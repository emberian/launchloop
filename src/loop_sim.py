#!/usr/bin/env python3
"""Nonlinear time-domain model of a finite, closed launch loop.

One closed rotor passes through four sections of a fixed guideway:

    east track -> east turnaround deflector -> west track -> west deflector

The rotor is a Lagrangian chain of material elements (no numerical transport);
the guideway is an Eulerian mesh. They exchange force through cloud-in-cell
weights, so the pair conserves transverse momentum and the magnetic force is
the gradient of one potential. Both transverse planes are carried: 0 is
vertical (the loaded plane on the tracks), 1 is horizontal (the loaded plane in
the deflectors).

What is in the model
  rotor      inertia in the material frame, centrifugal load on the design
             path, gravity, bending with soft hinges at the expansion joints,
             one shell ovalisation mode, temperature
  suspension bilateral repulsive screening law  F = -f_o e^{2x/b} + f_i e^{-2x/b}
             with the stator fields scheduled on rotor speed, hard walls at
             +-g0, a critical-current margin on the moving screen
  sheath     tensioned beam (tracks only), clamped at the stations, on a
             unilateral ground cradle during spin-up, held down by tension-only
             anchors with spreader footprints, with moving-ballast dampers
  control    strictly local: trim force proportional to the Doppler (material)
             transverse velocity of the rotor relative to the sheath; ballast
             force proportional to sheath velocity; anchor winch on its own
             footprint. Force limits, stroke limits and a first-order lag.
  vehicle    a sled that loads the rotor with its weight and takes its thrust
             from the rotor

Units are SI. Run `python3 loop_sim.py --help`.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time

import numpy as np
from numba import njit, prange

MU0 = 4e-7 * math.pi
SIGMA_SB = 5.670374419e-8


def defaults():
    return dict(
        # rotor (docs/02, docs/05: 3 kg/m, 50 mm, 14 km/s)
        m_r=3.0, v_max=14_000.0, B_r=2.51e4, w_r=0.05,
        joint_pitch=2.0, hinge=0.1,          # sleeve joints: bending stiffness ratio at a joint
        # shell n=2 mode (docs/09): static squeeze per line load, frequency, loss
        S_ov=79.607e-6 / 42_000.0, f_ov=2763.737, zeta_ov=0.005,
        E_wall=2.0e11, t_wall=2.4e-3, r_wall=0.025, yield_wall=1.0e9,
        # suspension: 50 mm clearance, 100 mm transverse decay (docs/05 section 6)
        g0=0.05, b=0.10, floor=0.2, bias_error=0.005, bias_corr=10.0, taper=0.0,
        # sheath (docs/07 table): 7.1 kg/m of which 3 kg/m is moving ballast
        m_s=7.1, m_b=3.0, T_s=5.0e5, B_s=5.02e4,
        grav=9.565,
        # geometry
        d=1.0, L_track=6000.0, R_D=14_000.0, arc=-1.0,
        # anchors: spacing, footprint half-width, lift surplus they hold down
        l_a=500.0, h_a=50.0, surplus=0.3, k_a=1.0e5, c_a=2.0e4, k_h=1.0e5, c_h=2.0e4, tension_max=10.0,
        # cradle under the sheath during spin-up
        k_g=1.0e5, c_g=2.0e3,
        # local control
        c_w=100.0, tau_a=1.0e-3, l_c=10.0, trim_track=35.0, trim_defl=200.0,
        c_s=20.0, amd_max=80.0, stroke=0.05, w_b=4.0, zeta_b=0.7,
        # thermal: 40 K bore, REBCO screen sized at utilisation u_J on the turn
        T_wall=40.0, emis=0.5, area=0.10, theta_D=470.0, molar=0.05585, u_J=0.62,
        q_ref=0.02053, b_ref=647.7e-6, f_ref=140_000.0,
        # vehicle
        m_v=5000.0, a_v=30.0, l_sled=50.0, s_start=300.0, drag_in_rotor=1.0,
        # schedule [s]
        t_dwell=1.0, t_ramp=40.0, t_settle=8.0, t_launch=-1.0, t_end=60.0,
        seed=7, rough=1.0e-5, layout="loop",
    )


def debye_cp(T, theta, molar):
    """Debye specific heat [J/kg/K] on an array of temperatures."""
    T = np.maximum(np.asarray(T, float), 1e-3)
    out = np.empty_like(T)
    grid = np.linspace(1e-6, 1.0, 2001)
    for n, temp in enumerate(T):
        x = grid * theta / temp
        integrand = x**4 / (4.0 * np.sinh(np.minimum(x, 600.0) / 2.0) ** 2)
        out[n] = 9 * 8.314462618 * (temp / theta) ** 3 * np.trapezoid(integrand, x) / molar
    return out


def rebco_jc(B, T):
    """Illustrative critical surface of docs/05 section 6 [A/mm^2], field normal to the tape."""
    frac = np.clip((T - 20.0) / 57.0, 0.0, None)
    J0 = 1400.0 + frac * (350.0 - 1400.0)
    Bs = 5.0 + frac * (0.7 - 5.0)
    Birr = 45.0 + frac * (7.0 - 45.0)
    ok = (J0 > 0) & (Bs > 0) & (Birr > 0)
    value = np.where(ok, J0 * np.clip(1 - B / np.where(ok, Birr, 1.0), 0, None) ** 2
                     / np.sqrt(1 + B / np.where(ok, Bs, 1.0)), 0.0)
    return np.clip(value, 0.0, None)


def build(P):
    """Guideway arrays for the chosen layout."""
    d = P["d"]
    if P["layout"] == "ring":            # a periodic track with no stations, for validation
        nt, nd = int(round(P["L_track"] / d)), 0
        kind = np.zeros(nt, np.int64)
        seg_start = [0]
    else:
        nt = int(round(P["L_track"] / d))
        # arc < 0: a full half-turn. A shorter arc keeps the turn's load, field and stiffness and
        # shortens only the time the rotor spends in it (and the loop's recirculation time).
        nd = int(round((P["arc"] if P["arc"] > 0 else math.pi * P["R_D"]) / d))
        kind = np.concatenate([np.zeros(nt), np.ones(nd), np.zeros(nt), np.ones(nd)]).astype(np.int64)
        seg_start = [0, nt + nd]
    N = len(kind)
    if N % 2:
        raise ValueError("cell count must be even")
    free = (kind == 0).astype(np.float64)
    if P["layout"] != "ring":
        for s0 in seg_start:               # station clamps: two cells at each end of a track
            free[[s0, s0 + 1, s0 + nt - 2, s0 + nt - 1]] = 0.0
    # anchors with triangular spreader footprints
    anchor = -np.ones(N, np.int64)
    wt = np.zeros(N)
    trib = -np.ones(N, np.int64)
    centres = []
    half = int(round(P["h_a"] / d))
    step = int(round(P["l_a"] / d))
    if P["l_a"] > 0:
        for s0 in seg_start:
            for c in range(s0 + step // 2, s0 + nt, step):
                a = len(centres)
                centres.append(c)
                lo, hi = max(s0 + 2, c - half), min(s0 + nt - 2, c + half + 1)
                cells = np.arange(lo, hi)
                shape = 1.0 - np.abs(cells - c) / (half + 1.0)
                wt[cells] = shape / shape.sum()
                anchor[cells] = a
                trib[max(s0, c - step // 2): min(s0 + nt, c + step - step // 2)] = a
    n_anchor = len(centres)
    theta_design = P["surplus"] * P["m_s"] * P["grav"] * P["l_a"] if n_anchor else 0.0
    p_a = theta_design * wt / d
    kap = np.zeros((2, N))
    track = kind == 0
    kap[0, track] = (P["grav"] + (P["m_s"] * P["grav"] + p_a[track]) / P["m_r"]) / P["v_max"] ** 2
    if nd:
        kap[1, kind == 1] = 1.0 / P["R_D"]
    load = np.maximum(P["m_r"] * (P["v_max"] ** 2 * kap[0] - P["grav"]), P["m_r"] * P["v_max"] ** 2 * kap[1])
    ffl = P["floor"] * np.maximum(load, P["m_r"] * P["grav"])
    n_tp = int(round(P["taper"] / d))
    if n_tp and nd:                       # geometric stiffness taper from each deflector into the track
        high = float(ffl[kind == 1].max())
        for s0 in seg_start:
            for n in range(n_tp):
                scale = high * (ffl[s0 + n_tp] / high) ** (n / n_tp)
                ffl[s0 + n] = max(ffl[s0 + n], scale)
                scale = high * (ffl[s0 + nt - 1 - n_tp] / high) ** (n / n_tp)
                ffl[s0 + nt - 1 - n] = max(ffl[s0 + nt - 1 - n], scale)
    rng = np.random.default_rng(P["seed"])
    span = max(1, int(round(P["bias_corr"] / d)))
    kernel = np.hanning(2 * span + 1)
    kernel /= np.sqrt(np.sum(kernel**2))
    err = np.empty((2, 2, N))
    for a in range(2):
        for p in range(2):
            raw = rng.standard_normal(N)
            err[a, p] = P["bias_error"] * np.real(np.fft.ifft(np.fft.fft(raw) * np.fft.fft(kernel, N)))
    return dict(N=N, nt=nt, nd=nd, kind=kind, free=free, anchor=anchor, wt=wt, trib=trib,
                n_anchor=n_anchor, theta_design=theta_design, kap=kap, ffl=ffl, err=err,
                centres=np.array(centres, np.int64), seg_start=seg_start)


PARALLEL = os.environ.get("LOOPSIM_PARALLEL", "0") == "1"   # one core per run is faster on a shared box


@njit(cache=True, parallel=PARALLEL, fastmath=False)
def step(n_sub, t, X, v, bias_v, dt, par, kind, free, kap, ffl, err, anchor, wt, trib, n_anchor,
         eta, w, ov, ovd, Trot, ftr_prev, y, u, zb, vb, ftrim, amd, oscA, oscB, cp_table,
         veh, flags, peak, work, cradle_on):
    """Advance n_sub ticks. Returns (t, X, status); status 0 running, 1 wall contact."""
    N = eta.shape[1]
    (m_r, B_r, d, b, g0, grav, m_f, m_b, T_s, B_s, c_w, tau_a, trim_track, trim_defl, c_s, amd_max,
     stroke, w_b, zeta_b, k_a, c_a, k_h, c_h, theta_design, tension_max, k_g, c_g, S_ov, hinge_pitch,
     hinge, T_wall, rad_coef, w_r, q_ref, f_ref, F_ref_coef, m_s, v_max, heat_drag, alpha) = par
    est = work[12:14]
    Fm = work[0:2]
    wcell = work[2:4]
    mom = work[4:6]
    bend = work[6:8]
    ftr_e = work[8]
    theta = work[9]
    yb = work[10]
    ub = work[11]
    status = 0
    for _ in range(n_sub):
        shift = X / d
        j0 = int(math.floor(shift))
        f = shift - j0
        j0 = j0 % N
        # vehicle
        s_veh, v_veh, W_veh, F_thr, l_sled, veh_on = veh[0], veh[1], veh[2], veh[3], veh[4], veh[5]
        # bending moments on the material mesh (soft hinges at joints)
        for p in range(2):
            for i in prange(N):
                im, ip = (i - 1) % N, (i + 1) % N
                stiff = B_r * (hinge if (i % hinge_pitch) == 0 else 1.0)
                mom[p, i] = stiff * (eta[p, im] - 2 * eta[p, i] + eta[p, ip]) / (d * d)
            for i in prange(N):
                im, ip = (i - 1) % N, (i + 1) % N
                bend[p, i] = (mom[p, im] - 2 * mom[p, i] + mom[p, ip]) / (d * d)
        # rotor elements
        for i in prange(N):
            c0 = (i + j0) % N
            c1 = (c0 + 1) % N
            squeeze = 0.0
            hot = 0.0
            for p in range(2):
                ye = (1 - f) * y[p, c0] + f * y[p, c1]
                ke = (1 - f) * kap[p, c0] + f * kap[p, c1]
                fl = (1 - f) * ffl[c0] + f * ffl[c1]
                eo = 1.0 + (1 - f) * err[0, p, c0] + f * err[0, p, c1]
                ei = 1.0 + (1 - f) * err[1, p, c0] + f * err[1, p, c1]
                g_p = grav if p == 0 else 0.0
                L = m_r * (bias_v * bias_v * ke - g_p)
                fo = (fl + (L if L > 0 else 0.0)) * eo
                fi = (fl + (-L if L < 0 else 0.0)) * ei
                x = eta[p, i] - ye
                sgn = 1.0 if ((1 - f) * kind[c0] + f * kind[c1] > 0.5) == (p == 1) else -1.0
                E = math.exp(2.0 * (x - sgn * ov[i]) / b)
                Ei = math.exp(-2.0 * (x + sgn * ov[i]) / b)
                force = -fo * E + fi * Ei
                squeeze += sgn * (fo * E + fi * Ei)
                face = fo * E if fo * E > fi * Ei else fi * Ei
                if face > hot:
                    hot = face
                Fm[p, i] = force
                ft = (1 - f) * ftrim[p, c0] + f * ftrim[p, c1]
                load = 0.0
                if p == 0 and veh_on > 0.5:
                    s_i = (i * d + X) % (N * d)
                    rel = (s_i - s_veh) / l_sled
                    if -0.5 < rel < 0.5:
                        load = -W_veh / l_sled * 2.0 * math.cos(math.pi * rel) ** 2
                acc = (m_r * v * v * ke - m_r * g_p + force + ft + load - bend[p, i]) / m_r
                w[p, i] += dt * acc
                if p == 0:
                    ftr_e[i] = ft
                if abs(x) >= g0:
                    flags[0] = 1.0
                    flags[1] = c0
                    flags[2] = p
                    flags[3] = x
            # shell ovalisation: exact update of a driven damped oscillator over one tick
            a0, a1 = ov[i], ovd[i]
            drive = S_ov * squeeze
            ov[i] = oscA[0, 0] * a0 + oscA[0, 1] * a1 + oscB[0] * drive
            ovd[i] = oscA[1, 0] * a0 + oscA[1, 1] * a1 + oscB[1] * drive
            # temperature: vehicle drag, AC loss of the trim field on the screen, radiation
            q = -rad_coef * (Trot[i] ** 4 - T_wall**4)
            if veh_on > 0.5 and heat_drag > 0.5:
                s_i = (i * d + X) % (N * d)
                rel = (s_i - s_veh) / l_sled
                if -0.5 < rel < 0.5:
                    q += F_thr / l_sled * 2.0 * math.cos(math.pi * rel) ** 2 * (v - v_veh)
            F_ref = F_ref_coef * math.sqrt(hot + 1e-9)
            rate = abs(ftr_e[i] - ftr_prev[i]) / dt
            q += q_ref * (rate / (4.0 * f_ref * F_ref)) * (abs(ftr_e[i]) / F_ref) ** 3
            ftr_prev[i] = ftr_e[i]
            k = int(Trot[i])
            if k > cp_table.shape[0] - 2:
                k = cp_table.shape[0] - 2
            Trot[i] += dt * q / (m_r * cp_table[k])
            peak[0, i] = hot
        for p in range(2):
            for i in prange(N):
                eta[p, i] += dt * w[p, i]
        # gather rotor force and Doppler velocity onto the guideway
        for c in prange(N):
            i0 = (c - j0) % N
            i1 = (i0 - 1) % N
            for p in range(2):
                wcell[p, c] = (1 - f) * w[p, i0] + f * w[p, i1]
                mom[p, c] = (1 - f) * Fm[p, i0] + f * Fm[p, i1]      # reuse as reaction buffer
        # material-frame estimate of the rotor's Doppler velocity relative to the sheath:
        # each element's sample is low-passed along the rotor (zero phase, length l_c) and the
        # packet rides downstream with it; a coil reads the packet that will be over it one
        # actuator lag later.
        for p in prange(2):
            for i in range(N):
                c0 = (i + j0) % N
                c1 = (c0 + 1) % N
                est[p, i] = w[p, i] - ((1 - f) * u[p, c0] + f * u[p, c1])
            for _r in range(2):
                acc = 0.0
                for i in range(2 * N):
                    k = i % N
                    acc = alpha * acc + (1 - alpha) * est[p, k]
                    if i >= N:
                        wcell[p, k] = acc
                acc = 0.0
                for i in range(2 * N - 1, -1, -1):
                    k = i % N
                    acc = alpha * acc + (1 - alpha) * wcell[p, k]
                    if i < N:
                        est[p, k] = acc
        lead = v * tau_a / d
        for p in range(2):
            for c in prange(N):
                e = c - j0 - f - lead
                e0 = math.floor(e)
                fe = e - e0
                k0 = int(e0) % N
                bend[p, c] = (1 - fe) * est[p, k0] + fe * est[p, (k0 + 1) % N]
        # anchors: footprint means, winch law, tension only
        for a in range(n_anchor):
            yb[a] = 0.0
            ub[a] = 0.0
            theta[a] = 0.0
            yb[n_anchor + a] = 0.0
            ub[n_anchor + a] = 0.0
        for c in range(N):
            a = anchor[c]
            if a >= 0:
                yb[a] += wt[c] * y[0, c]
                ub[a] += wt[c] * u[0, c]
                yb[n_anchor + a] += wt[c] * y[1, c]
                ub[n_anchor + a] += wt[c] * u[1, c]
            a = trib[c]
            if a >= 0:
                theta[a] += (m_r * (bias_v * bias_v * kap[0, c] - grav) - m_s * grav) * d
        for a in range(n_anchor):
            ff = theta[a]
            if ff < 0.0:
                ff = 0.0
            ten = ff + k_a * yb[a] + c_a * ub[a]
            if ten < 0.0:
                ten = 0.0
                if ff > 0.0:
                    flags[4] += 1.0
            if ten > tension_max * theta_design:
                ten = tension_max * theta_design
            theta[a] = ten
            theta[n_anchor + a] = -(k_h * yb[n_anchor + a] + c_h * ub[n_anchor + a])
        # sheath, ballast, trim
        for p in range(2):
            g_p = grav if p == 0 else 0.0
            for c in prange(N):
                limit = trim_track if kind[c] == 0 else trim_defl
                cmd = -c_w * m_r * bend[p, c]
                if cmd > limit:
                    cmd = limit
                elif cmd < -limit:
                    cmd = -limit
                react = -mom[p, c] - ftrim[p, c]
                ftrim[p, c] += dt / tau_a * (cmd - ftrim[p, c])
                if free[c] > 0.5:
                    cm, cp_, cmm, cpp = (c - 1) % N, (c + 1) % N, (c - 2) % N, (c + 2) % N
                    lap = (y[p, cm] - 2 * y[p, c] + y[p, cp_]) / (d * d)
                    bi = (y[p, cmm] - 4 * y[p, cm] + 6 * y[p, c] - 4 * y[p, cp_] + y[p, cpp]) / d**4
                    A = amd[p, c] + m_b * (w_b * w_b * (zb[p, c] - y[p, c]) + 2 * zeta_b * w_b * (vb[p, c] - u[p, c]))
                    total = react - m_s * g_p + T_s * lap - B_s * bi + A
                    if p == 0 and cradle_on > 0.5:
                        support = -k_g * y[p, c] - c_g * u[p, c]
                        if support > 0.0:
                            total += support
                    a = anchor[c]
                    if a >= 0:
                        if p == 0:
                            total -= theta[a] * wt[c] / d
                        else:
                            total += theta[n_anchor + a] * wt[c] / d
                    Fm[p, c] = total          # reuse: frame force buffer
                    bend[p, c] = A
        for p in range(2):
            for c in prange(N):
                if free[c] > 0.5:
                    u[p, c] += dt * Fm[p, c] / m_f
                    vb[p, c] -= dt * bend[p, c] / m_b
        for p in range(2):
            for c in prange(N):
                if free[c] > 0.5:
                    y[p, c] += dt * u[p, c]
                    zb[p, c] += dt * vb[p, c]
                    rel = zb[p, c] - y[p, c]
                    if abs(rel) >= stroke:          # inelastic stop, momentum conserving
                        excess = rel - (stroke if rel > 0 else -stroke)
                        share = m_b / (m_b + m_f)
                        y[p, c] += share * excess
                        zb[p, c] -= (1 - share) * excess
                        if rel * (vb[p, c] - u[p, c]) > 0:
                            vc = (m_f * u[p, c] + m_b * vb[p, c]) / (m_f + m_b)
                            u[p, c] = vc
                            vb[p, c] = vc
                        flags[5] += 1.0
                    drive = -c_s * (m_f + m_b) * u[p, c]
                    if drive > amd_max:
                        drive = amd_max
                    elif drive < -amd_max:
                        drive = -amd_max
                    amd[p, c] = drive
        t += dt
        X += v * dt
        if veh_on > 0.5:
            veh[0] += veh[1] * dt
            veh[1] += veh[6] * dt
        if flags[0] > 0.5:
            status = 1
            break
    return t, X, status


def speed_profile(t, P):
    """Rest, then a smooth ramp to v_max."""
    s = (t - P["t_dwell"]) / P["t_ramp"]
    s = min(1.0, max(0.0, s))
    return P["v_max"] * s * s * (3 - 2 * s)


def run(P, out=sys.stdout, n_diag=1400):
    G = build(P)
    N, d = G["N"], P["d"]
    dt = d / P["v_max"]
    m_f = P["m_s"] - P["m_b"]
    w2 = 2 * math.pi * P["f_ov"]
    from scipy.linalg import expm
    Ac = np.array([[0.0, 1.0], [-w2 * w2, -2 * P["zeta_ov"] * w2]])
    oscA = expm(Ac * dt)
    oscB = np.linalg.solve(Ac, (oscA - np.eye(2)) @ np.array([0.0, w2 * w2]))
    cp_table = debye_cp(np.arange(0.0, 3000.0), P["theta_D"], P["molar"])
    hinge_pitch = max(1, int(round(P["joint_pitch"] / d)))
    par = np.array([
        P["m_r"], P["B_r"], d, P["b"], P["g0"], P["grav"], m_f, P["m_b"], P["T_s"], P["B_s"], P["c_w"],
        P["tau_a"], P["trim_track"], P["trim_defl"], P["c_s"], P["amd_max"], P["stroke"], P["w_b"],
        P["zeta_b"], P["k_a"], P["c_a"], P["k_h"], P["c_h"], G["theta_design"], P["tension_max"],
        P["k_g"], P["c_g"], P["S_ov"], hinge_pitch, P["hinge"], P["T_wall"],
        P["emis"] * SIGMA_SB * P["area"], P["w_r"], P["q_ref"], P["f_ref"],
        P["b_ref"] * math.sqrt(2 * P["w_r"] / MU0), P["m_s"], P["v_max"], P["drag_in_rotor"],
        math.exp(-d / P["l_c"]),
    ])
    rng = np.random.default_rng(P["seed"] + 1)
    eta = P["rough"] * rng.standard_normal((2, N))
    w = np.zeros((2, N))
    ov, ovd = np.zeros(N), np.zeros(N)
    Trot = np.full(N, P["T_wall"])
    ftr_prev = np.zeros(N)
    y, u, zb, vb = (np.zeros((2, N)) for _ in range(4))
    ftrim, amd = np.zeros((2, N)), np.zeros((2, N))
    veh = np.zeros(8)
    flags = np.zeros(8)
    peak = np.zeros((1, N))
    na = max(1, G["n_anchor"])
    work = np.zeros((14, max(N, 2 * na)))
    track = G["kind"] == 0
    defl = ~track
    # screen thickness sized on the turn: sheet current B/mu0 at utilisation u_J, 40 K
    f_turn = P["m_r"] * P["v_max"] ** 2 / P["R_D"] * (1 + P["floor"])
    B_turn = math.sqrt(2 * MU0 * f_turn / P["w_r"])
    t_screen = B_turn / MU0 / (P["u_J"] * rebco_jc(np.array(B_turn), np.array(40.0)) * 1e6)
    info = dict(cells=N, dt=dt, track_cells=int(track.sum()), deflector_cells=int(defl.sum()),
                anchors=G["n_anchor"], anchor_pretension_N=G["theta_design"],
                design_curvature_track=float(G["kap"][0][track].min()), B_turn_T=B_turn,
                screen_thickness_mm=float(t_screen * 1e3),
                track_bias_stiffness=float(2 * (1 + 2 * P["floor"]) * P["m_s"] * P["grav"] / P["b"]))
    print(json.dumps(dict(event="setup", **info)), file=out, flush=True)
    t, X = 0.0, 0.0
    status, launched, first = 0, False, {}
    t0 = time.time()
    cradle_on = 1.0 if P["layout"] != "ring" else 0.0
    t_full = P["t_dwell"] + P["t_ramp"]
    hist = dict(amp=[])
    while t < P["t_end"] and status == 0:
        v = speed_profile(t + 0.5 * n_diag * dt, P) if P["layout"] != "ring" else P["v_max"]
        if P["layout"] != "ring" and t > t_full + 0.5 * P["t_settle"]:
            cradle_on = 0.0
        if P["t_launch"] >= 0 and not launched and t >= P["t_launch"]:
            launched = True
            veh[:] = [P["s_start"], 0.0, P["m_v"] * P["grav"], P["m_v"] * P["a_v"], P["l_sled"], 1.0, P["a_v"], 0.0]
        if launched and veh[5] > 0.5 and veh[0] > P["L_track"] - 2 * P["l_sled"]:
            veh[5] = 0.0
            print(json.dumps(dict(event="vehicle leaves track", t=t, v_vehicle=veh[1])), file=out, flush=True)
        for _ in range(10):
            if P["layout"] != "ring":
                v = speed_profile(t + 0.05 * n_diag * dt, P)
            t, X, status = step(n_diag // 10, t, X, v, v, dt, par, G["kind"], G["free"], G["kap"], G["ffl"],
                                G["err"], G["anchor"], G["wt"], G["trib"], G["n_anchor"], eta, w, ov, ovd, Trot,
                                ftr_prev, y, u, zb, vb, ftrim, amd, oscA, oscB, cp_table, veh, flags, peak, work,
                                cradle_on)
            if status:
                break
        # diagnostics on the guideway mesh
        shift = X / d
        j0 = int(math.floor(shift)) % N
        f = shift - math.floor(shift)
        cell = (np.arange(N) + j0) % N
        gap = eta - ((1 - f) * y[:, cell] + f * y[:, (cell + 1) % N])
        on_track = track[cell]
        B_face = np.sqrt(2 * MU0 * peak[0] / P["w_r"])
        util = (B_face / MU0) / (np.maximum(rebco_jc(B_face, Trot), 1e-9) * 1e6 * t_screen)
        row = dict(
            t=round(t, 4), v=round(v, 1),
            gap_track_mm=[round(float(np.max(abs(gap[p][on_track]))) * 1e3, 4) for p in range(2)],
            gap_defl_mm=[round(float(np.max(abs(gap[p][~on_track]))) * 1e3, 4) if defl.any() else 0.0 for p in range(2)],
            sheath_mm=[round(float(np.max(abs(y[p]))) * 1e3, 3) for p in range(2)],
            oval_um=round(float(np.max(abs(ov))) * 1e6, 3),
            T_max=round(float(Trot.max()), 3), util_max=round(float(util.max()), 4),
            trim_sat=round(float(np.mean(abs(ftrim[0][track]) > 0.98 * P["trim_track"])), 4),
            stroke_mm=round(float(np.max(abs(zb - y))) * 1e3, 2),
            tension_N=[round(float(work[9][: G["n_anchor"]].min()), 1), round(float(work[9][: G["n_anchor"]].max()), 1)] if G["n_anchor"] else [0, 0],
            slack_ticks=int(flags[4]), stop_hits=int(flags[5]),
        )
        if launched:
            row["vehicle"] = [round(float(veh[0]), 1), round(float(veh[1]), 1)]
        sigma_ov = P["E_wall"] * 3 * np.max(abs(ov)) * P["t_wall"] / (2 * P["r_wall"] ** 2)
        row["oval_stress_MPa"] = round(float(sigma_ov) / 1e6, 3)
        hinge_angle = np.max(abs(eta[:, :-2] - 2 * eta[:, 1:-1] + eta[:, 2:])) / d
        row["hinge_mrad"] = round(float(hinge_angle) * 1e3, 5)
        print(json.dumps(row), file=out, flush=True)
        hist["amp"].append((t, max(row["gap_track_mm"]), max(row["sheath_mm"])))
        for key, bad in (("quench", row["util_max"] >= 1.0), ("ballast stop", flags[5] > 0),
                         ("anchor slack", flags[4] > 0), ("trim saturated on >5% of track", row["trim_sat"] > 0.05),
                         ("shell yield", sigma_ov > P["yield_wall"])):
            if bad and key not in first:
                first[key] = round(t, 4)
                print(json.dumps(dict(event="first " + key, t=round(t, 4), v=round(v, 1))), file=out, flush=True)
        if status == 1:
            c = int(flags[1])
            first["wall contact"] = round(t, 4)
            print(json.dumps(dict(event="wall contact", t=round(t, 4), v=round(v, 1), cell=c, plane=int(flags[2]),
                                  section="deflector" if G["kind"][c] else "track", gap_mm=flags[3] * 1e3)),
                  file=out, flush=True)
    print(json.dumps(dict(event="end", t=round(t, 4), status=int(status), first=first,
                          wall_seconds=round(time.time() - t0, 1))), file=out, flush=True)
    return hist, first


def main():
    P = defaults()
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for key, value in P.items():
        parser.add_argument("--" + key, type=type(value), default=value)
    args = parser.parse_args()
    P.update(vars(args))
    run(P)


if __name__ == "__main__":
    main()
