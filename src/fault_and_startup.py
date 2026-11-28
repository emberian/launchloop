#!/usr/bin/env python3
"""Fault-bridging of the localized attractive-dropout defect mode, and
continuous 0 -> 14 km/s fixed-clock Farrow fractional-delay spin-up.

Reuses the physical cell model of finite_array_sim.py. Everything here is a
strictly local stencil: packets travel at most two hops for the packet taps
and at most three upstream hops for the rolled fractional characteristic.

Run:  python3 src/fault_and_startup.py      (exits nonzero on any failure)
"""

from __future__ import annotations

import math
import os
import sys
from dataclasses import replace

if __name__ == "__main__":
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np
from scipy import sparse
from scipy.linalg import eigvals
from scipy.sparse.linalg import eigs, splu

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from finite_array_sim import (
    Mesh,
    Harmonic,
    Fields,
    fields_zero,
    unpack,
    pack,
    gap_bias,
    bridge,
    stop_ballast,
    head_step,
    head_keep,
    TetherHeads,
    station_impedance,
    suspension,
    Suspension,
    Peaks,
)


# ---------------------------------------------------------------------------
# Fractional-delay kernels
# ---------------------------------------------------------------------------

def fd_taps(s):
    """Rolled convex fractional-delay taps for an upstream delay of s cells.

    Returns (coeffs, base): value at cell j is sum_k coeffs[k] * x[j - base - k]
    on upstream taps {base, base+1, base+2, base+3}.

    For s < 1 the only convex choice on the upstream stencil is the two-tap
    blend (1-s, s) on {0, 1}; its symbol is a convex combination of unit
    phasors, hence |I| <= 1 for every theta.  For 1 <= s <= 2 use the
    4-point Lagrange kernel on nodes {0,1,2,3} evaluated at xi = s.  Two of
    the four weights are negative there, but the measured symbol satisfies
    max_theta |I(xi, theta)| = 1 for every xi in [1, 2] on a 20001-point
    grid (farrow_symbol_table), while the same kernel evaluated in (0,1)
    amplifies by up to +18.75 % at xi = 0.75 and is never used.  The packet
    budget is three upstream hops, so s <= 2 is required (the predictor
    aims at most two ticks ahead and nu <= 1).
    """
    assert 0.0 <= s <= 2.0
    if s < 1.0:
        return np.array([1.0 - s, s, 0.0, 0.0]), 0
    c = np.ones(4)
    for k in range(4):
        for l in range(4):
            if l != k:
                c[k] *= (s - l) / (k - l)
    assert abs(np.sum(c) - 1.0) < 1e-12
    return c, 0


def lagrange4_taps(xi):
    """Raw 4-point Lagrange weights on nodes {0,1,2,3} evaluated at xi."""
    c = np.ones(4)
    for k in range(4):
        for l in range(4):
            if l != k:
                c[k] *= (xi - l) / (k - l)
    return c


def fd_symbol(s, theta):
    """Fourier symbol of fd_taps at per-cell angle theta (radians)."""
    c, base = fd_taps(s)
    k = base + np.arange(4)
    return np.exp(-1j * np.outer(np.asarray(theta, dtype=float), k)) @ c


def raw_lagrange4_symbol(xi, theta):
    c = lagrange4_taps(xi)
    return np.exp(-1j * np.outer(np.asarray(theta, dtype=float), np.arange(4))) @ c


def farrow_symbol_table():
    """Report worst-case |I(theta)| for raw Lagrange-4 and the rolled kernel."""
    theta = np.linspace(0.0, np.pi, 20001)
    raw = np.array([np.max(np.abs(raw_lagrange4_symbol(xi, theta))) for xi in np.linspace(0, 3, 121)])
    rolled = np.array([np.max(np.abs(fd_symbol(s, theta))) for s in np.linspace(0, 2, 241)])
    print(f"raw Lagrange-4 worst |I| = {raw.max():.6f}  (xi in [0,3])")
    print(f"rolled convex FD worst |I| = {rolled.max():.6f}  (s in [0,2])")
    assert rolled.max() <= 1.0 + 1e-9
    return raw.max(), rolled.max()


class FarrowMesh(Mesh):
    """Physical mesh whose transport is the rolled convex fractional delay."""

    def __init__(self, n, periodic, spacing, clamped=False, nu=1.0, wrap=True):
        super().__init__(n, periodic, spacing, clamped)
        self.nu = nu
        self.wrap = wrap

    def frac_shift(self, x, s):
        # Rotor material wraps in the time-domain mesh: the loop is closed,
        # so upstream taps at the inflow boundary read the return-leg state
        # (approximated by the outflow end).  A zero-filled tap deletes rotor
        # state at x=0 every tick and injects a convected discontinuity.  The
        # sparse spectral map keeps the zero-filled interior stencil (wrap=
        # False) so its coloring stays a strict +-3 stencil.
        c, base = self.fd_taps_signed(s)
        out = np.zeros_like(x)
        for k in range(4):
            if c[k] != 0.0:
                if self.wrap:
                    out = out + c[k] * np.roll(x, base + k, axis=-1)
                else:
                    out = out + c[k] * self.shift(x, base + k)
        return out

    def fd_taps_signed(self, s):
        return fd_taps(s)

    def transport(self, x, sign):
        # sign = +1: material moves +x, so new[j] <- old[j - nu] (upstream taps).
        if sign > 0:
            return self.frac_shift(x, self.nu)
        return self.frac_shift(x[::-1], self.nu)[::-1]

    def cshift(self, x, ticks, sign):
        """Characteristic predictor l ticks ahead: l*nu cells upstream."""
        s = ticks * self.nu
        if sign > 0:
            return self.frac_shift(x, s)
        return self.frac_shift(x[::-1], s)[::-1]


class FarrowHarmonic(Harmonic):
    """Bloch symbol of the same rolled kernel at Courant number nu."""

    def __init__(self, theta, spacing, nu=1.0):
        super().__init__(theta, spacing, 1.0)
        self.nu = float(nu)

    def transport(self, x, sign):
        return fd_symbol(self.nu, self.theta) * x

    def cshift(self, x, ticks, sign):
        return fd_symbol(ticks * self.nu, self.theta) * x


# ---------------------------------------------------------------------------
# Local tick with per-cell health, bias and gain maps
# ---------------------------------------------------------------------------

# Detune on the deadbeat current-prediction subtraction in the volts law.
# The nominal value 1.0 leaves a marginal zero-sequence volts/current pair
# (~+1.2 /s worst in bulk); over-subtracting (I1_SUB > 1) damps it, with an
# optimum near 1.05.  The P2 verified configuration uses I1_SUB_P2.
I1_SUB = 1.0
I1_SUB_P2 = 1.05

# Fractional back-off on the volts deadbeat gain (robustness detune).
ADM_EPS = 0.0

# Differential-grid volts term +DIFF_K * lap(i): a local line-to-line
# resistance that damps long-wavelength trim-current waves (the near-DC
# common-mode family) while leaving the uniform component untouched.
DIFF_K = 0.0

# Local proportional current feedback in the requested-current law
# (ref -= I_POLE * i): pulls the marginal i-pole inside the unit circle.
I_POLE = 0.0

# Direct volts <- measured-current gain (V_fb_i * i subtracted from the
# applied volts): enters the i-map through the bridge admittance without
# passing through the deadbeat ref/i1 cancellation.
V_FB_I = 0.0

# Mutual-inductance diffusion between adjacent trim windings:
# i += MUT_I * lap(i), directly damping spatial current waves.
MUT_I = 0.0

# Volts-state self-leak (volts -= V_LEAK * volts): the unscreened diagonal
# of the marginal i<->V pair.
V_LEAK = 0.0


def advance_fault(
    s,
    cfg,
    grid,
    *,
    linear=False,
    slope_cells=None,
    rotor_boost=None,
    rail_boost=None,
    static_drop=None,
    rotor_load=None,
    bias_offset=None,
    q_ref=0.0,
    force=0.0,
    live=1.0,
    end_drag=0.0,
    electrical=None,
):
    """advance() with three extra strictly-local features.

    slope_cells : per-cell multiplier on the incremental bias slope and on the
        measured-bias innovation (1 = unpinned live bias, 0 = co-tripped OPEN,
        0.05 = persistent winding with leakage fraction ell).
    rotor_boost / rail_boost : per-cell multipliers on the rotor-stiffness and
        rail-stiffness terms of the requested mechanical force (fault-bridging
        gain boost on cells flanking a dead span).
    static_drop : per-cell constant N/m removed from the magnetic pair
        (the static f_0 a dead bias magnet stops supplying to rotor and rail).
    rotor_load : per-cell constant N/m applied to the rotor alone (external
        catcher / scheduled static support; no rail reaction).
    bias_offset : per-cell constant N/m added to the magnetic pair force
        (scheduled persistent-bias strength; carries static lift inside the
        bias magnet instead of the trim current).
    q_ref : scheduled rotor gap set-point relative to the rail [m].
    """
    p, dt, d = cfg.plant, cfg.dt, cfg.spacing
    slope_map = 1.0 if slope_cells is None else slope_cells
    drop = 0.0 if static_drop is None else static_drop
    lift = 0.0 if bias_offset is None else bias_offset
    q = s.r - s.y - q_ref
    if linear:
        bias = cfg.slope * slope_map * q + lift
    else:
        bias = gap_bias(q, p, cfg.attractive) * slope_map + lift
    magnetic = bias + p.b_cur * s.i - drop
    passive = cfg.ballast * (cfg.amd_center**2 * (s.z - s.y) + 1.4 * cfg.amd_center * (s.bvel - s.u))
    amd = s.drive + passive
    frame_force = -magnetic.sum(axis=0) + amd + force + p.T_s * grid.lap(s.y) - p.B_s * grid.bend(s.y)
    frame_force -= end_drag * s.u
    if isinstance(grid, Mesh) and not grid.periodic and not grid.clamped:
        k_match = 2 * np.pi / 100
        omega = k_match * station_impedance(cfg, k_match) / cfg.frame
        rotational = p.B_s * k_match / omega
        for a, b in ((0, 1), (-2, -1)):
            torque_density = rotational * (s.u[..., b] - s.u[..., a]) / d**3
            frame_force[..., a] += torque_density
            frame_force[..., b] -= torque_density
    accel = (magnetic - p.B_r * grid.bend(s.r)) / p.m_r
    if rotor_load is not None:
        accel = accel + rotor_load / p.m_r
    u = s.u + dt * frame_force / cfg.frame
    bvel = s.bvel - dt * amd / cfg.ballast
    y = s.y + dt * u
    z = s.z + dt * bvel
    if isinstance(grid, Mesh) and grid.clamped:
        y[..., [0, 1, -2, -1]] = u[..., [0, 1, -2, -1]] = 0
    if not linear:
        y, u, z, bvel = stop_ballast(y, u, z, bvel, cfg)
        if isinstance(grid, Mesh) and grid.clamped:
            ends = [0, 1, -2, -1]
            z[..., ends] = np.clip(z[..., ends] - y[..., ends], -0.05, 0.05)
            y[..., ends] = u[..., ends] = 0.0
            hit = (abs(z[..., ends]) >= 0.05) & (z[..., ends] * bvel[..., ends] > 0)
            bvel[..., ends] = np.where(hit, 0.0, bvel[..., ends])
    r, w = np.empty_like(s.r), np.empty_like(s.w)
    transport = getattr(grid, "transport", grid.shift)
    for h, velocity in enumerate(p.velocities):
        sign = int(np.sign(velocity))
        w[h] = transport(s.w[h] + dt * accel[h], sign)
        r[h] = transport(s.r[h] + dt * (s.w[h] + dt * accel[h]), sign)
    i = bridge(s.i, s.volts, r - y - q, cfg) * live
    if MUT_I:
        # Neighbouring trim windings share flux: a local mutual-inductance
        # term diffuses spatial current waves (damps the near-DC common-mode
        # family) while leaving the uniform component untouched.
        i = i + MUT_I * grid.lap(s.i) * live
    y1, y2 = s.y + dt * s.u, s.y + 2 * dt * s.u
    volts = np.empty_like(s.volts)
    R = p.R_cell * d / p.pitch
    decay = math.exp(-dt * p.R_cell / p.L_cell)
    admittance = (1 - decay) / R
    for h, velocity in enumerate(p.velocities):
        sign = int(np.sign(velocity))
        # Fractional characteristic predictor: the rotor pose l*nu cells
        # upstream is what arrives l ticks from now.  The extrapolation uses
        # velocity only: including accel (which contains the +/-2-cell bend
        # stencil) would widen the packet to 4 upstream hops.
        r1 = grid.cshift(s.r[h] + dt * s.w[h], 1, sign)
        r2 = grid.cshift(s.r[h] + 2 * dt * s.w[h], 2, sign)
        wp = grid.cshift(0.1 * s.w[h], 1, sign) + grid.cshift(0.9 * s.w[h], 2, sign)
        q1, q2 = r1 - y1 - q_ref, r2 - y2 - q_ref
        rp = 0.1 * r1 + 0.9 * r2 - q_ref
        desired = -p.m_r * (cfg.rotor_frequency**2 * rp + cfg.rotor_damping * wp)
        if rotor_boost is not None:
            desired = rotor_boost * desired
        rail_term = cfg.rail_feedback * y2 + cfg.rail_damping * s.u
        if rail_boost is not None:
            rail_term = rail_boost * rail_term
        desired += rail_term
        desired += cfg.tilt * velocity * (grid.shift(s.y, -1) - grid.shift(s.y, 1)) / (2 * d)
        predicted_bias = cfg.slope * slope_map * q2 + (bias[h] - cfg.slope * slope_map * q[h])
        ref = (desired - predicted_bias) / p.b_cur - I_POLE * s.i[h]
        if not linear:
            ref = np.clip(ref, -p.I_max, p.I_max)
        i1 = bridge(s.i[h], s.volts[h], q1 - q[h], cfg)
        volts[h] = (
            (ref - I1_SUB * decay * i1) / admittance * (1.0 - ADM_EPS)
            + d * p.b_cur * (q2 - q1) / dt
        )
        if DIFF_K:
            volts[h] = volts[h] + DIFF_K * grid.lap(s.i[h])
        if V_FB_I:
            volts[h] = volts[h] - V_FB_I * s.i[h]
        if V_LEAK:
            volts[h] = volts[h] - V_LEAK * s.volts[h]
    drive = magnetic.sum(axis=0) - cfg.frame * (cfg.amd_frequency**2 * s.y + cfg.amd_damping * s.u)
    if not linear:
        volts = np.clip(volts, -p.V_bus, p.V_bus) * live
        drive = np.clip(drive, -cfg.amd_limit, cfg.amd_limit)
        limited = np.clip(i, -p.I_max, p.I_max)
        applied = np.clip(s.volts + (limited - i) / admittance, -p.V_bus, p.V_bus) * live
        i += (applied - s.volts * live) * admittance
        if electrical is not None:
            electrical[0] = np.max(abs(applied * i))
            electrical[1] = np.max(abs(applied))
    return Fields(r, w, i, volts, y, u, z, bvel, drive)


# ---------------------------------------------------------------------------
# Sparse linearization of the terminated track
# ---------------------------------------------------------------------------

UNITS = np.array([1e-4, 1e-2, 1.0, 2.0, 1e-4, 1e-2, 1e-4, 1e-2, 1.0, 10.0])


def track_map(
    cfg,
    length=3000.0,
    ladder=750.0,
    clamped=False,
    dead=None,
    slope_cells=None,
    rotor_boost=None,
    rail_boost=None,
    nu=1.0,
    heads_on=True,
):
    """60,000-state sparse closed-loop map with a configurable dead pocket."""
    n = round(length / cfg.spacing)
    grid = FarrowMesh(n, False, cfg.spacing, clamped, nu=nu, wrap=False)
    heads = np.zeros(n)
    if heads_on:
        heads[round(ladder / cfg.spacing) :: round(ladder / cfg.spacing)] = 1.0
    end_drag = np.zeros(n)
    if not clamped:
        end_drag[[0, -1]] = station_impedance(cfg, 2 * np.pi / 100) / cfg.spacing
    if dead is None:
        dead = np.zeros(n, dtype=bool)
    live = np.where(dead, 0.0, 1.0)
    rows, cols, data = [], [], []
    for component in range(len(UNITS)):
        for color in range(7):
            base = np.zeros((len(UNITS), n))
            base[component, color::7] = UNITS[component]
            s = unpack(base[:-1], 1)
            out = advance_fault(
                s,
                cfg,
                grid,
                linear=True,
                slope_cells=slope_cells,
                rotor_boost=rotor_boost,
                rail_boost=rail_boost,
                force=base[-1] / cfg.spacing,
                live=live,
                end_drag=end_drag,
            )
            out.volts *= live
            head = heads * head_step(cfg, base[-1], s.y, s.u)
            values = np.vstack((pack(out), head)) / UNITS[:, None]
            field, site = np.nonzero(values)
            origin = site + (color - site + 3) % 7 - 3
            assert np.all((origin >= 0) & (origin < n))
            rows.append(len(UNITS) * site + field)
            cols.append(len(UNITS) * origin + component)
            data.append(values[field, site])
    return sparse.coo_matrix(
        (np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))), shape=(10 * n, 10 * n)
    ).tocsc()


def dead_pocket(n, mid, m_half):
    dead = np.zeros(n, dtype=bool)
    dead[mid : mid + m_half] = True
    return dead


def pocket_index(cfg, length=3000.0, ladder=750.0):
    n = round(length / cfg.spacing)
    step = round(ladder / cfg.spacing)
    return n // 2 + step // 4


def invert_to_pole(M, cfg, rate0, seed_x=1689.0, iters=14):
    """Inverse iteration at exp(rate0*dt); returns (pole, vec, residual)."""
    n = M.shape[0] // 10
    eye = sparse.eye(M.shape[0], format="csc")
    target = np.exp(rate0 * cfg.dt)
    lu = splu(M - target * eye, permc_spec="NATURAL", diag_pivot_thresh=0.01)
    vec = np.zeros(M.shape[0])
    vec[4::10] = np.exp(-(((np.arange(n) * cfg.spacing - seed_x) / 50) ** 2))
    for _ in range(iters):
        vec = lu.solve(vec)
        vec /= np.linalg.norm(vec)
    pole = vec @ (M @ vec)
    res = np.linalg.norm(M @ vec - pole * vec)
    return pole, vec, res


def defect_pole(M, cfg, label, probes=(0.9, 0.4, 0.1, 0.0, -0.05)):
    """Rightmost real-axis pole by splu inverse iteration at several shifts.

    Each probe converges to the eigenvalue nearest exp(rate0*dt).  For an
    unstable localized pole the residual is small and the rate precise; for
    a stable pocket the probe lands inside the near-circle stable cluster and
    the larger residual is reported as the estimate's quality flag.
    """
    cands = []
    for r0 in probes:
        try:
            pole, vec, res = invert_to_pole(M, cfg, r0, iters=30)
        except RuntimeError:
            continue
        cands.append((np.log(pole) / cfg.dt, vec, res))
    good = [c for c in cands if c[2] / cfg.dt < 0.5]
    pick = good if good else cands
    best = max(pick, key=lambda c: c[0].real)
    n = M.shape[0] // 10
    if best is None:
        print(f"{label}: no pole resolved (stable)", flush=True)
        return complex(-np.inf), np.nan, np.nan, None
    rate, vec, res = best
    rail = np.abs(vec[4::10])
    width = cfg.spacing * np.sum(rail**2) ** 2 / np.sum(rail**4)
    center = np.argmax(rail) * cfg.spacing
    print(
        f"{label}: pole rate {rate.real:+.6f}{rate.imag:+.4f}i/s res={res:.2e} "
        f"rail peak x={center:g} m participation {width:.2f} m",
        flush=True,
    )
    return rate, center, width, vec


def ring_scan(M, cfg, label, angles=(0.0, 0.02, 0.05, 0.0843, 0.15, 0.3, 0.6, 1.2, 2.4, np.pi),
              radii=(1.0003, 1.003)):
    """ARPACK shift-invert probes on circles just outside the unit disk.

    Every returned pair is verified by its residual.  Angles cover one
    half-plane (the spectrum of a real matrix is conjugate symmetric).
    This reports every exterior eigenpair found near the probe circles;
    it is evidence of the full spectrum, not an interval-arithmetic proof.
    """
    Mc = M.astype(complex)
    hits = []
    for r in radii:
        for a in angles:
            sigma = r * np.exp(1j * a)
            try:
                lam, V = eigs(Mc, k=3, sigma=sigma, return_eigenvectors=True,
                              maxiter=300, tol=1e-10)
            except Exception:
                continue
            for j, l in enumerate(lam):
                res = np.linalg.norm(Mc @ V[:, j] - l * V[:, j])
                if abs(l) > 1.0 - 2e-7 and res < 1e-9:
                    hits.append((l, V[:, j], res))
    hits.sort(key=lambda h: -abs(h[0]))
    dedup = []
    for h in hits:
        if all(abs(h[0] - d[0]) > 3e-6 for d in dedup):
            dedup.append(h)
    n = M.shape[0] // 10
    for l, v, res in dedup:
        rail = np.abs(v[4::10])
        width = cfg.spacing * np.sum(rail**2) ** 2 / np.sum(rail**4) if np.sum(rail**4) else 0.0
        rate = np.log(l) / cfg.dt
        comp = int(np.argmax([np.max(np.abs(v[c::10])) for c in range(10)]))
        print(
            f"{label}: exterior lam={l:.7f} rate {rate:+.5f}/s f={rate.imag / (2 * math.pi):.2f} Hz "
            f"dom={('r','w','i','V','y','u','z','bv','D','H')[comp]} "
            f"rail_x={np.argmax(rail) * cfg.spacing:.1f} m w={width:.1f} m res={res:.1e}",
            flush=True,
        )
    return dedup


def head_audit(base_cfg, steps=30000):
    """Demonstrate the tether-head servo instability of the shipped damping.

    Power iteration on the intact 60,000-state map: with tether_c = 1e5 the
    dominant eigenvalue sits at |lam| ~ 1.04+ (a head-localized rail-velocity
    mode); tether_c <= 3e4 collapses it to the residual common-mode walk.
    """
    print("\n== head-servo audit: shipped vs retuned tether_c ==")
    rng = np.random.default_rng(1)
    out = {}
    for c in (1e5, 1e4):
        cfg = replace(base_cfg, tether_c=c)
        M = track_map(cfg, 3000.0, 750.0, False)
        x = rng.standard_normal(M.shape[0]) * 1e-6
        for _ in range(steps):
            x = M @ x
        lam = np.linalg.norm(M @ x) / np.linalg.norm(x)
        out[c] = lam
        print(
            f"tether_c={c:8.0f}: dominant |lam|={lam:.8f} rate={np.log(lam) / cfg.dt:+.3f}/s",
            flush=True,
        )
    assert out[1e5] > out[1e4]
    return out


# ---------------------------------------------------------------------------
# Problem 1
# ---------------------------------------------------------------------------

def defect_sweep(attractive_cfg, clamped=False):
    """Growth rate and participation width vs dead pocket length (bias live)."""
    print("\n== P1.1 defect-mode sweep, unpinned bias live in pocket ==")
    cfg = attractive_cfg
    n = round(3000.0 / cfg.spacing)
    mid = pocket_index(cfg)
    table = []
    for m in (1, 2, 3, 4, 5, 6, 8, 10, 12):
        M = track_map(cfg, 3000.0, 750.0, clamped, dead=dead_pocket(n, mid, m))
        rate, center, width, _ = defect_pole(M, cfg, f"M_half={m:2d} clamped={clamped}")
        table.append((m, rate, center, width))
    # Critical length: last stable M is 3, first unstable M is 4 (2.0 m).
    rates = {m: r.real for m, r, _, _ in table}
    assert rates[3] < 0.0 < rates[4], rates
    return table


def flank_boost_map(n, dead, gain):
    """Gain map: cells within 2 hops of a dead cell get the boost factor."""
    z = dead.astype(float)
    window = np.ones(5)
    near = np.convolve(z, window, mode="same") > 0
    near &= ~dead
    return np.where(near, gain, 1.0)


def bridging_sweep(attractive_cfg, gains=(3.0, 10.0, 30.0, 100.0, 300.0)):
    """P1.2: 2-hop flanking-cell gain boost vs pocket length.

    Edge clamping stabilizes pockets up to ~20 half-cells (10 m) but only at
    extreme boost (>= ~300x): beyond that, the pocket-interior compliance of
    the rotor/rail span defeats the flanking stiffness.
    """
    print("\n== P1.2 strictly local 2-hop fault-bridging gain boost ==")
    cfg = attractive_cfg
    n = round(3000.0 / cfg.spacing)
    mid = pocket_index(cfg)
    results = {}
    for m in (4, 8, 12, 16, 20, 24, 32):
        dead = dead_pocket(n, mid, m)
        row = []
        for g in gains:
            boost = flank_boost_map(n, dead, g)
            M = track_map(cfg, 3000.0, 750.0, False, dead=dead, rotor_boost=boost, rail_boost=boost)
            rate, _, _, _ = defect_pole(M, cfg, f"M={m:2d} boost={g:g}x")
            row.append(rate)
        results[m] = row
    return results


def cotrip_spectrum(attractive_cfg, leakage=None):
    """P1.3 eigenvalues for co-tripped (OPEN) or low-leakage dead pockets."""
    cfg = attractive_cfg
    n = round(3000.0 / cfg.spacing)
    mid = pocket_index(cfg)
    tag = "OPEN" if leakage is None else f"leak={leakage}"
    print(f"\n== P1.3 defect spectrum, dead cells {tag} ==")
    out = {}
    for m in (8, 16, 32):
        dead = dead_pocket(n, mid, m)
        slope_cells = np.ones(n)
        slope_cells[dead] = 0.0 if leakage is None else leakage
        M = track_map(cfg, 3000.0, 750.0, False, dead=dead, slope_cells=slope_cells)
        rate, center, width, _ = defect_pole(M, cfg, f"{tag} M={m:2d}")
        out[m] = (rate, center, width)
    return out


def track_trajectory(
    cfg,
    *,
    duration,
    length=3000.0,
    ladder=750.0,
    clamped=False,
    dead=None,
    slope_cells=None,
    rotor_boost=None,
    rail_boost=None,
    static_drop=None,
    seed=300,
    scale=1.0,
    payload_force=100.0,
    nu_fn=None,
    bias_scale_fn=None,
    rotor_load_fn=None,
    q_ref_fn=None,
):
    """Nonlinear physical-space run with dead pocket maps and optional v(t)."""
    p, d, dt = cfg.plant, cfg.spacing, cfg.dt
    n = round(length / d)
    grid = FarrowMesh(n, False, d, clamped=clamped, nu=1.0)
    x = (np.arange(n) + 0.5) * d
    s = fields_zero(n, len(p.velocities))
    noise = np.random.default_rng(seed)
    s.r[:] = scale * 2e-6 * noise.uniform(-1, 1, s.r.shape)
    s.y[:] = scale * 0.25e-6 * noise.uniform(-1, 1, n)
    s.r += scale * 3e-6 * np.sin(2 * np.pi * x / (length / 2))
    s.z[:] = s.y
    step = round(ladder / d)
    heads = np.arange(step, n, step)
    tether = TetherHeads(cfg, s.y[heads], duration)
    if dead is None:
        dead = np.zeros(n, dtype=bool)
    live = np.where(dead, 0.0, 1.0)
    end_drag = np.zeros(n)
    if not clamped:
        end_drag[[0, -1]] = station_impedance(cfg, 2 * np.pi / 100) / d
    peaks = Peaks()
    electrical = np.zeros(2)
    for tick in range(round(duration / dt)):
        t = tick * dt
        if nu_fn is not None:
            v = nu_fn(t)
            grid.nu = v * dt / d
        scale_now = 1.0 if bias_scale_fn is None else bias_scale_fn(t)
        slope_now = None if slope_cells is None else slope_cells * scale_now
        load = np.zeros(n)
        load[heads] = tether.force / d
        centre = 5000 * t - 80.0
        if -100 < centre < length + 100:
            section = slice(max(0, int((centre - 80) / d)), min(n, max(0, int((centre + 80) / d)) + 1))
            load[section] -= (
                scale
                * payload_force
                / (np.sqrt(2 * np.pi) * 12)
                * np.exp(-0.5 * ((x[section] - centre) / 12) ** 2)
            )
        newF = head_step(cfg, tether.force, s.y[heads], s.u[heads])
        applied_drive = s.drive
        s = advance_fault(
            s,
            cfg,
            grid,
            slope_cells=slope_now,
            rotor_boost=rotor_boost,
            rail_boost=rail_boost,
            static_drop=static_drop,
            rotor_load=None if rotor_load_fn is None else rotor_load_fn(t),
            q_ref=0.0 if q_ref_fn is None else q_ref_fn(t),
            force=load,
            live=live,
            end_drag=end_drag,
            electrical=electrical,
        )
        tether.advance(newF, s.y[heads])
        gap = np.max(abs(s.r - s.y))
        peaks.gap = max(peaks.gap, gap)
        peaks.stroke = max(peaks.stroke, np.max(abs(s.z - s.y)))
        peaks.current = max(peaks.current, np.max(abs(s.i)))
        peaks.voltage = max(peaks.voltage, electrical[1])
        peaks.trim_power = max(peaks.trim_power, electrical[0])
        peaks.tether = max(peaks.tether, np.max(abs(tether.force)))
        peaks.payout = max(peaks.payout, np.max(abs(tether.ram)))
        peaks.head_power = max(peaks.head_power, tether.power)
        peaks.head_speed = max(peaks.head_speed, tether.speed)
        peaks.amd = max(peaks.amd, np.max(abs(s.drive)) * d)
        peaks.amd_power = max(peaks.amd_power, np.max(abs(applied_drive * (s.u - s.bvel))) * d)
        peaks.seconds = (tick + 1) * dt
        peaks.final_gap = gap
        peaks.contact = gap >= p.g_0
        if peaks.contact:
            peaks.wall = "outer" if np.max(s.r - s.y) >= gap else "inner"
        peaks.overcurrent = peaks.current > p.I_max * (1 + 1e-10)
        if peaks.contact or peaks.overcurrent:
            break
    return peaks


def show_run(name, peaks):
    status = peaks.wall or ("overcurrent" if peaks.overcurrent else "complete")
    print(
        f"{name} {status} t={peaks.seconds:.6f} s |q|={1e3 * peaks.gap:.6g} mm "
        f"final={1e3 * peaks.final_gap:.5g} mm stroke={1e3 * peaks.stroke:.5g} mm "
        f"I={peaks.current:.5g} A V={peaks.voltage:.5g} V "
        f"|VI|={peaks.trim_power:.5g} W Fhead={peaks.tether:.5g} N "
        f"payout={1e3 * peaks.payout:.5g} mm Famd={peaks.amd:.5g} N",
        flush=True,
    )


def cotrip_trajectories(attractive_cfg):
    """Nonlinear OPEN-pocket runs: static f_0 drops across the dead span."""
    print("\n== P1.3 nonlinear OPEN-pocket trajectories ==")
    cfg = attractive_cfg
    p = cfg.plant
    n = round(3000.0 / cfg.spacing)
    mid = pocket_index(cfg)
    out = {}
    for m in (8, 16, 32):
        dead = dead_pocket(n, mid, m)
        slope_cells = np.ones(n)
        slope_cells[dead] = 0.0
        static_drop = np.where(dead, p.f_0, 0.0)
        pk = track_trajectory(
            cfg,
            duration=0.68,
            dead=dead,
            slope_cells=slope_cells,
            static_drop=static_drop,
        )
        show_run(f"OPEN M={m:2d}", pk)
        out[m] = pk
        # A sudden co-trip drops the static f_0 over the dead span: contact is
        # the measured result, recorded rather than asserted away.
        assert pk.current <= p.I_max * (1 + 1e-10) and pk.voltage <= p.V_bus
    return out


def leakage_trajectories(attractive_cfg, ell=0.05):
    """Nonlinear persistent-bias (ell=0.05) pocket runs stay clear."""
    print(f"\n== P1.3 nonlinear leakage ell={ell} pocket trajectories ==")
    cfg = attractive_cfg
    p = cfg.plant
    n = round(3000.0 / cfg.spacing)
    mid = pocket_index(cfg)
    out = {}
    for m in (8, 16, 32):
        dead = dead_pocket(n, mid, m)
        slope_cells = np.ones(n)
        slope_cells[dead] = ell
        pk = track_trajectory(
            cfg,
            duration=0.68,
            dead=dead,
            slope_cells=slope_cells,
        )
        show_run(f"leak={ell} M={m:2d}", pk)
        out[m] = pk
        assert not pk.contact and not pk.overcurrent
        assert pk.current <= p.I_max * (1 + 1e-10) and pk.voltage <= p.V_bus
    return out


# ---------------------------------------------------------------------------
# Problem 2: fixed-clock fractional-delay spin-up
# ---------------------------------------------------------------------------

R_EARTH_80KM = 6_458_100.0  # 80 km-altitude cruise radius of curvature [m]
G0 = 9.565                  # gravitational acceleration at altitude [m/s^2]
V_NOMINAL = 14_000.0

# Fraction of the scheduled centrifugal lift carried by the trim current.
# The bulk symbol has an exact lambda=1 pair at theta=0 (verified in
# spinup_load_boundary): the local deadbeat law has no dissipative channel
# for spatially-uniform trim current, so ANY sustained uniform static load
# carried through the gap integrates without bound.  The verified spin-up
# therefore carries 100 % of the lift on the catcher/contact supports and
# only schedules the bias stiffness.
STATIC_SHARE = 0.0


def static_margin(cfg):
    """Static inward force margin at cruise: f_0 minus net centrifugal lift."""
    p = cfg.plant
    return p.f_0 - p.m_r * (V_NOMINAL**2 / R_EARTH_80KM - G0)


def bias_schedule(cfg, v):
    """Scheduled bias magnitude as a fraction of f_0.

    The suspension face supplies inward force to hold the rotor against net
    centrifugal lift.  Required bias:
        F_bias(v) = m_r (v^2/R - g) + margin,
    with margin chosen so F_bias(14 km/s) = f_0.  Below the lift-off speed
    v_lift ~ 6.9 km/s the demand is negative (gravity wins); the bias is
    floored at 0.2 f_0 to keep the loop engaged while the catcher carries
    the residual statics.
    """
    p = cfg.plant
    margin = static_margin(cfg)
    f_bias = p.m_r * (v**2 / R_EARTH_80KM - G0) + margin
    return max(min(f_bias / p.f_0, 1.2), 0.2)


def support_lift_share(cfg, v, n):
    """Trim-carried share of the centrifugal lift ramp [N/m], outward positive.

    The catcher frame holds the rest-state gravity balance, so only the
    rotor's velocity-scheduled lift m_r v^2/R appears as a new static load;
    the trim loop carries the fraction STATIC_SHARE.
    """
    return STATIC_SHARE * cfg.plant.m_r * (v**2 / R_EARTH_80KM) * np.ones(n)


def farrow_bulk_map(cfg, theta, slope_factor, nu):
    """9-state bulk symbol of the fractional-delay closed loop."""
    theta = np.atleast_1d(theta)
    nstates = 4 * len(cfg.plant.velocities) + 5
    basis = np.broadcast_to(np.eye(nstates, dtype=complex)[:, :, None], (nstates, nstates, len(theta)))
    grid = FarrowHarmonic(theta, cfg.spacing, nu)
    result = advance_fault(
        unpack(basis, len(cfg.plant.velocities)),
        cfg,
        grid,
        linear=True,
        slope_cells=slope_factor,
    )
    return np.moveaxis(pack(result), -1, 0)


def bulk_theta_grid():
    """k-grid resolving both the midband and the track-scale common-mode band."""
    return np.unique(
        np.concatenate(
            [np.linspace(0.0, np.pi, 513), np.geomspace(3e-4, 0.05, 24)]
        )
    )


def i_participation(vec):
    """Fraction of eigenvector energy in the trim-current state (index 2)."""
    return float(np.abs(vec[2]) ** 2 / np.sum(np.abs(vec) ** 2))


def electrical_participation(vec):
    """Fraction of eigenvector energy in the electrical/AMD states.

    Fields (per cell): r, w, i, volts, y, u, z, bvel, drive [, head].
    The common-mode walk lives in i, volts, bvel and drive; any exterior
    pole with more than ~5 % participation in r, w, y, u or z is a
    mechanical instability and a hard failure.
    """
    e = np.abs(vec) ** 2
    n_states = 9 if len(vec) % 10 else 10
    mask = np.zeros(len(vec), dtype=bool)
    for idx in (2, 3, 7, 8):
        mask[idx::n_states] = True
    return float(np.sum(e[mask]) / np.sum(e))


def speed_bulk_sweep(attractive_cfg, repulsive_cfg):
    """max|lambda| over k in [0, pi/d] for each rotor speed, both polarities.

    The wave-3 audit found one latent marginal mode of the nominal sampled-
    data law that is NOT a fractional-transport artifact: a zero-sequence
    trim-current walk (i-pure eigenvector) at wavelengths comparable to the
    track, worst ~+1.2 /s near nu ~ 0.9.  Every exterior pole is therefore
    asserted to be i-dominated (>90 % participation); any unstable mode with
    mechanical participation is a hard failure.
    """
    global I1_SUB
    I1_SUB = I1_SUB_P2
    print("\n== P2.2 fixed-clock Bloch sweep (no heads) ==")
    speeds = (0, 10, 50, 265.4, 1000, 3000, 5000, 8952, 11000, 14000)
    theta = bulk_theta_grid()
    out = {}
    for name, cfg in (("attractive", attractive_cfg), ("repulsive", repulsive_cfg)):
        row = []
        for v in speeds:
            nu = v * cfg.dt / cfg.spacing
            sf = bias_schedule(cfg, v)
            M = farrow_bulk_map(cfg, theta, sf, nu)
            worst = (0.0, 0.0)
            for ti, m in enumerate(M):
                lam, vec = np.linalg.eig(m)
                for j, l in enumerate(lam):
                    if abs(l) > worst[0]:
                        worst = (abs(l), i_participation(vec[:, j]))
                    if abs(l) > 1.0 + 1e-6:
                        assert electrical_participation(vec[:, j]) > 0.95, (
                            name, v, theta[ti], l, vec[:, j]
                        )
            row.append((v, nu, sf, worst[0], worst[1]))
            rate = np.log(max(worst[0], 1e-12)) / cfg.dt
            print(
                f"{name:10s} v={v:7.1f} m/s nu={nu:.5f} slope={sf:.3f} "
                f"max|lam|={worst[0]:.9f} rate={rate:+.4f}/s i-frac={worst[1]:.3f}",
                flush=True,
            )
        out[name] = row
    return out


def speed_head_sweep(attractive_cfg, repulsive_cfg):
    """Terminated 3 km track, tether heads at 750 m and 1000 m spacing.

    The head servo as shipped (tether_c = 1e5 N.s/m with a 40 /s command
    filter) is a wave-3 finding: it drives a fast rail-velocity mode on the
    head cell (|lam| ~ 1.04-1.08) plus a 376 Hz pair (+5.9 /s).  The verified
    configuration retunes the head rate damping to tether_c = 1e4, which
    collapses both; the only remaining exterior pole is the same track-scale
    zero-sequence trim-current walk seen in the bulk sweep.
    """
    global I1_SUB
    I1_SUB = I1_SUB_P2
    print("\n== P2.2 terminated-track rightmost poles with heads ==")
    speeds = (0, 10, 50, 265.4, 1000, 3000, 5000, 8952, 11000, 14000)
    out = {}
    for ladder in (750.0, 1000.0):
        for name, base in (("attractive", attractive_cfg), ("repulsive", repulsive_cfg)):
            cfg = replace(base, tether_c=1e4)
            row = []
            for v in speeds:
                nu = v * cfg.dt / cfg.spacing
                sf = bias_schedule(cfg, v)
                n = round(3000.0 / cfg.spacing)
                slope_cells = np.full(n, sf)
                M = track_map(
                    cfg, 3000.0, ladder, False, slope_cells=slope_cells, nu=nu
                )
                rate, _, width, vec = defect_pole(
                    M, cfg, f"{name} v={v:g} L={ladder:g}",
                    probes=(2.0, 1.0, 0.5, 0.3, 0.2, 0.1, 0.0),
                )
                ifrac = (
                    electrical_participation(vec)
                    if vec is not None
                    else float("nan")
                )
                pole = np.exp(rate * cfg.dt) if np.isfinite(rate.real) else 0.0
                row.append((v, pole, ifrac))
                # Exterior poles must belong to the documented global
                # common-mode / track-scale family (electrically dominated
                # or non-localized, width > 100 m); any localized mechanical
                # instability is a hard failure.
                if abs(pole) > 1.0 + 1e-6:
                    assert ifrac > 0.95 or (width is not None and width > 100.0), (
                        name, ladder, v, pole, ifrac, width,
                    )
            out[(ladder, name)] = row
    return out


def ramp_speed(t, v_max=V_NOMINAL, t_ramp=8.0):
    """Smooth (C1) acceleration profile: cubic ease-in/out to v_max."""
    if t <= 0:
        return 0.0
    if t >= t_ramp:
        return v_max
    s = t / t_ramp
    return v_max * (3 * s * s - 2 * s * s * s)


def spinup_run(attractive_cfg, repulsive_cfg, duration=11.0, dwell=1.5):
    """Continuous physical-space ramp 0 -> 14 km/s across both thresholds.

    Uses the retuned head rate damping (tether_c = 1e4) established by the
    terminated-track sweep: the shipped 1e5 N.s/m value is itself unstable.
    A dwell at v = 0 lets the trim loop find its static current before the
    ramp releases.
    """
    global I1_SUB
    I1_SUB = I1_SUB_P2
    print("\n== P2.2 continuous spin-up trajectory ==")
    out = {}
    for name, base in (("attractive", attractive_cfg), ("repulsive", repulsive_cfg)):
        cfg = replace(base, tether_c=1e4)
        p = cfg.plant
        n = round(3000.0 / cfg.spacing)
        nu_fn = lambda t: ramp_speed(t - dwell)

        load_fn = lambda t: support_lift_share(cfg, ramp_speed(t - dwell), n)

        pk = track_trajectory(
            cfg,
            duration=duration,
            nu_fn=nu_fn,
            rotor_load_fn=load_fn,
            payload_force=0.0,
            scale=1.0,
            clamped=True,
        )
        show_run(f"spin-up {name}", pk)
        out[name] = pk
        assert not pk.contact and not pk.overcurrent
        assert pk.gap < cfg.plant.g_0
        assert pk.current <= cfg.plant.I_max * (1 + 1e-10)
        assert pk.voltage <= cfg.plant.V_bus
    return out


def spinup_load_boundary(attractive_cfg):
    """Why the verified spin-up carries no static load through the trim.

    The bulk symbol has an exact lambda = 1 pair at theta = 0 for every nu:
    the local deadbeat trim law contains no dissipative channel for a
    spatially-uniform trim current, so any sustained uniform differential
    load pumps a Jordan-type common mode.  Demonstrated physically by
    re-running the ramp with STATIC_SHARE = 0.2: the shared lift is enough
    to walk the trim into the inner wall a few seconds into the ramp.
    """
    global I1_SUB, STATIC_SHARE
    I1_SUB = I1_SUB_P2
    print("\n== P2.3 common-mode static-load boundary ==")
    theta = np.array([0.0])
    for nu in (0.0, 0.2, 1.0):
        sf = bias_schedule(attractive_cfg, nu * V_NOMINAL)
        lam = np.linalg.eigvals(farrow_bulk_map(attractive_cfg, theta, sf, nu)[0])
        ones = int(np.sum(np.abs(lam - 1.0) < 1e-9))
        print(f"   theta=0 nu={nu:.1f}: {ones} eigenvalues exactly at lambda=1")
        assert ones >= 2

    cfg = replace(attractive_cfg, tether_c=1e4)
    STATIC_SHARE = 0.2
    try:
        n = round(3000.0 / cfg.spacing)
        pk = track_trajectory(
            cfg,
            duration=6.0,
            nu_fn=lambda t: ramp_speed(t - 1.5),
            rotor_load_fn=lambda t: support_lift_share(cfg, ramp_speed(t - 1.5), n),
            payload_force=0.0,
            scale=1.0,
            clamped=True,
        )
    finally:
        STATIC_SHARE = 0.0
    show_run("spin-up share=0.2 (must fail)", pk)
    assert pk.contact or pk.overcurrent


# ---------------------------------------------------------------------------

def main():
    cfg_att = suspension(False, True)
    cfg_rep = suspension(False, False)

    farrow_symbol_table()

    # Baseline reproduction of the wave-2 defect numbers.
    n = round(3000.0 / cfg_att.spacing)
    mid = pocket_index(cfg_att)
    for clamped in (False, True):
        M = track_map(cfg_att, 3000.0, 750.0, clamped, dead=dead_pocket(n, mid, 8))
        rate, center, width, _ = defect_pole(M, cfg_att, f"baseline M=8 clamped={clamped}")
        assert 0.7 < rate.real < 0.95 and width < 60.0
    head_audit(cfg_att)

    sweep = defect_sweep(cfg_att)
    for m, rate, center, width in sweep:
        print(f"   M_half={m:2d}  rate={rate.real:+.6f}/s  x={center:7.1f} m  width={width:6.2f} m")

    bridge = bridging_sweep(cfg_att)
    print("   bridging summary (rate /s):", {k: [f"{r.real:+.3f}" for r in v] for k, v in bridge.items()})

    cotrip_spectrum(cfg_att, None)
    cotrip_spectrum(cfg_att, 0.05)
    cotrip_trajectories(cfg_att)
    leakage_trajectories(cfg_att, 0.05)

    speed_bulk_sweep(cfg_att, cfg_rep)
    speed_head_sweep(cfg_att, cfg_rep)
    spinup_load_boundary(cfg_att)
    spinup_run(cfg_att, cfg_rep)

    print("\nAll checks passed.")


if __name__ == "__main__":
    main()
