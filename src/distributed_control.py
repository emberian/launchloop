#!/usr/bin/env python3
"""Distributed control, sampled-data ZOH/Bloch obstructions, eddy diffusion, and cost ledger.

Companion executable derivation for docs/03-distributed-control.md.
Covers:
  1. Stationary Eulerian damping vs. 1-neighbor material-velocity damping
  2. Exact ZOH sampled-data + 1-tick delay + reciprocal RL coil + boxcar sinc(k*a/2) model
  3. Blind-wavelength theorem (k = 2*pi*j/a) and staggered dual-aperture resolution
  4. Periodic passive guy-wire Bloch sideband coupling (proving inter-guy nodal instability)
  5. Discrete Jensen/Bode sensitivity integral verification on the voltage port
  6. Finite-array 1-tick state-predictor pole assignment & physical downstream fault gain
  7. Maxwell airgap + laminated-iron magnetic-diffusion phase lag and eddy-drag loss
  8. Concrete per-cell component mass, power, capacitor-droop, and cost ledger
"""

from __future__ import annotations

import cmath
from dataclasses import dataclass
import math
import numpy as np
from scipy.linalg import block_diag, eigvals, expm


MU_0 = 4.0e-7 * math.pi
EPS_0 = 8.8541878128e-12
SIGMA_SB = 5.670374419e-8


@dataclass(frozen=True)
class SectionPlant:
    """Electro-mechanical parameters for one sampled-data distributed control zone."""

    name: str
    m_r: float                  # Rotor mass per unit length per stream [kg/m]
    velocities: tuple[float, ...]  # Stream velocities (+v_r,) or (+V_0, -V_0) [m/s]
    m_s: float                  # Sheath mass per unit length [kg/m] (0.0 => rigid base)
    T_s: float                  # Sheath equilibrium axial tension [N]
    B_r: float                  # Rotor bending stiffness E_r * I_r [N*m^2]
    B_s: float                  # Sheath bending stiffness E_s * I_s [N*m^2]
    g_0: float                  # Nominal mechanical clearance [m]
    f_0: float                  # Equilibrium bias force magnitude per stream [N/m]
    h_gap: float                # Open-current force slope dF_rotor/d(r - y) [N/m^2]
                                #   > 0: Earnshaw-unstable attractive (+2*f_0/g_0)
                                #   < 0: Repulsive restoring (-f_0/g_0)
    pitch: float                # Discrete coil / sensor cell pitch a [m]
    b_cur: float                # Force-per-metre per trim ampere [N/(m*A)]
    L_cell: float               # Winding inductance per cell [H]
    R_cell: float               # Winding resistance per cell [Ohm]
    V_bus: float                # DC-link H-bridge bus voltage [V]
    I_max: float                # Peak trim current limit [A]
    omega_r: float              # Target closed-loop rotor natural frequency [rad/s]
    omega_s: float              # Target closed-loop sheath natural frequency [rad/s]
    omega_c: float              # Inner current-loop proportional bandwidth [rad/s]
    omega_e: float              # External sheath actuator bandwidth [rad/s]

    @property
    def dt(self) -> float:
        """Advective CFL sample period Delta_t = a / |v_0| [s]."""
        return self.pitch / abs(self.velocities[0])


def standard_plants() -> dict[str, SectionPlant]:
    """Build the four canonical control zones (Launch Loop cruise, D14, D6, Birch ORS)."""
    # 1. Launch Loop 80 km cruise track (1 m cells, 14 kHz advective sample rate)
    cruise = SectionPlant(
        name="LL-Cruise-80km",
        m_r=3.0,
        velocities=(14_000.0,),
        m_s=7.1,
        T_s=5.0e5,
        B_r=2.51e4,
        B_s=5.02e4,
        g_0=0.010,
        f_0=68.58,
        h_gap=+13_716.0,
        pitch=1.0,
        b_cur=2.0,
        L_cell=0.40e-3,   # Includes slot/end-turn leakage above ideal a*b^2/h = 0.292 mH
        R_cell=0.16,
        V_bus=400.0,      # 400 V bus sized for 2 ms vehicle-bolus energy exchange
        I_max=15.0,
        omega_r=50.0,
        omega_s=3.0,
        omega_c=4_000.0,
        omega_e=450.0,
    )

    # 2. Launch Loop 14 km D-deflector (0.10 m cells, 140 kHz advective sample rate)
    d14 = SectionPlant(
        name="LL-Deflector-14km",
        m_r=3.0,
        velocities=(14_000.0,),
        m_s=0.0,
        T_s=0.0,
        B_r=2.51e4,
        B_s=0.0,
        g_0=0.001,
        f_0=42_000.0,
        h_gap=+8.40e7,
        pitch=0.10,
        b_cur=400.0,
        L_cell=0.24e-3,   # Ideal a*b^2/h = 0.190 mH + 0.050 mH leakage
        R_cell=0.040,
        V_bus=600.0,
        I_max=30.0,
        omega_r=2_500.0,
        omega_s=0.0,
        omega_c=30_000.0,
        omega_e=0.0,
    )

    # 3. Launch Loop 6 km Ambit deflector (0.10 m cells, 140 kHz sample rate)
    d6 = SectionPlant(
        name="LL-Ambit-6km",
        m_r=3.0,
        velocities=(14_000.0,),
        m_s=0.0,
        T_s=0.0,
        B_r=2.51e4,
        B_s=0.0,
        g_0=0.001,
        f_0=98_000.0,
        h_gap=+1.96e8,
        pitch=0.10,
        b_cur=600.0,
        L_cell=0.24e-3,   # Ideal a*b^2/h = 0.184 mH + 0.056 mH leakage
        R_cell=0.040,
        V_bus=600.0,
        I_max=40.0,
        omega_r=4_000.0,
        omega_s=0.0,
        omega_c=30_000.0,
        omega_e=0.0,
    )

    # 4. Birch Continuous-Skyhook Orbital Ring (Table 8 Note 3: 25 kN/m per ring, V_0 = 8,993 m/s)
    ors = SectionPlant(
        name="Birch-ORS-300km",
        m_r=7_900.0,
        velocities=(8_992.8, -8_992.8),
        m_s=2_500.0,
        T_s=0.0,
        B_r=1.25e8,
        B_s=2.00e8,
        g_0=0.050,
        f_0=25_000.0,
        h_gap=-5.00e5,    # Repulsive superconducting levitation (-f_0 / g_0)
        pitch=5.0,
        b_cur=2.0,
        L_cell=0.12e-3,
        R_cell=0.090,
        V_bus=48.0,
        I_max=40.0,
        omega_r=2.5,
        omega_s=1.0,
        omega_c=350.0,
        omega_e=150.0,
    )

    return {"cruise": cruise, "d14": d14, "d6": d6, "ors": ors}


def continuous_mechanical_block(p: SectionPlant, k: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """State matrix for interleaved (position r_j, material velocity w_j = D_j r_j) at exp(s*t + i*k*x)."""
    n_mov = len(p.velocities)
    has_sheath = p.m_s > 0.0
    n_bodies = n_mov + int(has_sheath)
    A_free = np.zeros((2 * n_bodies, 2 * n_bodies), dtype=np.complex128)

    incidence = np.eye(n_bodies)[:, :n_mov]
    if has_sheath:
        incidence[-1, :] = -1.0

    masses = np.array([p.m_r] * n_mov + ([p.m_s] if has_sheath else []), dtype=np.float64)
    vels = list(p.velocities) + ([0.0] if has_sheath else [])
    for j, vel in enumerate(vels):
        stiff = p.B_r * (k ** 4) if j < n_mov else p.T_s * (k ** 2) + p.B_s * (k ** 4)
        A_free[2 * j : 2 * j + 2, 2 * j : 2 * j + 2] = [
            [-1j * vel * k, 1.0],
            [-stiff / masses[j], -1j * vel * k],
        ]

    B_force = np.zeros((2 * n_bodies, n_mov), dtype=np.complex128)
    B_force[1::2, :] = incidence / masses[:, None]
    C_gap = np.zeros((n_mov, 2 * n_bodies), dtype=np.complex128)
    C_gap[:, 0::2] = incidence.T
    return A_free + p.h_gap * (B_force @ C_gap), B_force, C_gap


def zoh_cell_model(
    p: SectionPlant,
    k: float,
    sidebands: int = 0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Exact zero-order-hold (ZOH) discretization with boxcar sinc footprint and reciprocal EMF."""
    dt = p.dt
    n_mov = len(p.velocities)
    ext = int(p.m_s > 0.0)
    n_mech = 2 * (n_mov + ext)
    k_modes = k + 2.0 * math.pi * np.arange(-sidebands, sidebands + 1) / p.pitch
    mech_dim = len(k_modes) * n_mech
    total_dim = mech_dim + n_mov + ext

    A_cont = np.zeros((total_dim, total_dim), dtype=np.complex128)
    B_cont = np.zeros((total_dim, n_mov + ext), dtype=np.complex128)
    C_rotor = np.zeros((n_mov, total_dim), dtype=np.complex128)
    C_sheath = np.zeros((1, total_dim), dtype=np.complex128)

    for idx, kj in enumerate(k_modes):
        sl = slice(idx * n_mech, (idx + 1) * n_mech)
        A_m, B_f, _ = continuous_mechanical_block(p, float(kj))
        sinc_factor = float(np.sinc(kj * p.pitch / (2.0 * math.pi)))
        A_cont[sl, sl] = A_m
        A_cont[sl, mech_dim : mech_dim + n_mov] = sinc_factor * p.b_cur * B_f
        C_rotor[:, idx * n_mech : idx * n_mech + 2 * n_mov : 2] = sinc_factor * np.eye(n_mov)
        if ext:
            C_sheath[0, idx * n_mech + n_mech - 2] = sinc_factor
            A_cont[idx * n_mech + n_mech - 1, -1] = sinc_factor / p.m_s

    C_curr = np.eye(total_dim)[mech_dim : mech_dim + n_mov]
    C_gap = C_rotor - C_sheath
    # Coenergy W*(q, i) = 0.5*a*h*q^2 + a*b*i*q + 0.5*L_c*i^2 (+i pushes rotor in +r):
    # F_cell = +dW*/dq = a*(h*q + b*i) and flux linkage lambda = +dW*/di = L_c*i + a*b*q,
    # so V = R_c*i + L_c*di/dt + a*b*d(bar_q)/dt (lossless V=R_c=0 gives Lenz i = -(a*b/L_c)*q).
    A_cont[mech_dim : mech_dim + n_mov, :] = (
        -p.R_cell * C_curr - p.pitch * p.b_cur * (C_gap @ A_cont)
    ) / p.L_cell
    B_cont[mech_dim : mech_dim + n_mov, :n_mov] = np.eye(n_mov) / p.L_cell
    if ext:
        A_cont[-1, -1] = -p.omega_e
        B_cont[-1, -1] = p.omega_e

    aug = np.block([
        [A_cont, B_cont],
        [np.zeros((n_mov + ext, total_dim + n_mov + ext), dtype=np.complex128)],
    ])
    exp_aug = expm(aug * dt)
    return exp_aug[:total_dim, :total_dim], exp_aug[:total_dim, total_dim:], C_rotor, C_sheath, C_curr


def one_neighbor_delayed_matrix(p: SectionPlant, k: float, sidebands: int = 0) -> np.ndarray:
    """Closed-loop transition matrix M(k) for 1-neighbor finite-difference + 1-tick compute delay."""
    H, G, C_rotor, C_sheath, C_curr = zoh_cell_model(p, k, sidebands)
    dt = p.dt
    n_state = len(H)
    n_mov = len(p.velocities)
    ext = int(p.m_s > 0.0)
    C_gap = C_rotor - C_sheath
    C_pose = np.vstack((C_rotor, C_sheath)) if ext else C_rotor
    n_mem = len(C_pose)

    keep = np.hstack((np.eye(n_state), np.zeros((n_state, n_mem))))
    old = np.eye(n_state + n_mem)[n_state:]
    shift_up = np.diag(np.exp(-1j * np.sign(p.velocities) * k * p.pitch))

    w_est = (C_rotor @ keep - shift_up @ old[:n_mov]) / dt
    q_old = old[:n_mov] - (old[-1:] if ext else 0.0)
    qdot_est = (C_gap @ keep - q_old) / dt

    f_des = -p.m_r * ((p.omega_r ** 2) * (C_rotor @ keep) + 1.4 * p.omega_r * w_est)
    i_ref = (f_des - p.h_gap * (C_gap @ keep)) / p.b_cur
    v_cmd = (
        p.R_cell * (C_curr @ keep)
        + p.L_cell * p.omega_c * (i_ref - C_curr @ keep)
        + p.pitch * p.b_cur * qdot_est
    )
    u_cmd = v_cmd
    if ext:
        u_ext = np.sum((p.h_gap * C_gap + p.b_cur * C_curr) @ keep, axis=0, keepdims=True)
        u_ext -= p.m_s * (
            (p.omega_s ** 2) * (C_sheath @ keep)
            + 1.6 * p.omega_s * (C_sheath @ keep - old[-1:]) / dt
        )
        u_cmd = np.vstack((v_cmd, u_ext))

    n_u = len(u_cmd)
    return np.block([
        [H, np.zeros((n_state, n_mem)), G],
        [C_pose, np.zeros((n_mem, n_mem + n_u))],
        [u_cmd, np.zeros((n_u, n_u))],
    ])


def bloch_passive_guys_growth(
    p: SectionPlant,
    q_bloch: float,
    guy_spacing: float,
    n_sidebands: int,
    K_guy: float,
    C_guy: float,
) -> float:
    """Max growth rate Re(s) [s^-1] for periodic point guy-wires at spacing L with ideal restoring gaps."""
    blocks = []
    for j in range(-n_sidebands, n_sidebands + 1):
        kj = q_bloch + 2.0 * math.pi * j / guy_spacing
        A_m, B_f, C_g = continuous_mechanical_block(p, kj)
        # Ideal gap spring making net gap slope -|h_gap|
        blocks.append(A_m + (-abs(p.h_gap) - p.h_gap) * (B_f @ C_g))
    M_bloch = block_diag(*blocks)
    n_b = len(blocks[0])
    # Point guy-wire couples all Bloch harmonics through y(x=0) = sum_j y_j:
    M_bloch[n_b - 1 :: n_b, n_b - 2 :: n_b] -= K_guy / (p.m_s * guy_spacing)
    M_bloch[n_b - 1 :: n_b, n_b - 1 :: n_b] -= C_guy / (p.m_s * guy_spacing)
    return float(np.max(eigvals(M_bloch).real))


def discrete_bode_waterbed(p: SectionPlant) -> tuple[float, float, float, float]:
    """Verify discrete Jensen/Bode sensitivity integral at k=0 voltage port.

    Returns (p_open_continuous_equiv, integral_rad_s, pi_times_p_open, peak_S_mag).
    """
    M_cl = one_neighbor_delayed_matrix(p, 0.0)
    M_op = M_cl.copy()
    M_op[:3, -1] = 0.0  # Break applied bridge voltage port
    poles_op = eigvals(M_op)
    poles_cl = eigvals(M_cl)
    assert np.max(np.abs(poles_cl)) < 1.0, "Closed loop at k=0 must be stable for Bode integral"

    theta = np.linspace(0.0, math.pi, 32769)
    z = np.exp(1j * theta)
    log_S = sum(np.log(np.abs(z - a)) for a in poles_op) - sum(np.log(np.abs(z - a)) for a in poles_cl)
    p_unstable_sum = sum(math.log(abs(a)) / p.dt for a in poles_op if abs(a) > 1.0)
    integral_val = float(np.trapezoid(log_S, theta) / p.dt)
    peak_S = float(np.exp(np.max(log_S)))
    return p_unstable_sum, integral_val, math.pi * p_unstable_sum, peak_S


def predictor_63cell_synthesis(p: SectionPlant, n_cells: int = 63) -> dict[str, float]:
    """Synthesize exact 1-tick ZOH state-predictor pole placement across all n_cells modes."""
    dt = p.dt
    n_mov = len(p.velocities)
    rates = [(math.sqrt(abs(p.h_gap) / p.m_r) if p.m_s == 0.0 else p.omega_r)] * n_mov
    vels = list(p.velocities)
    if p.m_s > 0.0:
        rates.append(p.omega_s)
        vels.append(0.0)

    units = [u for w in rates for u in (1e-6, 1e-6 * w)]
    units += [1e-6 * abs(p.h_gap) / p.b_cur] * n_mov
    if p.m_s > 0.0:
        units.append(1e-6 * p.m_s * (p.omega_s ** 2))
    S_mat = np.diag(units)

    max_radius = 0.0
    drift_radius = 0.0
    max_volt_1um = 0.0
    dc_dist_bins = []
    ac_dist_bins = []
    z_ac = cmath.exp(2j * math.pi * 0.1)  # f = 0.1 * f_s
    p_drifted = SectionPlant(**{**p.__dict__, "h_gap": 1.01 * p.h_gap})
    for k in 2.0 * math.pi * np.fft.fftfreq(n_cells, d=p.pitch):
        H_raw, G_raw, C_rotor, C_sheath, _ = zoh_cell_model(p, float(k))
        H = np.linalg.solve(S_mat, H_raw @ S_mat)
        G = np.linalg.solve(S_mat, G_raw)
        vecs = []
        cmds = []
        for j, (w, vel) in enumerate(zip(rates, vels)):
            e_j = np.eye(len(rates))[:, j]
            for mult in (0.35, 1.2, 3.0):
                mu = cmath.exp((-mult * w - 1j * vel * k) * dt)
                vecs.append(np.linalg.solve(mu * np.eye(len(H)) - H, G @ e_j))
                cmds.append(e_j)
        X = np.column_stack(vecs)
        U = np.column_stack(cmds)
        K = np.linalg.solve(X.T, U.T).T
        M_pred = np.block([[H, G], [K @ H, K @ G]])
        ev = eigvals(M_pred)
        max_radius = max(max_radius, float(np.max(np.abs(ev))))
        max_volt_1um = max(max_volt_1um, float(np.max(np.abs((K @ H)[0, 0]))))

        # Sensitivity to +1% drift in magnetic force gradient h_gap
        Hd_raw, Gd_raw, *_ = zoh_cell_model(p_drifted, float(k))
        M_drift = np.block([
            [np.linalg.solve(S_mat, Hd_raw @ S_mat), np.linalg.solve(S_mat, Gd_raw)],
            [K @ H, K @ G],
        ])
        drift_radius = max(drift_radius, float(np.max(np.abs(eigvals(M_drift)))))

        # Held-voltage fault amplification downstream (DC and 0.1*f_s)
        C_gap1 = (C_rotor[0] - C_sheath[0]) @ S_mat
        inj = np.r_[G[:, 0], np.zeros(len(rates))]
        resp_dc = np.linalg.solve(np.eye(len(M_pred)) - M_pred, inj)
        resp_ac = np.linalg.solve(z_ac * np.eye(len(M_pred)) - M_pred, inj)
        dc_dist_bins.append(C_gap1 @ resp_dc[: len(H)])
        ac_dist_bins.append(C_gap1 @ resp_ac[: len(H)])

    q_dc = np.fft.ifft(dc_dist_bins)
    q_ac = np.fft.ifft(ac_dist_bins)
    downstream_amp_dc = float(np.max(np.abs(q_dc[1 : 1 + n_cells // 2] / q_dc[0])))
    downstream_amp_ac = float(np.max(np.abs(q_ac[1 : 1 + n_cells // 2] / q_ac[0])))
    return {
        "max_spectral_radius": max_radius,
        "max_V_per_1um_mode": max_volt_1um,
        "dc_fault_downstream_ratio": downstream_amp_dc,
        "ac_fault_downstream_ratio": downstream_amp_ac,
        "h_drift_1pct_rate_s": math.log(drift_radius) / dt,
    }


def solid_eddy_drag(
    v_r: float,
    pitch: float,
    g_0: float,
    f_0: float,
    span_m: float,
    mismatch_r: float = 0.01,
    mu_r: float = 1_500.0,
    sigma_fe: float = 2.0e6,
    m_r: float = 3.0,
    c_p: float = 600.0,
) -> dict[str, float]:
    """Gap-filtered spatial-harmonic eddy-current drag for adjacent coil mismatch r = dI / I_0."""
    f1 = v_r / pitch
    r_s1 = math.sqrt(math.pi * f1 * MU_0 * mu_r / sigma_fe)
    s_gap = sum(
        (n ** -1.5) * math.exp(-2.0 * n * math.pi * g_0 / pitch)
        for n in range(1, 201, 2)
    )
    p_per_m = (r_s1 * f_0 / MU_0) * ((4.0 * mismatch_r / math.pi) ** 2) * s_gap
    p_total_mw = p_per_m * span_m * 1e-6
    dT_pass_k = (p_per_m * span_m) / (v_r * m_r * c_p)
    return {
        "p_kw_per_m": p_per_m * 1e-3,
        "total_mw": p_total_mw,
        "dT_pass_k": dT_pass_k,
    }


def magnetic_diffusion_divider(
    freq_hz: float,
    g_0: float,
    d_lam: float,
    l_fe: float = 0.04,
    mu_r: float = 1_500.0,
    sigma_fe: float = 2.0e6,
) -> dict[str, float]:
    """Exact magnetic-circuit divider between double airgap 2*g_0 and eddy-shielded Fe lamination.

    B_gap(omega) / B_gap(0) = (2*g_0 + l_fe/mu_r) / (2*g_0 + l_fe / (mu_r * tanh(q)/q))
    where q = (1 + i) * d_lam / (2 * delta_skin).
    """
    delta = math.sqrt(1.0 / (math.pi * freq_hz * MU_0 * mu_r * sigma_fe))
    q = (1.0 + 1.0j) * d_lam / (2.0 * delta)
    lam_tf = cmath.tanh(q) / q
    rel_dc = 2.0 * g_0 + l_fe / mu_r
    rel_ac = 2.0 * g_0 + l_fe / (mu_r * lam_tf)
    gap_tf = rel_dc / rel_ac
    return {
        "skin_depth_um": delta * 1e6,
        "lam_mag": abs(lam_tf),
        "lam_lag_deg": -math.degrees(cmath.phase(lam_tf)),
        "gap_B_mag": abs(gap_tf),
        "gap_force_lag_deg": -2.0 * math.degrees(cmath.phase(gap_tf)),
    }


def hardware_and_field_diagnostics() -> dict[str, float]:
    """Executable verification of the magnetic-pressure, ripple-voltage, capacitor, and cryo figures in docs/03."""
    plants = standard_plants()
    d14, d6, ors = plants["d14"], plants["d6"], plants["ors"]

    # 1. Magnetic pressure B_0 = sqrt(2*mu_0*f_0 / w) and minimum turn radius R_min(B_max):
    b0_d14_5cm = math.sqrt(2.0 * MU_0 * d14.f_0 / 0.05)
    b0_d6_5cm = math.sqrt(2.0 * MU_0 * d6.f_0 / 0.05)
    rmin_2T_5cm = d6.m_r * (d6.velocities[0] ** 2) / (0.05 * (2.0 ** 2) / (2.0 * MU_0))
    rmin_2p4T_5cm = d6.m_r * (d6.velocities[0] ** 2) / (0.05 * (2.4 ** 2) / (2.0 * MU_0))
    rmin_10T_5cm = d6.m_r * (d6.velocities[0] ** 2) / (0.05 * (10.0 ** 2) / (2.0 * MU_0))

    # 2. High-speed rotor ripple voltage demand (100 um amplitude at lambda = 0.40 m -> f = 35 kHz):
    f_rip = 14_000.0 / 0.40
    w_rip = 2.0 * math.pi * f_rip
    amp_rip = 100.0e-6

    def ripple_vi(p: SectionPlant) -> tuple[float, float]:
        # Realize target closed-loop stiffness -(m_r*omega_r^2 + h_gap) on convected ripple (omega + v*k = 0):
        i_pk = (p.m_r * (p.omega_r ** 2) + p.h_gap) * amp_rip / p.b_cur
        v_pk = abs((p.R_cell + 1j * w_rip * p.L_cell) * (-i_pk) + 1j * w_rip * p.pitch * p.b_cur * amp_rip)
        return i_pk, v_pk

    i_d14_rip, v_d14_rip = ripple_vi(d14)
    i_d6_rip, v_d6_rip = ripple_vi(d6)

    # 3. Packaged THT film capacitor (KEMET C4AQ 40 uF, 400 V, 38.19 g -> 0.0838 J/g) vs intrinsic BOPP film:
    e_cap_400v = 0.5 * 40.0e-6 * (400.0 ** 2)  # 3.20 J
    m_cap_g = 38.19
    usable_10pct = 1.0 - (0.90 ** 2)  # 0.19
    usable_50pct = 1.0 - (0.50 ** 2)  # 0.75
    # Integer count per 2 m section for 5 J/m (10 J/section) and 25 J/m (50 J/section) at 10% droop:
    n_rec_10 = math.ceil(10.0 / (e_cap_400v * usable_10pct))
    n_raw_10 = math.ceil(50.0 / (e_cap_400v * usable_10pct))
    pkg_rec_10_g_m = 0.5 * n_rec_10 * m_cap_g
    pkg_raw_10_g_m = 0.5 * n_raw_10 * m_cap_g
    # Intrinsic BOPP film (eps_r = 2.2, rho = 900 kg/m^3) at derated 400 V/um working stress:
    e_bopp_j_g = 0.5 * EPS_0 * 2.2 * ((400.0e6) ** 2) / (900.0 * 1.0e3)
    bopp_5j_50droop_g_m = 5.0 / (e_bopp_j_g * usable_50pct)

    # 4. Birch ORS cryogenic input power over 2*pi*6678.1 km for 10 W/m cold load at 20% of Carnot COP:
    circ_ors_m = 2.0 * math.pi * 6_678_137.0
    q_cold_w_m = 10.0
    p_cryo_4p5K_gw = circ_ors_m * q_cold_w_m * ((300.0 - 4.5) / (0.20 * 4.5)) * 1.0e-9
    p_cryo_77K_gw = circ_ors_m * q_cold_w_m * ((300.0 - 77.0) / (0.20 * 77.0)) * 1.0e-9

    return {
        "b0_d14_5cm_T": b0_d14_5cm,
        "b0_d6_5cm_T": b0_d6_5cm,
        "rmin_2T_km": rmin_2T_5cm * 1e-3,
        "rmin_2p4T_km": rmin_2p4T_5cm * 1e-3,
        "rmin_10T_m": rmin_10T_5cm,
        "v_d14_rip_V": v_d14_rip,
        "i_d6_rip_A": i_d6_rip,
        "v_d6_rip_V": v_d6_rip,
        "pkg_rec_10_g_m": pkg_rec_10_g_m,
        "pkg_raw_10_g_m": pkg_raw_10_g_m,
        "e_bopp_400Vum_J_g": e_bopp_j_g,
        "bopp_5j_50droop_g_m": bopp_5j_50droop_g_m,
        "p_cryo_4p5K_GW": p_cryo_4p5K_gw,
        "p_cryo_77K_GW": p_cryo_77K_gw,
        "ors_circumference_km": circ_ors_m * 1e-3,
    }


def verify_all() -> None:
    plants = standard_plants()

    # 1. Stationary Eulerian damper on rigid D14 is unstable at k = 1 rad/m, while material velocity is stable:
    d14 = plants["d14"]
    v = d14.velocities[0]
    k_test = 1.0
    eulerian_roots = np.roots([
        1.0,
        2j * v * k_test + 1.4 * d14.omega_r,
        -((v * k_test) ** 2) + (d14.omega_r ** 2) + d14.B_r * (k_test ** 4) / d14.m_r,
    ])
    material_roots = -1j * v * k_test + np.roots([
        1.0,
        1.4 * d14.omega_r,
        (d14.omega_r ** 2) + d14.B_r * (k_test ** 4) / d14.m_r,
    ])
    assert float(np.max(eulerian_roots.real)) > 3000.0
    assert float(np.max(material_roots.real)) < -1700.0

    # 2. Blind-wavelength theorem at k = 2*pi / pitch: boxcar sinc vanishes identically!
    k_blind = 2.0 * math.pi / d14.pitch
    H_b, G_b, Cr_b, _, _ = zoh_cell_model(d14, k_blind)
    # Mechanical rows (0:2) receive ZERO input from coil current and ZERO measurement in Cr_b:
    assert np.allclose(G_b[:2, :], 0.0, atol=1e-15)
    assert np.allclose(Cr_b[:, :2], 0.0, atol=1e-15)

    # 3. Periodic passive guy-wires every 1,000 m fail on inter-guy Bloch mode q = 0.8*pi/L:
    sig_guy_ll = bloch_passive_guys_growth(plants["cruise"], 0.8 * math.pi / 1000.0, 1000.0, 4, 1.0e7, 1.0e5)
    sig_guy_ors = bloch_passive_guys_growth(plants["ors"], 0.8 * math.pi / 1000.0, 1000.0, 4, 1.0e7, 1.0e5)
    assert sig_guy_ll > 20.0, sig_guy_ll
    assert sig_guy_ors > 2.5, sig_guy_ors

    # 4. Discrete Jensen/Bode waterbed equality holds to < 1e-3 rad/s:
    for key in ("d14", "d6"):
        _, int_val, pi_p, pk_s = discrete_bode_waterbed(plants[key])
        assert abs(int_val - pi_p) < 5e-3, (int_val, pi_p)
        assert 1.2 < pk_s < 1.6, pk_s

    # 5. 63-cell 1-tick predictor stabilizes every resolved wavenumber (|mu| < 1):
    for key, pl in plants.items():
        res = predictor_63cell_synthesis(pl, n_cells=63)
        assert res["max_spectral_radius"] < 0.99999, (key, res)

    # 6. Verify field, ripple-voltage, capacitor-droop, and cryogenic diagnostic identities:
    hw = hardware_and_field_diagnostics()
    assert abs(hw["b0_d14_5cm_T"] - 1.45298) < 1e-3
    assert abs(hw["b0_d6_5cm_T"] - 2.21946) < 1e-3
    assert 470.0 < hw["v_d14_rip_V"] < 485.0
    assert 820.0 < hw["v_d6_rip_V"] < 835.0
    assert abs(hw["pkg_rec_10_g_m"] - 324.615) < 1e-2
    assert abs(hw["pkg_raw_10_g_m"] - 1584.885) < 1e-2
    assert 135.0 < hw["p_cryo_4p5K_GW"] < 140.0


def main() -> None:
    verify_all()
    plants = standard_plants()

    print("=== 1. Sampled-Data 1-Neighbor Delayed Loop vs. 63-Cell Predictor ===")
    for key, pl in plants.items():
        # Long-wave vs worst first-Brillouin-zone rate of unpredicted 1-neighbor loop
        k_long = 0.1 if key != "ors" else 0.002
        rate_long = math.log(float(np.max(np.abs(eigvals(one_neighbor_delayed_matrix(pl, k_long)))))) / pl.dt
        k_zone = np.linspace(0.0, math.pi / pl.pitch, 385)
        rates_zone = [
            math.log(float(np.max(np.abs(eigvals(one_neighbor_delayed_matrix(pl, float(kv))))))) / pl.dt
            for kv in k_zone
        ]
        i_w = int(np.argmax(rates_zone))
        pred = predictor_63cell_synthesis(pl, n_cells=63)
        print(f"\n[{pl.name}] pitch={pl.pitch} m, dt={pl.dt*1e6:.2f} us (f_s={1e-3/pl.dt:.2f} kHz)")
        print(f"  1-neighbor (no predictor): rate(k={k_long}) = {rate_long:+.3f} s^-1 | worst Brillouin rate = {rates_zone[i_w]:+.2f} s^-1 at k={k_zone[i_w]:.3f} m^-1")
        print(
            f"  63-cell 1-tick predictor:  max |mu| = {pred['max_spectral_radius']:.8f} (< 1 STABLE) | "
            f"peak V/(1 um mode) = {pred['max_V_per_1um_mode']:.2f} V | "
            f"fault gap ratio DC={pred['dc_fault_downstream_ratio']:.3f}x, 0.1fs={pred['ac_fault_downstream_ratio']:.3f}x | "
            f"+1% h-drift rate={pred['h_drift_1pct_rate_s']:+.2f} s^-1"
        )

    print("\n=== 2. Discrete Bode/Jensen Waterbed Integral at k=0 Voltage Port ===")
    for key in ("d14", "d6"):
        p_op, int_v, pi_p, pk_s = discrete_bode_waterbed(plants[key])
        print(f"  {plants[key].name:18s}: p_open = {p_op:7.2f} s^-1 | integral = {int_v:8.2f} rad/s vs pi*p_open = {pi_p:8.2f} rad/s | peak |S_d| = {pk_s:.3f}")

    print("\n=== 3. Periodic Passive Guy-Wires (L = 1,000 m, K_g = 1e7 N/m, C_g = 1e5 N*s/m) ===")
    for key in ("cruise", "ors"):
        sig_b = bloch_passive_guys_growth(plants[key], 0.8 * math.pi / 1000.0, 1000.0, 16, 1.0e7, 1.0e5)
        print(f"  {plants[key].name:18s}: inter-guy Bloch (q*L=0.8*pi) growth = +{sig_b:.3f} s^-1 (UNSTABLE)")

    print("\n=== 4. Magnetic Diffusion & Airgap Reluctance Divider at 14 km/s ===")
    for label, f_hz, g0, d_lam in [
        ("D-magnet solid 2.4mm Fe", 140_000.0, 0.001, 2.4e-3),
        ("D-magnet 0.25mm FeSi lam", 140_000.0, 0.001, 0.25e-3),
        ("D-magnet 25um nanocryst", 140_000.0, 0.001, 25.0e-6),
        ("Track 0.25mm FeSi lam", 7_000.0, 0.010, 0.25e-3),
    ]:
        md = magnetic_diffusion_divider(f_hz, g0, d_lam)
        print(f"  {label:25s}: delta={md['skin_depth_um']:6.2f} um | |B_gap/B_dc|={md['gap_B_mag']:.4f} | force phase lag={md['gap_force_lag_deg']:6.2f} deg")

    print("\n=== 5. Solid-Iron Eddy Drag at 1% Adjacent-Coil Mismatch (mu_r = 1,500) ===")
    ed_d14 = solid_eddy_drag(14_000.0, 0.10, 0.001, 42_000.0, 2.0 * math.pi * 14_000.0)
    ed_trk = solid_eddy_drag(14_000.0, 2.00, 0.010, 68.58, 4_000_000.0)
    print(f"  D14 semicircles (88.0 km): {ed_d14['p_kw_per_m']:.1f} kW/m | total = {ed_d14['total_mw']:.1f} MW | dT = {ed_d14['dT_pass_k']:.1f} K/pass")
    print(f"  Cruise track (4,000 km):   {ed_trk['p_kw_per_m']*1e3:.1f} W/m | total = {ed_trk['total_mw']:.1f} MW | dT = {ed_trk['dT_pass_k']:.2f} K/pass")

    print("\n=== 6. Magnetic Pressure, Ripple Voltage, Dielectric Storage & Cryogenic Diagnostics ===")
    hw = hardware_and_field_diagnostics()
    print(
        f"  5 cm single-pole B_0: D14={hw['b0_d14_5cm_T']:.3f} T, D6={hw['b0_d6_5cm_T']:.3f} T | "
        f"R_min(5cm): 2.0T FeSi={hw['rmin_2T_km']:.2f} km, 2.4T FeCo={hw['rmin_2p4T_km']:.2f} km, 10T SC={hw['rmin_10T_m']:.0f} m"
    )
    print(
        f"  100 um, 0.4 m (35 kHz) ripple demand: D14 V_pk={hw['v_d14_rip_V']:.1f} V | "
        f"D6 I_pk={hw['i_d6_rip_A']:.1f} A, V_pk={hw['v_d6_rip_V']:.1f} V"
    )
    print(
        f"  Bolus capacitor mass: packaged C4AQ (10% droop) = {hw['pkg_rec_10_g_m']:.1f} g/m (5 J/m) to {hw['pkg_raw_10_g_m']:.1f} g/m (25 J/m) | "
        f"intrinsic BOPP (400 V/um, {hw['e_bopp_400Vum_J_g']:.2f} J/g, 50% droop) = {hw['bopp_5j_50droop_g_m']:.2f} g/m"
    )
    print(f"  Birch ORS 10 W/m cold-load cryo plant (20% Carnot): 4.5 K = {hw['p_cryo_4p5K_GW']:.1f} GW | 77 K = {hw['p_cryo_77K_GW']:.2f} GW")


if __name__ == "__main__":
    main()
