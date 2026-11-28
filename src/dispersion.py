#!/usr/bin/env python3
"""Exact linearised dispersion solver for momentum-supported sheath/rotor structures.

Implements the coupled Euler-Bernoulli + Paidoussis moving-stream + Maxwell
reluctance + RL control-winding operator derived in docs/02-linearised-equations.md
for:
  1. Lofstrom Launch Loop — 80 km cruise track (1985 flat ribbon & 2009 5 cm tube)
  2. Lofstrom Launch Loop — D-deflector / ambit (14 km 1985/2009 & 6 km 2022)
  3. Birch Continuous-Skyhook Orbital Ring (1982 JBIS Part I, Table 8, twin rings)
  4. Birch Partial Orbital Ring System (1983 JBIS Part II, Table 3, PORS)

Convention: waves vary as exp(i * (omega * t - k * x)).
  - Temporal growth rate is sigma(k) = -Im(omega(k)):
      sigma(k) > 0  => exponentially UNSTABLE as exp(+sigma * t)
      sigma(k) <= 0 => temporally stable / damped
"""

from __future__ import annotations

from dataclasses import dataclass
import cmath
import math
import numpy as np


G_STD = 9.80665
R_EARTH = 6_378_100.0
OMEGA_EARTH = 7.2921159e-5
MU_0 = 4.0e-7 * math.pi


@dataclass(frozen=True)
class LoopRegime:
    """Physical parameters for a linearised sheath-rotor-coil section."""

    name: str
    rho_r: float          # Rotor mass per unit length per stream [kg/m]
    rho_s: float          # Stationary sheath/track mass per unit length [kg/m]
    v_r: float            # Rotor axial speed relative to sheath [m/s]
    B_r: float            # Rotor bending stiffness E_r * I_r [N*m^2]
    B_s: float            # Sheath bending stiffness E_s * I_s [N*m^2]
    T_r: float            # Rotor equilibrium tension [N]
    T_s: float            # Sheath equilibrium tension [N]
    g_0: float            # Nominal magnetic airgap [m]
    f_0: float            # Equilibrium magnetic coupling force per stream [N/m]
    alpha_gap: float      # Open-loop gap stiffness dF_up_rotor/d(z_r - z_s) [N/m^2]
                          #   > 0: Earnshaw-unstable attractive ferromagnetism (+2*f_0/g_0)
                          #   < 0: Passively restoring repulsive/fringing (-f_0/g_0)
    R_c: float            # Reference radius of curvature [m]
    twin_counter: bool = False   # True for Birch twin counter-rotating rings (+v_r, -v_r)
    k_ext: float = 0.0    # External guy-wire stiffness per unit length [N/m^2]
    c_ext: float = 0.0    # External sheath damping per unit length [N*s/m^2]
    omega_rl: float = 50.0  # Open-loop coil resistive decay rate R'_c / L'_c [rad/s]

    @property
    def mu(self) -> float:
        return self.rho_s / self.rho_r

    @property
    def stream_thrust(self) -> float:
        n_streams = 2.0 if self.twin_counter else 1.0
        return n_streams * self.rho_r * self.v_r * self.v_r

    @property
    def compression_excess(self) -> float:
        n_streams = 2.0 if self.twin_counter else 1.0
        return self.stream_thrust - (n_streams * self.T_r + self.T_s)


def canonical_regimes() -> dict[str, LoopRegime]:
    """Build the primary-source parameter regimes checked in docs/01-primary-sources.md."""
    # Iron properties (Lofstrom 2009 p. 14): E = 211 GPa, rho = 7874 kg/m^3
    E_fe = 211.0e9
    # 1985 flat ribbon: W = 0.05 m, thickness = 0.0076 m -> I_b = W * delta^3 / 12
    I_ribbon_1985 = 0.05 * (0.0076 ** 3) / 12.0  # 1.829e-9 m^4
    B_r_1985 = E_fe * I_ribbon_1985              # 385.9 N*m^2
    # 2009 hollow cylinder: R = 0.025 m, th = 0.0024 m -> I_b = 1.19e-7 m^4
    B_r_2009 = E_fe * 1.19e-7                    # 25,109 N*m^2

    # 1. Launch Loop 80 km prograde cruise track
    H_ll = 80_000.0
    R_ll = R_EARTH + H_ll
    g_ll = G_STD * (R_EARTH / R_ll) ** 2
    v_eq = OMEGA_EARTH * R_ll
    g_s_eff = g_ll - (v_eq ** 2) / R_ll
    f0_ll = 3.0 * (((14_000.0 + v_eq) ** 2) / R_ll - g_ll)  # 68.58 N/m
    rho_s_ll = f0_ll / g_s_eff                              # 7.20 kg/m (Lofstrom: 7.1)

    ll_track_2009 = LoopRegime(
        name="Lofstrom Launch Loop — 80 km track (2009 5 cm tube)",
        rho_r=3.0,
        rho_s=7.1,
        v_r=14_000.0,
        B_r=B_r_2009,
        B_s=2.0 * B_r_2009,  # Comparable steel/magnet rail section
        T_r=0.0,
        T_s=5.0e5,           # 500 kN nominal launch-cadence track tension (TrackTension 2017)
        g_0=0.01,
        f_0=f0_ll,
        alpha_gap=2.0 * f0_ll / 0.01,
        R_c=R_ll,
        omega_rl=40.0,
    )

    ll_track_1985 = LoopRegime(
        name="Lofstrom Launch Loop — 80 km track (1985 flat ribbon)",
        rho_r=3.0,
        rho_s=7.1,
        v_r=14_000.0,
        B_r=B_r_1985,
        B_s=5.0e3,
        T_r=0.0,
        T_s=5.0e5,
        g_0=0.01,
        f_0=f0_ll,
        alpha_gap=2.0 * f0_ll / 0.01,
        R_c=R_ll,
        omega_rl=40.0,
    )

    # 2. Launch Loop D-deflector (14 km radius, anchored heavy magnet frame)
    R_d14 = 14_000.0
    f0_d14 = 3.0 * (14_000.0 ** 2) / R_d14  # 42,000 N/m
    ll_deflector_1985 = LoopRegime(
        name="Lofstrom D-deflector — R=14 km, g0=1 mm (1985 ribbon)",
        rho_r=3.0,
        rho_s=3_000.0,       # Anchored heavy D-magnet frame (mu = 1000 >> 1)
        v_r=14_000.0,
        B_r=B_r_1985,
        B_s=1.0e8,
        T_r=0.0,
        T_s=0.0,
        g_0=0.001,
        f_0=f0_d14,
        alpha_gap=2.0 * f0_d14 / 0.001,
        R_c=R_d14,
        k_ext=1.0e9,         # Rigidly braced deflector structure
        omega_rl=100.0,
    )

    # 2b. ShortIntro 2022 6 km ambit deflector
    R_d6 = 6_000.0
    f0_d6 = 3.0 * (14_000.0 ** 2) / R_d6    # 98,000 N/m
    ll_ambit_2022 = LoopRegime(
        name="Lofstrom Ambit — R=6 km, g0=1 mm (2022 ShortIntro)",
        rho_r=3.0,
        rho_s=3_000.0,
        v_r=14_000.0,
        B_r=B_r_2009,
        B_s=1.0e8,
        T_r=0.0,
        T_s=0.0,
        g_0=0.001,
        f_0=f0_d6,
        alpha_gap=2.0 * f0_d6 / 0.001,
        R_c=R_d6,
        k_ext=1.0e9,
        omega_rl=100.0,
    )

    # 3. Birch Continuous-Skyhook Orbital Ring (1982 Part I, Table 8, p. 485)
    # Note (3) on Table 8 states that the tabulated force 2.5e4 N/m is per SINGLE orbital ring!
    H_ors = 300_000.0
    R_ors = R_EARTH + H_ors
    g_ors = G_STD * (R_EARTH / R_ors) ** 2  # 8.945 m/s^2
    rho_r_ors = 7_900.0                     # per ring (1 m radius, rho=2500 kg/m^3)
    rho_s_ors = 2_500.0                     # geosynchronous skyhook ring
    f0_per_ring = 2.5e4                     # N/m per single orbital ring (Table 8, Note 3)
    # Equilibrium: 2 * rho_r * V0^2 / R_ors = 2 * rho_r * g_ors + 2 * f0_per_ring
    v0_ors = math.sqrt(R_ors * (g_ors + f0_per_ring / rho_r_ors))  # 8,992.8 m/s
    g0_ors = 0.05                           # z_0 = 5.0e-2 m (Table 8)
    # Braided slag/steel/Al ring has low bending stiffness (Birch Part II p. 117);
    # even if treated as solid steel cylinder equivalent of 1e-2 m^2 steel at r=0.5 m:
    B_r_ors = 200.0e9 * (0.005 * (0.5 ** 2) * 0.5)  # ~1.25e8 N*m^2 upper bound
    B_s_ors = 2.0e8

    birch_ors = LoopRegime(
        name="Birch Continuous-Skyhook Orbital Ring — H=300 km (Table 8)",
        rho_r=rho_r_ors,
        rho_s=rho_s_ors,
        v_r=v0_ors,
        B_r=B_r_ors,
        B_s=B_s_ors,
        T_r=0.0,
        T_s=0.0,
        g_0=g0_ors,
        f_0=f0_per_ring,
        alpha_gap=-f0_per_ring / g0_ors,  # Repulsive superconducting levitation (-5.0e5 N/m^2)
        R_c=R_ors,
        twin_counter=True,
        omega_rl=0.0,
    )

    # 4. Birch Partial Orbital Ring System (1983 Part II, Table 3, p. 119, Abemana-Canton)
    # Two opposing cables in a balloon/Kevlar sheath, H_peak = 385 km, m_p = 0.25 kg/m, m_s = 0.073 kg/m
    H_pors = 385_000.0
    R_pors = R_EARTH + H_pors
    birch_pors = LoopRegime(
        name="Birch Partial Orbital Ring (PORS) — H=385 km apex (1983 Table 3)",
        rho_r=0.20,          # Apex stretched cable density m_p / 1.25 ~ 0.20 kg/m per stream
        rho_s=0.073,         # Stationary Kevlar/balloon/TTFLIM tube mass (Part II Eq. 41)
        v_r=3_780.0 / (1.25 ** 0.5),  # ~3,381 m/s apex stream speed
        B_r=50.0,            # 1 cm braided Al cable
        B_s=500.0,           # 10 cm Kevlar pressurized tube
        T_r=0.0,
        T_s=2.0e4,           # Balloon longitudinal strength up to 4e4 N (Part II p. 120)
        g_0=0.007,           # ~7 mm radial clearance inside 2.9 cm ID tube
        f_0=0.70,            # Supporting stationary tube weight per stream
        alpha_gap=-0.70 / 0.007,  # Repulsive eddy-current / superconducting levitation
        R_c=R_pors,
        twin_counter=True,
        omega_rl=0.0,
    )

    return {
        "ll_track_2009": ll_track_2009,
        "ll_track_1985": ll_track_1985,
        "ll_deflector_1985": ll_deflector_1985,
        "ll_ambit_2022": ll_ambit_2022,
        "birch_ors": birch_ors,
        "birch_pors": birch_pors,
    }


@dataclass(frozen=True)
class LocalController:
    """Distributed feedback law acting on local observables at wavenumber k.

    Ideal force-mode law (L_c -> 0 limit) or voltage-mode RL law:
      f_c(omega, k) = K_p * eta + i*omega * K_d * eta - i*k*v_r * K_adv * eta
                    + K_curv_eta * k^2 * eta
                    + K_s * z_s + i*omega * C_s * z_s
                    + K_curv_s * k^2 * z_s + i*omega * C_curv_s * k^2 * z_s
    where eta = z_r - z_s.

    If voltage_mode=True, this commanded force is passed through a realistic
    first-order RL coil actuator with bandwidth omega_bw (or open-loop R'_c/L'_c
    plus current loop) and pure loop delay tau_delay [s] approximated by a
    2nd-order Pade rational factor so all poles are captured via companion eigenvalues.
    """

    K_p: float = 0.0         # Proportional gap stiffness [N/m^2]
    K_d: float = 0.0         # Eulerian gap-rate damping [N*s/m^2]
    K_adv: float = 0.0       # Spatial gap-slope term v_r * d(eta)/dx [N*s/m^2]
    K_adv_s: float = 0.0     # Sheath tilt compensation v_r * d(z_s)/dx so K_adv=K_adv_s=K_d gives D_t z_r - d_t z_s
    K_curv_eta: float = 0.0  # Local gap-curvature stiffness -d^2(eta)/dx^2 [N]
    lead_dist: float = 0.0   # Upstream sensor lookahead distance ell_lead [m] (multiplies command by exp(+i*k*ell_lead))
    K_s: float = 0.0         # Absolute Earth-frame sheath position term in +f_c [N/m^2]
    C_s: float = 0.0         # Inertial sheath velocity term in +f_c [N*s/m^2] (C_s < 0 damps sheath if rotor stiff)
    K_curv_s: float = 0.0    # Sheath bending-strain feedback -d^2(z_s)/dx^2 [N]
    C_curv_s: float = 0.0    # Curvature-rate term in +f_c [N*s]
    voltage_mode: bool = False
    passive_short: bool = False    # True: v'_c = 0 passive shorted coil with corner reg.omega_rl
    omega_actuator: float = 2.0e4  # Closed current-loop pole (R'_c + R_f)/L'_c [rad/s] when voltage_mode=True
    tau_delay: float = 0.0         # Digital sensing + switching command delay [s]


def dispersion_roots_single_stream(
    reg: LoopRegime,
    k: float,
    ctrl: LocalController | None = None,
) -> np.ndarray:
    """Compute exact complex angular frequencies omega(k) [rad/s] for a single-stream section.

    Builds the exact polynomial in s = i * omega (so time dependence is exp(s * t),
    Re(s) > 0 is unstable, and omega = -i * s) and returns omega sorted by growth rate
    sigma = -Im(omega) = Re(s) descending.
    """
    assert not reg.twin_counter, "Use dispersion_roots_twin_ring for twin_counter=True regimes"
    if ctrl is None:
        ctrl = LocalController()

    # In s = i * omega variables (d/dt -> s, d/dx -> -i * k):
    #   D_t = s - i * v_r * k
    #   P_r(s) = rho_r * (s - i * v_r * k)^2 + T_r * k^2 + B_r * k^4
    #   P_s(s) = rho_s * s^2 + c_ext * s + k_ext + T_s * k^2 + B_s * k^4
    # Note: in docs Eq. (14), P_r_doc(omega) = P_r(s = i*omega).
    ikv = 1j * reg.v_r * k
    P_r = np.array([
        reg.rho_r,
        -2.0 * reg.rho_r * ikv,
        reg.rho_r * (ikv ** 2) + reg.T_r * (k ** 2) + reg.B_r * (k ** 4),
    ], dtype=np.complex128)

    P_s = np.array([
        reg.rho_s,
        reg.c_ext,
        reg.k_ext + reg.T_s * (k ** 2) + reg.B_s * (k ** 4),
    ], dtype=np.complex128)

    # Commanded force polynomials N_rs(s), N_s(s):
    #   f_cmd = exp(+i*k*lead_dist) * [N_rs(s) * eta + N_s(s) * z_s]
    # Note i*omega = s, d/dx -> -i*k, so v_r * d/dx -> -ikv:
    phase_lead = cmath.exp(1j * k * ctrl.lead_dist) if ctrl.lead_dist != 0.0 else 1.0 + 0.0j
    N_rs = phase_lead * np.array([
        ctrl.K_d,
        ctrl.K_p - ikv * ctrl.K_adv + ctrl.K_curv_eta * (k ** 2),
    ], dtype=np.complex128)

    N_s = phase_lead * np.array([
        ctrl.C_s + ctrl.C_curv_s * (k ** 2),
        ctrl.K_s - ikv * ctrl.K_adv_s + ctrl.K_curv_s * (k ** 2),
    ], dtype=np.complex128)

    # Delay rational Pade(2,2): exp(-tau * s) ~ (1 - tau*s/2 + tau^2*s^2/12) / (1 + tau*s/2 + tau^2*s^2/12)
    if ctrl.tau_delay > 0.0 and not ctrl.passive_short:
        td = ctrl.tau_delay
        num_d = np.array([(td ** 2) / 12.0, -0.5 * td, 1.0], dtype=np.complex128)
        den_d = np.array([(td ** 2) / 12.0, +0.5 * td, 1.0], dtype=np.complex128)
    else:
        num_d = np.array([1.0], dtype=np.complex128)
        den_d = np.array([1.0], dtype=np.complex128)

    # Exact Faraday / Lenz coil circuit Eq. (10c):
    #   (L'_c * s + R'_c) * i_c - K_i * s * eta = v'_c
    # With undelayed proportional current loop R_f * i_c and delayed force command H(s) * F_cmd:
    #   v'_c = (L'_c * w_act / K_i) * H(s) * F_cmd - R_f * i_c,   where w_act = (R'_c + R_f) / L'_c
    # Using K_i^2 / L'_c = |alpha_gap|, f_c = K_i * i_c becomes:
    #   f_c(s) = [w_act * H(s) * F_cmd + |alpha_gap| * s * eta] / (s + w_act)
    # Note the POSITIVE +|alpha_gap| * s * eta Lenz flux-pinning back-EMF term!
    if ctrl.passive_short:
        w_rl = reg.omega_rl
        alpha_mag = abs(reg.alpha_gap)
        Den = np.array([1.0, w_rl], dtype=np.complex128)
        Num_Krs = np.array([+alpha_mag, 0.0], dtype=np.complex128)
        Num_Ks = np.array([0.0], dtype=np.complex128)
    elif ctrl.voltage_mode:
        w_act = ctrl.omega_actuator
        alpha_mag = abs(reg.alpha_gap)
        Den = np.polymul(np.array([1.0, w_act], dtype=np.complex128), den_d)
        term1 = np.polymul(w_act * num_d, N_rs)
        term2 = np.polymul(np.array([+alpha_mag, 0.0], dtype=np.complex128), den_d)
        Num_Krs = np.polyadd(term1, term2)
        Num_Ks = np.polymul(w_act * num_d, N_s)
    else:
        Den = den_d
        Num_Krs = np.polymul(num_d, N_rs)
        Num_Ks = np.polymul(num_d, N_s)

    # Characteristic equation Eq. (17):
    #   Den * P_r * P_s + (Num_Krs - alpha_gap * Den) * (P_r + P_s) - Num_Ks * P_r = 0
    Pr_Ps = np.polymul(P_r, P_s)
    Pr_plus_Ps = np.polyadd(P_r, P_s)
    Krs_eff = np.polysub(Num_Krs, reg.alpha_gap * Den)

    poly_s = np.polyadd(
        np.polymul(Den, Pr_Ps),
        np.polysub(np.polymul(Krs_eff, Pr_plus_Ps), np.polymul(Num_Ks, P_r)),
    )

    s_roots = np.roots(poly_s)
    # Sort by Re(s) descending (most unstable first)
    order = np.argsort(-s_roots.real)
    s_sorted = s_roots[order]
    omega_sorted = -1j * s_sorted
    return omega_sorted


def dispersion_roots_twin_ring(reg: LoopRegime, k: float) -> np.ndarray:
    """Exact 6th-order open-loop dispersion for Birch's counter-rotating Orbital Ring (Eq. 22)."""
    assert reg.twin_counter, "dispersion_roots_twin_ring requires twin_counter=True"
    alpha_rep = -reg.alpha_gap  # Positive restoring stiffness f_0 / g_0 > 0
    ikv = 1j * reg.v_r * k

    # P_{r+}(s) = rho_r * (s - i*v_r*k)^2 + T_r*k^2 + B_r*k^4
    P_rp = np.array([
        reg.rho_r,
        -2.0 * reg.rho_r * ikv,
        reg.rho_r * (ikv ** 2) + reg.T_r * (k ** 2) + reg.B_r * (k ** 4),
    ], dtype=np.complex128)
    P_rm = np.array([
        reg.rho_r,
        +2.0 * reg.rho_r * ikv,
        reg.rho_r * (ikv ** 2) + reg.T_r * (k ** 2) + reg.B_r * (k ** 4),
    ], dtype=np.complex128)
    P_s = np.array([
        reg.rho_s,
        reg.c_ext,
        reg.k_ext + reg.T_s * (k ** 2) + reg.B_s * (k ** 4),
    ], dtype=np.complex128)

    P_rp_a = np.polyadd(P_rp, np.array([alpha_rep], dtype=np.complex128))
    P_rm_a = np.polyadd(P_rm, np.array([alpha_rep], dtype=np.complex128))

    # P_s * (P_rp + a) * (P_rm + a) + a * P_rp * (P_rm + a) + a * P_rm * (P_rp + a) = 0
    t1 = np.polymul(P_s, np.polymul(P_rp_a, P_rm_a))
    t2 = alpha_rep * np.polymul(P_rp, P_rm_a)
    t3 = alpha_rep * np.polymul(P_rm, P_rp_a)
    poly_s = np.polyadd(t1, np.polyadd(t2, t3))

    s_roots = np.roots(poly_s)
    s_sorted = s_roots[np.argsort(-s_roots.real)]
    return -1j * s_sorted


def max_growth_rate(
    reg: LoopRegime,
    k_grid: np.ndarray,
    ctrl: LocalController | None = None,
) -> tuple[float, float, np.ndarray]:
    """Return (max_sigma, argmax_k, sigma_curve) across k_grid."""
    sigmas = np.empty_like(k_grid, dtype=np.float64)
    for idx, kv in enumerate(k_grid):
        if reg.twin_counter:
            if ctrl is not None and ctrl != LocalController():
                raise ValueError("Active LocalController on twin_counter requires twin-channel solver")
            om = dispersion_roots_twin_ring(reg, float(kv))
        else:
            om = dispersion_roots_single_stream(reg, float(kv), ctrl)
        sigmas[idx] = float(np.max(-om.imag))
    i_max = int(np.argmax(sigmas))
    return float(sigmas[i_max]), float(k_grid[i_max]), sigmas


def verify_analytical_identities() -> None:
    """Verify every closed-form theorem and primary-source number in docs/01 and docs/02."""
    regs = canonical_regimes()

    # 1. Verify 180 us D-deflector Earnshaw figure
    d14 = regs["ll_deflector_1985"]
    om_d0 = dispersion_roots_single_stream(d14, k=0.0)
    sigma_d14 = float(np.max(-om_d0.imag))
    tau_d14 = 1.0 / sigma_d14
    tau_exact_rigid = math.sqrt(d14.rho_r / d14.alpha_gap)
    assert abs(tau_exact_rigid - 1.889822e-4) < 1e-9, tau_exact_rigid
    assert abs(tau_d14 - tau_exact_rigid) / tau_exact_rigid < 2e-3, (tau_d14, tau_exact_rigid)

    # 2. Verify D-deflector 1985 flat-ribbon Earnshaw cutoff wavelength (~29.0 cm)
    k_c_d14 = (d14.alpha_gap / d14.B_r) ** 0.25
    lam_c_d14 = 2.0 * math.pi / k_c_d14
    assert 0.285 < lam_c_d14 < 0.295, lam_c_d14
    # Check stability right above k_c_d14 vs instability below
    sig_below = float(np.max(-dispersion_roots_single_stream(d14, 0.95 * k_c_d14).imag))
    sig_above = float(np.max(-dispersion_roots_single_stream(d14, 1.05 * k_c_d14).imag))
    assert sig_below > 500.0 and sig_above < 50.0, (sig_below, sig_above)

    # 3. Verify 80 km track open-loop gap e-folding time (12.40 ms free, 14.79 ms rigid)
    ll = regs["ll_track_2009"]
    tau_track_rigid = math.sqrt(ll.rho_r / ll.alpha_gap)
    tau_track_free_exact = tau_track_rigid / math.sqrt(1.0 + 1.0 / ll.mu)
    om_ll0 = dispersion_roots_single_stream(ll, k=0.0)
    tau_ll0 = 1.0 / float(np.max(-om_ll0.imag))
    assert abs(tau_ll0 - tau_track_free_exact) < 1e-9, (tau_ll0, tau_track_free_exact)

    # 3b. Verify passive Lenz flux-pinning on shorted resistive coil (s^2 * (s + w_rl) = gamma^2 * w_rl)
    om_short0 = dispersion_roots_single_stream(ll, k=0.0, ctrl=LocalController(passive_short=True))
    sig_short0 = float(np.max(-om_short0.imag))
    gamma0_sq = (1.0 / tau_track_free_exact) ** 2
    assert abs((sig_short0 ** 2) * (sig_short0 + ll.omega_rl) - gamma0_sq * ll.omega_rl) < 1e-6
    assert sig_short0 < 1.0 / tau_track_free_exact  # 52.915 s^-1 < 80.647 s^-1

    # 4. Verify Impossibility Theorem (Eq. 27): ANY pure gap PD controller (K_s = 0, K_p > alpha_0)
    #    leaves the long-wavelength Paidoussis-Kelvin-Helmholtz growth rate UNCHANGED!
    pd_gap_only = LocalController(K_p=5.0 * ll.alpha_gap, K_d=2000.0)
    k_test = 1.0e-3  # wavelength 6.28 km
    om_pd = dispersion_roots_single_stream(ll, k_test, pd_gap_only)
    sigma_pd = float(np.max(-om_pd.imag))
    kh_factor = math.sqrt(ll.mu - (1.0 + ll.mu) * ll.T_s / (ll.rho_r * ll.v_r ** 2)) / (1.0 + ll.mu)
    sigma_kh_exact = kh_factor * ll.v_r * k_test
    assert abs(sigma_pd - sigma_kh_exact) / sigma_kh_exact < 2e-3, (sigma_pd, sigma_kh_exact)

    # 5. Verify Mid-Wavenumber Saddle-Node Instability of Constant-Gain Local (K_p, K_s) Feedback:
    #    Stable at k=0 and k->0 when Delta_K < K_s < (1+mu)*Delta_K, yet UNSTABLE at v_r*k >= sqrt(Delta_K/rho_r)!
    delta_K = 4.0 * ll.alpha_gap
    K_p_loc = ll.alpha_gap + delta_K
    K_s_loc = (1.0 + 0.5 * ll.mu) * delta_K
    const_ctrl = LocalController(K_p=K_p_loc, K_s=K_s_loc)
    # Stable at k=0 and k=1e-4:
    assert float(np.max(-dispersion_roots_single_stream(ll, 0.0, const_ctrl).imag)) < 1e-9
    assert float(np.max(-dispersion_roots_single_stream(ll, 1.0e-4, const_ctrl).imag)) < 1e-9
    # Unstable at omega_k = 1.2 * sqrt(delta_K / rho_r):
    k_mid = 1.2 * math.sqrt(delta_K / ll.rho_r) / ll.v_r
    sig_mid = float(np.max(-dispersion_roots_single_stream(ll, k_mid, const_ctrl).imag))
    assert sig_mid > 10.0, f"Expected mid-band instability, got {sig_mid}"

    # 6. Verify Birch Orbital Ring four-regime spectrum (Table 8 Note 3: f_0 = 25 kN/m per ring):
    #    - 1 km: soft-suspension isolated (6 real frequencies)
    #    - 2.13 km: oscillatory resonant quartet (Re(omega) != 0, sigma ~ 4.37 s^-1)
    #    - 5 km: intermediate real window (6 real frequencies)
    #    - 100 km: standing-wave buckling branch (Re(omega) == 0, sigma ~ 0.52 s^-1)
    ors = regs["birch_ors"]
    assert float(np.max(-dispersion_roots_twin_ring(ors, 2.0 * math.pi / 1_000.0).imag)) < 1e-9
    om_ors_osc = dispersion_roots_twin_ring(ors, 2.0 * math.pi / 2_131.0)
    assert float(np.max(-om_ors_osc.imag)) > 4.3 and abs(om_ors_osc[0].real) > 15.0
    assert float(np.max(-dispersion_roots_twin_ring(ors, 2.0 * math.pi / 5_000.0).imag)) < 1e-9

    k_ors = 2.0 * math.pi / 100_000.0  # 100 km wavelength
    om_ors = dispersion_roots_twin_ring(ors, k_ors)
    unstable_ors = om_ors[0]
    sigma_ors_asymp = math.sqrt(2.0 * ors.rho_r / (2.0 * ors.rho_r + ors.rho_s)) * ors.v_r * k_ors
    assert abs(unstable_ors.real) < 1e-7, f"Expected standing wave Re(omega)=0, got {unstable_ors}"
    assert abs((-unstable_ors.imag) - sigma_ors_asymp) / sigma_ors_asymp < 2e-2, (
        -unstable_ors.imag,
        sigma_ors_asymp,
    )


def print_summary() -> None:
    verify_analytical_identities()
    regs = canonical_regimes()

    print("=== Verified Canonical Regimes & Uncontrolled Instability Rates ===")
    for key, reg in regs.items():
        if reg.twin_counter:
            k_100km = 2.0 * math.pi / 100_000.0
            om_100km = dispersion_roots_twin_ring(reg, k_100km)
            sig_100km = float(np.max(-om_100km.imag))
            k_grid = np.geomspace(1e-6, 1.0, 800)
            sig_max, k_pk, sig_curve = max_growth_rate(reg, k_grid)
            unstable_mask = sig_curve > 1e-6
            lam_iso = 2.0 * math.pi / float(np.max(k_grid[unstable_mask]))
            print(f"\n[{key}] {reg.name}")
            print(f"  v_r = {reg.v_r:,.1f} m/s | 2*rho_r*v_r^2 = {reg.stream_thrust:.3e} N | T_s = {reg.T_s:.2e} N")
            print(f"  Passive gap stiffness = {reg.alpha_gap:.3e} N/m^2 (repulsive restoring, soft-isolation cutoff lambda_iso = {lam_iso:,.1f} m)")
            print(f"  100 km standing-wave growth: sigma = {sig_100km:.4f} s^-1 (tau = {1.0/sig_100km:.3f} s, t_2 = {math.log(2)/sig_100km:.3f} s)")
            print(f"  Peak uncontrolled growth:    sigma_max = {sig_max:.3f} s^-1 (tau = {1.0/sig_max:.3f} s) at lambda = {2*math.pi/k_pk:,.1f} m")
        else:
            om_0 = dispersion_roots_single_stream(reg, 0.0)
            sig_0 = float(np.max(-om_0.imag))
            tau_0 = 1.0 / sig_0 if sig_0 > 0 else float("inf")
            k_grid = np.geomspace(1e-5, 300.0, 800)
            sig_max, k_pk, _ = max_growth_rate(reg, k_grid)
            k_earn = (abs(reg.alpha_gap) / reg.B_r) ** 0.25
            num_fire = (reg.mu / (1.0 + reg.mu)) * reg.rho_r * (reg.v_r ** 2) - reg.T_s
            lam_fire_str = (
                f"{2*math.pi / math.sqrt(num_fire / (reg.B_r + reg.B_s)):.4f} m"
                if num_fire > 0 and reg.k_ext == 0.0
                else "braced by k_ext"
            )
            print(f"\n[{key}] {reg.name}")
            print(f"  v_r = {reg.v_r:,.1f} m/s | rho_r*v_r^2 = {reg.stream_thrust:.3e} N | T_s = {reg.T_s:.2e} N")
            print(f"  k=0 Earnshaw growth: tau = {tau_0*1e6:,.2f} us | doubling tau*ln2 = {tau_0*math.log(2)*1e6:,.2f} us")
            print(f"  Earnshaw bending cutoff lambda_Earn = {2*math.pi/k_earn:.4f} m | Firehose cutoff lambda_fire = {lam_fire_str}")
            print(f"  Peak uncontrolled growth across k: sigma_max = {sig_max:,.2f} s^-1 at lambda = {2*math.pi/k_pk:.4f} m")


if __name__ == "__main__":
    print_summary()
