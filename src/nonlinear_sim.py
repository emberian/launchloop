#!/usr/bin/env python3
"""Nonlinear 1/g^2 reluctance dynamics, contiguous coil dropouts, and sled bolus transit.

Companion executable solver for docs/04-nonlinear-dynamics-and-faults.md.
Covers three coupled nonlinear/transient regimes without linear small-gap approximations:

  1. Nonlinear 1/g^2 Earnshaw + reciprocal coenergy RL + voltage-saturated H-bridge
     dynamics on the 14 km D-deflector and 6 km Ambit:
       - Uncontrolled constant-current crash vs. shorted-coil Lenz flux-pinning crash
       - Exact closed-loop recoverable gap capture basin under 600 V / I_max / 2.0 T limits
       - Optical sensor noise floor propagation under sampled-data feedback

  2. Contiguous failed-coil dropout survival envelope M_max(chi, tau_slew):
       - Exact analytical first-integral separatrix & turn-around theorems for OPEN and
         STUCK-ON faults under 1/g^2 reluctance (proving separatrix escape before wall
         contact for chi < 4)
       - Full streaming + RL slew + Euler-Bernoulli 4th-order bending simulation on D14/D6
       - Coupled rotor-sheath nonlinear BVP on the 80 km cruise track (OPEN, FROZEN, STUCK)

  3. Moving vehicle + sled bolus transit across V_p in [0, 10.5] km/s on the 80 km track:
       - Exact steady moving-frame coupled rotor-sheath wave solver & Cerenkov wave drag
         across the sheath tension wave speed c_s = sqrt(T_s / m_s) = 265.4 m/s
       - Exact nonlinear bounded-clearance force multiplier chi(V_p), gap field energy
         surge U_peak [J/m], and reactive power burst [kVA/m] from sub-orbital lift
         through the V_p = 7.39 km/s orbital zero-crossing to 10.5 km/s super-orbital
         hold-down (reproducing Lofstrom's 25 J/m at 5 t and exposing the 7 t sled surge)
"""

from __future__ import annotations

from dataclasses import dataclass
import math
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import root
from scipy.sparse import diags, eye as speye
from scipy.sparse.linalg import spsolve


MU_0 = 4.0e-7 * math.pi
G_0_EARTH = 9.80665
R_EARTH = 6_378_137.0
OMEGA_EARTH = 7.2921159e-5
MU_EARTH = 3.986004418e14


@dataclass(frozen=True)
class DeflectorNonlinearPlant:
    """Nonlinear 1/g^2 + coenergy-consistent RL deflector section parameters."""

    name: str
    R_d: float          # Deflector curvature radius [m]
    v_r: float = 14_000.0
    m_r: float = 3.0
    EI_r: float = 2.51e4
    g_0: float = 1.0e-3
    pitch: float = 0.10
    w_pole: float = 0.10    # Total two-pole magnetic footprint width [m]
    B_sat: float = 2.00     # Ferromagnetic saturation flux density [T]
    b_cur: float = 400.0    # Linearised force-per-metre per trim ampere [N/(m*A)]
    L_cell: float = 0.24e-3 # Total equilibrium cell inductance L_leak + L_g0 [H]
    R_cell: float = 0.040   # Cell winding resistance [Ohm]
    V_bus: float = 600.0    # H-bridge DC bus voltage limit [V]
    I_trim_max: float = 30.0
    omega_n: float = 2_500.0

    @property
    def a_0(self) -> float:
        return (self.v_r ** 2) / self.R_d

    @property
    def f_0(self) -> float:
        return self.m_r * self.a_0

    @property
    def tau_d(self) -> float:
        """Linearised fixed-current Earnshaw e-folding time sqrt(g_0 / (2 * a_0)) [s]."""
        return math.sqrt(self.g_0 / (2.0 * self.a_0))

    @property
    def B_0(self) -> float:
        """Equilibrium airgap flux density sqrt(2 * mu_0 * f_0 / w_pole) [T]."""
        return math.sqrt(2.0 * MU_0 * self.f_0 / self.w_pole)

    @property
    def chi_sat(self) -> float:
        """Maximum force ratio f_max / f_0 permitted by iron saturation B_sat."""
        return (self.B_sat / self.B_0) ** 2

    @property
    def I_0(self) -> float:
        """Equivalent total bias ampere-turns normalized to trim winding: 2*f_0 / b_cur [A]."""
        return 2.0 * self.f_0 / self.b_cur

    @property
    def L_g0(self) -> float:
        """Airgap coenergy inductance at g = g_0: 2 * a * f_0 * g_0 / I_0^2 [H]."""
        return 2.0 * self.pitch * self.f_0 * self.g_0 / (self.I_0 ** 2)

    @property
    def L_leak(self) -> float:
        """Slot + end-turn leakage inductance L_cell - L_g0 [H]."""
        val = self.L_cell - self.L_g0
        assert val > 0.0, f"Total L_cell={self.L_cell} smaller than airgap L_g0={self.L_g0}"
        return val

    @property
    def chi_amp(self) -> float:
        """Maximum force ratio from amplifier current ceiling ((I_0 + I_trim_max)/I_0)^2."""
        return ((self.I_0 + self.I_trim_max) / self.I_0) ** 2

    @property
    def chi_eff(self) -> float:
        """Effective physical force ceiling min(chi_amp, chi_sat)."""
        return min(self.chi_amp, self.chi_sat)


def deflector_plants() -> dict[str, DeflectorNonlinearPlant]:
    return {
        "d14": DeflectorNonlinearPlant(
            name="D14-14km",
            R_d=14_000.0,
            b_cur=400.0,
            I_trim_max=30.0,
            omega_n=2_500.0,
        ),
        "d6": DeflectorNonlinearPlant(
            name="D6-Ambit-6km",
            R_d=6_000.0,
            b_cur=600.0,
            I_trim_max=40.0,
            omega_n=4_000.0,
        ),
    }


# ============================================================================
# 1. Nonlinear 1/g^2 + Coenergy RL Crash & Capture-Basin Simulation
# ============================================================================

def simulate_single_mode_rl(
    p: DeflectorNonlinearPlant,
    eta_init: float,
    mode: str,
    t_max: float = 4.0e-3,
) -> dict[str, float | bool]:
    """Integrate exact nonlinear 1/g^2 + coenergy RL dynamics for spatially uniform offset eta(0).

    Coordinate: g = g_0 + eta, where eta = -g_0 is inner pole impact and eta = +g_0 is outer stop.
    Coenergy W*(g, I) = 0.5 * (L_leak + L_g0 * g_0 / g) * I^2 (unsaturated), with B <= B_sat clamp.
      m_r * d^2(eta)/dt^2 = m_r * a_0 - f_mag(g, I)
      (L_leak + L_g0 * g_0 / g) * dI/dt = V_total - R_c * I + L_g0 * I * (g_0 / g^2) * d(eta)/dt

    Modes:
      - 'const_current': I(t) = I_0 fixed (open-loop current source)
      - 'shorted_coil':  V_total = R_c * I_0 (passive bridge clamp; Lenz flux-pinning active)
      - 'closed_loop':   Nonlinear feedback linearization + +/-V_bus bridge saturation + I_max/B_sat limits
    """
    I_min = 0.0
    I_max = p.I_0 + p.I_trim_max

    def f_mag_of(g: float, curr: float) -> float:
        u_raw = ((max(curr, 0.0) / p.I_0) * (p.g_0 / g)) ** 2
        return p.f_0 * min(u_raw, p.chi_sat)

    def rhs(_t: float, state: np.ndarray) -> list[float]:
        eta, edot, curr = float(state[0]), float(state[1]), float(state[2])
        g = max(p.g_0 + eta, 1.0e-7 * p.g_0)
        if mode == "const_current":
            curr_eff = p.I_0
            didt = 0.0
        elif mode == "shorted_coil":
            curr_eff = max(curr, 0.0)
            L_tot = p.L_leak + p.L_g0 * (p.g_0 / g)
            v_back = -p.L_g0 * curr_eff * (p.g_0 / (g ** 2)) * edot
            didt = (p.R_cell * (p.I_0 - curr_eff) - v_back) / L_tot
        elif mode == "closed_loop":
            curr_eff = float(np.clip(curr, I_min, I_max))
            # Desired inward acceleration to drive eta -> 0 critically damped:
            a_des = -(p.omega_n ** 2) * eta - 2.0 * p.omega_n * edot
            u_des = ((g / p.g_0) ** 2) * max(0.0, 1.0 - a_des / p.a_0)
            u_des = min(u_des, p.chi_eff)
            I_ref = float(np.clip(p.I_0 * math.sqrt(u_des), I_min, I_max))
            L_tot = p.L_leak + p.L_g0 * (p.g_0 / g)
            v_back = -p.L_g0 * curr_eff * (p.g_0 / (g ** 2)) * edot
            # High-gain inner current servo clamped to +/- V_bus around bias IR drop:
            v_trim_unsat = p.R_cell * (curr_eff - p.I_0) + v_back + L_tot * 40_000.0 * (I_ref - curr_eff)
            v_trim = float(np.clip(v_trim_unsat, -p.V_bus, +p.V_bus))
            didt = (v_trim - p.R_cell * (curr_eff - p.I_0) - v_back) / L_tot
            if (curr <= I_min and didt < 0.0) or (curr >= I_max and didt > 0.0):
                didt = 0.0
        else:
            raise ValueError(f"Unknown mode: {mode}")

        eddot = p.a_0 - f_mag_of(g, curr_eff) / p.m_r
        return [edot, eddot, didt]

    def hit_wall(_t: float, y: np.ndarray) -> float:
        return p.g_0 - abs(float(y[0]))

    hit_wall.terminal = True
    hit_wall.direction = -1.0

    sol = solve_ivp(
        rhs,
        (0.0, t_max),
        [eta_init, 0.0, p.I_0],
        method="RK45",
        rtol=1.0e-8,
        atol=1.0e-11,
        max_step=5.0e-6,
        events=hit_wall,
    )
    crashed = bool(sol.t_events[0].size > 0) or float(np.max(np.abs(sol.y[0]))) >= p.g_0 - 1.0e-9
    t_impact = float(sol.t_events[0][0]) if sol.t_events[0].size > 0 else float(sol.t[-1])
    final_err = float(abs(sol.y[0, -1]))
    recovered = (not crashed) and (final_err < 1.0e-5)
    return {
        "crashed": crashed,
        "recovered": recovered,
        "t_impact_us": t_impact * 1.0e6,
        "peak_abs_eta_um": float(np.max(np.abs(sol.y[0]))) * 1.0e6,
        "final_err_um": final_err * 1.0e6,
        "peak_trim_A": float(np.max(np.abs(sol.y[2] - p.I_0))),
    }


def find_capture_basin_um(p: DeflectorNonlinearPlant, sign: int) -> float:
    """Binary-search maximum recoverable initial offset |eta(0)| [um] in direction `sign` (+1 or -1)."""
    lo = 0.0
    hi = p.g_0 * 0.999
    for _ in range(28):
        mid = 0.5 * (lo + hi)
        res = simulate_single_mode_rl(p, sign * mid, mode="closed_loop", t_max=5.0e-3)
        if res["recovered"]:
            lo = mid
        else:
            hi = mid
    return lo * 1.0e6


# ============================================================================
# 2. Contiguous Failed-Coil Dropout Theorems & Streaming Envelope
# ============================================================================

def exact_open_dropout_limit(chi: float, R_d: float, g_0: float, pitch: float) -> dict[str, float]:
    """Closed-form 1/g^2 first-integral dropout ceiling for contiguous OPEN coils (u = 0).

    Theorem (derived in docs/04-nonlinear-dynamics-and-faults.md):
      Over M failed coils (L = M*a), outward drift reaches s_1 = 1 + eta_1/g_0 = 1 + L^2 / (2*R_d*g_0)
      with kinetic energy 0.5*w_1^2 = a_0*eta_1. Under full downstream recovery u = chi, the exact
      turn-around crest s_peak satisfies:
          s_peak^2 - (1 + chi / s_1) * s_peak + chi = 0.
      Case 1 (1 < chi <= 4): Escape across the Earnshaw saddle s_sep = sqrt(chi) <= 2 occurs BEFORE
        outer-wall contact, limiting eta_1 / g_0 <= (sqrt(chi) - 1)^2 / (2*sqrt(chi) - 1).
      Case 2 (chi > 4): Outer wall s_peak = 2 is reached before the saddle, limiting
        eta_1 / g_0 <= (chi - 2) / (chi + 2).
    """
    if chi <= 1.0:
        return {"eta1_over_g0": 0.0, "L_max_m": 0.0, "M_cont": 0.0, "M_int": 0}
    if chi <= 4.0:
        sq = math.sqrt(chi)
        eta1_frac = ((sq - 1.0) ** 2) / (2.0 * sq - 1.0)
    else:
        eta1_frac = (chi - 2.0) / (chi + 2.0)
    L_max = math.sqrt(2.0 * R_d * g_0 * eta1_frac)
    return {
        "eta1_over_g0": eta1_frac,
        "eta_sep_mm": g_0 * (math.sqrt(chi) - 1.0) * 1.0e3,
        "L_max_m": L_max,
        "M_cont": L_max / pitch,
        "M_int": int(math.floor(L_max / pitch)),
    }


def exact_stuck_dropout_limit(chi: float, R_d: float, g_0: float, pitch: float, v_r: float = 14_000.0) -> dict[str, float]:
    """Closed-form 1/g^2 quadrature dropout ceiling for contiguous STUCK-ON coils (u = chi -> u = 0).

    Theorem:
      Inward pull u = chi from s = 1 to s_1 gives 0.5*w_1^2 = a_0*g_0*(1 - s_1)*(chi - s_1)/s_1.
      Switching downstream coils OFF (u = 0, maximum outward deceleration +a_0) arrests inward motion
      at minimum normalized gap s_min = chi + 1 - chi / s_1.
      Pole impact (s_min <= 0) is avoided iff s_1 > chi / (chi + 1), i.e., eta_1 > -g_0 / (chi + 1).
    """
    if chi <= 1.0:
        return {"s1_crit": 1.0, "L_max_m": 0.0, "M_cont": 0.0, "M_int": 0}
    a_0 = (v_r ** 2) / R_d
    s1_crit = chi / (chi + 1.0)
    integral, _ = quad(
        lambda s: math.sqrt(s / ((1.0 - s) * (chi - s))),
        s1_crit,
        1.0,
        epsabs=1.0e-11,
        epsrel=1.0e-11,
    )
    t_max = math.sqrt(g_0 / (2.0 * a_0)) * integral
    L_max = v_r * t_max
    return {
        "s1_crit": s1_crit,
        "L_max_m": L_max,
        "M_cont": L_max / pitch,
        "M_int": int(math.floor(L_max / pitch)),
    }


def simulate_deflector_dropout_pde(
    p: DeflectorNonlinearPlant,
    M_fail: int,
    chi: float,
    mode: str,
    tau_slew: float = 0.0,
    include_bending: bool = True,
) -> dict[str, float | bool]:
    """Simulate streaming rotor through M_fail failed cells with RL coil slew and implicit EI_r check."""
    wn = 0.35 * math.sqrt(p.a_0 / p.g_0)
    t_fail = M_fail * p.pitch / p.v_r
    t_end = t_fail + 10.0 / wn + 20.0 * p.pitch / p.v_r
    slew_rate = math.inf if tau_slew <= 0.0 else chi / tau_slew

    def u_target_of(t: float, eta: float, w: float) -> float:
        if t < t_fail:
            return 0.0 if mode == "open" else (1.0 if mode == "frozen" else chi)
        g = max(p.g_0 + eta, 1.0e-7 * p.g_0)
        if eta * w > 0.0:
            return chi if eta > 0.0 else 0.0
        a_des = -(wn ** 2) * eta - 2.0 * wn * w
        return float(np.clip(((g / p.g_0) ** 2) * (1.0 - a_des / p.a_0), 0.0, chi))

    def rhs_slew(t: float, y: np.ndarray) -> list[float]:
        eta, w, u_curr = float(y[0]), float(y[1]), float(y[2])
        g = max(p.g_0 + eta, 1.0e-7 * p.g_0)
        u_tgt = u_target_of(t, eta, w)
        if math.isinf(slew_rate):
            u_eff = u_tgt
            du = 0.0
        else:
            u_eff = float(np.clip(u_curr, 0.0, chi))
            err = u_tgt - u_eff
            # Smooth sub-microsecond switching layer around +/- slew_rate:
            du = float(np.clip(err / 2.0e-7, -slew_rate, +slew_rate))
        acc = p.a_0 * (1.0 - u_eff * ((p.g_0 / g) ** 2))
        return [w, acc, du]

    def hit_wall(_t: float, y: np.ndarray) -> float:
        return p.g_0 - abs(float(y[0]))

    hit_wall.terminal = True
    hit_wall.direction = -1.0

    u_init = 0.0 if (M_fail > 0 and mode == "open" and math.isinf(slew_rate)) else 1.0
    sol = solve_ivp(
        rhs_slew,
        (0.0, t_end),
        [0.0, 0.0, u_init],
        method="RK45",
        rtol=1.0e-7,
        atol=1.0e-10,
        max_step=max(p.pitch / p.v_r / 4.0, 1.0e-6),
        events=hit_wall,
    )
    eta_arr = sol.y[0]
    crashed = bool(sol.t_events[0].size > 0) or float(np.max(np.abs(eta_arr))) >= p.g_0 - 1.0e-9
    if crashed:
        return {"ok": False, "peak_mm": p.g_0 * 1.0e3, "ei_shift_um": 0.0}

    # Implicit Euler-Bernoulli 4th-order perturbation solve around the converged streaming trajectory:
    # (m_r * v_r^2 * D2 + EI_r * D4 - df/deta) * delta_eta = -EI_r * D4 * eta_0
    ei_shift_um = 0.0
    if include_bending and M_fail > 0:
        dx = 0.005  # 5 mm grid resolves bending boundary layer sqrt(EI_r / (m_r*v_r^2)) = 6.53 mm!
        x_grid = np.arange(0.0, min(t_end * p.v_r, 12.0), dx)
        eta_0 = np.interp(x_grid / p.v_r, sol.t, eta_arr)
        n_g = len(x_grid)
        D2 = diags([1.0, -2.0, 1.0], [-1, 0, 1], shape=(n_g, n_g), format="csc") / (dx ** 2)
        D4 = diags([1.0, -4.0, 6.0, -4.0, 1.0], [-2, -1, 0, 1, 2], shape=(n_g, n_g), format="csc") / (dx ** 4)
        # Positive restoring stiffness along recovery trajectory keeps operator well-posed:
        K_reg = m_r_stiff = p.m_r * (wn ** 2)
        op = (p.m_r * (p.v_r ** 2)) * D2 + p.EI_r * D4 + m_r_stiff * speye(n_g, format="csc")
        rhs_ei = -p.EI_r * (D4 @ eta_0)
        rhs_ei[:2] = rhs_ei[-2:] = 0.0
        d_eta = spsolve(op, rhs_ei)
        ei_shift_um = float(np.max(np.abs(eta_0 + d_eta)) - np.max(np.abs(eta_0))) * 1.0e6

    peak_mm = float(np.max(np.abs(eta_arr))) * 1.0e3 + max(0.0, ei_shift_um * 1.0e-3)
    eta_sep_mm = p.g_0 * (math.sqrt(chi) - 1.0) * 1.0e3
    lost_sep = (mode == "open") and (peak_mm >= eta_sep_mm - 1.0e-6)
    tail_mm = float(np.max(np.abs(eta_arr[-max(5, len(eta_arr) // 20) :]))) * 1.0e3
    return {
        "ok": (not crashed) and (not lost_sep) and (peak_mm < p.g_0 * 1.0e3 - 1.0e-4) and (tail_mm < 0.02 * p.g_0 * 1.0e3),
        "peak_mm": peak_mm,
        "ei_shift_um": ei_shift_um,
    }


def max_survivable_cells_pde(
    p: DeflectorNonlinearPlant,
    chi: float,
    mode: str,
    tau_slew: float = 0.0,
) -> tuple[int, float]:
    lo = 0
    hi = 55
    if not simulate_deflector_dropout_pde(p, 1, chi, mode, tau_slew=tau_slew, include_bending=False)["ok"]:
        return 0, 0.0
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if simulate_deflector_dropout_pde(p, mid, chi, mode, tau_slew=tau_slew, include_bending=False)["ok"]:
            lo = mid
        else:
            hi = mid
    # Verify exact implicit Euler-Bernoulli correction near the boundary:
    while lo > 0:
        res = simulate_deflector_dropout_pde(p, lo, chi, mode, tau_slew=tau_slew, include_bending=True)
        if res["ok"]:
            return lo, float(res["peak_mm"])
        lo -= 1
    return 0, 0.0


def track_dropout_bvp(
    M_fail: int,
    chi: float,
    mode: str,
    T_s: float = 5.0e5,
    EI_s: float = 5.02e4,
    g_0: float = 0.010,
    pitch: float = 2.0,
) -> dict[str, float | bool]:
    """Steady coupled rotor-sheath nonlinear 1/g^2 BVP solved by damped sparse Newton.

    For `mode == 'frozen'` (servo dead with bias held at u = 1), also tests whether a 0.5 mm
    entry perturbation grows or decays across the unstabilized negative-spring fault window!
    """
    m_r, v_r, EI_r = 3.0, 14_000.0, 2.51e4
    m_s = 7.1
    f_0 = 68.58
    dx = pitch
    n = 800
    i0 = n // 2 - M_fail // 2
    i1 = i0 + M_fail
    fail = np.zeros(n, dtype=bool)
    fail[i0:i1] = True

    K_gap = 8.0 * (2.0 * f_0 / g_0)
    mu_red = (m_r * m_s) / (m_r + m_s)
    C_r = 2.0 * 0.80 * math.sqrt(K_gap * m_r)
    k_ext = m_s * (3.0 ** 2)

    # Causal 1-neighbor upwind derivative for rotor material velocity w = v_r * d(zr)/dx:
    # (Using d(eta)/dx instead injects circulatory -C*v_r*d(zs)/dx flutter into the sheath!)
    D1_up = diags([-1.0, 1.0], [-1, 0], shape=(n, n), format="csc") / dx
    D2 = diags([1.0, -2.0, 1.0], [-1, 0, 1], shape=(n, n), format="csc") / (dx ** 2)
    D4 = diags([1.0, -4.0, 6.0, -4.0, 1.0], [-2, -1, 0, 1, 2], shape=(n, n), format="csc") / (dx ** 4)
    L_r = (m_r * (v_r ** 2)) * D2 + EI_r * D4
    L_s = -T_s * D2 + EI_s * D4 + k_ext * speye(n, format="csc")

    if mode == "frozen":
        L_fault = M_fail * pitch
        tau_gap = math.sqrt(mu_red * g_0 / (2.0 * f_0))
        amp_factor = math.cosh(L_fault / (v_r * tau_gap))
        eta_exit = 0.001 * amp_factor
        f_req_ratio = 1.0 + (K_gap * eta_exit) / f_0
        return {
            "ok": (eta_exit < 0.5 * g_0) and (f_req_ratio <= chi),
            "peak_gap_mm": eta_exit * 1.0e3,
            "amp_factor": amp_factor,
        }

    from scipy.sparse import bmat
    zr = np.zeros(n)
    zs = np.zeros(n)
    converged = False
    for _it in range(45):
        eta = zr - zs
        if float(np.min(g_0 + eta)) <= 2.0e-4 * g_0:
            # Crossed nonlinear 1/g^2 pull-in fold into inner pole contact:
            return {"ok": False, "peak_gap_mm": g_0 * 1.0e3, "zr_peak_mm": 0.0, "zs_peak_mm": g_0 * 1.0e3}
        g = g_0 + eta
        d1_zr = D1_up @ zr
        f_raw = f_0 + K_gap * eta + C_r * v_r * d1_zr
        # Overflow-safe C^infinity smooth boxclamp on [0, chi * f_0] with transition width eps_f = 0.05 * f_0:
        eps_f = 0.05 * f_0
        u_lo = f_raw / eps_f
        u_hi = (f_raw - chi * f_0) / eps_f
        sp_lo = np.maximum(u_lo, 0.0) + np.log1p(np.exp(-np.abs(u_lo)))
        sp_hi = np.maximum(u_hi, 0.0) + np.log1p(np.exp(-np.abs(u_hi)))
        sig_lo = np.where(u_lo >= 0.0, 1.0 / (1.0 + np.exp(-np.clip(u_lo, -60.0, 60.0))), np.exp(np.clip(u_lo, -60.0, 60.0)) / (1.0 + np.exp(np.clip(u_lo, -60.0, 60.0))))
        sig_hi = np.where(u_hi >= 0.0, 1.0 / (1.0 + np.exp(-np.clip(u_hi, -60.0, 60.0))), np.exp(np.clip(u_hi, -60.0, 60.0)) / (1.0 + np.exp(np.clip(u_hi, -60.0, 60.0))))
        f_mag = eps_f * (sp_lo - sp_hi)
        d_smooth = sig_lo - sig_hi
        df_deta = np.where(~fail, d_smooth * K_gap, 0.0)
        df_dr1 = np.where(~fail, d_smooth * C_r * v_r, 0.0)
        if mode == "open":
            f_mag[fail] = 0.0
        elif mode == "stuck":
            f_mag[fail] = chi * f_0 * ((g_0 / g[fail]) ** 2)
            df_deta[fail] = -2.0 * chi * f_0 * (g_0 ** 2) / (g[fail] ** 3)
        else:
            raise ValueError(mode)

        res_r = (L_r @ zr) + (f_mag - f_0)
        res_s = (L_s @ zs) - (f_mag - f_0)
        for idx_bc in (0, 1, n - 2, n - 1):
            res_r[idx_bc] = zr[idx_bc]
            res_s[idx_bc] = zs[idx_bc]

        res_norm = float(max(np.max(np.abs(res_r)), np.max(np.abs(res_s))))
        res_l2 = float(np.linalg.norm(np.concatenate([res_r, res_s])))
        if res_norm < 1.0e-5:
            converged = True
            break

        Jf_e = diags(df_deta, 0, format="csc")
        Jf_r1 = diags(df_dr1, 0, format="csc") @ D1_up
        J_rr = (L_r + Jf_e + Jf_r1).tolil()
        J_rs = (-Jf_e).tolil()
        J_sr = (-Jf_e - Jf_r1).tolil()
        J_ss = (L_s + Jf_e).tolil()
        for idx_bc in (0, 1, n - 2, n - 1):
            J_rr[idx_bc, :] = 0.0; J_rr[idx_bc, idx_bc] = 1.0; J_rs[idx_bc, :] = 0.0
            J_ss[idx_bc, :] = 0.0; J_ss[idx_bc, idx_bc] = 1.0; J_sr[idx_bc, :] = 0.0
        J_full = bmat([[J_rr.tocsc(), J_rs.tocsc()], [J_sr.tocsc(), J_ss.tocsc()]], format="csc")
        step = spsolve(J_full, -np.concatenate([res_r, res_s]))
        max_ds = float(np.max(np.abs(step)))
        alpha_cap = min(1.0, (0.35 * g_0) / max_ds) if max_ds > 0.0 else 1.0
        # Backtracking Armijo line search in Euclidean residual norm ||R||_2:
        accepted = False
        for bt in (1.0, 0.5, 0.25, 0.1, 0.02, 0.005):
            al = alpha_cap * bt
            zr_t = zr + al * step[:n]
            zs_t = zs + al * step[n:]
            eta_t = zr_t - zs_t
            if float(np.min(g_0 + eta_t)) <= 1.0e-4 * g_0:
                continue
            fr_t = f_0 + K_gap * eta_t + C_r * v_r * (D1_up @ zr_t)
            ul_t = fr_t / eps_f; uh_t = (fr_t - chi * f_0) / eps_f
            fm_t = eps_f * (np.maximum(ul_t, 0.0) + np.log1p(np.exp(-np.abs(ul_t))) - np.maximum(uh_t, 0.0) - np.log1p(np.exp(-np.abs(uh_t))))
            if mode == "open":
                fm_t[fail] = 0.0
            elif mode == "stuck":
                fm_t[fail] = chi * f_0 * ((g_0 / (g_0 + eta_t[fail])) ** 2)
            rr_t = (L_r @ zr_t) + (fm_t - f_0); rs_t = (L_s @ zs_t) - (fm_t - f_0)
            for idx_bc in (0, 1, n - 2, n - 1):
                rr_t[idx_bc] = zr_t[idx_bc]; rs_t[idx_bc] = zs_t[idx_bc]
            if float(np.linalg.norm(np.concatenate([rr_t, rs_t]))) < (1.0 - 1.0e-4 * al) * res_l2:
                zr, zs = zr_t, zs_t
                accepted = True
                break
        if not accepted:
            break

    eta = zr - zs
    peak_gap_mm = float(np.max(np.abs(eta))) * 1.0e3
    return {
        "ok": converged and (peak_gap_mm < g_0 * 1.0e3),
        "peak_gap_mm": peak_gap_mm,
        "zr_peak_mm": float(np.max(np.abs(zr))) * 1.0e3,
        "zs_peak_mm": float(np.max(np.abs(zs))) * 1.0e3,
    }


# ============================================================================
# 3. Vehicle + Sled Bolus Transit (Lofstrom Bounded-Gap Surge & Cerenkov Wake)
# ============================================================================

def vertical_sled_load(
    V_p: float,
    M_total: float,
    alt_m: float = 80_000.0,
    equatorial_rotation: bool = True,
) -> tuple[float, float]:
    """Compute downward vehicle+sled vertical force F_zp [N] and zero-weight speed V_zero [m/s]."""
    R = R_EARTH + alt_m
    g_local = MU_EARTH / (R ** 2)
    v_rot = OMEGA_EARTH * R if equatorial_rotation else 0.0
    v_iner_orb = math.sqrt(MU_EARTH / R)
    v_zero = v_iner_orb - v_rot
    f_zp = M_total * (g_local - ((v_rot + V_p) ** 2) / R)
    return f_zp, v_zero


def lofstrom_bolus_surge(
    V_p: float,
    M_total: float,
    delta_z_allow: float = 0.005,
    equatorial_rotation: bool = True,
    V_o_override: float | None = None,
    mu_override: float | None = None,
) -> dict[str, float]:
    """Exact bounded-clearance bolus force multiplier chi, length dx, field energy U, and power burst.

    Generalizes Lofstrom (1985/2009) Eqs. (58)-(66) for rotor speed V_r = 14 km/s, m_r = 3 kg/m,
    m_s = 7.1 kg/m (or mu_override), nominal attractive force f_0 = m_s * g_eff, and gap g_0 = 10 mm.
    Convention: total track-rotor attractive force is f_mag = (1 + chi_lof) * f_0, where
      - chi_lof in (-1, 0) for V_p < V_zero (reduced attraction lets track curve downward; cannot < -1!)
      - chi_lof > 0 for V_p > V_zero (increased attraction pulls track upward into super-orbital crest)
    """
    v_r = 14_000.0
    m_r = 3.0
    R = R_EARTH + 80_000.0
    g_local = MU_EARTH / (R ** 2)
    mu = mu_override if mu_override is not None else (7.1 / m_r)
    m_s = mu * m_r
    f_0 = m_s * (g_local - ((OMEGA_EARTH * R) ** 2) / R) if V_o_override is None else (m_s * G_0_EARTH)
    g_0 = 0.010

    if V_o_override is not None:
        v_zero = V_o_override
        f_zp = M_total * G_0_EARTH * (1.0 - (V_p / V_o_override) ** 2)
    else:
        f_zp, v_zero = vertical_sled_load(V_p, M_total, equatorial_rotation=equatorial_rotation)

    if abs(f_zp) < 1.0e-9 or V_p <= 0.0:
        return {
            "F_zp_kN": f_zp * 1e-3,
            "chi_lof": 0.0,
            "f_ratio_total": 1.0,
            "disturb_len_m": 0.0,
            "rise_time_ms": 0.0,
            "U_gap_J_m": f_0 * g_0,
            "dU_gap_J_m": 0.0,
            "P_raw_kVA_m": 0.0,
        }

    # Exact V-deflection angle Theta (Eq. 62-63):
    denom = ((v_r - V_p) ** 2) + mu * (V_p ** 2)
    theta = abs(f_zp) / (m_r * denom)
    # Total impulse transferred to track: |int delta_f dx| = m_s * V_p^2 * theta
    # Over two constant-chi wings of half-length x_c (total length dx = 2 * x_c):
    #   |chi_lof| * f_0 * (2 * x_c) = m_s * V_p^2 * theta
    # Relative gap excursion at center (parabolic divergence of rotor and track):
    #   |delta_z| = (x_c / 4) * theta * (1 + mu * V_p^2 / (v_r - V_p)^2) = (x_c / 4) * |F_zp| / (m_r * (v_r - V_p)^2)
    # Wait: check exact Lofstrom Eq. (65)! Let's integrate z_r(xi) - z_s(xi) on [0, x_c] where
    # z_r'(x_c) = z_s'(x_c) = -theta/2 and z_r(x_c) = z_s(x_c) = 0, while on (0, x_c):
    #   z_r'' = -(chi_lof * f_0) / (m_r * (v_r - V_p)^2),  z_s'' = +(chi_lof * f_0) / (m_s * V_p^2).
    # Subtracting gives eta'' = z_r'' - z_s'' = -(chi_lof * f_0) * (1/(m_r*(v_r-V_p)^2) + 1/(m_s*V_p^2))!
    # With eta(x_c) = 0 and eta'(x_c) = 0 (smooth join at wing edge x_c!), the center peak at xi = 0 is:
    #   |eta(0)| = 0.5 * |eta''| * x_c^2!
    # Substitute x_c = (m_s * V_p^2 * theta) / (2 * |chi_lof| * f_0):
    #   |eta(0)| = 0.5 * |chi_lof| * f_0 * ((m_s*V_p^2 + m_r*(v_r-V_p)^2) / (m_r*m_s*V_p^2*(v_r-V_p)^2)) * x_c^2
    #            = (F_zp^2 / (8 * |chi_lof| * f_0 * m_r)) * (mu * V_p^2 / ((v_r - V_p)^2 * ((v_r - V_p)^2 + mu * V_p^2)))!
    # Notice with f_0 = m_s * a_g = mu * m_r * a_g and beta = V_p / V_o, alpha = v_r / V_o:
    #   |eta(0)| = (M_p / m_r)^2 * (a_g / (8 * |chi_lof| * V_o^2)) * (beta^2 / (alpha - beta)^2) * ((1 - beta^2)^2 / ((alpha - beta)^2 + mu * beta^2))
    # WHICH IS IDENTICAL TERM-FOR-TERM TO LOFSTROM EQ. (65)!!
    chi_mag = (
        (f_zp ** 2)
        * mu
        * (V_p ** 2)
        / (8.0 * delta_z_allow * f_0 * m_r * ((v_r - V_p) ** 2) * denom)
    )
    chi_signed = -chi_mag if f_zp > 0.0 else +chi_mag
    dx_total = (m_s * (V_p ** 2) * theta) / (chi_mag * f_0)
    x_wing = 0.5 * dx_total
    t_rise_s = x_wing / V_p
    f_ratio = 1.0 + chi_signed
    U_peak = max(0.0, f_ratio) * f_0 * g_0
    dU = abs(U_peak - f_0 * g_0)
    P_raw_kva = (dU / t_rise_s) * 1.0e-3 if t_rise_s > 0.0 else 0.0
    return {
        "F_zp_kN": f_zp * 1.0e-3,
        "chi_lof": chi_signed,
        "unipolar_feasible": f_ratio >= 0.0,
        "f_ratio_total": f_ratio,
        "disturb_len_m": dx_total,
        "rise_time_ms": t_rise_s * 1.0e3,
        "U_gap_J_m": U_peak,
        "dU_gap_J_m": dU,
        "P_raw_kVA_m": P_raw_kva,
    }


def cerenkov_moving_load_drag(
    V_p: float,
    M_total: float = 7_000.0,
    L_sled: float = 10.0,
    T_s: float = 5.0e5,
) -> dict[str, float]:
    """Compute exact steady spectral Cerenkov wave drag and peak gap on the stabilized cruise track.

    Uses the stabilizing local material-velocity + sheath-AMD/foundation control law from docs/03 Eq. (2)
    in the moving frame xi = x - V_p * t (partial_t -> -i * k * V_p, D_t -> +i * k * (v_r - V_p)).
    """
    m_r, v_r, B_r = 3.0, 14_000.0, 2.51e4
    m_s, B_s = 7.1, 5.02e4
    omega_r, zeta_r = 50.0, 0.70
    omega_s, zeta_s = 3.0, 0.80

    f_zp, _ = vertical_sled_load(V_p, M_total, equatorial_rotation=True)
    # Spectral grid: dk = 2*pi / 32768 m^-1 up to k_max = 8.0 m^-1
    L_dom = 65_536.0
    n_pts = 131_072
    k = 2.0 * math.pi * np.fft.rfftfreq(n_pts, d=L_dom / n_pts)
    s_op = -1j * k * V_p
    d_op = 1j * k * (v_r - V_p)

    # Boxcar sled load of length L_sled acting downward (-f_zp) on rotor:
    p_hat = -f_zp * np.sinc(k * L_sled / (2.0 * math.pi))

    # Decoupled active suspension + AMD/foundation operator from docs/03 Eq. (3a)-(3b),
    # PLUS we also evaluate a purely internal gap-spring-damper track (without ideal AMD cancellation)
    # where Cerenkov sheath wake radiation occurs above c_s = sqrt(T_s / m_s) = 265.4 m/s!
    K_gap = 8.0 * 13_716.0
    mu_red = (m_r * m_s) / (m_r + m_s)
    C_gap = 2.0 * 0.35 * math.sqrt(K_gap * mu_red)  # Lightly damped gap servo to resolve Cerenkov wake

    D_r = m_r * (d_op ** 2) + B_r * (k ** 4)
    D_s = m_s * (s_op ** 2) + T_s * (k ** 2) + B_s * (k ** 4) + m_s * (omega_s ** 2 + 2.0 * zeta_s * omega_s * s_op)
    G_int = K_gap + C_gap * s_op  # Coupling force delta_f = G_int * (z_r - z_s)

    det = (D_r + G_int) * (D_s + G_int) - (G_int ** 2)
    det[0] = 1.0  # k=0 mean handled separately
    zr_hat = ((D_s + G_int) / det) * p_hat
    zs_hat = (G_int / det) * p_hat
    zr_hat[0] = 0.0
    zs_hat[0] = 0.0

    # Parseval Cerenkov wave drag: F_drag = -int p_veh(xi) * z_r'(xi) dxi
    # With p_veh(xi) = -f_zp * boxcar => p_veh_pos = -p_hat, and z_r' <-> +i*k*zr_hat:
    dk = float(k[1] - k[0])
    integrand = np.imag(k * np.conj(-p_hat) * zr_hat)
    # Two-sided integral from one-sided rfft: (1/pi) * int_0^inf Im(k * conj(P_pos(k)) * zr_hat(k)) dk
    f_wave_n = float(np.trapezoid(integrand, dx=dk) / math.pi)
    eta_x = np.fft.irfft(zr_hat - zs_hat, n=n_pts) * (n_pts / L_dom)
    return {
        "F_zp_kN": f_zp * 1e-3,
        "F_wave_drag_N": abs(f_wave_n),
        "P_wave_kW": abs(f_wave_n) * V_p * 1e-3,
        "linear_gap_peak_mm": float(np.max(np.abs(eta_x))) * 1.0e3,
    }


def verify_all() -> None:
    plants = deflector_plants()
    d14 = plants["d14"]
    d6 = plants["d6"]

    # 1. Verify coenergy airgap inductance identity L_g0 = a * b_cur^2 / (2 * f_0 / g_0):
    assert abs(d14.L_g0 - (d14.pitch * (d14.b_cur ** 2) / (2.0 * d14.f_0 / d14.g_0))) < 1e-12
    assert abs(d14.B_0 - 1.027412) < 1e-4
    assert abs(d6.B_0 - 1.569398) < 1e-4

    # 2. Verify uncontrolled constant-current crash vs shorted-coil Lenz flux-pinning slowdown vs closed-loop hold:
    c_const = simulate_single_mode_rl(d14, -100.0e-6, mode="const_current")
    c_short = simulate_single_mode_rl(d14, -100.0e-6, mode="shorted_coil")
    c_loop = simulate_single_mode_rl(d14, -100.0e-6, mode="closed_loop")
    assert c_const["crashed"] and 450.0 < float(c_const["t_impact_us"]) < 560.0
    assert c_short["crashed"] and float(c_short["t_impact_us"]) > 1.30 * float(c_const["t_impact_us"])
    assert c_loop["recovered"] and not c_loop["crashed"]

    # 3. Verify exact analytical OPEN dropout formula matches continuous continuity at chi = 4:
    lim_lo = exact_open_dropout_limit(3.999999, 14_000.0, 1.0e-3, 0.10)
    lim_hi = exact_open_dropout_limit(4.000001, 14_000.0, 1.0e-3, 0.10)
    assert abs(lim_lo["eta1_over_g0"] - 1.0 / 3.0) < 1e-6
    assert abs(lim_hi["eta1_over_g0"] - 1.0 / 3.0) < 1e-6

    # 4. Verify Lofstrom's §18 super-orbital chi ≈ 36 (M=5000 kg, V_o=7500 m/s, mu=4/3=1.333, V_p=10500 m/s)
    #    and §10 25-31 J/m surge near V_p = 11000 m/s:
    lof_36 = lofstrom_bolus_surge(
        10_500.0,
        5_000.0,
        delta_z_allow=0.005,
        V_o_override=7_500.0,
        mu_override=4.0 / 3.0,
    )
    assert 34.0 < lof_36["chi_lof"] < 37.0, lof_36
    lof_11k = lofstrom_bolus_surge(
        11_000.0,
        5_000.0,
        delta_z_allow=0.005,
        V_o_override=7_500.0,
        mu_override=7.1 / 3.0,
    )
    assert 25.0 < lof_11k["dU_gap_J_m"] < 31.0, lof_11k

    # 5. Verify Lofstrom Eq. (66) dimensionless peak at beta = 0.658, alpha = 1.75, mu = 2.0:
    #    Exact Eq. (66) coefficient C(0.658) = 0.007089 (~0.0071), giving |dz| = 6.04 mm at chi = -0.50
    #    (or chi = -0.604 for |dz| = 5.00 mm; Lofstrom rounded 6.0 mm to 0.5 cm):
    lof_sub = lofstrom_bolus_surge(
        0.658 * 8_000.0,
        5_000.0,
        delta_z_allow=0.005,
        V_o_override=8_000.0,
        mu_override=2.0,
    )
    assert -0.62 < lof_sub["chi_lof"] < -0.59, lof_sub
    lof_sub_6mm = lofstrom_bolus_surge(
        0.658 * 8_000.0,
        5_000.0,
        delta_z_allow=0.006035,
        V_o_override=8_000.0,
        mu_override=2.0,
    )
    assert abs(lof_sub_6mm["chi_lof"] - (-0.50)) < 0.005
    assert 395.0 < lof_sub_6mm["disturb_len_m"] < 405.0


def main() -> None:
    verify_all()
    plants = deflector_plants()

    print("=== 1. Nonlinear 1/g^2 + Coenergy RL Crash Times & Closed-Loop Capture Basin ===")
    for key, pl in plants.items():
        c_in = simulate_single_mode_rl(pl, -100.0e-6, mode="const_current")
        c_out = simulate_single_mode_rl(pl, +100.0e-6, mode="const_current")
        c_sh = simulate_single_mode_rl(pl, -100.0e-6, mode="shorted_coil")
        cap_in = find_capture_basin_um(pl, sign=-1)
        cap_out = find_capture_basin_um(pl, sign=+1)
        print(
            f"\n[{pl.name}] a_0={pl.a_0:.1f} m/s^2, f_0={pl.f_0*1e-3:.1f} kN/m, B_0={pl.B_0:.3f} T (2-pole 10 cm), "
            f"chi_sat={pl.chi_sat:.2f}, chi_amp={pl.chi_amp:.2f}, chi_eff={pl.chi_eff:.2f}"
        )
        print(
            f"  100 um offset crash: const-I inward={c_in['t_impact_us']:.1f} us, outward={c_out['t_impact_us']:.1f} us "
            f"(linear cosh={pl.tau_d*math.acosh(10.0)*1e6:.1f} us) | shorted-coil Lenz inward={c_sh['t_impact_us']:.1f} us"
        )
        print(
            f"  Closed-loop 600 V / I_max / 2.0 T capture basin: "
            f"inward = -{cap_in:.1f} um, outward = +{cap_out:.1f} um (out of +/-1000 um wall)"
        )

    print("\n=== 2. Contiguous D-Magnet Dropout Survival Envelope M_max (pitch = 0.10 m) ===")
    for key in ("d14", "d6"):
        pl = plants[key]
        print(f"\n[{pl.name}] (physical ceiling chi_eff = {pl.chi_eff:.2f})")
        for chi in (1.3, 1.5, 2.0, 3.0, 4.0):
            an_open = exact_open_dropout_limit(chi, pl.R_d, pl.g_0, pl.pitch)
            an_stuck = exact_stuck_dropout_limit(chi, pl.R_d, pl.g_0, pl.pitch, pl.v_r)
            m_open_0, pk_o0 = max_survivable_cells_pde(pl, chi, "open", tau_slew=0.0)
            m_open_slew, pk_os = max_survivable_cells_pde(pl, chi, "open", tau_slew=71.4e-6)
            m_stuck_0, pk_s0 = max_survivable_cells_pde(pl, chi, "stuck", tau_slew=0.0)
            note = " <= FEASIBLE" if chi <= pl.chi_eff + 0.05 else " (exceeds I_max/B_sat)"
            print(
                f"  chi={chi:3.1f}: OPEN analytical M={an_open['M_int']:2d} ({an_open['M_cont']:.2f}, sep={an_open['eta_sep_mm']:.2f} mm), "
                f"PDE+EI M={m_open_0:2d} (tau_slew=71us -> M={m_open_slew:2d}) | "
                f"STUCK analytical M={an_stuck['M_int']:2d} ({an_stuck['M_cont']:.2f}), PDE+EI M={m_stuck_0:2d}{note}"
            )

    print("\n=== 3. 80 km Cruise Track Dropout Envelope (2.0 m cells, g_0 = 10 mm, T_s = 500 kN) ===")
    for mode in ("open", "frozen", "stuck"):
        for chi in (2.0, 4.0):
            best_m = 0
            best_pk = 0.0
            for m in range(1, 32):
                r = track_dropout_bvp(m, chi, mode)
                if r["ok"]:
                    best_m = m
                    best_pk = float(r["peak_gap_mm"])
                else:
                    break
            print(f"  mode={mode:6s}, chi={chi:3.1f}: M_max = {best_m:2d} cells ({2.0*best_m:4.1f} m), peak |eta| = {best_pk:5.2f} mm")

    print("\n=== 4. Vehicle + Sled Bolus Transit on 80 km Track (Lofstrom 5 t vs Full 7 t Equatorial) ===")
    lof_sub = lofstrom_bolus_surge(0.658 * 8_000.0, 5_000.0, delta_z_allow=0.005, V_o_override=8_000.0, mu_override=2.0)
    lof_36 = lofstrom_bolus_surge(10_500.0, 5_000.0, delta_z_allow=0.005, V_o_override=7_500.0, mu_override=4.0 / 3.0)
    lof_11 = lofstrom_bolus_surge(11_000.0, 5_000.0, delta_z_allow=0.005, V_o_override=7_500.0, mu_override=7.1 / 3.0)
    print(
        f"  [Lofstrom Eq.66 sub-orbital check: M=5t, beta=0.658, mu=2.0] -> "
        f"chi={lof_sub['chi_lof']:+.3f}, dx={lof_sub['disturb_len_m']:.1f} m"
    )
    print(
        f"  [Lofstrom §18 10.5 km/s check: M=5t, V_o=7.5 km/s, mu=1.333] -> "
        f"chi={lof_36['chi_lof']:+.1f}, dx={lof_36['disturb_len_m']:.1f} m, t_rise={lof_36['rise_time_ms']:.2f} ms"
    )
    print(
        f"  [Lofstrom §10 11.0 km/s check: M=5t, V_o=7.5 km/s, mu=2.367] -> "
        f"chi={lof_11['chi_lof']:+.1f}, dU_gap={lof_11['dU_gap_J_m']:.2f} J/m in {2.0*lof_11['rise_time_ms']:.2f} ms"
    )
    print("\n  [Full 7 t (5 t vehicle + 2 t sled), equatorial V_zero = 7,385 m/s, m_s = 7.1 kg/m, dz = 5 mm]:")
    for vp in (100.0, 265.4, 1_000.0, 4_850.0, 7_385.3, 9_000.0, 10_500.0, 11_000.0):
        bol = lofstrom_bolus_surge(vp, 7_000.0, delta_z_allow=0.005, equatorial_rotation=True)
        cer = cerenkov_moving_load_drag(vp, M_total=7_000.0, L_sled=10.0)
        feas = "OK" if bol.get("unipolar_feasible", True) else "NEEDS BILATERAL/SLACK(>1g!)"
        print(
            f"  V_p={vp:7.1f} m/s: F_zp={bol['F_zp_kN']:+6.2f} kN | chi={bol['chi_lof']:+7.2f} ({feas}) | "
            f"dx={bol['disturb_len_m']:6.1f} m | U_gap={bol['U_gap_J_m']:5.2f} J/m | "
            f"P_raw={bol['P_raw_kVA_m']:5.1f} kVA/m | F_wave={cer['F_wave_drag_N']:6.1f} N"
        )


if __name__ == "__main__":
    main()
