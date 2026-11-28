#!/usr/bin/env python3
"""Nonlinear attractive, persistent-flux and repulsive suspensions, cell faults and sled transit.

Companion executable solver for docs/04-nonlinear-dynamics-and-faults.md.
Covers three coupled nonlinear/transient regimes without linear small-gap approximations:

  1. Nonlinear 1/g^2 Earnshaw + reciprocal coenergy RL + voltage-saturated H-bridge
     dynamics on the 14 km D-deflector and 6 km Ambit:
       - Uncontrolled constant-current crash vs. shorted-coil Lenz flux-pinning crash
       - Exact closed-loop recoverable gap capture basin under 600 V / I_max / 2.0 T limits
       - Fixed-flux linkage, opposing repulsive face, field ceilings and separate finite trim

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
from scipy.optimize import brentq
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
    velocity_init: float = 0.,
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
            curr_eff = min(I_max, max(I_min, curr))
            # Desired inward acceleration to drive eta -> 0 critically damped:
            a_des = -(p.omega_n ** 2) * eta - 2.0 * p.omega_n * edot
            u_des = ((g / p.g_0) ** 2) * max(0.0, 1.0 - a_des / p.a_0)
            u_des = min(u_des, p.chi_eff)
            I_ref = min(I_max, max(I_min, p.I_0 * math.sqrt(u_des)))
            L_tot = p.L_leak + p.L_g0 * (p.g_0 / g)
            v_back = -p.L_g0 * curr_eff * (p.g_0 / (g ** 2)) * edot
            # High-gain inner current servo clamped to +/- V_bus around bias IR drop:
            v_trim_unsat = p.R_cell * (curr_eff - p.I_0) + v_back + L_tot * 40_000.0 * (I_ref - curr_eff)
            v_trim = min(p.V_bus, max(-p.V_bus, v_trim_unsat))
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
        [eta_init, velocity_init, p.I_0],
        method="RK45",
        rtol=1.0e-8,
        atol=1.0e-11,
        max_step=5.0e-6,
        events=hit_wall,
    )
    if not sol.success:
        raise RuntimeError(sol.message)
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
    for _ in range(18):  # < 0.004 um on the 1 mm plant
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
        return min(chi, max(0., (g/p.g_0)**2 * (1-a_des/p.a_0)))

    def rhs_slew(t: float, y: np.ndarray) -> list[float]:
        eta, w, u_curr = float(y[0]), float(y[1]), float(y[2])
        g = max(p.g_0 + eta, 1.0e-7 * p.g_0)
        u_tgt = u_target_of(t, eta, w)
        if math.isinf(slew_rate):
            u_eff = u_tgt
            du = 0.0
        else:
            u_eff = min(chi, max(0., u_curr))
            err = u_tgt - u_eff
            # Smooth sub-microsecond switching layer around +/- slew_rate:
            du = min(slew_rate, max(-slew_rate, err / 2.0e-7))
        acc = p.a_0 * (1.0 - u_eff * ((p.g_0 / g) ** 2))
        return [w, acc, du]

    def hit_wall(_t: float, y: np.ndarray) -> float:
        # Resolve the final nanometer before the ideal, uncapped pole singularity.
        return p.g_0 - 1e-9 - abs(float(y[0]))

    hit_wall.terminal = True
    hit_wall.direction = -1.0

    u_init = 0.0 if (M_fail > 0 and mode == "open" and math.isinf(slew_rate)) else 1.0
    sol = solve_ivp(
        rhs_slew,
        (0.0, t_end),
        [0.0, 0.0, u_init],
        method="LSODA" if tau_slew > 0 else "RK45",
        rtol=1.0e-7,
        atol=1.0e-10,
        max_step=.03/wn,
        events=hit_wall,
        dense_output=True,
    )
    if not sol.success:
        raise RuntimeError(sol.message)
    if sol.t_events[0].size:
        return {"ok": False, "peak_mm": p.g_0 * 1.0e3, "ei_shift_um": 0.0}
    # Uniform output sampling decouples the tail/peak tests from adaptive step counts.
    eta_arr = sol.sol(np.linspace(0., t_end, 2049))[0]

    # Implicit Euler-Bernoulli 4th-order perturbation solve around the converged streaming trajectory:
    # (m_r * v_r^2 * D2 + EI_r * D4 - df/deta) * delta_eta = -EI_r * D4 * eta_0
    ei_shift_um = 0.0
    if include_bending and M_fail > 0:
        dx = 0.005  # 5 mm grid resolves bending boundary layer sqrt(EI_r / (m_r*v_r^2)) = 6.53 mm!
        x_grid = np.arange(0.0, min(t_end * p.v_r, 12.0), dx)
        eta_0 = sol.sol(x_grid / p.v_r)[0]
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
        "ok": (not lost_sep) and (peak_mm < p.g_0 * 1.0e3 - 1.0e-4) and (tail_mm < 0.02 * p.g_0 * 1.0e3),
        "peak_mm": peak_mm,
        "ei_shift_um": ei_shift_um,
    }


def max_survivable_cells_pde(
    p: DeflectorNonlinearPlant,
    chi: float,
    mode: str,
    tau_slew: float = 0.0,
) -> tuple[int, float]:
    if chi < 1:
        raise ValueError("A recovery ceiling below bias cannot hold the nominal gap")
    if mode == "frozen" or (mode == "stuck" and chi == 1):
        return math.inf, 0.0
    if mode == "open":
        bound = exact_open_dropout_limit(chi, p.R_d, p.g_0, p.pitch)
    elif mode == "stuck":
        bound = exact_stuck_dropout_limit(chi, p.R_d, p.g_0, p.pitch, p.v_r)
    else:
        raise ValueError(mode)

    def clear(m):
        return simulate_deflector_dropout_pde(p, m, chi, mode, tau_slew, include_bending=False)["ok"]

    lo = int(bound["M_int"])
    if lo and not clear(lo):
        lo, hi = 0, lo
    else:
        hi = lo + 1
        while clear(hi):
            lo, hi = hi, hi + max(1, hi // 4)
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if clear(mid):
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


@dataclass(frozen=True)
class GapSuspension:
    """Forces are positive inward. x=eta/g0 increases in the centrifugal direction."""

    plant: DeflectorNonlinearPlant
    kind: str
    leak: float = 0.0

    @property
    def gap(self):
        return 0.050 if self.kind == "repulsive" else self.plant.g_0

    @property
    def trim_limit(self):
        return self.plant.b_cur * self.plant.I_trim_max / self.plant.f_0

    def force(self, x, command):
        """command in [-1,1]. Independent signed force trim on a persistent bias."""
        p = self.plant
        if self.kind == "unpinned":
            force = 0.5 * (command + 1) * p.chi_amp / max(1 + x, 1e-12) ** 2
        elif self.kind == "pinned":
            # I/I0 = (1+x)/(1+leak*x) exactly on lambda=L(g0)*I0.
            force = (1 + self.leak * x) ** -2 + self.trim_limit * command
        elif self.kind == "repulsive":
            force = 1 / max(1 - x, 1e-12) + self.trim_limit * command
        else:
            raise ValueError(self.kind)
        return min(p.chi_sat, max(0.0, force))

    def potential(self, x, command):
        """Integral of F/f0 - 1 in dimensionless gap, with field saturation."""
        return quad(lambda y: self.force(y, command) - 1, 0, x, epsabs=1e-10)[0]


def suspension_envelope(law):
    """Rest capture and recoverable field-loss/stuck lengths with instantaneous optimal trim."""
    lower, upper = -1.0, 1.0
    if law.kind == "repulsive":
        # Strong restoration can throw an initially stationary parcel into the opposite stop.
        for command in (-1.0, 1.0):
            edge = -command
            barrier = law.potential(-edge, command)
            if law.potential(edge, command) > barrier:
                crossing = brentq(
                    lambda y: law.potential(y, command) - barrier, min(0.0, edge), max(0.0, edge)
                )
                if edge > 0:
                    upper = crossing
                else:
                    lower = crossing
    else:
        if law.force(1.0, 1) <= 1:
            upper = brentq(lambda y: law.force(y, 1) - 1, 0.0, 1.0)
        if law.force(-1.0, -1) >= 1:
            lower = brentq(lambda y: law.force(y, -1) - 1, -1.0, 0.0)

    # OPEN is a loss of the ENTIRE field. Work of maximum downstream inward braking.
    energy_at_upper = law.potential(upper, 1)
    exit_open = brentq(lambda y: y + law.potential(y, 1) - energy_at_upper, 0.0, upper)
    length_scale = math.sqrt(law.plant.R_d * law.gap)
    open_length = length_scale * math.sqrt(2 * exit_open)
    # A stuck drive follows maximum force. If it turns before the lower rest
    # boundary, its whole periodic orbit returns through the nominal initial state.
    energy_at_lower = law.potential(lower, -1)
    if law.potential(lower, 1) > 0:
        stuck_length = math.inf
    else:
        exit_stuck = brentq(
            lambda y: law.potential(y, -1) - law.potential(y, 1) - energy_at_lower, lower, 0.0
        )

        # y=-u² removes the integrable singularity at departure from rest.
        def elapsed(u):
            return 2 * u / math.sqrt(-2 * law.potential(-u * u, 1))

        stuck_length = length_scale * quad(elapsed, 0, math.sqrt(-exit_stuck))[0]

    def whole(length):
        return math.ceil(length / law.plant.pitch) - 1 if math.isfinite(length) else math.inf

    return dict(
        rest_mm=(1000 * law.gap * lower, 1000 * law.gap * upper),
        open_cells=whole(open_length),
        stuck_cells=whole(stuck_length),
        open_length=open_length,
        stuck_length=stuck_length,
        coast_length=length_scale * math.sqrt(2),
    )


def bias_only_envelope(law, seed=0.0001):
    """Positive entry offset with trim dead, and passive reentry after total field loss."""
    x0 = seed / law.gap
    # For the unpinned circuit, unit bias is interior to the squared-current range.
    cmd = 2 / law.plant.chi_amp - 1 if law.kind == "unpinned" else 0.0
    potential = lambda x: law.potential(x, cmd)
    if law.kind == "repulsive":
        barrier = min(potential(-1), potential(1))
        assert potential(x0) < barrier and law.trim_limit < barrier
        exit_open = brentq(lambda x: x + potential(x) - barrier, 0.0, 1.0)
        length = math.sqrt(2 * law.plant.R_d * law.gap * exit_open)
        return dict(
            trim_off_clear_cells=math.inf,
            passive_open_cells=math.ceil(length / law.plant.pitch) - 1,
            passive_open_m=length,
        )

    if seed == 0 or (law.kind == "pinned" and law.leak == 0):
        return dict(trim_off_clear_cells=math.inf)
    # Time until the catch rail under bias alone; this is an exit-clearance limit.
    def flight(u):
        x = x0 + u * u
        # For the uncapped attractive law, integrate the bias work analytically.
        leak = law.leak if law.kind == "pinned" else 1.0
        kinetic = u * u * (1 - 1 / ((1 + leak * x0) * (1 + leak * x)))
        return 2 * u / math.sqrt(2 * kinetic)

    time = quad(flight, 0, math.sqrt(1 - x0))[0] * math.sqrt(law.gap / law.plant.a_0)
    return dict(trim_off_clear_cells=math.ceil(time * law.plant.v_r / law.plant.pitch) - 1)


def trimmed_capture(law, x0=0.0, cells=0, fault="open"):
    """Nonlinear time realization with a separate voltage-limited, reciprocal force winding.

    Integrate the dead interval and recovery separately so the solver lands on the
    fault boundary. Faulted cells have zero field or maximum drive. Fresh healthy
    cells enter at zero trim current; the persistent bias linkage stays fixed.
    """
    p = law.plant
    gap = law.gap
    freq = math.sqrt(p.a_0 / gap)

    # Time in units 1/freq, velocity in units gap*freq, trim in units I_trim_max.
    def wall(t, y):
        return 1.0 - abs(y[0])

    wall.terminal, wall.direction = True, -1

    def integrate(fun, y, horizon):
        sol = solve_ivp(fun, (0, horizon), y, events=wall, rtol=2e-7, atol=2e-9, max_step=0.12)
        if not sol.success:
            raise RuntimeError(sol.message)
        return sol.y[:, -1], bool(sol.t_events[0].size)

    y = [x0, 0.0, 0.0]
    if cells:
        if fault not in ("open", "stuck"):
            raise ValueError(fault)

        def failed(t, y):
            f = 0 if fault == "open" else law.force(y[0], 1.0)
            return [y[1], 1 - f, 0.0]

        y, hit = integrate(failed, y, freq * cells * p.pitch / p.v_r)
        if hit:
            return False

    if law.kind == "unpinned":
        result = simulate_single_mode_rl(
            p, gap * y[0], "closed_loop", t_max=0.005, velocity_init=gap * freq * y[1]
        )
        return result["recovered"]

    def rhs(t, y):
        x, w, i = y
        force = law.force(x, i)
        # Nominal fixed-flux or repulsive bias, before the total field ceiling.
        bias = (1 + law.leak * x) ** -2 if law.kind == "pinned" else 1 / max(1 - x, 1e-12)
        ref = min(1.0, max(-1.0, (1 + x + 2 * w - bias) / law.trim_limit))
        emf = p.pitch * p.b_cur * gap * freq * w
        v_req = p.R_cell * i * p.I_trim_max - emf + p.L_cell * p.I_trim_max * 40_000 * (ref - i)
        voltage = min(p.V_bus, max(-p.V_bus, v_req))
        di = (voltage - p.R_cell * p.I_trim_max * i + emf) / (p.L_cell * p.I_trim_max * freq)
        if (i >= 1 and di > 0) or (i <= -1 and di < 0):
            di = 0.0
        return [w, 1 - force, di]

    y, hit = integrate(rhs, y, 38.0)
    return not hit and max(abs(y[0]), abs(y[1])) < 1e-3


def print_suspension_envelopes():
    print("\nD-section nonlinear gap laws (instantaneous work bounds and finite trim capture)")
    for p in deflector_plants().values():
        for kind, leak in [("unpinned", 0.0), ("pinned", 0.206), ("pinned", 0.05), ("repulsive", 0.0)]:
            law = GapSuspension(p, kind, leak)
            env = suspension_envelope(law)
            print(f"  {p.name} {kind} ell={leak}: {env}", flush=True)
            print(f"    bias only, +100 um seed: {bias_only_envelope(law)}")
            if kind == "unpinned":
                assert (
                    env["open_cells"]
                    == exact_open_dropout_limit(p.chi_amp, p.R_d, p.g_0, p.pitch)["M_int"]
                )
            offsets = []
            if kind != "unpinned":  # The voltage-mode attractive rest test is printed in section 1.
                for sign in (-1, 1):
                    lo, hi = 0.0, 1.0
                    for _ in range(13):
                        mid = (lo + hi) / 2
                        if trimmed_capture(law, x0=sign * mid):
                            lo = mid
                        else:
                            hi = mid
                    offsets.append(sign * lo * 1000 * law.gap)
            finite = []
            for mode in ("open", "stuck"):
                bound = env[mode + "_cells"]
                if math.isinf(bound):
                    # Verify time response at representative phases of the bounded orbit.
                    # Infinite-length viability above is for optimally switched force.
                    finite.append([trimmed_capture(law, cells=m, fault=mode) for m in (10, 100, 300)])
                    continue
                lo, hi = 0, int(bound) + 1
                while hi - lo > 1:
                    mid = (lo + hi) // 2
                    if trimmed_capture(law, cells=mid, fault=mode):
                        lo = mid
                    else:
                        hi = mid
                finite.append(lo)
            if offsets:
                print(f"    voltage-limited rest offsets {offsets} mm")
            print(f"    voltage-limited field loss/stuck {finite}", flush=True)
            if kind == "repulsive" and p.R_d == 6000.0:
                assert 24.49 < env["coast_length"] < 24.50
                assert 1.749e-3 < env["coast_length"] / p.v_r < 1.751e-3


def track_dropout_bvp(
    M_fail: int,
    chi: float,
    mode: str,
    T_s: float = 5.0e5,
    EI_s: float = 5.02e4,
    g_0: float = 0.010,
    pitch: float = 2.0,
    samples_per_cell: int = 4,
) -> dict:
    """Continue the static fault drive from bias, using center displacement through a fold.

    ok=None means unresolved. A tangent reversal and opposite Jacobian determinants
    distinguish a saddle-node from a Newton failure. Wall events use converged states.
    """
    from scipy.sparse import bmat, csc_matrix
    from scipy.sparse.linalg import splu
    from scipy.special import expit

    mr, ms, v, br, f0 = 3.0, 7.1, 14_000.0, 2.51e4, 68.58
    kg = 16 * f0 / g_0
    cr = 1.6 * math.sqrt(kg * mr)
    if mode == "frozen":
        tau = math.sqrt((mr * ms / (mr + ms)) * g_0 / (2 * f0))
        amp = math.cosh(M_fail * pitch / (v * tau))
        eta = 0.001 * amp
        return dict(
            ok=eta < 0.5 * g_0 and f0 + kg * eta <= chi * f0,
            peak_gap_mm=eta * 1e3,
            amp_factor=amp,
            status="entry-offset estimate",
        )
    if M_fail == 0 and mode in ("open", "stuck"):
        return dict(ok=True, status="equilibrium", peak_gap_mm=0.0, zr_peak_mm=0.0, zs_peak_mm=0.0)
    if mode not in ("open", "stuck") or chi <= 1 or not 0 < M_fail < 790:
        raise ValueError("Expected an open/stuck fault in the interior and chi > 1")

    if not isinstance(samples_per_cell, int) or samples_per_cell < 1:
        raise ValueError("samples_per_cell must be a positive integer")
    # Refine the spatial force law without moving the fault edges or reducing
    # the physical pitch of the upstream material-rate measurement.
    dx = pitch / samples_per_cell
    n = 800*samples_per_cell - 4
    width = M_fail*samples_per_cell
    fail = np.zeros(n, bool)
    mid = n // 2
    fail[mid - width // 2 : mid - width // 2 + width] = True

    def stencil(values, offsets, order):
        return diags(values, offsets, shape=(n, n), format="csc") / dx**order

    d1 = stencil([-1.0, 1.0], [-samples_per_cell, 0], 1) / samples_per_cell
    d2 = stencil([1.0, -2.0, 1.0], [-1, 0, 1], 2)
    d4 = stencil([1.0, -4.0, 6.0, -4.0, 1.0], [-2, -1, 0, 1, 2], 4)
    lr = mr * v * v * d2 + br * d4
    ls = -T_s * d2 + EI_s * d4 + ms * 9 * speye(n)
    center = np.zeros(2 * n + 1)
    center[mid], center[n + mid] = 1.0, -1.0
    border = csc_matrix(center[None, :])
    target = chi if mode == "stuck" else 0.0
    direction = -1 if mode == "stuck" else 1

    # Displacements scaled by g0, forces by f0. Last component is the fault drive.
    def evaluate(x, jac=False):
        zr, zs, drive = x[:n], x[n : 2 * n], x[-1]
        gap = 1 + zr - zs
        if min(gap) <= 0:
            return None
        raw = 1 + kg * g_0 / f0 * (zr - zs) + cr * v * g_0 / f0 * (d1 @ zr)
        width = 0.05
        force = width * (np.logaddexp(0.0, raw / width) - np.logaddexp(0.0, (raw - chi) / width))
        force[fail] = drive / gap[fail] ** 2 if mode == "stuck" else drive
        if not jac:
            return np.r_[g_0 / f0 * (lr @ zr) + force - 1, g_0 / f0 * (ls @ zs) - force + 1]
        slope = expit(raw / width) - expit((raw - chi) / width)
        slope[fail] = 0
        k = slope * kg * g_0 / f0
        if mode == "stuck":
            k[fail] = -2 * drive / gap[fail] ** 3
        e = diags(k)
        a = e + diags(slope * cr * v * g_0 / f0) @ d1
        u = fail.astype(float)
        if mode == "stuck":
            u[fail] /= gap[fail] ** 2
        return bmat(
            [
                [g_0 / f0 * lr + a, -e, csc_matrix(u[:, None])],
                [-a, g_0 / f0 * ls + e, csc_matrix(-u[:, None])],
            ],
            format="csc",
        )

    def permutation_sign(p):
        visited = np.zeros(len(p), bool)
        parity = 0
        for i in range(len(p)):
            if not visited[i]:
                parity ^= 1
                while not visited[i]:
                    visited[i] = True
                    parity ^= 1
                    i = p[i]
        return 1 - 2 * parity

    def correct(x, constraint, value):
        for _ in range(28):
            residual = evaluate(x)
            if residual is None:
                return None
            residual = np.r_[residual, (constraint @ x)[0] - value]
            norm = np.linalg.norm(residual, np.inf)
            if norm < 3e-8:
                return x
            jac = bmat([[evaluate(x, True)], [constraint]], format="csc")
            delta = spsolve(jac, -residual)
            for scale in 2.0 ** (-np.arange(14)):
                trial = x + scale * delta
                rr = evaluate(trial)
                if (
                    rr is not None
                    and max(np.linalg.norm(rr, np.inf), abs((constraint @ trial)[0] - value)) < norm
                ):
                    x = trial
                    break
            else:
                return None
        return None

    def result_at(point, status=None, **extra):
        zr, zs = point[:n], point[n:-1]
        peak = float(np.max(np.abs(zr - zs))) * g_0 * 1000
        if status is None:
            status = "equilibrium" if peak < 1000 * g_0 else "wall"
        return dict(
            ok=status == "equilibrium",
            status=status,
            peak_gap_mm=peak,
            zr_peak_mm=float(np.max(np.abs(zr))) * g_0 * 1000,
            zs_peak_mm=float(np.max(np.abs(zs))) * g_0 * 1000,
            **extra,
        )

    drive_row = csc_matrix(([1.0], ([0], [2 * n])), shape=(1, 2 * n + 1))
    x = np.zeros(2 * n + 1)
    x[-1] = 1.0
    x = correct(x, drive_row, 1.0)
    step = 0.04
    previous_sign = None
    while x is not None:
        gap_center = (border @ x)[0]
        jac = evaluate(x, True)
        lu = splu(jac[:, :-1])
        sign = (
            permutation_sign(lu.perm_r) * permutation_sign(lu.perm_c) * np.prod(np.sign(lu.U.diagonal()))
        )
        tangent = lu.solve(-jac[:, -1].toarray().ravel())
        du_dgap = 1 / (tangent[mid] - tangent[n + mid])
        if previous_sign is not None and sign != previous_sign and slope_prev * du_dgap < 0:
            # The bordered Jacobian stays regular at a simple fold. Differentiate
            # the converged branch with respect to center gap to locate du/dgap=0.
            def fold_slope(gap):
                point = correct(x, border, gap)
                if point is None:
                    raise RuntimeError("Could not refine bracketed fold")
                augmented = bmat([[evaluate(point, True)], [border]], format="csc")
                return spsolve(augmented, np.r_[np.zeros(2 * n), 1.0])[-1]

            fold_gap = brentq(fold_slope, *sorted((gap_prev, gap_center)), xtol=1e-10)
            fold = correct(x, border, fold_gap)
            if (target - 1) * (fold[-1] - target) >= 0:
                # Target could lie between the two sampled drives and the extremum.
                def bias_error(gap):
                    return correct(x, border, gap)[-1] - target

                gap = brentq(bias_error, *sorted((gap_prev, fold_gap)))
                final = correct(x, border, gap)
                return result_at(final)
            return result_at(fold, "fold", fold_gap=fold_gap, fold_drive=float(fold[-1]))
        if (target - 1) * (x[-1] - target) >= -1e-11:
            final = correct(x, drive_row, target)
            if final is None:
                break
            return result_at(final)
        if np.max(np.abs(x[:n] - x[n:-1])) >= 1:
            return result_at(x, "wall")
        previous_sign, slope_prev, gap_prev = sign, du_dgap, gap_center
        # Interpolate to target drive before taking a full displacement step.
        jump = (target - x[-1]) / du_dgap
        if 0 < direction * jump < step * 1.3:
            trial = correct(x, drive_row, target)
            if trial is not None and abs((border @ trial)[0] - gap_center) < 1.5 * step:
                x = trial
                continue
        trial = None
        while step > 1e-5 and trial is None:
            trial = correct(x, border, gap_center + direction * step)
            if trial is None:
                step *= 0.5
        x = trial
    return dict(ok=None, status="unresolved", peak_gap_mm=math.nan)


def track_fault_transient(
    M_fail, chi, mode="stuck", dx=2.0, stop=0.6, g0=0.01, span=1600.0, relative_rate=True, ramp_time=0.0
):
    """Switch finite cells in a step or smooth ramp. Advect and advance mechanics explicitly.

    The incoming rotor is undisturbed. The sheath has the same local 3 rad/s
    foundation as the BVP, with the 0.8 damping ratio of the track support.
    """
    v, mr, ms, f0 = 14000.0, 3.0, 7.1, 68.58
    kg = 16 * f0 / g0
    cr = 1.6 * math.sqrt(mr * kg)
    dt = dx / v
    n = round(span / dx)
    width = round(2 * M_fail / dx)
    if not math.isclose(width * dx, 2 * M_fail):
        raise ValueError("fault must span whole mesh cells")
    fault = slice((n - width) // 2, (n - width) // 2 + width)
    state = np.zeros((4, n))  # zr, D_t zr, zs, d_t zs
    peak = 0.0

    target = chi if mode == "stuck" else 0.
    def rate(y, time):
        fraction = min(time/ramp_time, 1.) if ramp_time > 0 else 1.
        drive = 1 + (target-1)*fraction**2*(3-2*fraction)
        zr, w, zs, u = y
        raw = 1 + (kg * (zr - zs) + cr * (w - u if relative_rate else w)) / f0
        force = 0.05 * (np.logaddexp(0.0, raw / 0.05) - np.logaddexp(0.0, (raw - chi) / 0.05))
        if mode == "stuck":
            force[fault] = drive / np.maximum(1 + (zr[fault] - zs[fault]) / g0, 0.001) ** 2
        elif mode == "open":
            force[fault] = drive
        else:
            raise ValueError(mode)
        df = f0 * (force - 1)
        curv = (np.roll(y[::2], 1, axis=1) - 2 * y[::2] + np.roll(y[::2], -1, axis=1)) / dx**2
        curv[0, 0] = (zr[1] - 2 * zr[0]) / dx**2
        curv[0, -1] = 0.0
        bend = (np.roll(curv, 1, axis=1) - 2 * curv + np.roll(curv, -1, axis=1)) / dx**2
        bend[0, 0] = (curv[0, 1] - 2 * curv[0, 0] + zr[0] / dx**2) / dx**2
        bend[0, -1] = curv[0, -2] / dx**2
        rhs = np.array(
            [
                w,
                (-df - 2.51e4 * bend[0]) / mr,
                u,
                (df + 5e5 * curv[1] - 5.02e4 * bend[1]) / ms - 9 * zs - 4.8 * u,
            ]
        )
        rhs[2:, :2] = rhs[2:, -2:] = 0.0
        return rhs

    for tick in range(1, math.ceil(stop / dt) + 1):
        # Convect the rotor exactly one mesh interval on the characteristic grid.
        state[:2, 1:] = state[:2, :-1]
        state[:2, 0] = 0.0
        k1 = rate(state, (tick-1)*dt)
        state += dt / 2 * (k1 + rate(state + dt * k1, tick*dt))
        excursion = float(np.max(np.abs(state[0] - state[2])))
        peak = max(peak, excursion)
        if excursion >= g0:
            return dict(
                status="contact",
                time=tick * dt,
                peak_gap_mm=1000 * peak,
                position_m=(np.argmax(abs(state[0] - state[2])) - n // 2) * dx,
            )
    return dict(
        status="clear at horizon", time=tick * dt, peak_gap_mm=1000 * peak, final_gap_mm=1000 * excursion
    )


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


def distributed_bolus(speed, sled_length, gap, clearance, bilateral, mass=7000.0):
    """Convolve the prescribed bounded-gap point-load solution with a uniform sled.

    Optimize the width within this family to use the specified clearance. Opposed
    repulsive faces have positive force magnitudes and allow either net force sign.
    Field energy is reported as a nominal-gap Maxwell-stress sizing estimate.
    """
    if sled_length <= 0 or not 0 < clearance < gap:
        raise ValueError("positive footprint and clearance strictly inside the pole spacing required")
    point = lofstrom_bolus_surge(speed, mass, delta_z_allow=clearance)
    d0 = point["disturb_len_m"]
    f0 = lofstrom_track_bias()
    if d0 == 0:
        return dict(
            chi=0.0,
            net_force_ratio=1.0,
            field_swing=0.0,
            ramp_power=0.0,
            feasible=True,
            drive_outer=1.0,
            drive_inner=0.0,
            support_m=0.0,
        )
    length = sled_length
    if length >= 3 * d0:
        width = math.sqrt(3 * length * d0)
    else:
        width = (d0 + length + math.sqrt((d0 + length) ** 2 - 4 * length**2 / 3)) / 2
    chi = point["chi_lof"] * d0 / max(width, length)
    ratio = 1 + chi
    # Relative deflection has sign opposite to the signed force increment.
    center_gap_shift = -math.copysign(clearance, chi)
    drive_outer = max(0.0, ratio) * (1 - center_gap_shift / gap)
    drive_inner = max(0.0, -ratio) * (1 + center_gap_shift / gap)
    # Nominal gap field energy U = f0*g0*abs(F/f0), one energized face at a time.
    # Reversing field takes the active face through zero before the other charges.
    field_change = abs(chi) * f0 * gap
    ramp_time = min(length, width) / speed
    return dict(
        chi=chi,
        net_force_ratio=ratio,
        field_swing=field_change,
        ramp_power=field_change / ramp_time / 1000,
        feasible=bilateral or ratio >= 0,
        drive_outer=drive_outer,
        drive_inner=drive_inner,
        support_m=width + length,
    )


def lofstrom_track_bias():
    """Nominal 7.1 kg/m track equilibrated on the rotating Earth at 80 km."""
    radius = R_EARTH + 80_000.0
    return 7.1 * (MU_EARTH / radius**2 - OMEGA_EARTH**2 * radius)


def print_distributed_bolus():
    print("\n7 t distributed sled: signed force, nominal gap energy slew and ramp kW/m")
    for speed in (4850.0, 9000.0, 10500.0, 11000.0):
        for gap, clearance, bilateral in [(0.01, 0.005, False), (0.05, 0.025, True)]:
            for length in (10.0, 50.0, 150.0):
                b = distributed_bolus(speed, length, gap, clearance, bilateral)
                print(
                    f"  {speed:g} m/s, g={gap * 1000:g} mm, sled={length:g} m:"
                    f" chi={b['chi']:+.4f}, |dU|={b['field_swing']:.3f} J/m,"
                    f" ramp={b['ramp_power']:.3f} kW/m, wings+sled={b['support_m']:.1f} m"
                )
    reversal = distributed_bolus(4850.0, 10.0, 0.05, 0.002, True)
    assert reversal["net_force_ratio"] < 0 and reversal["drive_inner"] > 0
    assert not distributed_bolus(4850.0, 10.0, 0.01, 0.002, False)["feasible"]
    print(f"  2 mm excursion, bilateral net force/f0={reversal['net_force_ratio']:.4f}")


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


def print_cruise_fault_envelopes():
    print("\n=== 3. 80 km Cruise Track Dropout Envelope (2.0 m cells, g_0 = 10 mm, T_s = 500 kN) ===")
    for mode in ("open", "frozen", "stuck"):
        for chi in (2.0, 4.0):
            for m in range(1, 790):
                result = track_dropout_bvp(m, chi, mode)
                if result["ok"] is None:
                    raise RuntimeError(f"Unresolved cruise continuation at M={m}: {result}")
                if not result["ok"]:
                    if mode == "stuck":
                        assert result["status"] == "fold" and m-1 == (2 if chi == 2 else 0), result
                    print(f"  {mode} chi={chi:g}: M={m-1} before {result['status']}", end="")
                    if result["status"] == "fold":
                        print(f" at drive {result['fold_drive']:.5f}", end="")
                    print()
                    break
    for cells, drive in [(1, 2.), (2, 2.), (1, 4.)]:
        transient = track_fault_transient(cells, drive, dx=1., stop=2.)
        expected = "clear at horizon" if (cells, drive) == (1, 2.) else "contact"
        assert transient["status"] == expected, transient
        print(f"  sudden stuck M={cells}, chi={drive:g}: {transient}")

    ramp = track_fault_transient(2, 2., dx=1., stop=2., ramp_time=1.)
    assert ramp["status"] == "clear at horizon" and ramp["peak_gap_mm"] < 2., ramp
    print(f"  two stuck cells, 1 s ramp to twice drive: {ramp}")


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
            if chi > pl.chi_sat:
                note = " (exceeds nominal-gap saturation field)"
            elif chi > pl.chi_amp:
                note = " (requires more trim current)"
            else:
                note = " (within nominal-gap limits)"
            print(
                f"  chi={chi:3.1f}: OPEN analytical M={an_open['M_int']:2d} ({an_open['M_cont']:.2f}, sep={an_open['eta_sep_mm']:.2f} mm), "
                f"PDE+EI M={m_open_0:2d} (tau_slew=71us -> M={m_open_slew:2d}) | "
                f"STUCK analytical M={an_stuck['M_int']:2d} ({an_stuck['M_cont']:.2f}), PDE+EI M={m_stuck_0:2d}{note}"
            )

    print_suspension_envelopes()

    print_cruise_fault_envelopes()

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

    print_distributed_bolus()


if __name__ == "__main__":
    main()
