#!/usr/bin/env python3
"""Shell ovalization, Timoshenko aliases, and periodic expansion-joint checks."""

from __future__ import annotations

from dataclasses import dataclass
import math
import os

if __name__ == "__main__":
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np
from scipy.linalg import eigvals, expm
from scipy.optimize import brentq

from finite_array_sim import d14_alias_rate, d14_constants


@dataclass(frozen=True)
class RotorGeometry:
    outer_radius: float = 0.025
    wall: float = 0.0024
    density: float = 7_800.0
    modulus: float = 200.0e9
    poisson: float = 0.29

    @property
    def inner_radius(self):
        return self.outer_radius - self.wall

    @property
    def mean_radius(self):
        return self.outer_radius - self.wall / 2

    @property
    def area(self):
        return math.pi * (self.outer_radius**2 - self.inner_radius**2)

    @property
    def second_moment(self):
        return math.pi * (self.outer_radius**4 - self.inner_radius**4) / 4

    @property
    def line_mass(self):
        return self.density * self.area

    @property
    def bending_stiffness(self):
        return self.modulus * self.second_moment

    @property
    def shear_modulus(self):
        return self.modulus / (2 * (1 + self.poisson))

    @property
    def shear_factor(self):
        return 2 * (1 + self.poisson) / (4 + 3 * self.poisson)

    @property
    def shear_stiffness(self):
        return self.shear_factor * self.shear_modulus * self.area

    @property
    def rotary_inertia(self):
        return self.density * self.second_moment

    @property
    def shell_bending_stiffness(self):
        return self.modulus * self.wall**3 / (12 * (1 - self.poisson**2))

    @property
    def shell_line_mass(self):
        return self.density * self.wall


ROTOR = RotorGeometry()


def pressure_harmonic(force, theta_p, n=2, centres=(0.0,), shares=None):
    """Magnitude of the inward-pressure cosine coefficient for finite arcs."""
    if shares is None:
        shares = np.full(len(centres), 1.0 / len(centres))
    shares = np.asarray(shares, dtype=float)
    assert np.isclose(np.sum(shares), 1.0) and len(shares) == len(centres)
    window = 1.0 if theta_p == 0 else np.sinc(n * theta_p / np.pi)
    return sum(
        share * force / (math.pi * ROTOR.mean_radius) * math.cos(n * centre) * window
        for share, centre in zip(shares, centres)
    )


def ovalization(force, theta_p=0.0, centres=(0.0,), shares=None):
    """Positive result is inward lobar squeeze at theta=0 and theta=pi."""
    p_n = pressure_harmonic(force, theta_p, 2, centres, shares)
    return p_n * ROTOR.mean_radius**4 / (9 * ROTOR.shell_bending_stiffness)


def gap_sensor_readings(centre, squeeze, nominal_gap=0.001):
    top = nominal_gap - centre - squeeze
    bottom = nominal_gap + centre - squeeze
    recovered_centre = (bottom - top) / 2
    recovered_squeeze = nominal_gap - (top + bottom) / 2
    return top, bottom, recovered_centre, recovered_squeeze


def lobar_material_frequency(k=0.0):
    ring_term = 3 / ROTOR.mean_radius**2
    speed_factor = math.sqrt(
        ROTOR.shell_bending_stiffness / (ROTOR.shell_line_mass * (1 + 1 / 4))
    )
    return speed_factor * (k * k + ring_term)


def lobar_doppler_roots(frequency):
    """All nonnegative material wavenumbers at a positive laboratory frequency."""
    target = 2 * math.pi * frequency
    velocity = 14_000.0
    roots = []
    for sign in (-1.0, 1.0):
        def residual(k):
            return velocity * k + sign * lobar_material_frequency(k) - target

        grid = np.linspace(0.0, max(200.0, target / velocity * 3), 2001)
        values = np.array([residual(k) for k in grid])
        for j in np.flatnonzero(values[:-1] * values[1:] < 0):
            root = brentq(residual, grid[j], grid[j + 1])
            if not roots or min(abs(root - old) for old in roots) > 1e-7:
                roots.append(root)
    return sorted(roots)


def timoshenko_material_frequencies(k, geometry=ROTOR):
    """The two positive material-frame frequencies of the exact 2-DOF operator."""
    m = geometry.line_mass
    c = geometry.shear_stiffness
    b = geometry.bending_stiffness
    rotary = geometry.rotary_inertia
    # Solve the quadratic in Omega^2 directly, retaining both flexural branches.
    aa = m * rotary
    bb = -(m * (b * k**2 + c) + rotary * c * k**2)
    cc = c * b * k**4
    roots = np.roots([aa, bb, cc])
    frequencies = np.sqrt(np.maximum(roots.real, 0.0))
    assert max(abs(roots.imag)) < 1e-7
    return np.sort(frequencies)


def phase_speed_ratio(k):
    eb = math.sqrt(ROTOR.bending_stiffness / ROTOR.line_mass) * k
    timo = timoshenko_material_frequencies(k)[0] / k
    return timo / eb, timo, eb


@dataclass(frozen=True)
class AntiAliasControl:
    position_factor: float = 1.7
    damping_factor: float = 1.4
    current_bandwidth: float = 30_000.0
    predictor: tuple[float, ...] = (0.625, 0.375)
    difference_scale: float = 1.0

    def predict(self, upstream):
        return sum(weight * upstream**j for j, weight in enumerate(self.predictor))


def aperture_values(harmonics, d, aperture):
    x = harmonics * d / (2 * np.pi)
    if aperture == "box":
        return np.sinc(x)
    if aperture == "tri":
        return np.sinc(x) ** 2
    if aperture == "raised_cosine":
        return np.sinc(2 * x) + 0.5 * (np.sinc(2 * x - 1) + np.sinc(2 * x + 1))
    raise ValueError(aperture)


def mechanical_block(k, slope, rotor, relaxation=0.0, bending_scale=1.0):
    """Material-coordinate Euler-Bernoulli or four-state Timoshenko block."""
    p, _, _ = d14_constants()
    if rotor == "eb":
        bend = bending_scale * p.B_r * k**4 / p.m_r
        block = np.array(
            [[0.0, 1.0], [slope * p.h_gap / p.m_r - bend, -relaxation * bend]],
            dtype=complex,
        )
        return block, 1.0 / p.m_r, np.array([1e-6, 0.01])
    if rotor != "timoshenko":
        raise ValueError(rotor)
    assert relaxation == 0.0 and bending_scale == 1.0
    m = ROTOR.line_mass
    c = ROTOR.shear_stiffness
    block = np.array(
        [
            [0.0, 1.0, 0.0, 0.0],
            [(slope * p.h_gap - c * k**2) / m, 0.0, 1j * c * k / m, 0.0],
            [0.0, 0.0, 0.0, 1.0],
            [-1j * c * k / ROTOR.rotary_inertia, 0.0,
             -(ROTOR.bending_stiffness * k**2 + c) / ROTOR.rotary_inertia, 0.0],
        ],
        dtype=complex,
    )
    return block, 1.0 / m, np.array([1e-6, 0.01, 1e-4, 1.0])


_ALIAS_PLANT_CACHE = {}


def alias_plant(
    k, slope, rotor="eb", aperture="tri", sidebands=2,
    gap_scale=1.0, inductance_scale=1.0, bending_scale=1.0,
):
    """Cached exact ZOH plant; the queued voltage row is applied separately."""
    key = (float(k), float(slope), rotor, aperture, sidebands,
           float(gap_scale), float(inductance_scale), float(bending_scale))
    if key in _ALIAS_PLANT_CACHE:
        return _ALIAS_PLANT_CACHE[key]
    p, d, dt = d14_constants()
    velocity = p.velocities[0]
    inductance = p.L_cell * inductance_scale
    harmonics = k + 2 * np.pi * np.arange(-sidebands, sidebands + 1) / d
    aperture_value = aperture_values(harmonics, d, aperture)
    per_mode = 4 if rotor == "timoshenko" else 2
    mechanical_size = per_mode * len(harmonics)
    size = mechanical_size + 2
    generator = np.zeros((size, size), complex)
    units = np.ones(size)
    for j, wave in enumerate(harmonics):
        offset = per_mode * j
        block, force_mass, mode_units = mechanical_block(
            wave, slope * gap_scale, rotor, bending_scale=bending_scale
        )
        generator[offset : offset + per_mode, offset : offset + per_mode] = block
        for component in range(per_mode):
            generator[offset + component, offset + component] += -1j * velocity * wave
        generator[offset + 1, mechanical_size] = p.b_cur * aperture_value[j] * force_mass
        generator[mechanical_size] -= (
            2 * d * p.b_cur / inductance * aperture_value[j] * generator[offset]
        )
        units[offset : offset + per_mode] = mode_units
    generator[mechanical_size, mechanical_size] = -p.R_cell / inductance
    generator[mechanical_size, -1] = 2 / inductance
    scaled = generator * units[None, :] / units[:, None]
    transition = expm(dt * scaled)
    result = (transition, units, harmonics, aperture_value)
    _ALIAS_PLANT_CACHE[key] = result
    return result


def apply_d14_packet(k, plant_data, control, rotor):
    p, d, dt = d14_constants()
    plant, units, _, aperture_value = plant_data
    transition = plant.copy()
    upstream = np.exp(-1j * k * d)
    predictor = control.predict(upstream)
    difference = control.difference_scale * (upstream - 1) / (4 * dt)
    inductance = p.L_cell / 2
    resistance = p.R_cell / 2
    mass = ROTOR.line_mass if rotor == "timoshenko" else p.m_r
    position_gain = -control.position_factor * p.h_gap / p.b_cur
    velocity_gain = -control.damping_factor * math.sqrt(p.h_gap * mass) / p.b_cur
    current_gain = inductance * control.current_bandwidth
    flux_gain = d * p.b_cur + inductance * position_gain
    qr = (resistance + current_gain) * position_gain * predictor + flux_gain * difference
    qw = ((resistance + current_gain) * velocity_gain + flux_gain) * predictor
    qw += inductance * velocity_gain * difference
    voltage_row = np.zeros(len(units), complex)
    per_mode = 4 if rotor == "timoshenko" else 2
    mechanical_size = len(units) - 2
    for j in range(len(aperture_value)):
        offset = per_mode * j
        voltage_row[offset : offset + 2] = qr * aperture_value[j], qw * aperture_value[j]
    voltage_row[mechanical_size] = -current_gain
    transition[-1] = units * voltage_row
    return transition


def anti_alias_rate(
    k, slope, rotor="eb", aperture="tri", sidebands=2,
    control=AntiAliasControl(), return_transition=False,
):
    """Exact ZOH spectral radius growth rate for one interleaved D14 winding."""
    dt = d14_constants()[2]
    plant_data = alias_plant(k, slope, rotor, aperture, sidebands)
    transition = apply_d14_packet(k, plant_data, control, rotor)
    if return_transition:
        return transition, plant_data[1], plant_data[2], plant_data[3]
    return np.log(max(abs(eigvals(transition)))) / dt


JOINT_LENGTH = 2.0
ROTOR_SPEED = 14_000.0
JOINT_PERIOD = JOINT_LENGTH / ROTOR_SPEED
BEST_LOCAL_CONTROL = AntiAliasControl(
    position_factor=1.12466952,
    damping_factor=0.0608243102,
    current_bandwidth=math.exp(11.3084894),
    predictor=(1 - 0.000752712838 - 0.346634884, 0.000752712838, 0.346634884),
    difference_scale=0.280401169,
)


def joint_floquet_d14(
    k, epsilon, gamma, coil_aperture=0.05, sidebands=0, control=AntiAliasControl()
):
    """Monodromy of the piecewise-constant-in-each-ZOH-tick D14 joint model."""
    _, d, dt = d14_constants()
    steps = round(JOINT_PERIOD / dt)
    assert math.isclose(steps * dt, JOINT_PERIOD)
    chi = np.sinc(coil_aperture / JOINT_LENGTH)
    monodromy = np.eye(2 * (2 * sidebands + 1) + 2, dtype=complex)
    for tick in range(steps):
        time = (tick + 0.5) * dt
        gap_scale = 1 + epsilon * chi * math.cos(2 * math.pi * time / JOINT_PERIOD)
        assert gap_scale > 0
        plant = alias_plant(
            k, 1.0, "eb", "box", sidebands,
            gap_scale=gap_scale,
            inductance_scale=1 / gap_scale,
            bending_scale=1 / (1 + gamma),
        )
        monodromy = apply_d14_packet(k, plant, control, "eb") @ monodromy
    return eigvals(monodromy)


def cruise_tick(k, spacing, gap_scale, gamma):
    from dataclasses import replace
    from finite_array_sim import bulk_matrices, suspension

    cfg = replace(suspension(False, True), spacing=spacing)
    plant = replace(
        cfg.plant,
        f_0=cfg.plant.f_0 * gap_scale,
        h_gap=cfg.plant.h_gap * gap_scale,
        L_cell=cfg.plant.L_cell / gap_scale,
        B_r=cfg.plant.B_r / (1 + gamma),
    )
    cfg = replace(cfg, plant=plant)
    return bulk_matrices(cfg, np.array([k]))[0]


def joint_floquet_cruise(k, epsilon, gamma, spacing=0.5):
    """Exact monodromy of the existing local Cruise advance law at one Bloch k."""
    steps = round(JOINT_PERIOD / (spacing / ROTOR_SPEED))
    assert math.isclose(steps * spacing / ROTOR_SPEED, JOINT_PERIOD)
    chi = np.sinc(spacing / JOINT_LENGTH)
    size = 9
    monodromy = np.eye(size, dtype=complex)
    for tick in range(steps):
        time = (tick + 0.5) * JOINT_PERIOD / steps
        gap_scale = 1 + epsilon * chi * math.cos(2 * math.pi * time / JOINT_PERIOD)
        assert gap_scale > 0
        monodromy = cruise_tick(k, spacing, gap_scale, gamma) @ monodromy
    return eigvals(monodromy)


def floquet_margin(multipliers):
    return np.log(max(abs(multipliers))) / JOINT_PERIOD


def joint_epsilon_margin(model, k_values, gamma, upper=0.9):
    """First epsilon at which any requested Bloch harmonic crosses the unit circle."""
    def worst(epsilon):
        return max(floquet_margin(model(k, epsilon, gamma)) for k in k_values)

    if worst(0.0) >= -1e-8:
        return 0.0, worst(0.0)
    if worst(upper) < 0:
        return math.inf, worst(upper)
    low, high = 0.0, upper
    for _ in range(36):
        middle = (low + high) / 2
        if worst(middle) < 0:
            low = middle
        else:
            high = middle
    return high, worst(high)


def hinge_transfer(frequency, gamma, length=2.0, bending=None, line_mass=None):
    """Exact dimensionless transfer across one EB segment and one slope hinge."""
    bending = ROTOR.bending_stiffness if bending is None else bending
    line_mass = ROTOR.line_mass if line_mass is None else line_mass
    q4 = line_mass * frequency**2 * length**4 / bending
    q = q4**0.25
    derivative = np.array(
        [[0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0],
         [0.0, 0.0, 0.0, 1.0], [q**4, 0.0, 0.0, 0.0]]
    )
    hinge = np.eye(4)
    hinge[1, 2] = gamma
    return hinge @ expm(derivative)


def hinge_stopbands(gamma, q_max=2 * np.pi, samples=4097, length=2.0):
    """Intervals in q^4=m Omega^2 L^4/B with no unit-modulus Bloch wave."""
    q = np.linspace(0.0, q_max, samples)
    propagating = np.empty(samples, dtype=bool)
    for j, value in enumerate(q):
        frequency = math.sqrt(ROTOR.bending_stiffness / ROTOR.line_mass) * value**2 / length**2
        multipliers = eigvals(hinge_transfer(frequency, gamma, length))
        propagating[j] = np.min(abs(abs(multipliers) - 1)) < 2e-7
    intervals = []
    blocked = ~propagating
    starts = np.flatnonzero(blocked & ~np.r_[False, blocked[:-1]])
    ends = np.flatnonzero(blocked & ~np.r_[blocked[1:], False])
    for start, end in zip(starts, ends):
        intervals.append((q[start], q[end]))
    return intervals


def verify_shell_and_timoshenko():
    assert math.isclose(ROTOR.mean_radius, 0.0238)
    assert math.isclose(ROTOR.shear_factor, 0.530, abs_tol=3e-4)
    omega_squared = 36 * ROTOR.shell_bending_stiffness / (
        5 * ROTOR.shell_line_mass * ROTOR.mean_radius**4
    )
    assert math.isclose(lobar_material_frequency() ** 2, omega_squared, rel_tol=2e-15)
    # The n=0 balance supplies the centrifugal reaction; the centred arc has n=1=0.
    theta = np.linspace(-math.pi / 3, math.pi / 3, 200_001)
    theta_p = math.pi / 3
    pressure = 42_000 / (2 * ROTOR.mean_radius * theta_p)
    direct_p2 = np.trapezoid(pressure * np.cos(2 * theta), theta) / math.pi
    assert math.isclose(direct_p2, pressure_harmonic(42_000, theta_p), rel_tol=5e-11)
    centrifugal_acceleration = 42_000 / (
        2 * math.pi * ROTOR.mean_radius * ROTOR.shell_line_mass
    )
    assert centrifugal_acceleration > 0
    assert math.isclose(
        ovalization(42_000, 0.0), 79.60738601947769e-6, rel_tol=1e-12
    )
    assert math.isclose(
        ovalization(98_000, 0.0), 185.75056737878126e-6, rel_tol=1e-12
    )
    # Splitting the same total load equally over opposed arcs preserves p2.
    assert math.isclose(
        ovalization(42_000, 0.0, (0.0, math.pi)), ovalization(42_000, 0.0)
    )
    # Four equal inward quadrupole arcs cancel at n=2.
    assert abs(ovalization(42_000, 0.0, np.arange(4) * math.pi / 2)) < 1e-20
    top, bottom, centre, squeeze = gap_sensor_readings(37e-6, 79.60738601947769e-6)
    assert math.isclose(centre, 37e-6) and math.isclose(squeeze, 79.60738601947769e-6)
    assert math.isclose(top, 0.001 - 37e-6 - 79.60738601947769e-6)
    assert math.isclose(bottom, 0.001 + 37e-6 - 79.60738601947769e-6)
    shear_speed = math.sqrt(ROTOR.shear_stiffness / ROTOR.line_mass)
    for k in (math.pi / 0.10, math.pi / 0.05, 5 * math.pi / 0.05):
        ratio, timo, eb = phase_speed_ratio(k)
        assert 0 < ratio < 1 and timo < shear_speed
        assert math.isclose(timo * k, timoshenko_material_frequencies(k)[0])
    assert phase_speed_ratio(5 * math.pi / 0.05)[2] > 10 * shear_speed
    for target in (7_000.0, 140_000.0):
        roots = lobar_doppler_roots(target)
        assert len(roots) == 2
        for k in roots:
            shifts = (14_000 * k - lobar_material_frequency(k), 14_000 * k + lobar_material_frequency(k))
            assert min(abs(shift / (2 * math.pi) - target) for shift in shifts) < 1e-7
    print(
        f"Shell: A={ROTOR.area:.9e} m^2, I={ROTOR.second_moment:.9e} m^4, "
        f"m={ROTOR.line_mass:.6f} kg/m, EI={ROTOR.bending_stiffness:.3f} N m^2"
    )
    print(
        f"n=2: f={lobar_material_frequency() / (2 * math.pi):.6f} Hz; "
        f"point D14/D6={1e6 * ovalization(42_000):.6f}/{1e6 * ovalization(98_000):.6f} um; "
        f"pi/3={1e6 * ovalization(42_000, math.pi / 3):.6f}/{1e6 * ovalization(98_000, math.pi / 3):.6f} um"
    )
    for k in (math.pi / 0.10, math.pi / 0.05, 5 * math.pi / 0.05):
        ratio, timo, eb = phase_speed_ratio(k)
        print(f"Timoshenko k={k:.6f}: cT/cEB={ratio:.9f}, cT={timo:.6f}, cEB={eb:.6f} m/s")
    print(f"Shear speed={shear_speed:.6f} m/s; centrifugal balance a0={centrifugal_acceleration:.6f} m/s^2")
    print(f"7 kHz Doppler roots k={lobar_doppler_roots(7_000)} 1/m")
    print(f"140 kHz Doppler roots k={lobar_doppler_roots(140_000)} 1/m")


def verify_aliasing():
    _, d, dt = d14_constants()
    assert np.allclose(
        aperture_values(2 * np.pi * np.arange(-2, 3) / d, d, "tri"),
        [0.0, 0.0, 1.0, 0.0, 0.0], atol=2e-33,
    )
    witness = d14_alias_rate(28.47, 1.0, 0.0, 2)
    assert 1120 < witness < 1121
    assert math.isclose(
        anti_alias_rate(28.47, 1.0, "eb", "box"), witness, rel_tol=1e-10
    )
    k_grid = np.linspace(0, np.pi / d, 257)
    original = {}
    for rotor in ("eb", "timoshenko"):
        for aperture in ("box", "tri"):
            rates = [anti_alias_rate(k, 1.0, rotor, aperture) for k in k_grid]
            original[rotor, aperture] = max(rates)
            assert original[rotor, aperture] > 0
            print(f"Lossless original five-harmonic {rotor}/{aperture}: {max(rates):+.9f}/s")
    # At k=0 the four nonzero aliases are exactly disconnected and neutral.
    for rotor in ("eb", "timoshenko"):
        M, _, _, _ = anti_alias_rate(
            0.0, 1.0, rotor, control=BEST_LOCAL_CONTROL, return_transition=True
        )
        per_mode = 4 if rotor == "timoshenko" else 2
        centre = 2 * per_mode
        current = len(M) - 2
        # Timoshenko's k=0 rotation/shear oscillation is also transversally unforced.
        coupled = [centre, centre + 1, current, current + 1]
        free = [j for j in range(current) if j not in coupled]
        free_radius = max(abs(eigvals(M[np.ix_(free, free)])))
        coupled_rate = np.log(max(abs(eigvals(M[np.ix_(coupled, coupled)])))) / dt
        assert abs(free_radius - 1) < 2e-12 and coupled_rate < 0
        print(f"k=0 {rotor}: free alias radius={free_radius:.15f}, coupled rate={coupled_rate:+.9f}/s")
    worst = {}
    for rotor in ("eb", "timoshenko"):
        for slope in (0.9, 1.0, 1.1):
            rates = np.array([
                anti_alias_rate(k, slope, rotor, control=BEST_LOCAL_CONTROL)
                for k in k_grid[1:]
            ])
            worst[rotor, slope] = max(rates)
            assert 0 < max(rates) < 0.16
            print(f"Retuned tri lossless {rotor} slope={slope:.1f}: {max(rates):+.9f}/s")
    assert max(worst.values()) > 0, "A future valid controller should replace this open-failure assertion"
    print(f"Original box lossless witness={witness:+.9f}/s; strict full-state decay is not achieved")


def verify_joints():
    for gamma in (0.0, 0.5, 2.0):
        transfer = hinge_transfer(1000.0, gamma)
        assert math.isclose(np.linalg.det(transfer), 1.0, rel_tol=2e-12, abs_tol=5e-10)
        if gamma == 0:
            assert np.min(abs(abs(eigvals(transfer)) - 1)) < 1e-12
    bands = hinge_stopbands(0.5, samples=1025)
    assert bands and 2.6 < bands[0][0] < 2.7 and 3.1 < bands[0][1] < 3.16
    print(f"Hinge gamma=0.5 first stopband q={bands[0]} (q^4=m Omega^2 Lj^4/B)")
    k_d14 = np.linspace(1e-3, np.pi / 0.05, 65)
    for gamma in (0.0, 0.5, 2.0):
        for epsilon in (0.0, 0.5, 0.95):
            for aperture in (0.05, 0.10):
                rates = np.array([
                    floquet_margin(joint_floquet_d14(k, epsilon, gamma, aperture))
                    for k in k_d14
                ])
                assert max(rates) < 0
                print(
                    f"D14 Floquet aperture={aperture:.2f} eps={epsilon:.2f} gamma={gamma:.1f}: "
                    f"max rate={max(rates):+.9f}/s at k={k_d14[rates.argmax()]:.6f}"
                )
    stable_cruise_k = (0.1, 0.5, 1.0, 1.5)
    for spacing in (0.5, 2.0):
        for gamma in (0.0, 0.5, 2.0):
            rates = [
                max(floquet_margin(joint_floquet_cruise(k, 0.95, gamma, spacing)) for k in stable_cruise_k)
            ]
            assert rates[0] < 0
            print(f"Cruise Floquet stable-k subset a={spacing:.1f} gamma={gamma:.1f}: {rates[0]:+.9f}/s")
    baseline_cruise = floquet_margin(joint_floquet_cruise(0.001, 0.0, 0.0, 0.5))
    assert baseline_cruise > 1.1
    assert np.allclose(
        joint_floquet_cruise(1.0, 0.0, 0.5, 2.0),
        joint_floquet_cruise(1.0, 0.95, 0.5, 2.0), rtol=2e-12, atol=2e-12,
    )
    print(f"Cruise pre-existing long-wave rate at k=0.001: {baseline_cruise:+.9f}/s")
    print("7 kHz aperture fundamental: Cruise a=2 m has exactly zero modulation; D14 margins exceed eps=0.95")


def main():
    verify_shell_and_timoshenko()
    verify_aliasing()
    verify_joints()


if __name__ == "__main__":
    main()
