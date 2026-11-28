#!/usr/bin/env python3
"""Outside review of the wave-2 finite-array results (docs/07, finite_array_sim.py).

Each subcommand attacks one claim by a route the original suite did not use:

  ors-phases    Bloch-phase sweep of the Birch pole count. The original tests
                3 to 21 phases of a 40 km ring plus one planetary phase.
  ors-dense     Direct eigenvalues of a real-space ladder supercell with a
                twisted (Bloch) boundary: no residues, no winding number.
  ors-mesh      The same count with continuum beam symbols, and at other
                cell sizes with the gains frozen.
  ors-basin     Nonlinear trajectories of the tethered ring: amplitude of a
                long wave, a static load, and runs past the cable return.
  track-lm      Largest-modulus eigenvalues of the 3 km track map (ARPACK).
  track-near1   Eigenvalues nearest z = 1 for both polarities, with and
                without the dropout.
  track-time    Time-domain growth of the defect with the trajectory code.

Run from src/:  python3 review_wave3.py <subcommand> [args]
"""

from __future__ import annotations

import contextlib
import math
import sys
import time
from dataclasses import replace

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigs, splu, LinearOperator

import finite_array_sim as fas
from finite_array_sim import (
    Mesh,
    TetherHeads,
    advance,
    fields_zero,
    finite_track_map,
    head_keep,
    head_step,
    pack,
    suspension,
    unpack,
    LadderSpectrum,
)


# ---------------------------------------------------------------------------
# Birch ring: Bloch phases
# ---------------------------------------------------------------------------

CORNERS = [(1.0, 1.0), (0.9, 0.9), (0.9, 1.1), (1.1, 0.9), (1.1, 1.1)]
LADDERS = (1000, 2500, 5000, 10000)


def ors_phases(points=48):
    cfg = suspension()
    phases = np.unique(np.r_[np.geomspace(1e-4, np.pi, points), np.linspace(0.05, np.pi, points)])
    worst = 0
    for slope, speed in CORNERS:
        for length in LADDERS:
            period = round(length / cfg.spacing)
            bad = []
            for phi in phases:
                try:
                    count = LadderSpectrum(cfg, period, slope, speed, phase=float(phi)).sector(period, 0)
                except (ArithmeticError, AssertionError, RecursionError) as err:
                    count = f"ERR {type(err).__name__}"
                if count != 0:
                    bad.append((float(phi), count))
            worst = max(worst, len(bad))
            print(
                f"ORS slope={slope} speed={speed} ladder={length} m: {len(phases)} Bloch phases, "
                f"nonzero counts at {bad[:6]}{' ...' if len(bad) > 6 else ''} (total {len(bad)})",
                flush=True,
            )
    return worst


# ---------------------------------------------------------------------------
# Birch ring: direct supercell eigenvalues
# ---------------------------------------------------------------------------


class BlochMesh(Mesh):
    """One ladder period in real space; x[j + n] = exp(i phi) x[j]."""

    def __init__(self, n, spacing, phi):
        super().__init__(n, True, spacing)
        self.twist = np.exp(1j * phi)

    def shift(self, x, hops):
        out = np.roll(x, hops, axis=-1)
        if hops > 0:
            out[..., :hops] = out[..., :hops] / self.twist
        elif hops < 0:
            out[..., hops:] = out[..., hops:] * self.twist
        return out


def supercell_matrix(cfg, n, phi, slope=1.0, chunk=1024):
    """Dense one-tick map of n stations and one ideal head at station 0."""
    size = 13 * n + 1
    real = abs(np.exp(1j * phi).imag) < 1e-14
    dtype = float if real else complex
    grid = BlochMesh(n, cfg.spacing, phi)
    if real:
        grid.twist = float(np.sign(np.cos(phi)))
    dense = np.empty((size, size), dtype)
    for lo in range(0, size, chunk):
        hi = min(size, lo + chunk)
        cols = np.zeros((size, hi - lo), dtype)
        cols[np.arange(lo, hi), np.arange(hi - lo)] = 1
        s = unpack(cols[:-1].reshape(13, n, hi - lo).swapaxes(1, 2).copy(), 2)
        force = np.zeros((hi - lo, n), dtype)
        force[:, 0] = cols[-1] / cfg.spacing
        nxt = advance(s, cfg, grid, linear=True, slope_factor=slope, force=force)
        head = head_step(cfg, cols[-1], s.y[:, 0], s.u[:, 0])
        dense[:-1, lo:hi] = pack(nxt).swapaxes(1, 2).reshape(13 * n, hi - lo)
        dense[-1, lo:hi] = head
    return dense


def ors_dense(length, phi, slope=1.0):
    cfg = suspension()
    n = round(length / cfg.spacing)
    start = time.time()
    M = supercell_matrix(cfg, n, phi, slope)
    # balance units before the eigenvalue call
    scales = np.r_[
        np.repeat(
            np.array([1e-4] * 2 + [1e-3] * 2 + [10.0] * 2 + [5.0] * 2 + [1e-4, 1e-3, 1e-4, 1e-3, 5.0]), n
        ),
        1e3,
    ]
    M = M * scales[None, :] / scales[:, None]
    poles = np.linalg.eigvals(M)
    rates = np.log(np.abs(poles) + 1e-300) / cfg.dt
    order = np.argsort(-rates)
    radius = math.exp(-1e-4 * cfg.dt)
    direct = int(np.count_nonzero(np.abs(poles) > radius))
    winding = LadderSpectrum(cfg, n, slope, 1.0, phase=phi if phi != 0 else None)
    counted = winding.sector(n, 0)
    top = ", ".join(
        f"{rates[j]:+.5f}{np.angle(poles[j]) / cfg.dt:+.3f}j" for j in order[:6]
    )
    print(
        f"ORS dense ladder={length} m phi={phi:.6f} slope={slope}: states={M.shape[0]} "
        f"direct exterior={direct} winding count={counted} "
        f"rightmost (rate/s, omega rad/s): {top}  [{time.time() - start:.0f} s]",
        flush=True,
    )
    return direct, counted, rates[order[0]]


def ors_static(length=2500.0, load=1.0):
    """Fixed point of the unsaturated linear tick under a uniform static frame load.

    Solves (I - M) x = b on one ladder period at Bloch phase 0. This is what the
    linear closed loop asks of its hardware for 1 N/m, with no limits applied.
    """
    cfg = suspension()
    p = cfg.plant
    n = round(length / cfg.spacing)
    M = supercell_matrix(cfg, n, 0.0)
    forced = advance(fields_zero(n, 2), cfg, Mesh(n, True, cfg.spacing), linear=True, force=-load * np.ones(n))
    b = np.r_[pack(forced).ravel(order="F"), 0.0]
    # supercell_matrix orders states by field then station
    b = np.r_[pack(forced).reshape(13 * n), 0.0]
    x = np.linalg.solve(np.eye(M.shape[0]) - M, b)
    fields = x[:-1].reshape(13, n)
    r, i, y = fields[0:2], fields[4:6], fields[8]
    drive = fields[12]
    print(
        f"ORS linear static response to {load:g} N/m uniform frame load, ladder {length:g} m: "
        f"head force {x[-1]:.4g} N (ideal {load * length:g}), rail at head {y[0] * 1e3:.4g} mm, "
        f"rail range {np.ptp(y) * 1e3:.4g} mm, max rail slope {np.max(abs(np.gradient(y, cfg.spacing))):.3g} rad, "
        f"max |gap| {np.max(abs(r - y)) * 1e3:.4g} mm, max trim |I| {np.max(abs(i)):.4g} A (limit {p.I_max:g}), "
        f"max AMD drive {np.max(abs(drive)):.4g} N/m (limit {cfg.amd_limit:g})",
        flush=True,
    )
    scale = min(p.I_max / np.max(abs(i)), cfg.amd_limit / max(np.max(abs(drive)), 1e-30), 11_600.0 / abs(x[-1]))
    print(
        f"    largest uniform load inside every limit: {scale * load:.4g} N/m "
        f"= {scale * load / (2 * p.f_0):.2e} of the {2 * p.f_0:g} N/m the two streams carry",
        flush=True,
    )


# ---------------------------------------------------------------------------
# Birch ring: is the count a property of the 5 m mesh?
# ---------------------------------------------------------------------------


class ContinuumHarmonic(fas.Harmonic):
    """Exact beam symbols k^2 and k^4; controller taps keep their lattice phase."""

    def __init__(self, theta, spacing, speed=1.0):
        super().__init__(theta, spacing, speed)
        self.laplacian = -((np.asarray(theta) / spacing) ** 2)


@contextlib.contextmanager
def continuum_symbols():
    original = fas.Harmonic
    fas.Harmonic = ContinuumHarmonic
    try:
        yield
    finally:
        fas.Harmonic = original


def ladder_counts(cfg, slope, speed, lengths=LADDERS, ring=40000.0):
    cell_count = round(ring / cfg.spacing)
    spectrum = LadderSpectrum(cfg, cell_count, slope, speed)
    counts = []
    for length in lengths:
        period = round(length / cfg.spacing)
        repeats = cell_count // period
        sectors = [spectrum.sector(period, j) for j in range(repeats // 2 + 1)]
        phi = 2 * np.pi / round(2 * np.pi * 6_678_100.0 / length)
        sectors.append(LadderSpectrum(cfg, period, slope, speed, phase=phi).sector(period, 0))
        counts.append(max(sectors))
    return counts


def ors_mesh():
    base = suspension()
    for slope, speed in CORNERS:
        with continuum_symbols():
            try:
                counts = ladder_counts(base, slope, speed)
            except (ArithmeticError, AssertionError) as err:
                counts = f"ERR {err!r}"
        print(f"ORS continuum k^2,k^4 symbols slope={slope} speed={speed}: exterior {counts}", flush=True)
    for spacing in (2.5, 10.0):
        cfg = replace(base, spacing=spacing)
        for slope, speed in CORNERS[:1]:
            try:
                counts = ladder_counts(cfg, slope, speed)
            except (ArithmeticError, AssertionError) as err:
                counts = f"ERR {err!r}"
            print(
                f"ORS cell={spacing} m (tick {cfg.dt * 1e6:.1f} us, gains frozen) slope={slope} "
                f"speed={speed}: exterior {counts}",
                flush=True,
            )


# ---------------------------------------------------------------------------
# Birch ring: nonlinear basin and static capacity
# ---------------------------------------------------------------------------


def ors_run(
    amplitude, static_load, duration, ladder=2500.0, length=10000.0, wavelength=5000.0, label="", authority=1.0,
    ramp=2.0,
):
    """Common-mode long wave (rotors and rail together) plus a uniform static load.

    Returns a one-line record. Stops at gap contact, overcurrent or divergence.
    """
    cfg = suspension()
    if authority != 1.0:
        # same winding, a bridge with more volts and amps: trim force limit b*I_max scales
        plant = replace(cfg.plant, I_max=cfg.plant.I_max * authority, V_bus=cfg.plant.V_bus * authority)
        cfg = replace(cfg, plant=plant, amd_limit=cfg.amd_limit * authority)
    p, d, dt = cfg.plant, cfg.spacing, cfg.dt
    n = round(length / d)
    grid = Mesh(n, True, d)
    x = (np.arange(n) + 0.5) * d
    s = fields_zero(n, 2)
    shape = amplitude * np.sin(2 * np.pi * x / wavelength)
    s.r[:] = shape
    s.y[:] = shape
    s.z[:] = shape
    step = round(ladder / d)
    heads = np.arange(0, n, step)
    tether = TetherHeads(cfg, s.y[heads], duration)
    peak_gap = peak_y = peak_head = peak_ram = peak_i = 0.0
    status = "complete"
    electrical = np.zeros(2)
    ticks = round(duration / dt)
    samples = []
    for tick in range(ticks):
        t = tick * dt
        load = np.zeros(n)
        load[heads] = tether.force / d
        load -= static_load * min(1.0, t / ramp)
        newF = head_step(cfg, tether.force, s.y[heads], s.u[heads])
        s = advance(s, cfg, grid, force=load, electrical=electrical)
        tether.advance(newF, s.y[heads])
        gap = float(np.max(abs(s.r - s.y)))
        peak_gap = max(peak_gap, gap)
        peak_y = max(peak_y, float(np.max(abs(s.y))))
        peak_head = max(peak_head, float(np.max(abs(tether.force))))
        peak_ram = max(peak_ram, float(np.max(abs(tether.ram))))
        peak_i = max(peak_i, float(np.max(abs(s.i))))
        if tick % 2000 == 0:
            samples.append((t, gap, float(np.max(abs(s.y)))))
        if not np.isfinite(gap) or gap >= p.g_0:
            status = "gap contact"
            break
        if np.max(abs(s.y)) > 5.0:
            status = "rail displaced 5 m"
            break
    t_end = (tick + 1) * dt
    final_y = float(np.max(abs(s.y)))
    final_gap = float(np.max(abs(s.r - s.y)))
    print(
        f"ORS basin {label}: A={amplitude * 1e3:g} mm load={static_load:g} N/m ladder={ladder:g} m "
        f"trim limit {p.b_cur * p.I_max:g} N/m -> {status} "
        f"at t={t_end:.2f} s; peak gap {peak_gap * 1e3:.4g} mm, peak |y| {peak_y * 1e3:.4g} mm, "
        f"final |y| {final_y * 1e3:.4g} mm, final gap {final_gap * 1e3:.4g} mm, "
        f"head force {peak_head:.5g} N, ram {peak_ram * 1e3:.4g} mm (limit 250), I {peak_i:.4g} A",
        flush=True,
    )
    trace = " ".join(f"({t:.0f}s {g * 1e3:.3g} {y * 1e3:.3g})" for t, g, y in samples[:: max(1, len(samples) // 12)])
    print(f"    trace (t, gap mm, |y| mm): {trace}", flush=True)
    return status, t_end, peak_gap, peak_y


def ors_basin(which="all"):
    if which in ("all", "amp"):
        for amplitude in (1e-4, 1e-3, 3e-3, 1e-2, 3e-2):
            ors_run(amplitude, 0.0, 60.0, label="amplitude")
    if which in ("all", "load"):
        for load in (0.5, 2.0, 4.0, 6.0, 10.0):
            ors_run(0.0, load, 150.0, label="static load")
    if which in ("all", "long"):
        ors_run(1e-4, 0.0, 200.0, label="past cable return (85.7 s)")
    if which in ("all", "slowload"):
        for load in (0.02, 0.05, 0.1, 0.2, 0.5):
            ors_run(0.0, load, 200.0, label="static load, 60 s ramp", ramp=60.0)
    if which in ("all", "fine"):
        for amplitude in (2e-4, 3e-4, 5e-4, 7e-4):
            ors_run(amplitude, 0.0, 60.0, label="amplitude")
    if which in ("all", "authority"):
        # is the basin set by the 80 N/m trim limit (0.32 % of the 25 kN/m bias)?
        for authority, amplitude in ((10.0, 1e-3), (10.0, 3e-3), (10.0, 1e-2), (100.0, 1e-2), (100.0, 3e-2)):
            ors_run(amplitude, 0.0, 60.0, label="authority", authority=authority)
    if which in ("all", "wide"):
        # same amplitude sweep with the heads 10 km apart on a 40 km section
        for amplitude in (1e-4, 1e-3, 1e-2):
            ors_run(amplitude, 0.0, 60.0, ladder=10000.0, length=40000.0, wavelength=20000.0, label="10 km ladders")


# ---------------------------------------------------------------------------
# 3 km terminated track
# ---------------------------------------------------------------------------


def participation(vec, spacing):
    rail = abs(vec[4::10])
    return spacing * np.sum(rail**2) ** 2 / np.sum(rail**4), np.argmax(rail) * spacing


def track_lm(spacing=None, attractive=True, dropout=True, k=6):
    cfg = suspension(False, attractive)
    if spacing is not None:
        cfg = replace(cfg, spacing=spacing)
    M = finite_track_map(cfg, 3000.0, 750.0, False, dropout)
    values, vectors = eigs(M, k=k, which="LM", tol=1e-10, maxiter=20000)
    name = "attractive" if attractive else "repulsive"
    for j in np.argsort(-abs(values)):
        z = values[j]
        width, peak = participation(vectors[:, j], cfg.spacing)
        residual = np.linalg.norm(M @ vectors[:, j] - z * vectors[:, j])
        print(
            f"track LM {name} dropout={dropout} cell={cfg.spacing} m tick={cfg.dt * 1e6:.2f} us: |z|={abs(z):.8f} "
            f"rate={np.log(abs(z)) / cfg.dt:+.2f}/s f={abs(np.angle(z)) / (2 * np.pi * cfg.dt):.2f} Hz "
            f"rail peak x={peak:g} m width={width:.2f} m res={residual:.1e}",
            flush=True,
        )


def track_lm_devin(tether_c, k=6):
    """ARPACK on wave 3's own map, for the pair its head audit reported by power iteration."""
    import fault_and_startup as fs

    cfg = replace(suspension(False, True), tether_c=tether_c)
    M = fs.track_map(cfg, 3000.0, 750.0, False)
    values, vectors = eigs(M, k=k, which="LM", tol=1e-10, maxiter=20000)
    rng = np.random.default_rng(1)
    v = rng.standard_normal(M.shape[0]) * 1e-6
    for _ in range(30000):
        v = M @ v
    ratio = np.linalg.norm(M @ v) / np.linalg.norm(v)
    print(
        f"wave-3 map tether_c={tether_c:g}: 30000-step norm ratio {ratio:.8f} "
        f"(log/dt = {np.log(ratio) / cfg.dt:+.1f}/s) versus eigenvalues:"
    )
    for j in np.argsort(-abs(values)):
        z = values[j]
        width, peak = participation(vectors[:, j], cfg.spacing)
        print(
            f"    |z|={abs(z):.8f} rate={np.log(abs(z)) / cfg.dt:+.3f}/s f={abs(np.angle(z)) / (2 * np.pi * cfg.dt):.2f} Hz "
            f"rail peak x={peak:g} m width={width:.2f} m",
            flush=True,
        )


def track_near1(attractive, dropout, clamped=False, k=10):
    cfg = suspension(False, attractive)
    M = finite_track_map(cfg, 3000.0, 750.0, clamped, dropout)
    name = "attractive" if attractive else "repulsive"
    seen = []
    for omega in (0.0, 2.0, 6.0, 20.0, 60.0, 200.0, 600.0, 2000.0):
        target = np.exp((2.0 + 1j * omega) * cfg.dt)
        lu = splu((M - target * sparse.eye(M.shape[0], format="csc")).astype(complex))
        op = LinearOperator(M.shape, matvec=lambda v: lu.solve(v.astype(complex)), dtype=complex)
        try:
            mu, vectors = eigs(op, k=k, which="LM", tol=1e-9, maxiter=4000)
        except Exception as err:  # ARPACK no-convergence still carries partial results
            print(f"track near1 {name} dropout={dropout} omega={omega}: {type(err).__name__}")
            continue
        values = target + 1 / mu
        for z, vec in zip(values, vectors.T):
            rate = np.log(abs(z)) / cfg.dt
            freq = np.angle(z) / cfg.dt
            if rate > -0.05 and not any(abs(z - other) < 1e-9 for other in seen):
                seen.append(z)
                width, peak = participation(vec, cfg.spacing)
                residual = np.linalg.norm(M @ vec - z * vec) / np.linalg.norm(vec)
                print(
                    f"track near1 {name} dropout={dropout} clamped={clamped}: rate={rate:+.5f}/s "
                    f"omega={freq:+.3f} rad/s rail peak x={peak:g} m width={width:.1f} m res={residual:.1e}",
                    flush=True,
                )
    print(f"track near1 {name} dropout={dropout} clamped={clamped}: {len(seen)} poles with rate > -0.05/s", flush=True)


def track_time(attractive=True, dropout=8, duration=12.0, seed_amplitude=1e-7, clamped=False):
    """Trajectory code (nonlinear gap law, finite-rate rams, delayed cables), no payload."""
    cfg = suspension(False, attractive)
    p, d, dt = cfg.plant, cfg.spacing, cfg.dt
    n = round(3000.0 / d)
    grid = Mesh(n, False, d, clamped=clamped)
    x = (np.arange(n) + 0.5) * d
    s = fields_zero(n, 1)
    step = round(750.0 / d)
    heads = np.arange(step, n, step)
    live = np.ones(n)
    mid = n // 2 + step // 4
    live[mid : mid + dropout] = 0
    bump = seed_amplitude * np.exp(-(((x - x[mid]) / 20.0) ** 2))
    s.r[0] = bump
    s.y[:] = bump
    s.z[:] = bump
    tether = TetherHeads(cfg, s.y[heads], duration)
    end_drag = np.zeros(n)
    if not clamped:
        end_drag[[0, -1]] = fas.station_impedance(cfg, 2 * np.pi / 100) / d
    window = slice(mid - 200, mid + 200)
    times, local, globalmax = [], [], []
    status = "complete"
    where = 0
    ring = np.zeros((8192, len(heads)))
    for tick in range(round(duration / dt)):
        load = np.zeros(n)
        load[heads] = tether.force / d
        newF = head_step(cfg, tether.force, s.y[heads], s.u[heads])
        s = advance(s, cfg, grid, force=load, live=live, end_drag=end_drag)
        tether.advance(newF, s.y[heads])
        ring[tick % len(ring)] = s.u[heads]
        if tick % 1400 == 0:
            times.append(tick * dt)
            local.append(float(np.max(abs(s.y[window]))))
            excursion = abs(s.r[0] - s.y)
            where = int(np.argmax(excursion))
            globalmax.append(float(excursion[where]))
            if globalmax[-1] >= p.g_0 or not np.isfinite(globalmax[-1]):
                status = "gap contact"
                break
    ring = np.roll(ring, -(tick + 1) % len(ring), axis=0)
    spectrum = abs(np.fft.rfft(ring * np.hanning(len(ring))[:, None], axis=0))
    tone = np.fft.rfftfreq(len(ring), dt)[np.argmax(spectrum[1:], axis=0) + 1]
    times, local, globalmax = map(np.array, (times, local, globalmax))
    name = "attractive" if attractive else "repulsive"
    print(
        f"track time {name} dropout={dropout} half-cells clamped={clamped}: {status} at t={times[-1]:.2f} s, "
        f"largest gap excursion at x={x[where]:g} m (heads at {x[heads]}); dominant tone of rail velocity at "
        f"each head over the last {len(ring) * dt * 1e3:.0f} ms: {np.round(tone, 1)} Hz"
    )
    for lo, hi in ((2.0, 5.0), (5.0, 8.0), (8.0, 11.0)):
        mask = (times >= lo) & (times <= hi) & (local > 0) & (globalmax < 0.2 * p.g_0)
        if mask.sum() > 5:
            fit = np.polyfit(times[mask], np.log(local[mask]), 1)[0]
            print(f"    fitted growth of |y| near the fault over {lo:g}-{hi:g} s: {fit:+.4f}/s")
    for t, a, g in list(zip(times, local, globalmax))[:: max(1, len(times) // 14)]:
        print(f"    t={t:6.2f} s  |y|fault={a:.3e} m  max gap excursion={g:.3e} m")
    sys.stdout.flush()


def main(argv):
    command = argv[1] if len(argv) > 1 else "help"
    if command == "ors-phases":
        ors_phases(int(argv[2]) if len(argv) > 2 else 48)
    elif command == "ors-dense":
        ors_dense(float(argv[2]), float(argv[3]), float(argv[4]) if len(argv) > 4 else 1.0)
    elif command == "ors-static":
        for length in LADDERS[:3]:
            ors_static(float(length))
    elif command == "ors-mesh":
        ors_mesh()
    elif command == "ors-basin":
        ors_basin(argv[2] if len(argv) > 2 else "all")
    elif command == "track-lm":
        spacing = float(argv[2]) if len(argv) > 2 and argv[2] != "-" else None
        track_lm(spacing, attractive=(argv[3] != "rep") if len(argv) > 3 else True,
                 dropout=(argv[4] != "intact") if len(argv) > 4 else True)
    elif command == "track-lm-devin":
        track_lm_devin(float(argv[2]))
    elif command == "track-near1":
        track_near1(argv[2] != "rep", argv[3] != "intact", clamped=len(argv) > 4 and argv[4] == "clamped")
    elif command == "track-time":
        track_time(argv[2] != "rep", int(argv[3]) if len(argv) > 3 else 8,
                   float(argv[4]) if len(argv) > 4 else 12.0)
    else:
        print(__doc__)


if __name__ == "__main__":
    main(sys.argv)
