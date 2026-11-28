#!/usr/bin/env python3
"""Local sampled controllers for a terminated D14, a lofted track and a twin ORS.

All voltages are computed from local physical measurements. Dense matrices appear
only in offline linear analysis of the small D14 segment or of a Bloch symbol.
"""
from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np
from scipy.linalg import eigvals, expm
from scipy import sparse

from distributed_control import SectionPlant, standard_plants


def gap_bias(q, p, attractive, slope_factor=1.0):
    """Incremental force on one rotor, excluding its independent trim winding."""
    x = q / p.g_0
    if attractive:
        return slope_factor * p.f_0 * x * (2 + x) / (1 + x)**2
    return -slope_factor * p.f_0 * x / (1 + x)


def d14_feedback(p, spacing, sample, upstream):
    """Tap coefficients on aperture-averaged position, material velocity and current."""
    identity = np.eye(len(upstream)) if upstream.ndim == 2 else 1.0
    # Mid-hold characteristic extrapolation and a rolled spatial difference.
    predictor = 0.625 * identity + 0.375 * upstream
    difference = (upstream - identity) / (4 * sample)
    inductance = p.L_cell / 2
    resistance = p.R_cell / 2
    position_gain = -1.7 * p.h_gap / p.b_cur
    velocity_gain = -1.4 * math.sqrt(p.h_gap * p.m_r) / p.b_cur
    current_gain = inductance * 30_000
    flux_gain = spacing * p.b_cur + inductance * position_gain
    qr = (resistance + current_gain) * position_gain * predictor + flux_gain * difference
    qw = ((resistance + current_gain) * velocity_gain + flux_gain) * predictor
    qw += inductance * velocity_gain * difference
    return qr, qw, -current_gain


def d14_constants():
    p = standard_plants()['d14']
    d = p.pitch / 2
    return p, d, d / (4 * p.velocities[0])


def d14_bulk(slope_factor, k):
    """Continuum, single spatial harmonic with exact boxcar and exact delayed ZOH."""
    p, d, dt = d14_constants()
    v = p.velocities[0]
    k = np.asarray(k)
    aperture = np.sinc(k * d / (2 * np.pi))
    A = np.zeros((len(k), 4, 4), complex)
    A[:, 0, 0] = A[:, 1, 1] = -1j * v * k
    A[:, 0, 1] = 1
    A[:, 1, 0] = (slope_factor * p.h_gap - p.B_r * k**4) / p.m_r
    A[:, 1, 2] = p.b_cur * aperture / p.m_r
    A[:, 2, :] = -(2 * d * p.b_cur / p.L_cell) * aperture[:, None] * A[:, 0, :]
    A[:, 2, 2] = -p.R_cell / p.L_cell
    A[:, 2, 3] = 2 / p.L_cell
    qr, qw, qi = d14_feedback(p, d, dt, np.exp(-1j * k * d))
    # Each 4-by-4 block is independent. The last state is the held bridge voltage.
    transition = np.stack([expm(block * dt) for block in A])
    transition[:, 3, :] = np.stack(np.broadcast_arrays(qr * aperture, qw * aperture,
                                                       qi, 0), axis=-1)
    return np.max(abs(np.linalg.eigvals(transition)), axis=-1)


def d14_segment(n, slope_factor):
    """Interior finite-volume transport, elastic end bearings and damped bending."""
    p, d, dt = d14_constants()
    v = p.velocities[0]
    identity = np.eye(n)
    upstream = np.eye(n, k=-1)
    downstream = upstream.T.copy()
    downstream[-1, -1] = 1  # convective outflow extrapolation
    U2 = upstream @ upstream
    advect = -(v / (6 * d)) * (U2 - 6 * upstream + 3 * identity + 2 * downstream)
    # Free-end beam energy from interior curvatures. Bearings supply shear
    # through end springs/dashpots; no fictitious curvature across the cut.
    curvature = np.diff(identity, n=2, axis=0) / d**2
    ends = np.diag(np.r_[1., np.zeros(n - 2), 1.])
    bending = p.B_r * curvature.T @ curvature + (1e5 / d) * ends
    # Integral mean of linear hats over each half-width aperture, flat end extension.
    aperture = 0.75 * identity + 0.125 * (upstream + upstream.T + ends)
    A = np.zeros((4*n+1, 4*n+1))
    r, w, i, held = [slice(j*n, (j+1)*n) for j in range(4)]
    A[r, r], A[r, w] = advect, identity
    A[w, r] = (slope_factor * p.h_gap * identity - bending) / p.m_r
    A[w, w] = advect
    # Ground dashpots respond to Eulerian displacement rate at the end bearings.
    A[w] -= (50 / (p.m_r * d)) * ends @ A[r]
    A[w, i] = p.b_cur * aperture.T / p.m_r
    # Prescribed inlet position pulse in both upstream ghost cells; w_in = 0.
    A[r, -1] = -advect @ np.ones(n)
    A[w, -1] -= (50 / (p.m_r * d)) * ends @ A[r, -1]
    A[i] = -(2 * d * p.b_cur / p.L_cell) * aperture @ A[r]
    A[i, i], A[i, held] = -(p.R_cell / p.L_cell)*identity, (2 / p.L_cell)*identity
    M = expm(dt * A)
    qr, qw, qi = d14_feedback(p, d, dt, upstream)
    M[held, r], M[held, w] = qr @ aperture, qw @ aperture
    M[held, i], M[held, held] = qi * identity, 0
    # First station gets the prescribed inlet packet as its upstream sample.
    M[held, -1] = d14_feedback(p, d, dt, np.array([1.]))[0][0] - qr @ np.ones(n)
    return M[:-1, :-1], M[:-1, -1]


def verify_d14():
    p, d, dt = d14_constants()
    assert abs(np.sinc(p.pitch / p.pitch)) < 1e-14
    assert np.isclose(np.sinc(d / p.pitch), 2 / np.pi)
    k = np.linspace(0, np.pi / d, 513)
    for slope in (0.9, 1., 1.1):
        bulk = d14_bulk(slope, k)
        M, inlet = d14_segment(48, slope)
        # Homogeneous scaling improves eigenvalue conditioning in physical units.
        units = np.repeat([1e-6, 0.01, 0.5, 1.], 48)
        scaled = M * units[None, :] / units[:, None]
        finite = max(abs(eigvals(scaled)))
        assert max(bulk) < 1 and finite < 1, (slope, max(bulk), finite)
        x = np.zeros(len(M))
        peak = 0.
        for tick in range(900):
            x = M @ x + inlet * (1e-6 * np.exp(-((tick - 45) / 12)**2))
            peak = max(peak, np.max(abs(x[:48])))
        assert 0 < peak < p.g_0 and np.max(abs(x[:48])) < 0.02 * peak
        print(f'D14 slope={slope:.1f} bulk={np.log(max(bulk))/dt:+.2f}/s '
              f'finite={np.log(finite)/dt:+.2f}/s inlet_peak={peak*1e6:.3f} um')
