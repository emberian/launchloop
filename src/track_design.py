#!/usr/bin/env python3
"""Linear design scan for the lofted repulsive track of docs/10.

Continuous-time plane-wave symbol of rotor a(x,t) and sheath b(x,t) with a trim
force F between them (first-order lag tau):

    m_r (d/dt + v d/dx)^2 a = -K (a - b) - B_r a'''' + F
    m_s  d^2 b/dt^2         =  K (a - b) + T b'' - B_s b'''' - F - c_s m_s db/dt

    F_cmd = -c_w m_r (w - u)        "doppler": w is the rotor's material velocity
    F_cmd = -c_w m_r (d/dt + v d/dx)(a - b), d/dx by a central difference of
            stationary gap sensors   "gap"

`worst_with_anchors` adds spring-damper anchors with triangular footprints at a
fixed spacing and takes the rightmost eigenvalue over Bloch phases.
"""

from __future__ import annotations

import numpy as np

M_R, M_S, V, T_S, B_R, B_S = 3.0, 7.1, 14_000.0, 5.0e5, 2.51e4, 5.02e4


def symbol(k, K, c_w=0.0, c_s=0.0, tau=1e-3, law="doppler", ds=1.0, v=V):
    ik = 1j * k
    A = np.zeros((5, 5), complex)          # states a, w = D_t a, b, u, F
    A[0, 0] = A[1, 1] = -ik * v
    A[0, 1] = 1
    A[1, 0] = -(K + B_R * k**4) / M_R
    A[1, 2] = K / M_R
    A[1, 4] = 1 / M_R
    A[2, 3] = 1
    A[3, 0] = K / M_S
    A[3, 2] = -(K + T_S * k**2 + B_S * k**4) / M_S
    A[3, 3] = -c_s
    A[3, 4] = -1 / M_S
    if law == "doppler":
        row = np.array([0, -c_w * M_R, 0, c_w * M_R, 0], complex)
    else:
        dx = 1j * np.sin(k * ds) / ds
        row = np.array([-c_w * M_R * v * (dx - ik), -c_w * M_R, c_w * M_R * v * dx, c_w * M_R, 0], complex)
    A[4] = row / tau
    A[4, 4] -= 1 / tau
    return A


def scan(label, lam=np.geomspace(4, 200_000, 500), **kw):
    rate = np.array([np.max(np.linalg.eigvals(symbol(2 * np.pi / l, **kw)).real) for l in lam])
    j = int(np.argmax(rate))
    marks = " ".join(f"{l:.0f}m:{r:+.2f}" for l, r in zip(lam[::62], rate[::62]))
    print(f"{label}: max {rate[j]:+.3f}/s at {lam[j]:.0f} m; {marks}", flush=True)
    return rate[j], lam[j]


def worst_with_anchors(spacing, k_a, c_a, half=50.0, lam_min=10.0, phases=np.linspace(0, np.pi, 7), **kw):
    n_h = int(spacing / lam_min)
    ls = np.arange(-n_h, n_h + 1)
    n = len(ls)
    best = (-np.inf, 0.0, 0.0)
    for phi in phases:
        ks = (2 * np.pi * ls + phi) / spacing
        ks[ks == 0] = 1e-9
        A = np.zeros((5 * n, 5 * n), complex)
        for j, k in enumerate(ks):
            A[5 * j: 5 * j + 5, 5 * j: 5 * j + 5] = symbol(k, **kw)
        shape = np.sinc(ks * half / (2 * np.pi)) ** 2          # triangular footprint
        rows = 5 * np.arange(n) + 3
        A[np.ix_(rows, 5 * np.arange(n) + 2)] -= k_a * np.outer(shape, shape) / (M_S * spacing)
        A[np.ix_(rows, 5 * np.arange(n) + 3)] -= c_a * np.outer(shape, shape) / (M_S * spacing)
        ev = np.linalg.eigvals(A)
        j = int(np.argmax(ev.real))
        if ev[j].real > best[0]:
            best = (ev[j].real, ev[j].imag, phi)
    return best


def main():
    K = 2 * (1 + 2 * 0.2) * M_S * 9.565 / 0.10        # bilateral exponential law, floor 0.2, b = 100 mm
    print(f"track stiffness K = {K:.1f} N/m^2")
    scan("open loop", K=K)
    scan("gap sensors, c_w=20", K=K, c_w=20, law="gap")
    for c_w, c_s in ((20, 0), (60, 0), (200, 0), (60, 10), (100, 20), (200, 30)):
        scan(f"doppler c_w={c_w} c_s={c_s}", K=K, c_w=c_w, c_s=c_s)
    print("anchors with 50 m footprints, k_a=1e5 N/m, c_a=2e4 N s/m:")
    for c_w, c_s in ((20, 0), (100, 20)):
        for spacing in (250.0, 500.0, 1000.0):
            rate, omega, phi = worst_with_anchors(spacing, 1e5, 2e4, K=K, c_w=c_w, c_s=c_s)
            print(f"  c_w={c_w} c_s={c_s} spacing={spacing:g} m: rightmost {rate:+.3f}/s at omega {omega:+.2f} rad/s, phase {phi:.2f}",
                  flush=True)


if __name__ == "__main__":
    main()
