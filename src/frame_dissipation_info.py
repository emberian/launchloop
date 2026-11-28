#!/usr/bin/env python3
"""Frame-dependent losses and open-loop entropy of the vertical suspension channel."""
from __future__ import annotations

from dataclasses import replace
from fractions import Fraction
import math

import numpy as np
from numpy.polynomial import Polynomial
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
from scipy.special import beta

from dispersion import LoopRegime, canonical_regimes
from distributed_control import standard_plants


def rigid_roots(k, r, stiffness, lab, rotor):
    """Temporal poles for exp(st + ikx), real viscous impedances per unit length."""
    q = r.v_r * k
    omega2 = (stiffness + r.T_r*k*k + r.B_r*k**4) / r.rho_r
    d = (lab + rotor) / (2*r.rho_r)
    radical = np.sqrt(complex(d*d - omega2, lab*q / r.rho_r))
    return np.array([-1j*q - d + radical, -1j*q - d - radical])


def worst_doppler(r, stiffness):
    k = (stiffness / r.B_r)**0.25
    return k, r.v_r / math.sqrt((r.T_r + 2*math.sqrt(stiffness*r.B_r)) / r.rho_r)


def loop_roots(k, r, stiffness, lab, dc_rotor, tau):
    """Keep the RL damper current as a state, with Z(d)=dc_rotor/(1+tau*d)."""
    q = r.v_r*k
    m = r.rho_r
    omega2 = (stiffness + r.T_r*k*k + r.B_r*k**4)/m
    mechanical = [m, lab, m*omega2-1j*lab*q]
    polynomial = np.polyadd(np.polymul([tau,1.], mechanical), [dc_rotor,0.])
    return np.roots(polynomial)-1j*q


def check_deflector_losses(r):
    stiffness = r.f_0/.05
    lab = 1.  # Illustrative N s/m²
    thrust = r.rho_r*r.v_r**2-r.T_r
    discr = math.sqrt(thrust**2-4*r.B_r*stiffness)
    low = math.sqrt(2*stiffness/(thrust+discr))
    high = math.sqrt((thrust+discr)/(2*r.B_r))
    def required_kv(log_k):
        k = math.exp(log_k)
        omega = math.sqrt((stiffness+r.T_r*k*k+r.B_r*k**4)/r.rho_r)
        return lab*(r.v_r*k/omega-1)/(r.B_r*k**4)
    extremum = minimize_scalar(lambda x: -required_kv(x), bounds=(math.log(low),math.log(high)),
                               method="bounded")
    tau_kv = -extremum.fun
    k = math.exp(extremum.x)
    for fraction, sign in [(.99,1), (1.01,-1)]:
        roots = rigid_roots(k,r,stiffness,lab,r.B_r*k**4*tau_kv*fraction)
        assert sign*max(roots.real) > 0
    kstar, gain = worst_doppler(r,stiffness)
    rotor, tau = 40*lab, 1e-7
    # At a possible crossing y<=vk<=q_max. This lower bound on Re Z is uniform.
    q_max = high*r.v_r
    assert rotor/(1+(tau*q_max)**2) > lab*(gain-1)
    assert max(loop_roots(kstar,r,stiffness,lab,rotor,tau).real) < 0
    assert max(loop_roots(kstar,r,stiffness,lab,rotor,.002).real) > 0
    print(f"  lab=1 N s/m²: supersonic ({low:.5g},{high:.5g})/m, "
          f"KV threshold {tau_kv:.6g} s at {k:.5g}/m; RL h/b=40, tau=0.1 us stable")


def rigid_information(r, h):
    """Exact continuum rate for T_r=0, rigid rail, constant open-current/flux slope."""
    if h <= 0:
        return 0.0
    assert r.T_r == 0
    return math.sqrt(h/r.rho_r)*(h/r.B_r)**0.25*beta(0.25, 1.5)/(4*math.pi*math.log(2))


def mechanical_poles(r, k):
    """Fixed electrical invariant. Use material velocities to avoid subtracting v²k²."""
    velocities = [r.v_r, -r.v_r] if r.twin_counter else [r.v_r]
    n = len(velocities)
    masses = np.array([r.rho_r]*n + [r.rho_s])
    elastic = [r.B_r*k**4 + r.T_r*k*k]*n + [r.B_s*k**4 + r.T_s*k*k + r.k_ext]
    link = np.vstack((np.eye(n), -np.ones(n)))
    acceleration = (r.alpha_gap * (link @ link.T) - np.diag(elastic)) / masses[:, None]
    convection = -1j * np.diag(velocities + [0.0]) * k
    return np.linalg.eigvals(np.block([[convection, np.eye(n+1)], [acceleration, convection]]))


def _band_polynomials(r):
    """Exact discriminants in k. A quartet can split in an extremely narrow EB crossing."""
    k = Polynomial([Fraction(0), Fraction(1)])
    m, M, v, h, br, bs, tr, ts, anchor = (
        Fraction(str(x)) for x in (r.rho_r, r.rho_s, r.v_r, r.alpha_gap, r.B_r, r.B_s,
                                    r.T_r, r.T_s, r.k_ext))
    u = br*k**4 + (tr-m*v*v)*k**2 - h
    n = 2 if r.twin_counter else 1
    y = bs*k**4 + ts*k**2 + anchor - n*h
    b1 = 2*m*v*k
    if n == 2:
        # Cubic in omega²: (y-Mx)((u-mx)²-b1² x)-2 h²(u-mx).
        a = -M*m*m
        p = -2*m*u - b1*b1
        b = y*m*m - M*p
        c = y*p - M*u*u + 2*h*h*m
        d = y*u*u - 2*h*h*u
        return [d, b*b*c*c - 4*a*c**3 - 4*b**3*d - 27*a*a*d*d + 18*a*b*c*d]
    # Quartic in omega. 27 times its discriminant is 4 I³ - J².
    a, b, c, d, e = m*M, -M*b1, -m*y-M*u, b1*y, u*y-h*h
    inv_i = 12*a*e - 3*b*d + c*c
    inv_j = 72*a*c*e + 9*b*c*d - 27*a*d*d - 27*b*b*e - 2*c**3
    return [4*inv_i**3 - inv_j**2]


def _positive_edges(poly, upper):
    """Isolate positive real roots by Bernstein sign variations with integer arithmetic."""
    coef = list(poly.trim().coef)
    while coef and coef[0] == 0:
        coef.pop(0)
    if len(coef) < 2:
        return []
    n = len(coef)-1
    scaled = [c*upper**j/math.comb(n, j) for j, c in enumerate(coef)]
    bern = [sum(math.comb(i, j)*scaled[j] for j in range(i+1)) for i in range(n+1)]
    denominator = math.lcm(*(x.denominator for x in bern))
    edges = []

    def split(b, lo, hi):
        signs = [x > 0 for x in b if x]
        if all(x == signs[0] for x in signs):
            return
        mid = (hi+lo)/2
        if hi-lo < 3e-14*max(1, mid):
            edges.append(mid)
            return
        left, right = [], []
        for j in range(n+1):
            left.append(b[0] << (n-j))
            right.append(b[-1] << (n-j))
            b = [x+y for x, y in zip(b, b[1:])]
        if left[-1] == 0:
            edges.append(mid)
        split(left, lo, mid)
        split(right[::-1], mid, hi)

    split([int(x*denominator) for x in bern], 0., float(upper))
    return edges


def information(r, pitch):
    """Integrate unstable growth over ±k and over the single resolved Brillouin zone."""
    if r.alpha_gap == 0:
        return 0., 0.
    # Beyond this point the LAB-frame quadratic energy is positive definite (Gershgorin).
    bound = 1
    h = abs(r.alpha_gap)
    while (r.B_r*bound**4 <= r.rho_r*(r.v_r*bound)**2 + 2*h or
           r.B_s*bound**4 <= 4*h):
        bound *= 2
    bz = math.pi/pitch
    edges = {0., float(bound), min(bz, bound)}
    for poly in _band_polynomials(r):
        edges.update(_positive_edges(poly, bound))
    edges = sorted(edges)

    def rate(k):
        roots = mechanical_poles(r, k)
        return np.maximum(roots.real, 0.).sum()/(math.pi*math.log(2))

    total = base = 0.
    for lo, hi in zip(edges, edges[1:]):
        poles = mechanical_poles(r, (lo+hi)/2)
        if max(poles.real) < 2e-12 * max(1., max(abs(poles))):
            continue
        mass, err = quad(rate, lo, hi, epsrel=2e-7, epsabs=2e-13, limit=150)
        assert err < 2e-6*mass + 2e-12, (lo, hi, mass, err)
        total += mass
        if hi <= bz:
            base += mass
    return total, pitch*base


def main():
    regimes = canonical_regimes()
    cells = standard_plants()
    for key, plant in [('d14','ll_deflector_1985'), ('d6','ll_ambit_2022'),
                       ('cruise','ll_track_2009'), ('ors','birch_ors')]:
        r = regimes[plant]
        K = r.f_0/.05
        k, gain = worst_doppler(r, K)
        lab = r.rho_r*10
        for fraction, sign in [(0.99, 1), (1.01, -1)]:
            rotor = lab*(gain-1)*fraction
            assert sign*max(rigid_roots(k, r, K, lab, rotor).real) > 0
        print(f'{key}: rigid 50 mm k*={k:.6g}/m, max vk/Omega={gain:.6g}')
        if key == 'd6':
            check_deflector_losses(r)
        if not r.k_ext:
            streams = 2 if r.twin_counter else 1
            total_mass = r.rho_s+streams*r.rho_r
            momentum = 0. if r.twin_counter else r.rho_r*r.v_r
            speed = math.sqrt((streams*r.rho_r*r.v_r**2-momentum**2/total_mass
                               -r.T_s-streams*r.T_r)/total_mass)
            small_k = math.sqrt(K/r.rho_r)/r.v_r * .0002
            growth = max(mechanical_poles(replace(r,alpha_gap=-K), small_k).real)
            assert math.isclose(growth/small_k, speed, rel_tol=2e-6)
        gaps = [.001] if r.g_0 == .001 else [.001, r.g_0]
        for gap in gaps:
            for leak in (1., .206, .05, .01, 0.):
                h = leak*2*r.f_0/gap
                density, cell = information(replace(r, alpha_gap=h), cells[key].pitch)
                print(f'  g={1000*gap:g} mm, slope x{leak:.3f}: {density:.8g} bit/s/m, {cell:.8g} bit/s/cell')
        density, cell = information(replace(r, alpha_gap=-K), cells[key].pitch)
        print(f'  repulsive: {density:.8g} bit/s/m, {cell:.8g} bit/s/cell')
        h = 2*r.f_0/.001
        kc = (h/r.B_r)**.25
        direct = quad(lambda k: math.sqrt(max(0., (h-r.B_r*k**4)/r.rho_r)), 0, kc)[0]
        assert math.isclose(rigid_information(r, h), direct/(math.pi*math.log(2)), rel_tol=1e-10)


if __name__ == '__main__':
    main()
