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


@dataclass(frozen=True)
class Suspension:
    plant: SectionPlant
    attractive: bool
    spacing: float
    ballast: float
    rotor_frequency: float
    rotor_damping: float
    rail_feedback: float
    rail_damping: float
    amd_frequency: float
    amd_damping: float
    amd_center: float
    amd_limit: float
    tether_k: float
    tether_c: float
    tether_rate: float
    cable_z: float
    pad_k: float
    tilt: float = 0.

    @property
    def dt(self):
        return self.spacing / abs(self.plant.velocities[0])

    @property
    def frame(self):
        return self.plant.m_s - self.ballast

    @property
    def slope(self):
        return self.plant.f_0 / self.plant.g_0 * (2 if self.attractive else -1)


def suspension(birch=True, attractive=False):
    if birch:
        p = standard_plants()['ors']
        return Suspension(p, False, p.pitch, 500., 3., 10., -300., 1e4,
                          4., 8., 0.5, 2000., 1e7, 2e6, 12., 2e6, 1e7, -8000.)
    p = standard_plants()['cruise']
    return Suspension(p, attractive, p.pitch/2, 3., 50., 80., 800., 300.,
                      8., 18., 1., 80., 2e6, 1e5, 40., 1e5, 1e6)


class Mesh:
    """Physical cell averages, unit-shift characteristics and local beam energy."""
    def __init__(self, n, periodic, spacing, clamped=False):
        self.n = n
        self.periodic = periodic
        self.spacing = spacing
        self.clamped = clamped

    def shift(self, x, hops):
        if self.periodic:
            return np.roll(x, hops, axis=-1)
        out = np.zeros_like(x)
        if hops > 0:
            out[..., hops:] = x[..., :-hops]
        elif hops < 0:
            out[..., :hops] = x[..., -hops:]
        else:
            return x
        return out

    def lap(self, x):
        # Natural discrete gradient energy at a free end (one incident edge).
        value = self.shift(x, 1) + self.shift(x, -1) - 2*x
        if not self.periodic:
            value[..., 0] += x[..., 0]
            value[..., -1] += x[..., -1]
        return value / self.spacing**2

    def bend(self, x):
        if self.periodic:
            return self.lap(self.lap(x))
        # Transpose of interior curvature sampling, free moment and shear.
        c = (x[..., :-2] - 2*x[..., 1:-1] + x[..., 2:]) / self.spacing**4
        result = np.zeros_like(x)
        result[..., :-2] += c
        result[..., 1:-1] -= 2*c
        result[..., 2:] += c
        return result


class Harmonic:
    """Spatial symbol of the very same stencils, for offline analysis only."""
    def __init__(self, theta, spacing, speed=1.0):
        self.phase = np.exp(-1j * theta)
        self.laplacian = -4 * np.sin(theta/2)**2 / spacing**2
        self.theta = theta
        self.speed = speed

    def shift(self, x, hops):
        return self.phase**hops * x

    def transport(self, x, sign):
        # Exact fractional characteristic at drifted speed; packet taps stay fixed.
        return np.exp(-1j*self.theta*self.speed*sign) * x

    def lap(self, x):
        return self.laplacian * x

    def bend(self, x):
        return self.laplacian**2 * x


@dataclass
class Fields:
    r: np.ndarray
    w: np.ndarray
    i: np.ndarray
    volts: np.ndarray
    y: np.ndarray
    u: np.ndarray
    z: np.ndarray
    bvel: np.ndarray
    drive: np.ndarray


def fields_zero(n, streams):
    rows = np.zeros((4*streams + 5, n))
    return unpack(rows, streams)


def unpack(rows, streams):
    r, w, i, volts = rows[:4*streams].reshape(4, streams, *rows.shape[1:])
    return Fields(r, w, i, volts, *rows[4*streams:])


def pack(s):
    return np.concatenate([s.r, s.w, s.i, s.volts,
                           np.stack((s.y, s.u, s.z, s.bvel, s.drive))], axis=0)


def bridge(i, v, delta_q, cfg):
    p = cfg.plant
    ratio = cfg.spacing / p.pitch
    decay = math.exp(-p.R_cell * cfg.dt / p.L_cell)
    admittance = -math.expm1(-p.R_cell * cfg.dt / p.L_cell) / (ratio * p.R_cell)
    emf = cfg.spacing * p.b_cur * delta_q / cfg.dt
    return decay*i + admittance*(v - emf)


def stop_ballast(y, u, z, bvel, cfg):
    """Perfectly inelastic hard stops. Both position and impulse preserve COM."""
    delta = z - y
    excess = delta - np.clip(delta, -0.05, 0.05)
    outward = (abs(delta) >= 0.05) & (np.sign(delta) * (bvel - u) > 0)
    impact = np.where(outward, bvel - u, 0.)
    share = cfg.ballast / cfg.plant.m_s
    return y + share*excess, u + share*impact, z - (1-share)*excess, bvel - (1-share)*impact


def advance(s, cfg, grid, *, linear=False, slope_factor=1., force=0.,
            live=1., end_drag=0., end_spring=0.):
    """One local ZOH tick. Currents integrate a linear gap ramp exactly.

    r,w and current/voltage are indexed by stream then by cell. Force is a
    physical load density on the frame, including discrete head reactions.
    """
    p, dt, d = cfg.plant, cfg.dt, cfg.spacing
    q = s.r - s.y
    bias = cfg.slope*slope_factor*q if linear else gap_bias(q, p, cfg.attractive, slope_factor)
    magnetic = bias + p.b_cur*s.i
    passive = cfg.ballast*(cfg.amd_center**2*(s.z-s.y) + 1.4*cfg.amd_center*(s.bvel-s.u))
    amd = s.drive + passive
    frame_force = -magnetic.sum(axis=0) + amd + force + p.T_s*grid.lap(s.y) - p.B_s*grid.bend(s.y)
    frame_force -= end_drag*s.u + end_spring*s.y
    if isinstance(grid, Mesh) and not grid.periodic and not grid.clamped:
        # End torque is a conjugate force on the one-sided slope coordinate.
        k_match = 2*np.pi/100
        omega = k_match*station_impedance(cfg,k_match)/cfg.frame
        rotational = p.B_s*k_match/omega
        for a, b in ((0,1),(-2,-1)):
            torque_density = rotational*(s.u[...,b]-s.u[...,a])/d**3
            frame_force[...,a] += torque_density
            frame_force[...,b] -= torque_density
    accel = (magnetic - p.B_r*grid.bend(s.r))/p.m_r
    # Symplectic kick-drift preserves the free stationary beam determinant.
    u = s.u + dt*frame_force/cfg.frame
    bvel = s.bvel - dt*amd/cfg.ballast
    y = s.y + dt*u
    z = s.z + dt*bvel
    if isinstance(grid, Mesh) and grid.clamped:
        y[..., [0,1,-2,-1]] = u[..., [0,1,-2,-1]] = 0
    if not linear:
        y, u, z, bvel = stop_ballast(y, u, z, bvel, cfg)
    r, w = np.empty_like(s.r), np.empty_like(s.w)
    transport = getattr(grid, 'transport', grid.shift)
    for h, velocity in enumerate(p.velocities):
        sign = int(np.sign(velocity))
        w[h] = transport(s.w[h]+dt*accel[h], sign)
        r[h] = transport(s.r[h]+dt*(s.w[h]+dt*accel[h]), sign)
    i = bridge(s.i, s.volts, r-y-q, cfg) * live
    # Physical two-upstream-packet voltage predictor. Measured bias innovation
    # corrects static slope error; gains and tap distances are frozen.
    y1, y2 = s.y+dt*s.u, s.y+2*dt*s.u
    volts = np.empty_like(s.volts)
    R = p.R_cell * d / p.pitch
    decay = math.exp(-dt * p.R_cell / p.L_cell)
    admittance = (1-decay) / R
    for h, velocity in enumerate(p.velocities):
        sign = int(np.sign(velocity))
        r1 = grid.shift(s.r[h]+dt*s.w[h], sign)
        r2 = grid.shift(s.r[h]+2*dt*s.w[h], 2*sign)
        q1, q2 = r1-y1, r2-y2
        # A convex two-tap rolloff of the predicted material pose and speed.
        rp = .1*r1 + .9*r2
        wp = grid.shift(.1*s.w[h], sign) + grid.shift(.9*s.w[h], 2*sign)
        desired = -p.m_r*(cfg.rotor_frequency**2*rp + cfg.rotor_damping*wp)
        desired += cfg.rail_feedback*y2 + cfg.rail_damping*s.u
        desired += cfg.tilt * velocity * (grid.shift(s.y, -1)-grid.shift(s.y, 1))/(2*d)
        predicted_bias = cfg.slope*q2 + (bias[h]-cfg.slope*q[h])
        ref = (desired - predicted_bias)/p.b_cur
        if not linear:
            ref = np.clip(ref, -p.I_max, p.I_max)
        i1 = bridge(s.i[h], s.volts[h], q1-q[h], cfg)
        volts[h] = (ref-decay*i1)/admittance + d*p.b_cur*(q2-q1)/dt
    drive = magnetic.sum(axis=0) - cfg.frame*(cfg.amd_frequency**2*s.y + cfg.amd_damping*s.u)
    if not linear:
        volts = np.clip(volts, -p.V_bus, p.V_bus)*live
        drive = np.clip(drive, -cfg.amd_limit, cfg.amd_limit)
        # Independent cycle-by-cycle current limiter. Record when its shunt
        # engages since an ideal projection would otherwise hide a bus overload.
        i = np.clip(i, -p.I_max, p.I_max)
    return Fields(r, w, i, volts, y, u, z, bvel, drive)


def bulk_matrices(cfg, theta, slope_factor=1., speed=1.):
    theta = np.atleast_1d(theta)
    n = 4*len(cfg.plant.velocities)+5
    basis = np.broadcast_to(np.eye(n, dtype=complex)[:, :, None], (n,n,len(theta)))
    grid = Harmonic(theta, cfg.spacing, speed)
    result = advance(unpack(basis, len(cfg.plant.velocities)), cfg, grid,
                     linear=True, slope_factor=slope_factor)
    return np.moveaxis(pack(result), -1, 0)


@dataclass
class Peaks:
    gap: float = 0.
    stroke: float = 0.
    current: float = 0.
    voltage: float = 0.
    trim_power: float = 0.
    tether: float = 0.
    payout: float = 0.
    amd: float = 0.
    amd_power: float = 0.
    seconds: float = 0.
    final_gap: float = 0.
    contact: bool = False


def station_impedance(cfg, k):
    """Driving shear velocity impedance of a travelling tension/bending wave."""
    p = cfg.plant
    return np.sqrt(cfg.frame*(p.T_s+p.B_s*k**2))


def trajectory(cfg, ladder, *, duration, length, clamped=False, seed=300,
               scale=1.0):
    p, d, dt = cfg.plant, cfg.spacing, cfg.dt
    ring = len(p.velocities) == 2
    n = round(length/d)
    assert np.isclose(n*d,length) and np.isclose(round(ladder/d)*d,ladder)
    grid = Mesh(n, ring, d, clamped=clamped)
    x = (np.arange(n)+.5)*d
    s = fields_zero(n,len(p.velocities))
    noise = np.random.default_rng(seed)
    s.r[:] = scale*2e-6*noise.uniform(-1,1,s.r.shape)
    s.y[:] = scale*0.25e-6*noise.uniform(-1,1,n)
    # A seeded long wave alongside independent cell roughness in both streams.
    s.r += scale*3e-6*np.sin(2*np.pi*x/(length/2))
    s.z[:] = s.y
    step = round(ladder/d)
    heads = np.arange(0 if ring else step, n, step)
    F = np.zeros(len(heads))
    tip = F.copy()
    live = np.ones(n)
    mid = n//2+step//4
    live[mid:mid+(1 if ring else 8)] = 0
    end_drag, end_spring = np.zeros(n), np.zeros(n)
    if not ring and not clamped:
        end_drag[[0,-1]] = station_impedance(cfg,2*np.pi/100)/d
    peaks = Peaks()
    for tick in range(round(duration/dt)):
        t = tick*dt
        load = np.zeros(n)
        load[heads] = F/d
        if ring:
            # Localized ladder disturbance, raised cosine with impulse 2 N s.
            if t < .04:
                load[heads[0]] += scale*50*(1-np.cos(2*np.pi*t/.04))/d
        else:
            # Moving Gaussian payload on the track, normalized by physical width.
            centre = 5000*t-80.
            if -100 < centre < length+100:
                section = slice(max(0,int((centre-80)/d)), min(n,max(0,int((centre+80)/d)+1)))
                load[section] -= scale*100/(np.sqrt(2*np.pi)*12)*np.exp(-.5*((x[section]-centre)/12)**2)
        newF = head_step(cfg,F,s.y[heads],s.u[heads])
        # Quiet cable, before the first return from its fixed far end.
        tip -= 0.5*dt*(F+newF)/cfg.cable_z
        applied_volts, applied_drive = s.volts, s.drive
        s = advance(s,cfg,grid,force=load,live=live,end_drag=end_drag,end_spring=end_spring)
        F = newF
        gap = np.max(abs(s.r-s.y))
        peaks.gap = max(peaks.gap,gap)
        peaks.stroke = max(peaks.stroke,np.max(abs(s.z-s.y)))
        peaks.current = max(peaks.current,np.max(abs(s.i)))
        peaks.voltage = max(peaks.voltage,np.max(abs(s.volts)))
        peaks.trim_power = max(peaks.trim_power,np.max(abs(s.i*applied_volts)))
        peaks.tether = max(peaks.tether,np.max(abs(F)))
        peaks.payout = max(peaks.payout,np.max(abs(tip-s.y[heads]-F/cfg.pad_k)))
        peaks.amd = max(peaks.amd,np.max(abs(s.drive))*d)
        peaks.amd_power = max(peaks.amd_power,np.max(abs(applied_drive*(s.u-s.bvel)))*d)
        peaks.seconds = (tick+1)*dt
        peaks.final_gap = gap
        if gap >= p.g_0:
            peaks.contact = True
            break
    assert np.isfinite(peaks.gap) and peaks.stroke <= .05+1e-12
    assert peaks.current <= p.I_max and peaks.voltage <= p.V_bus
    return peaks


def head_keep(cfg):
    return math.exp(-cfg.tether_rate*cfg.dt)


def head_step(cfg, reaction, y, u):
    keep = head_keep(cfg)
    return keep*reaction-(1-keep)*(cfg.tether_k*y+cfg.tether_c*u)


class LadderSpectrum:
    """Diagonalize homogeneous cell symbols once, then close each point head.

    Reflection plus exchange of the two rotors makes the scalar rail receptance
    even in k. No transformed state or gain is used in the time-domain update.
    """
    def __init__(self, cfg, cell_count, slope_factor, speed, margin=1e-4):
        self.cfg = cfg
        self.n = cell_count
        self.radius = np.exp(-margin*cfg.dt)
        theta = 2*np.pi*np.arange(cell_count//2+1)/cell_count
        M = bulk_matrices(cfg,theta,slope_factor,speed)
        scales = np.array([1e-4]*2+[1e-3]*2+[10.]*2+[5.]*2+[1e-4,1e-3,1e-4,1e-3,5.])
        M *= scales[None,None,:]/scales[None,:,None]
        poles, vectors = np.linalg.eig(M)
        B = pack(advance(fields_zero(5,2),cfg,Mesh(5,True,cfg.spacing),
                         linear=True,force=1/cfg.spacing))[:,0]/scales
        weights = np.linalg.solve(vectors,np.broadcast_to(B, poles.shape)[...,None])[...,0]
        C = cfg.tether_k*scales[-5]*vectors[:,-5] + cfg.tether_c*scales[-4]*vectors[:,-4]
        self.residues = C*weights
        self.poles = poles
        # The uniform free array has an exact double integrator in its total
        # displacement/momentum. Combine its numerically split poles before
        # tracing the Nyquist curve near DC.
        pair = np.argsort(abs(poles[0]-1))[:2]
        assert max(abs(poles[0,pair]-1)) < 1e-7
        self.double = np.sum(self.residues[0,pair]*(poles[0,pair]-1)).real
        self.simple = np.sum(self.residues[0,pair]).real
        self.poles[0,pair] = 1
        self.residues[0,pair] = 0

    def sector(self, period, j):
        repeat = self.n//period
        indices = np.arange(j,self.n,repeat)
        indices, multiplicity = np.unique(np.minimum(indices,self.n-indices),return_counts=True)
        poles = self.poles[indices].ravel()
        open_exterior = np.sum((abs(self.poles[indices])>self.radius)*multiplicity[:,None])
        residues = (self.residues[indices]*multiplicity[:,None]/period).ravel()
        double = self.double/period if j==0 else 0.
        simple = self.simple/period if j==0 else 0.
        keep = head_keep(self.cfg)
        active = abs(residues)>0
        poles, residues = poles[active], (1-keep)*residues[active]
        simple, double = (1-keep)*simple, (1-keep)*double
        radial = abs(abs(poles)-self.radius)
        def value(z):
            return z-keep + np.sum(residues/(z-poles)) + simple/(z-1) + double/(z-1)**2

        # On each accepted arc the image lies in a disk excluding the origin.
        # Use the exact first Taylor coefficient and bound the rational remainder.
        # This prevents an unseen narrow resonance from hiding a full winding.
        def angle(lo, hi, left, right):
            mid = self.radius*np.exp(.5j*(lo+hi))
            chord = 2*self.radius*np.sin(.25*(hi-lo))
            diff = mid-poles
            lower = np.maximum(radial,abs(diff)-chord)
            u = mid-1
            low_u = max(1-self.radius, abs(u)-chord)
            term = residues/diff
            center = mid-keep+np.sum(term)+simple/u+double/u**2
            derivative = 1-np.sum(term/diff)-simple/u**2-2*double/u**3
            remainder = np.sum(abs(term/diff)/np.maximum(lower,1e-30))
            remainder += abs(simple)/(abs(u)**2*low_u)
            remainder += abs(double)*(3*abs(u)+2*chord)/(abs(u)**3*low_u**2)
            bound = chord*(abs(derivative)+chord*remainder)
            if bound < .98*abs(center):
                return np.angle(center/left)+np.angle(right/center)
            if hi-lo < 1e-15:
                raise ArithmeticError('Contour meets a pole or zero')
            half = (lo+hi)/2
            return angle(lo,half,left,center)+angle(half,hi,center,right)
        path = np.r_[0,np.geomspace(1e-5*self.cfg.dt,np.pi,22)]
        endpoints = [value(self.radius*np.exp(1j*t)) for t in path]
        phase = sum(angle(a,b,left,right) for a,b,left,right in
                    zip(path[:-1],path[1:],endpoints[:-1],endpoints[1:]))
        winding = phase/np.pi-1  # remove the extra z-keep factor
        assert abs(winding-round(winding)) < 1e-4, winding
        return int(open_exterior-round(winding))


def verify_ladders(cell_count=2000):
    cfg = suspension()
    for slope in (.9,1.,1.1):
        for speed in (.9,1.,1.1):
            spectrum = LadderSpectrum(cfg,cell_count,slope,speed)
            counts = []
            for length in (1000,2500,5000,10000):
                period = round(length/cfg.spacing)
                assert cell_count % period == 0
                repeats = cell_count//period
                sectors = [spectrum.sector(period,j) for j in range(repeats//2+1)]
                counts.append(max(sectors))
            print(f'ORS slope={slope:.1f} speed={speed:.1f} exterior (1/2.5/5/10 km)={counts}',flush=True)
            assert counts==[0,0,0,0], counts


def end_reflection(cfg, k, clamped):
    """Incident + reflected + evanescent Euler-Bernoulli wave at one end."""
    p = cfg.plant
    omega = k*station_impedance(cfg,k)/cfg.frame
    decay = np.sqrt(k**2+p.T_s/p.B_s)
    match = 2*np.pi/100
    shear = station_impedance(cfg,match)
    torque = cfg.frame*p.B_s/shear
    def boundary(s):
        if clamped:
            return np.array([1.,s])
        return np.array([p.T_s*s-p.B_s*s**3+1j*omega*shear,
                         p.B_s*s**2+1j*omega*torque*s])
    scattered = np.column_stack((boundary(1j*k),boundary(-decay)))
    return np.linalg.solve(scattered,-boundary(-1j*k))[0]


def finite_track_map(cfg, length, ladder, clamped, dropout):
    """Assemble the local linearization sparsely by disjoint stencil columns."""
    n = round(length/cfg.spacing)
    grid = Mesh(n,False,cfg.spacing,clamped)
    heads = np.zeros(n)
    heads[round(ladder/cfg.spacing)::round(ladder/cfg.spacing)] = 1.
    end_drag = np.zeros(n)
    if not clamped:
        end_drag[[0,-1]] = station_impedance(cfg,2*np.pi/100)/cfg.spacing
    live = np.ones(n)
    if dropout:
        mid = n//2+round(ladder/cfg.spacing)//4
        live[mid:mid+8] = 0
    # States are ordered by station for the narrow-band factorization.
    units = np.array([1e-4,1e-2,1.,2.,1e-4,1e-2,1e-4,1e-2,1.,10.])
    rows, cols, data = [], [], []
    for component in range(len(units)):
        for color in range(7):
            base = np.zeros((len(units),n))
            base[component,color::7] = units[component]
            s = unpack(base[:-1],1)
            out = advance(s,cfg,grid,linear=True,force=base[-1]/cfg.spacing,
                          live=live,end_drag=end_drag)
            out.volts *= live
            # A disconnected winding has no accessible current or voltage state.
            head = heads*head_step(cfg,base[-1],s.y,s.u)
            values = np.vstack((pack(out),head))/units[:,None]
            field, site = np.nonzero(values)
            origin = site + (color-site+3)%7-3
            assert np.all((origin>=0)&(origin<n))
            rows.append(len(units)*site+field)
            cols.append(len(units)*origin+component)
            data.append(values[field,site])
    return sparse.coo_matrix((np.concatenate(data),(np.concatenate(rows),np.concatenate(cols))),
                             shape=(10*n,10*n)).tocsc()


def track_modes(cfg, clamped):
    from scipy.sparse.linalg import eigs
    M = finite_track_map(cfg,3000.,750.,clamped,True)
    low = []
    for s in (0., 2j*np.pi*.15, 2j*np.pi*1.5):
        target = np.exp(s*cfg.dt)
        vals, vectors = eigs(M,k=4,sigma=target,v0=np.sin(np.arange(M.shape[0])+0.5),
                             tol=1e-9)
        for val, vec in zip(vals,vectors.T):
            assert np.linalg.norm(M@vec-val*vec) < 1e-6*np.linalg.norm(vec)
        low.extend(np.log(vals)/cfg.dt)
    return max(low,key=lambda z:z.real), min(low,key=abs)


def verify_physics():
    cfg = suspension()
    p, d, dt = cfg.plant, cfg.spacing, cfg.dt
    rng = np.random.default_rng(89)
    grid = Mesh(23,True,d)
    s = unpack(rng.normal(size=(13,23))*1e-5,2)
    def momentum(x):
        return d*(p.m_r*x.w.sum()+cfg.frame*x.u.sum()+cfg.ballast*x.bvel.sum())
    load = rng.normal(size=23)
    nxt = advance(s,cfg,grid,force=load)
    assert abs(momentum(nxt)-momentum(s)-dt*d*load.sum()) < 1e-10
    y,u,z,bv = stop_ballast(0.,-.3,.07,.5,cfg)
    assert np.isclose(z-y,.05) and np.isclose(u,bv)
    assert np.isclose(cfg.frame*u+cfg.ballast*bv,-.3*cfg.frame+.5*cfg.ballast)
    assert np.isclose(cfg.frame*y+cfg.ballast*z,.07*cfg.ballast)
    for attractive in (False,True):
        h = (gap_bias(1e-8,p,attractive)-gap_bias(-1e-8,p,attractive))/(2e-8)
        assert np.isclose(h,p.f_0/p.g_0*(2 if attractive else -1))
    # Same kick/transport/difference as the time-domain rotor, with locked
    # ballast and open trim, at the published quartet wavelength.
    k = 2*np.pi/2131.
    ell = -4*np.sin(k*d/2)**2/d**2
    r1,w1,r2,w2,y,u = np.eye(6)
    f1,f2 = p.h_gap*(r1-y),p.h_gap*(r2-y)
    u = u+dt*(-f1-f2-p.B_s*ell**2*y)/p.m_s
    y = y+dt*u
    def stream(r,w,f,sign):
        wp = w+dt*(f-p.B_r*ell**2*r)/p.m_r
        a = np.exp(-1j*sign*k*d)
        return a*(r+dt*wp),a*wp
    open_map = np.stack((*stream(r1,w1,f1,1),*stream(r2,w2,f2,-1),y,u))
    rate = np.log(max(abs(eigvals(open_map))))/dt
    assert abs(rate-4.368) < .05,rate
    print(f'ORS open quartet at 2131 m = {rate:.4f}/s')
