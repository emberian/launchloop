#!/usr/bin/env python3
"""SI calculations for a momentum-supported guide. Run directly for the tables."""
from dataclasses import dataclass
from math import exp, expm1, hypot, log, log1p, pi, sqrt, tanh

import numpy as np
from numpy.polynomial import Polynomial
from scipy.integrate import quad
from scipy.optimize import brentq, root


# Fixed numerical realizations. mu0 is the rounded CODATA 2022 value.
C = 299_792_458
H = 6.62607015e-34
HBAR = H / (2 * pi)
KB = 1.380649e-23
E_CHARGE = 1.602176634e-19
MU = 1.25663706127e-6
EPS = 1 / (MU * C**2)
SB = 2 * pi**5 * KB**4 / (15 * H**3 * C**2)
AMU = 1.66053906892e-27
ME = 9.1093837139e-31
GM = 3.986004418e14  # Earth reference, m^3/s^2

MR, V, W = 3.0, 14_000.0, 0.050
RADII = (14_000.0, 6_000.0)
PERIOD, T_REF = 0.10, 293.15
FE = {"Fe–3Si": (2.0, 1015), "Fe–49Co–2V": (2.35, 1200),
      "FeSiBNbCu": (1.25, None)}
FECO_UPPER = 2.40
LTS = {"NbTi": (4.2, 10., 11.), "Nb3Sn": (4.2, 16., 16.)}
# REBCO scenario endpoints at 20 and 77 K. These are sensitivity inputs.
REBCO_T = (20., 77.)
REBCO_J = (1400e6, 350e6)
REBCO_BSTAR = (5., .7)
REBCO_BIRR = (45., 7.)
TC_REBCO, ANISOTROPY = 92., 3.
JE_OP, STACK_DENSITY = 500e6, 8500.
BOPP_ER, BOPP_RHO = 2.2, 900.
BOPP_CYCLE, BOPP_BD = (250e6, 400e6), (650e6, 750e6)
PLZT_RHO, PLZT_ER, PLZT_DP = 7800., 400., .25
PLZT_E1, PLZT_E2, PLZT_TOP = 20e6, 30e6, 50e6
# Density, tensile limit (metal yield or axial fiber/laminate ultimate), modulus.
STRUCTURE = {"Maraging steel": (8000., 2.0e9, 190e9),
             "UD carbon/epoxy": (1600., 2.4e9, 150e9),
             "PBO HM fiber": (1560., 5.8e9, 270e9),
             "Aramid 49 fiber": (1440., 3.6e9, 112e9)}


@dataclass(frozen=True)
class Metal:
    density: float
    resistivity_ref: float
    theta_transport: float
    rrr: float = 100.

    def sigma(self, temperature):
        """Zero-field Bloch-Grüneisen transport model, normalized at T_REF."""
        def phonon(t):
            y = self.theta_transport / t
            integral = quad(lambda x: x**5 * exp(-x) / expm1(-x)**2, 0, y)[0]
            return integral / y**5

        residual = 1 / self.rrr
        return 1 / (self.resistivity_ref * (residual + (1-residual)
                                             * phonon(temperature) / phonon(T_REF)))


METALS = {"Al": Metal(2700., 2.82e-8, 395.), "Cu": Metal(8960., 1.72e-8, 315.)}
AL = METALS["Al"].sigma(T_REF)


def force(radius, mass=MR, speed=V):
    return mass * speed**2 / radius


def pressure(field):
    return field**2 / (2 * MU)


def field_for(load, width=W):
    return sqrt(2 * MU * load / width)


def turn_radius(field, width=W, mass=MR, speed=V, utilization=1.):
    return mass * speed**2 / (pressure(field) * width * utilization)


def dead_section(radius, clearance, speed=V):
    length = sqrt(clearance * (2 * radius + clearance))
    return length / speed, length


def inductance(g, g0, lg, ell):
    return lg * (ell + g0 / g)


def d_inductance(g, g0, lg):
    return -lg * g0 / g**2


def pinned_current(x, ell):
    return (1 + ell) / (ell + 1 / x)


def pinned_force(x, ell):
    return ((1 + ell) / (1 + ell * x))**2


def pin_modes(omega, ell, lg, resistance):
    """Driven equilibrium with a fixed bias voltage during the perturbation."""
    lt, ll = lg * (1 + ell), lg * ell
    return np.roots([lt, resistance, -omega**2 * ll, -omega**2 * resistance])


def leakage(area_ratio, path_length, gap):
    return area_ratio * gap / path_length


def sheet_speed(sigma, depth):
    return 2 / (MU * sigma * depth)


def skin(sigma, omega):
    return sqrt(2 / (MU * sigma * omega))


def reflection(k, s, sigma, depth):
    """Minus the reflected vector potential / incident potential, vacuum backing."""
    u = MU * sigma * s
    q = np.sqrt(k**2 + u + 0j)
    t = np.tanh(q * depth)
    return u * t / (2 * k * q + (2 * k**2 + u) * t)


def slab(k, depth, sigma, speed=V):
    r = reflection(k, 1j * k * speed, sigma, depth)
    return r.real, speed * r.imag / r.real


def eds_modes_thin(k, depth, sigma, load, mass=MR, speed=V):
    """All four normal-axis eigenvalues of the single thin-sheet harmonic."""
    s = Polynomial([0., 1.])
    gamma, omega = k * sheet_speed(sigma, depth), k * speed
    den = (s + gamma)**2 + omega**2
    num = s * (s + gamma) + omega**2
    lift = omega**2 / (gamma**2 + omega**2)
    return (mass * s**2 * den + k * load * (den + num / lift)).roots()


def slab_gap_mode(k, depth, sigma, load, mass=MR, speed=V):
    """Continue the positive-frequency mechanical pole from static stiffness."""
    w = k * speed
    r0 = reflection(k, 1j * w, sigma, depth).real
    natural = sqrt(2 * k * load / mass)

    def residual(z):
        s = complex(*z) * natural
        sidebands = sum(reflection(k, s + sign*1j*w, sigma, depth) for sign in (1,-1))
        value = (s / natural)**2 + .5 * (1 + sidebands / (2*r0))
        return [value.real, value.imag]

    sol = root(residual, [0., 1.], tol=1e-11)
    assert np.linalg.norm(residual(sol.x)) < 1e-9
    return complex(*sol.x) * natural


def rebco_je(field, temperature, angle=0.):
    """Illustrative tape cross-section critical surface. Angle from tape normal."""
    if not REBCO_T[0] <= temperature <= REBCO_T[1]:
        raise ValueError("temperature outside the example interpolation")
    j0, scale, birr = (np.interp(temperature, REBCO_T, values)
                       for values in (REBCO_J, REBCO_BSTAR, REBCO_BIRR))
    b = abs(field) * hypot(np.cos(angle), np.sin(angle) / ANISOTROPY)
    return j0 * max(0., 1 - b / birr)**2 / sqrt(1 + b / scale)


def sharing_temperature(field, current_density):
    """Return the current-sharing boundary within the example critical surface."""
    return brentq(lambda t: rebco_je(field,t)-current_density,*REBCO_T)


def tape_loss(b_peak, ic=200., tape_width=.004, stripes=1):
    """J/(m cycle), perpendicular AC field, isolated Bean strip, zero transport."""
    h = pi * abs(b_peak) * tape_width / (MU * ic)
    if h < .02:
        shape = h**4 * (1/6 - 4*h**2/45 + 17*h**4/420)
    else:
        shape = 2 * (np.logaddexp(h, -h) - log(2)) - h * tanh(h)
    return MU * ic**2 / (pi * stripes) * shape


def transport_loss(fraction, ic=200.):
    """Isolated Bean strip, bipolar sinusoidal current; J per metre per cycle."""
    i = abs(fraction)
    if i > 1:
        raise ValueError("current exceeds critical current")
    if i == 1:
        shape = 2*log(2)-1
    elif i < .01:
        shape = i**4*(1/6+i**2/15+i**4/28)
    else:
        shape = (1-i)*log1p(-i)+(1+i)*log1p(i)-i**2
    return MU*ic**2/pi*shape


def iron_ripple(bpk, frequency, volume=.0004, thickness=1e-5,
                resistivity=4.7e-7, loop_area=.01):
    return volume * (frequency * loop_area +
                     (pi * thickness * frequency * bpk)**2 / (6 * resistivity))


def sc_ripple(bpk, pitch=PERIOD, tape_length=50., stripes=1):
    return tape_length * V / pitch * tape_loss(bpk, stripes=stripes)


def heat_out(temp, wall=40., area=.10, emissivity=.5):
    return area * emissivity * SB * (temp**4 - wall**4)


def equilibrium(heat, wall=40., area=.10, emissivity=.5):
    return (wall**4 + heat / (area * emissivity * SB))**.25


def fridge(temp, hot=300., carnot_fraction=.20):
    return (hot - temp) / (carnot_fraction * temp)


def bopp(field, droop):
    return EPS * BOPP_ER * field**2 / (2 * BOPP_RHO) * droop * (2 - droop)


def plzt(droop):
    low = (1 - droop) * PLZT_TOP
    background = EPS * PLZT_ER * (PLZT_TOP**2 - low**2) / 2
    transition = PLZT_DP * max(0., PLZT_E2**2 - max(low, PLZT_E1)**2)
    return (background + transition / (2 * (PLZT_E2 - PLZT_E1))) / PLZT_RHO


def ring_load(radius, speed, mass=MR, rotor_tension=0.):
    return mass * (speed**2 / radius - GM / radius**2) - rotor_tension / radius


def ring_balance(radius, speed, sheath_mass, sheath_tension=0., bolus_mass=0.,
                 footprint=1., bolus_speed=0., outward_external=0.):
    """Required stream mass per metre for a tensionless rotor and uniform footprint."""
    gravity = GM/radius**2
    load = (sheath_mass*gravity + sheath_tension/radius
            + bolus_mass/footprint*(gravity-bolus_speed**2/radius) - outward_external)
    return load/(speed**2/radius-gravity)


@dataclass(frozen=True)
class GapLaw:
    """One loaded face. Positive signed force opens the reference gap."""
    label: str
    law: str
    gap: float
    scale: float = 0.  # Leakage ratio for a bias loop, decay length for a harmonic.

    def force_and_slope(self, g, reference_load):
        if g <= 0:
            raise ValueError("gap must be positive")
        x = g/self.gap
        if self.law == "inverse-square":
            q = -reference_load/x**2
            return q, -2*q/g
        if self.law == "persistent":
            q = -reference_load*pinned_force(x,self.scale)
            return q, -2*q*self.scale/(self.gap+self.scale*g)
        if self.law == "exponential":
            q = reference_load*exp(-2*(g-self.gap)/self.scale)
            return q, -2*q/self.scale
        if self.law == "line pair":
            q = reference_load/x
            return q, -q/g
        raise ValueError("unknown force law")

    def equilibrium_gap(self, load, reference_load):
        if min(load, reference_load) <= 0:
            raise ValueError("load magnitudes must be positive")
        ratio = load/reference_load
        if self.law == "inverse-square":
            g = self.gap/sqrt(ratio)
        elif self.law == "persistent":
            if self.scale == 0:
                raise ValueError("constant-force circuit has no unique equilibrium gap")
            g = self.gap*((1+self.scale)/sqrt(ratio)-1)/self.scale
        elif self.law == "exponential":
            g = self.gap - self.scale*log(ratio)/2
        elif self.law == "line pair":
            g = self.gap/ratio
        else:
            raise ValueError("unknown force law")
        if g <= 0:
            raise ValueError("no positive equilibrium gap at this load")
        return g


EDS_PERIOD = 1.
EDS_GAP = GapLaw("3 · EDS, 1 m period","exponential",.03,EDS_PERIOD/(2*pi))
REFERENCE_GAPS = (
    GapLaw("1 · Fe, current","inverse-square",.001),
    GapLaw("2 · Fe, linkage","persistent",.001,.01),
    EDS_GAP,
    GapLaw("4 · Exclusion","exponential",.05,.1),
    GapLaw("5 · Opposed currents","line pair",.05),
)


def two_stream(k, stiffness, mr, ms, v, tr, ts):
    s = Polynomial([0., 1.])  # real variable is omega, with exp(-i omega t)
    dr = stiffness + tr*k**2 - mr*(s-k*v)**2
    ds = stiffness + ts*k**2 - ms*s**2
    return (dr*ds-stiffness**2).roots()


def common_speeds(mr, ms, v, tr, ts):
    mt = mr + ms
    radicand = (tr+ts)/mt - mr*ms*v**2/mt**2
    delta = np.sqrt(complex(radicand))
    return np.array([mr*v/mt-delta, mr*v/mt+delta])


def optical(wavelength=1.55e-6, power=.001, bandwidth=140e3, eta=1.):
    flux = power * wavelength / (H*C)
    return flux, wavelength / (4*pi) * sqrt(bandwidth / (2*eta*flux))


def deposition(flux, yield_per_ion, collection, target_u=26.98154, density=2700.):
    return flux * yield_per_ion * collection * target_u * AMU / density


def pwm(g, g0=.001, lg=.001, ell=.01, volts=10., interval=2e-6):
    return volts * interval / inductance(g, g0, lg, ell)


def table(head, rows):
    """Plain Markdown, also readable as a terminal table."""
    return "\n".join("| " + " | ".join(map(str, row)) + " |"
                     for row in [head, ["---"] * len(head), *rows])


def n(x):
    return f"{x:.4g}"


def tables():
    t = {}
    t["fundamentals"] = table(["Quantity", "SI value in module"],
                              [[name, str(value)] for name,value in
                               (("c (m/s)",C),("h (J s)",H),("ℏ (J s)",HBAR),
                                ("k_B (J/K)",KB),("e (C)",E_CHARGE),
                                ("μ₀ (H/m)",MU),("ε₀ (F/m)",EPS),
                                ("σ_SB (W m⁻² K⁻⁴)",SB),("u (kg)",AMU),
                                ("m_e (kg)",ME),("GM (m³/s²)",GM))])
    t["metals"] = table(["Metal", "77 K", "150 K", "293.15 K", "400 K", "500 K"],
                        [[m, *[n(spec.sigma(temp)/1e6) for temp in (77,150,T_REF,400,500)]]
                         for m, spec in METALS.items()])
    t["structures"] = table(["Axial material", "Strength/density (MJ/kg)", "Wave speed (km/s)",
                             "Ideal hoop (kJ/kg)", "Elastic (kJ/kg)"],
                            [[m,n(s/r/1e6),n(sqrt(e/r)/1000),n(s/(2*r)/1000),
                              n(s**2/(2*e*r)/1000)] for m,(r,s,e) in STRUCTURE.items()])
    t["pressure"] = table(["Field case", "T", "Pressure (MPa)", "Minimum radius (km)"],
                          [[m,n(b),n(pressure(b)/1e6),n(turn_radius(b)/1000)]
                           for m,b in [*((m,x[0]) for m,x in FE.items()),("FeCo upper",FECO_UPPER),
                                       ("Air core",5.),("Air core",10.),("Air core",16.)]])
    rows, deads = [], []
    for radius in RADII:
        f = force(radius)
        for profile in REFERENCE_GAPS:
            g = profile.gap
            _, gradient = profile.force_and_slope(g,f)
            rate = sqrt(abs(gradient)/MR)
            growth = rate if gradient > 0 else 0.
            if profile == EDS_GAP:
                growth = slab_gap_mode(1/profile.scale,.0024,AL,f).real
            rows.append([n(radius/1000),profile.label,n(g*1000),n(gradient/1e6),n(rate),
                         n(growth),n(f*g),n(dead_section(radius,g)[1])])
        for clearance in (.001,.005,.03,.05,.10):
            sec, dist = dead_section(radius,clearance)
            deads.append([n(radius/1000),n(clearance*1000),n(sec*1000),n(dist)])
    t["branches"] = table(["R (km)", "Branch", "Gap (mm)", "Signed slope (MN/m²)",
                           "Static rate magnitude (s⁻¹)", "Gap growth (s⁻¹)", "f₀g₀ (J/m)",
                           "Dead length (m)"], rows)
    t["dead"] = table(["R (km)", "Clearance (mm)", "Time (ms)", "Stream travel (m)"], deads)
    rows = []
    for ell in (0.,.0001,.01,1.):
        freq = sqrt(2*force(RADII[0])/(MR*.001))
        poles = pin_modes(freq,ell,.001,1e-6)
        rows.append([n(ell),n(freq*sqrt(ell/(1+ell))),n(max(poles.real)),
                     n(.001*(1+ell)/1e-6)])
    t["creep"] = table(["Leakage", "Lossless growth (s⁻¹)", "With 1 µΩ (s⁻¹)",
                        "Fixed-gap L/R (s)"], rows)
    rows = []
    for material, spec in METALS.items():
        sigma = spec.sigma(T_REF)
        for p in (.10,1.,10.,100.):
            k, d = 2*pi/p, .0024
            lift, loss = slab(k,d,sigma)
            rows.append([material,n(p),n(skin(sigma,k*V)*1000),n(lift),n(loss),
                         n(force(RADII[0])*loss/1000),n(force(RADII[1])*loss/1000),
                         n(pi*MR*V**2*loss/1e9)])
    t["slab"] = table(["Metal", "p (m)", "Skin depth (mm)", "Image lift fraction",
                       "P/F (m/s)", "14 km (kW/m)", "6 km (kW/m)", "Half-turn (GW)"], rows)
    rows = []
    for temp in (77.,T_REF,500.):
        for m,spec in METALS.items():
            depth = MR/(spec.density*W)
            floor = sheet_speed(spec.sigma(temp),depth)
            rows.append([m,f"{temp:g}",n(depth*1000),n(floor),
                         n(force(RADII[0])*floor/1000),n(force(RADII[1])*floor/1000),
                         n(pi*MR*V**2*floor/1e9)])
    t["floor"] = table(["Metal", "K", "Maximum d (mm)", "P/F floor (m/s)",
                        "14 km (kW/m)", "6 km (kW/m)", "Half-turn (GW)"], rows)
    rows = []
    for temp in (20.,40.,65.,77.):
        rows.append([n(temp),*[n(rebco_je(b,temp)/1e6) for b in (0.,2.,10.)],
                     n(np.interp(temp,REBCO_T,REBCO_BIRR)),n(heat_out(temp)),n(fridge(temp))])
    t["cryo"] = table(["K","Jₑ(0 T)", "Jₑ(2 T)", "Jₑ(10 T)", "Bᵢᵣᵣ,⊥ (T)",
                       "Net outgoing W/m to 40 K", "Wall W per cold W"], rows)
    t["stack"] = table(["B (T)", "K (MA/m)", "Active thickness (mm)", "Active kg/m"],
                       [[n(b),n(b/MU/1e6),n(b/MU/JE_OP*1000),n(b/MU/JE_OP*W*STACK_DENSITY)]
                        for b in [*(field_for(force(r)) for r in RADII),10.]])
    t["ripple"] = table(["Peak ripple (mT)", "Isolated stripes/tape", "W/m at pitch 0.1 m",
                         "Required radiating K at fixed loss", "P/F at 42 kN/m (m/s)"],
                        [[n(b*1000),fil,n(sc_ripple(b,stripes=fil)),
                          n(equilibrium(sc_ripple(b,stripes=fil))),n(sc_ripple(b,stripes=fil)/42000)]
                         for b in (.0001,.001,.01) for fil in (1,10)])
    rows = []
    for r in (6.46e6,6.68e6):
        grav = GM/r**2
        for v in (9000.,14000.):
            f = ring_load(r,v)
            time = sqrt(2*.05/(f/MR))
            rows.append([n(r/1e6),n(v/1000),n(grav),n(f),n(f/grav),
                         n(70/(f/MR)),n(50000/(f/MR)),n(time*1000),n(v*time)])
    t["ring"] = table(["R (Mm)", "v (km/s)", "g (m/s²)", "Lift (N/m)", "Sheath kg/m",
                       "Rotor kg/m for 70 N/m", "for 50 kN/m", "50 mm (ms)", "Travel (m)"],rows)
    t["buffers"] = table(["Bus droop", "Energy fraction, linear", "BOPP 250 MV/m (J/kg)",
                          "BOPP 400 MV/m (J/kg)", "PLZT example (J/kg)"],
                         [[n(d),n(d*(2-d)),n(bopp(BOPP_CYCLE[0],d)),n(bopp(BOPP_CYCLE[1],d)),
                           n(plzt(d))] for d in (.1,.3,.5,.7)])
    radius, speed = 6.46e6, 14000.
    accel = ring_load(radius,speed,mass=1.)
    ring_rows = []
    for load in (70.,50000.):
        mass = load/accel
        for branch, profile in enumerate(REFERENCE_GAPS,1):
            g = profile.gap
            _, gradient = profile.force_and_slope(g,load)
            rate = sqrt(abs(gradient)/mass)
            ring_rows.append([n(load),branch,n(field_for(load)),n(gradient/1000),
                              n(rate),n(load*g),n(sqrt(2*g/accel)*1000)])
    t["ringbranches"] = table(["Load (N/m)","Branch","Equiv. B (T)","K_g (kN/m²)",
                               "Static rate (s⁻¹)","f₀g₀ (J/m)","Clearance time (ms)"],
                              ring_rows)
    t["bandwidth"] = table(["R (km)", "Attractive law", "3σ (rad/s)", "3σ/(2π) (Hz)",
                            "Delay for π/4 at crossover (µs)"],
                           [[n(r/1000),label,n(3*s),n(3*s/(2*pi)),n(pi/(12*s)*1e6)]
                            for r in RADII for label,coefficient in
                            (("Fixed I",1.),("Persistent, ℓ=0.01",.01/1.01))
                            for s in [sqrt(2*force(r)*coefficient/(MR*.001))]])
    t["dragmap"] = table(["Branch", "Ideal smooth P/F (m/s)", "Example with pitch 0.1 m (m/s)",
                          "Quantity determining the example"],
                         [["Fe, fixed I","0",n(iron_ripple(.001,V/PERIOD)/force(RADII[0])),
                           "1 mT minor loop + eddy currents"],
                          ["Fe, linkage","0",n(iron_ripple(.001,V/PERIOD)/force(RADII[0])),
                           "Same actual iron ripple, bias winding loss additional"],
                          ["Al EDS","No steady lift",n(slab(2*pi/PERIOD,.0024,AL)[1]),
                           "2.4 mm plate, 293.15 K, harmonic supplies all lift"],
                          ["SC exclusion","0",n(sc_ripple(.001)/force(RADII[0])),
                           "50 tape m/m, 1 mT perpendicular ripple"],
                          ["SC current pair","0",n(sc_ripple(.001)/force(RADII[0])),
                           "Same magnetization-only benchmark; transport loss depends on bias"]])
    return t


def guide_force(phi, gradient, stored_linkage, induct):
    return (stored_linkage - phi) * gradient / induct


def pair_force(product, g):
    return -MU * product / (2*pi*g)


def capture_energy(q, g0, boundary, load):
    """Barrier relative to equilibrium for signed opening force q and constant load."""
    return quad(lambda g: load-q(g),g0,boundary)[0]


def persistent_stiffness(inductance_matrix, first, second, currents):
    """Force and slope with conserved linkages in linear coupled circuits."""
    gradient = first @ currents
    return (currents @ gradient / 2,
            currents @ second @ currents / 2
            - gradient @ np.linalg.solve(inductance_matrix, gradient))


def shaped_reluctance(g, area, bypass_gap, overlap, area_slope, g0):
    available = overlap - area_slope*(g-g0)
    return (g/area + bypass_gap/available)/MU


def slab_energy(load, g, k, image_fraction):
    """Time-mean field inventory per metre for one sinusoidal source sheet."""
    return load*(np.exp(2*k*g)/image_fraction-1)/(2*k)


def controller_gains(mass, stiffness, natural, damping):
    return stiffness+mass*natural**2, 2*damping*mass*natural


def thermal_time(initial, final, capacity, net_heating):
    """Integrate an available positive net heat input, per path metre."""
    return quad(lambda t: capacity(t)/net_heating(t),initial,final)[0]


def trim_inductance(trim, mutual, bias):
    return trim - mutual**2/bias


def ancillary():
    f = force(RADII[0])
    g, lg, ell = .001, .001, .01
    omega = sqrt(2*f/(MR*g))
    flux, noise = optical()
    electron_radius = E_CHARGE**2/(4*pi*EPS*ME*C**2)
    volume = .20 * .10  # Example field cross-section in square metres.
    massflow = MR*V
    kinetic_flux = massflow*V**2/2
    sample_draw = 1e6
    ms = (ring_load(6.46e6,V)-1e6/6.46e6)/(GM/6.46e6**2)
    ring_k = 2*pi/10000
    poles = two_stream(ring_k,1e5,MR,ms,V,0.,1e6)
    slope = pwm(g)/(g*(1+ell))
    wc = 2*pi*V/PERIOD
    wire_i = sqrt(f / pair_force(-1.,.05))
    test_depth = .0001
    thin_modes = eds_modes_thin(2*pi,test_depth,AL,f)
    return {
        "Kinetic energy (MJ/m)": MR*V**2/2e6,
        "Mass flow (kg/s)": massflow, "Kinetic flux (TW)": kinetic_flux/1e12,
        "1 MW extraction fraction": sample_draw/kinetic_flux,
        "1 MW speed decrement (m/s)": V*(sample_draw/kinetic_flux)/(1+sqrt(1-sample_draw/kinetic_flux)),
        "Stream orbit, 6.46 Mm circumference / 14 km/s (s)": 2*pi*6.46e6/V,
        "5 t at 11 km/s (GJ)": 5000*11000**2/2e9,
        "10 t at 11 km/s (GJ)": 10000*11000**2/2e9,
        "10 t at 11 km/s, 10 m/s² tangential (GW)": 10000*11000*10/1e9,
        "10 t at 11 km/s, radial outward reaction at 6.46 Mm (kN)":
            10000*(11000**2/6.46e6-GM/6.46e6**2)/1000,
        "Two-stream sample growth (1/s)": max(poles.imag),
        "Two-stream long-wave tension threshold (MN)": MR*ms/(MR+ms)*V**2/1e6,
        "Attraction example crossover 3 sigma (rad/s)": 3*omega,
        "Attraction delay for 45 degrees at crossover (µs)": pi/(4*3*omega)*1e6,
        "Air-gap ampere-turns, 1 mm at 42 kN/m": field_for(f)*g/MU,
        "Gap for one metre tangent travel at R=6 km (µm)": 1/(hypot(6000.,1.)+6000)*1e6,
        "Leakage example, area ratio .1, path 20 mm, gap 1 mm": leakage(.1,.020,.001),
        "Pair equal current magnitude at 42 kN/m (kA)": wire_i/1000,
        "Pair equal current magnitude at 98 kN/m (kA)": sqrt(2*pi*.05*force(6000)/MU)/1000,
        "Exclusion barrier to +50 mm at 42 kN/m (J/m)":
            capture_energy(lambda x: f*exp(-2*(x-.05)/.1),.05,.10,f),
        "2.4 mm Al sheet asymptote (m/s)": sheet_speed(AL,.0024),
        "EDS source-sheet field energy at 42 kN/m, 30 mm, 1 m period (J/m)":
            slab_energy(f,.03,2*pi,slab(2*pi,.0024,AL)[0]),
        "EDS Rmin at 2 T effective perfect-image field, 1 m period (km)":
            turn_radius(2.,utilization=slab(2*pi,.0024,AL)[0])/1000,
        "Pair Rmin at opposed 100 kA currents, 50 mm (km)":
            MR*V**2/pair_force(-1e10,.05)/1000,
        "1 s fixed-guide crossing, 50 mm: permissible excess lift (N/m)": MR*2*.05/1.**2,
        "Ideal retained-force time to 99%, tau=1000 s (s)": -.5*1000*log(.99),
        "Thermal time for 1 K at 100 J/(m K), net 0.1 W/m (s)":
            thermal_time(50.,51.,lambda t:100.,lambda t:.1),
        "Thin Al 0.1 mm, 1 m pitch maximum growth (1/s)": max(thin_modes.real),
        "Maximum radiation at 500 K to 300 K, example area (W/m)": heat_out(500.,300.),
        "Total drag heat for example thin-sheet 70 N/m (kW/m)": 70*sheet_speed(AL,.0024)/1000,
        "SC pure transport 20% bipolar ripple at carrier, 50 tape m/m (W/m)":
            50*V/PERIOD*transport_loss(.2),
        "Free-air gap ampere-turns for 10 T over 50 mm": 10*.05/MU,
        "Fe ripple loss, minor-loop example (W/m)": iron_ripple(.001,V/PERIOD),
        "Fe ripple P/F, 42 kN/m (m/s)": iron_ripple(.001,V/PERIOD)/f,
        "Fe ripple lamination skin depth, mu_r=100 (µm)": sqrt(2*4.7e-7/(100*MU*wc))*1e6,
        "4.2 K wall watts per cold watt": fridge(4.2),
        "42 kN/m screen at 500 A/mm², current-sharing T (K)":
            sharing_temperature(field_for(f),JE_OP),
        "98 kN/m screen at 500 A/mm², current-sharing T (K)":
            sharing_temperature(field_for(force(6000.)),JE_OP),
        "42 kN/m screen, radiative budget at current sharing (W/m)":
            heat_out(sharing_temperature(field_for(f),JE_OP)),
        "98 kN/m screen, radiative budget at current sharing (W/m)":
            heat_out(sharing_temperature(field_for(force(6000.)),JE_OP)),
        "77 K hot view fraction at zero internal heat": (77**4-40**4)/(300**4-40**4),
        "77 K peak ripple budget at 50 tape m/m (mT)":
            brentq(lambda b: sc_ripple(b)-heat_out(77.),1e-8,.01)*1000,
        "BOPP breakdown range low (J/kg)": bopp(BOPP_BD[0],1.),
        "BOPP breakdown range high (J/kg)": bopp(BOPP_BD[1],1.),
        "Inductor energy, 10 T over 0.02 m² (MJ/m)": pressure(10.)*volume/1e6,
        "Inductor usable fraction for 10% current swing": 1-.9**2,
        "Constant-force stroke 50 mm (J/m)": f*.05,
        "Zero-preload linear spring 50 mm to 42 kN/m (J/m)": f*.05/2,
        "2.1 kJ pulse BOPP mass at 400 MV/m, 30% droop (kg)": f*.05/bopp(400e6,.3),
        "2.1 kJ pulse at 1 MW (ms)": f*.05/sample_draw*1000,
        "Equal-gain PWM ripple (mA; 10 V net, 2 µs)": pwm(g)*1000,
        "Ripple sensitivity (A/m)": slope,
        "Gap-equivalent 10 µA ripple error (µm)": 1e-5/slope*1e6,
        "Detected photon flux at unit efficiency (1/s)": flux,
        "Ideal rms displacement (pm)": noise*1e12,
        "Projectile mass for 60 eV at stream speed (u)": 120*E_CHARGE/V**2/AMU,
        "Net condensate at example flux and yield (nm/day)":
            deposition(1e16,.05,.10)*1e9*86400,
        "Double-pass gap error for electron column 1e15/m² (nm)":
            -electron_radius*(1.55e-6)**2/(2*pi)*1e15*1e9,
    }


def check():
    close = np.testing.assert_allclose
    close(MU*EPS*C**2,1.)
    close(SB,pi**2*KB**4/(60*HBAR**3*C**2))
    close([force(r) for r in RADII],[42000.,98000.])
    for name,spec in METALS.items():
        close(spec.sigma(T_REF)*spec.resistivity_ref,1.)
        assert spec.sigma(77)>spec.sigma(T_REF)>spec.sigma(500)>0
    for r in RADII:
        close(turn_radius(field_for(force(r))),r)
        t,l = dead_section(r,.05)
        close((V*t)**2,.05*(2*r+.05))
        close(l,sqrt(.1*r),rtol=3e-6)
    g0,lg = .001,.002
    for ell in (0.,1e-6,.01,1.,1e6):
        for x in (.3,.95,1.,1.8,5.):
            i = pinned_current(x,ell)
            close(inductance(x*g0,g0,lg,ell)*i,lg*(1+ell))
            close(pinned_force(x,ell),(i/x)**2)
            close(.5*i**2*d_inductance(x*g0,g0,lg)/(-lg/(2*g0)),pinned_force(x,ell))
        step = 1e-4
        close((pinned_force(1+step,ell)-pinned_force(1-step,ell))/(2*step),
              -2*ell/(1+ell),atol=2e-12,rtol=1e-7)
    close(pinned_force(.3,0),1.)
    close(pinned_force(.3,1e10),1/.3**2)
    modes = pin_modes(100.,.01,lg,0.)
    close(sorted(modes),[-100*sqrt(.01/1.01),0,100*sqrt(.01/1.01)])
    tiny_r = 1e-12
    modes = sorted(pin_modes(100.,.01,lg,tiny_r))
    close(modes[1],-tiny_r/(lg*.01))
    close(max(pin_modes(100.,0.,lg,tiny_r).real),(100**2*tiny_r/lg)**(1/3),rtol=2e-6)
    # A decreasing overlap in series with the normal gap gives convex reluctance.
    reluctance = lambda x: shaped_reluctance(x,1.,1.,1.,1.,1.)
    assert reluctance(1.001)+reluctance(.999)-2*reluctance(1.)>0
    k = 2*pi
    for d in (1e-6,1e-4,.0024,.03):
        sigma = AL
        r, loss = slab(k,d,sigma)
        assert 0 < r < 1 and loss >= sheet_speed(sigma,d)*(1-1e-8)
        rlong, vlong = slab(k*1e-8,d,sigma)
        close(vlong,sheet_speed(sigma,d),rtol=1e-6)
        close(rlong,1/(1+(sheet_speed(sigma,d)/V)**2),rtol=1e-6)
    omega = k*V
    delta = skin(AL,omega)
    half_image, half_loss = slab(k,30*delta,AL)
    q = np.sqrt(k**2+1j*MU*AL*omega)
    close(half_image,((q-k)/(q+k)).real)
    close(half_loss,omega/q.imag)
    close(half_loss,omega*delta,rtol=1e-5)
    close(reflection(k,0.,AL,.0024),0.)
    thin = eds_modes_thin(k,1e-6,AL,42000)
    mechanical = slab_gap_mode(k,1e-6,AL,42000)
    close(min(abs(thin-mechanical)),0.,atol=.002)
    for r in RADII:
        close(pi*r*force(r),pi*MR*V**2)
    for g in (.04,.05,.06):
        phi = exp(-g/.1)
        close(guide_force(phi,-phi/.1,0.,.5),phi**2/.05)
        assert pair_force(-1,g)>0
    for profile in REFERENCE_GAPS:
        for g in (.9*profile.gap,profile.gap,1.1*profile.gap):
            q,gradient = profile.force_and_slope(g,42000.)
            close(profile.equilibrium_gap(abs(q),42000.),g)
            step = g*1e-5
            high = profile.force_and_slope(g+step,42000.)[0]
            low = profile.force_and_slope(g-step,42000.)[0]
            close((high-low)/(2*step),gradient,rtol=1e-7)
    close(transport_loss(.0001)*16,transport_loss(.0002))
    close(transport_loss(1.),MU*200**2/pi*(2*log(2)-1))
    assert capture_energy(lambda g: exp(-2*(g-1)),1.,.9,1.)>0
    assert rebco_je(7.,77.)==0 and rebco_je(2.,20.)>rebco_je(2.,77.)
    assert rebco_je(2.,77.,pi/2)>rebco_je(2.,77.)
    induct = np.array([[1.,.2],[.2,2.]])
    first = np.array([[0.,-.1],[-.1,0.]])
    second = np.array([[0.,.15],[.15,0.]])
    currents = np.array([2.,-1.])
    linkage = induct @ currents
    q0,stiff = persistent_stiffness(induct,first,second,currents)
    def energy(x):
        matrix = induct + x*first + x**2*second/2
        return linkage @ np.linalg.solve(matrix,linkage)/2
    step = .0003
    close((energy(-step)-energy(step))/(2*step),q0,rtol=1e-6)
    close((2*energy(0)-energy(step)-energy(-step))/step**2,stiff,rtol=1e-6)
    close(trim_inductance(2.,sqrt(2.),1.),0.,atol=1e-14)
    close(slab_energy(42.,.05,1e-5,1.),42*.05,rtol=1e-6)
    kp,kd = controller_gains(3.,100.,10.,1.)
    close(np.roots([3.,kd,kp-100.]),[-10.,-10.])
    close(tape_loss(1e-8)*16,tape_loss(2e-8))
    close(tape_loss(50.)/(200*.004*50.),1.,rtol=.001)
    close(tape_loss(.001,stripes=10)*10,tape_loss(.001))
    close(equilibrium(0.),40.)
    close(heat_out(equilibrium(.1)),.1)
    close(fridge(300.),0.)
    for d in (.0,.1,.3,.5,.7,1.):
        close(bopp(400e6,d),bopp(400e6,1.)*(1-(1-d)**2))
        lo = (1-d)*PLZT_TOP
        points = [e for e in (PLZT_E1,PLZT_E2) if lo<e<PLZT_TOP]
        integ = quad(lambda e:e*(EPS*PLZT_ER+(PLZT_DP/(PLZT_E2-PLZT_E1)
                     if PLZT_E1<e<PLZT_E2 else 0.)),lo,PLZT_TOP,points=points)[0]
        close(plzt(d),integ/PLZT_RHO)
    close(ring_load(6.46e6,sqrt(GM/6.46e6)),0.,atol=1e-12)
    close(ring_balance(6.46e6,V,ring_load(6.46e6,V)/(GM/6.46e6**2)),MR)
    for tr in (0.,1e9):
        ksmall = .00001
        roots = two_stream(ksmall,1e5,MR,6.,V,tr,1e6)
        pair = sorted(roots,key=abs)[:2]
        for c in common_speeds(MR,6.,V,tr,1e6):
            assert min(abs(np.array(pair)/ksmall-c))<.005*abs(c)
    close((pwm(g0+1e-8)-pwm(g0-1e-8))/2e-8,pwm(g0)/(g0*1.01))
    close(optical(power=.004)[1]*2,optical()[1])
    close(optical(bandwidth=4*140e3)[1],2*optical()[1])
    close(deposition(0.,.05,1.),0.)


def main():
    check()
    for name,block in tables().items():
        print(f"\n{name.upper()}\n\n{block}")
    print("\nADDITIONAL REFERENCE VALUES\n")
    for label,value in ancillary().items():
        print(f"{label:60s} {value:.6g}")
    print("\nAnalytical checks passed.")


if __name__ == "__main__":
    main()
