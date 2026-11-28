> **Provenance:** Nonlinear $1/g^2$ deflector dropout envelope and moving-load draft by **Grok** (Wave 1; process hung idle after writing `dropout_results.json` and `sled_results.json` and was stopped cleanly by PID file). **Verification note:** The rigid-deflector `OPEN` and `STUCK-ON` RK45 dropout counts below (`M = 9, 16, 24, 30` and `M = 39, 27, 17, 13` on D14) match exact closed-form first-integral theorems in `docs/04-nonlinear-dynamics-and-faults.md` cell-for-cell; however, Grok's `sled_transit.py` omitted sheath tension $T_s k^2$ and applied the sled load to the sheath rather than the rotor (corrected in `src/nonlinear_sim.py`).

# Launch-loop failure envelope and sled-transit wave drag

Partial write. Equations are fixed; numerical tables are filled as the solvers finish. All calculations live in this directory (`dropout_envelope.py`, `sled_transit.py`). Nothing outside this directory is read or written.

Parameters are the ones in the brief, interpreted with Lofstrom's 2009 gap law (the attractive deflector, flux crossing the gap twice):

\[
f = f_\mathrm{ref}\left(\frac{I}{I_0}\right)^2\left(\frac{g_0}{g}\right)^2,
\qquad
B=\frac{\mu_0 I}{2g},
\qquad
f=\frac{W_p B^2}{\mu_0}.
\]

Stored gap energy per length is \(u=f\,g\). Lossless coil power per length at fixed geometry is \(P=g\,\partial f/\partial t\).

## 1. Deflector dropout — model

Rotor speed \(v_r=14000\,\mathrm{m/s}\), \(m_r=3\,\mathrm{kg/m}\), \(EI_r=25100\,\mathrm{N\cdot m^2}\).

Centripetal acceleration demanded by a rigid circular deflector:

\[
a_0=\frac{v_r^2}{R_D},\qquad f_0=m_r a_0.
\]

| \(R_D\) | \(a_0\) | \(f_0\) |
|---|---|---|
| 14 km | \(14000\,\mathrm{m/s^2}\) (exactly \(v_r^2/R_D\)) | \(42.0\,\mathrm{kN/m}\) |
| 6 km | \(32666.7\,\mathrm{m/s^2}\) | \(98.0\,\mathrm{kN/m}\) |

Gap coordinate: \(g=g_0+\eta\), \(\eta>0\) outward (gap opens, rotor toward the outer wall). Collision when \(|\eta|\ge g_0=1\,\mathrm{mm}\). Block pitch \(d=0.10\,\mathrm{m}\).

Material acceleration of the rotor (lab-Eulerian form is the axially moving beam):

\[
\left(\partial_t+v_r\partial_s\right)^2\eta
  = a_0\left[1-u\left(\frac{g_0}{g_0+\eta}\right)^2\right]
  -\frac{EI_r}{m_r}\partial_s^4\eta,
\]

where \(u=(I/I_0)^2\in[0,\chi]\) on a healthy block, \(u=0\) on an OPEN block, and \(u=\chi\) on a STUCK-ON block. Steady streaming (\(\partial_t=0\)) collapses to

\[
v_r^2\eta''
  = a_0\left[1-u(s)\left(\frac{g_0}{g_0+\eta}\right)^2\right]
  -\frac{EI_r}{m_r}\eta''''.
\]

At fixed bias \(u=1\) the gap law is a negative spring. Linearized growth rate

\[
\gamma=\sqrt{\frac{2a_0}{g_0}},\qquad
\tau=1/\gamma,\qquad
\ell_\gamma=v_r/\gamma.
\]

Healthy control inverts the gap law and applies critical damping in the material frame, then saturates and slew-limits:

\[
a_\mathrm{des}=-\omega_n^2\eta-2\zeta\omega_n\,w,
\quad\zeta=1,
\quad
u_\mathrm{cmd}=\mathrm{clip}\!\left[\left(\frac{g}{g_0}\right)^2\left(1-\frac{a_\mathrm{des}}{a_0}\right),\,0,\,\chi\right],
\]

with transverse material velocity \(w=(\partial_t+v_r\partial_s)\eta\). Bandwidth used: \(\omega_n=\sqrt{a_0/g_0}=\gamma/\sqrt{2}\).

Force headroom collapses as the gap opens. Even at \(u=\chi\) the outward motion becomes unrecoverable past

\[
\eta_\mathrm{sep}=g_0(\sqrt{\chi}-1),
\]

because that is where \(\chi(g_0/g)^2=1\). For \(\chi\le 4\), \(\eta_\mathrm{sep}\le g_0\): the rotor hits a separatrix before the outer wall. For \(\chi>4\) the wall at \(+g_0\) is still inside the recoverable region, but authority there is only \(a_0(\chi/4-1)\).

A coil held at a steady current has \(\mathrm{d}I/\mathrm{d}t=0\). Slew therefore does not bind on the steady streaming solution. It binds on the switch-on transient (failed coils leave the bias, healthy coils have to move). Both limits are computed. Slew is a hard rate limit \(|\mathrm{d}(I/I_0)/\mathrm{d}t|\le\sqrt{\chi}/\tau_\mathrm{slew}\).

Iron saturation sidebar (not a substitute for the \(\chi\) sweep): \(B_\mathrm{sat}=2.0\,\mathrm{T}\) and a pole width that fits a 5 cm rotor cap the real \(\chi\). Reported next to the kinematic envelope so an infeasible amplifier gain is not mistaken for a survivable one.

## 2. Launch-track dropout — model

On the elevated track the same rotor supports the sheath, \(m_s=7.1\,\mathrm{kg/m}\), \(g_0=10\,\mathrm{mm}\), block pitch \(2\,\mathrm{m}\). Nominal magnet force is the sheath weight, not the deflector centripetal load:

\[
f_0=m_s g,\qquad a_0=f_0/m_r=(m_s/m_r)g\approx 23.2\,\mathrm{m/s^2}.
\]

(The 80 km figure is the classic altitude. It is not a deflector radius. Reaching \(10.5\,\mathrm{km/s}\) at \(30\,\mathrm{m/s^2}\) takes \(1.84\times 10^3\,\mathrm{km}\), so an 80 km *long* track at that acceleration only reaches \(\sim 2.2\,\mathrm{km/s}\). Local gap dynamics do not depend on that global length.)

Sheath deviation \(\zeta_s\) (up positive) and rotor deviation \(\zeta_r\):

\[
\begin{aligned}
D_t^2\zeta_r
  &= a_0\left[1-u\left(\frac{g_0}{g}\right)^2\right]-\frac{EI_r}{m_r}\partial_s^4\zeta_r,\\
\partial_t^2\zeta_s
  &= g\left[u\left(\frac{g_0}{g}\right)^2-1\right]-\frac{EI_s}{m_s}\partial_s^4\zeta_s,
\end{aligned}
\]

\(g=g_0+\zeta_r-\zeta_s\). OPEN is \(u=0\). STUCK-ON is \(u=\chi\). A third case, servo dead with bias frozen at \(u=1\), is the actual negative-spring controller dropout and is reported beside the two requested cases. \(EI_s\) is not in the brief; the worst case \(EI_s=0\) (sheath segments inertially independent) is the baseline, with a tube estimate beside it.

## 3. Sled transit — model

Total gravitating and accelerated mass \(M=5000+2000=7000\,\mathrm{kg}\). Horizontal thrust \(F_x=M\cdot 30\,\mathrm{m/s^2}=2.10\times 10^5\,\mathrm{N}\). Vertical load, positive downward:

\[
F_z(V_p)=M g\left(1-\left(\frac{V_p}{7400}\right)^2\right).
\]

Sign reversal at \(V_p=V_\mathrm{orb}\) is real: above that speed the sled must be held *down*. Attractive one-sided coils cannot do that; the required force goes negative and a hold-down or a second pole face is mandatory. That is reported, not smoothed over.

Deviations from the nominal arch (sheath weight already balanced by \(f_0\)):

\[
\begin{aligned}
m_r(\partial_t+v_r\partial_x)^2 z_r+EI_r\partial_x^4 z_r &= -\delta f,\\
m_s\partial_t^2 z_s+EI_s\partial_x^4 z_s &= \delta f-p(x,t).
\end{aligned}
\]

Active spacing: \(\eta=z_r-z_s\), \(\delta f=K\eta+C\partial_t\eta\), with \(C\) set to critical damping of the reduced-mass gap oscillator. A stationary pattern in the sled frame \(\xi=x-V_p t\) is solved by Fourier transform. Resonance is a real \(k\) with \(\Delta(k,\omega=k V_p)=0\). Cerenkov (wave) drag is the fore-aft asymmetry,

\[
F_d=\int p(\xi)\,\partial_\xi z_s\,\mathrm{d}\xi,
\]

which vanishes identically for an even response and equals radiated wake power over \(V_p\) when a wake exists. Suspension-coil electrical power per length from the gap energy identity \(u=fg\) is

\[
P_e=-V_p\, g\, \partial_\xi f.
\]

Net \(\int P_e\) is the real power (must match \(F_d V_p\) plus rotor/sheath kinetic flux). Peak \(|P_e|\) is the reactive burst in kVA/m. Propulsion slip power is separate and exact:

\[
P_\mathrm{slip}=F_x(v_r-V_p),\qquad P_\mathrm{vehicle}=F_x V_p,\qquad P_\mathrm{rotor}=F_x v_r.
\]

Dispersion (undamped) is the quartic given in `sled_transit.py`; phase and group velocities are roots of that quartic, not a fit.

## Status

Steady deflector trajectories already show the nonlinear gap law cutting `M` well below the constant-acceleration estimate (open, `R=14 km`, `χ=1.5` survives `M=9` blocks, crest `0.13 mm`, separatrix at `0.225 mm`). Full tables are being written by `dropout_envelope.py` and `sled_transit.py`.


## Verified `dropout_envelope.py` Run Output (Deflector Section)

```text
SAT [
  {
    "R_km": 14.0,
    "Wp_m": 0.02,
    "f0_kN_per_m": 42.0,
    "B0_T": 1.6244807875181,
    "chi_at_2T": 1.5157613627799558
  },
  {
    "R_km": 14.0,
    "Wp_m": 0.04,
    "f0_kN_per_m": 42.0,
    "B0_T": 1.1486813807613117,
    "chi_at_2T": 3.03152272555991
  },
  {
    "R_km": 6.0,
    "Wp_m": 0.04,
    "f0_kN_per_m": 98.0,
    "B0_T": 1.7546397922417003,
    "chi_at_2T": 1.2992240252399623
  },
  {
    "R_km": 14.0,
    "Wp_m": 0.066,
    "f0_kN_per_m": 42.0,
    "B0_T": 0.8942472421006813,
    "chi_at_2T": 5.002012497173854
  }
]
TAU [
  {
    "R_km": 14.0,
    "P_MW": 100.0,
    "U_J_per_m": 42.0,
    "p_ohm_W_per_m": 2273.6420441699333,
    "tau_LR_s": 0.036945129606215966,
    "arc_m": 43982.2971502571
  },
  {
    "R_km": 6.0,
    "P_MW": 100.0,
    "U_J_per_m": 98.0,
    "p_ohm_W_per_m": 5305.164769729845,
    "tau_LR_s": 0.036945129606215966,
    "arc_m": 18849.55592153876
  },
  {
    "R_km": 14.0,
    "P_MW": 40.0,
    "U_J_per_m": 42.0,
    "p_ohm_W_per_m": 909.4568176679734,
    "tau_LR_s": 0.09236282401553991,
    "arc_m": 43982.2971502571
  }
]
DEF open R 14000.0 chi 1.5 M 9 est 30.55 prim_mm 0.1278 sec_um 0.44 next True True True
DEF open R 14000.0 chi 2.0 M 16 est 37.42 prim_mm 0.3407 sec_um 1.48 next True True True
DEF open R 14000.0 chi 2.5 M 20 est 40.99 prim_mm 0.3937 sec_um 1.45 next True True True
DEF open R 14000.0 chi 3.0 M 24 est 43.2 prim_mm 0.5396 sec_um 2.12 next True True True
DEF open R 14000.0 chi 4.0 M 30 est 45.83 prim_mm 0.7807 sec_um 3.27 next True True True
DEF open R 14000.0 chi 5.0 M 34 est 47.33 prim_mm 0.8815 sec_um 3.41 next True False True
DEF stuck R 14000.0 chi 1.5 M 39 est 61.1 prim_mm -0.91 sec_um -3.21 next True False True
DEF stuck R 14000.0 chi 2.0 M 27 est 37.42 prim_mm -0.9428 sec_um -3.41 next True False True
DEF stuck R 14000.0 chi 2.5 M 21 est 27.33 prim_mm -0.9505 sec_um -3.49 next True False True
DEF stuck R 14000.0 chi 3.0 M 17 est 21.6 prim_mm -0.9076 sec_um -3.33 next True False True
DEF stuck R 14000.0 chi 4.0 M 13 est 15.28 prim_mm -0.9886 sec_um -3.74 next True False True
DEF stuck R 14000.0 chi 5.0 M 10 est 11.83 prim_mm -0.8994 sec_um -3.36 next True False True
DEF open R 6000.0 chi 1.5 M 6 est 20.0 prim_mm 0.1367 sec_um 0.44 next True True True
DEF open R 6000.0 chi 2.0 M 10 est 24.49 prim_mm 0.2645 sec_um 0.87 next True True True
DEF open R 6000.0 chi 2.5 M 13 est 26.83 prim_mm 0.3807 sec_um 1.26 next True True True
DEF open R 6000.0 chi 3.0 M 16 est 28.28 prim_mm 0.6154 sec_um 2.56 next True True True
DEF open R 6000.0 chi 4.0 M 19 est 30.0 prim_mm 0.6485 sec_um 2.14 next True True True
DEF open R 6000.0 chi 5.0 M 22 est 30.98 prim_mm 0.8286 sec_um 2.8 next True False True
DEF stuck R 6000.0 chi 1.5 M 26 est 40.0 prim_mm -0.9911 sec_um -3.26 next True False True
DEF stuck R 6000.0 chi 2.0 M 17 est 24.49 prim_mm -0.8202 sec_um -2.65 next True False True
DEF stuck R 6000.0 chi 2.5 M 13 est 17.89 prim_mm -0.7968 sec_um -2.59 next True False True
DEF stuck R 6000.0 chi 3.0 M 11 est 14.14 prim_mm -0.8769 sec_um -2.93 next True False True
DEF stuck R 6000.0 chi 4.0 M 8 est 10.0 prim_mm -0.8372 sec_um -2.81 next True False True
DEF stuck R 6000.0 chi 5.0 M 6 est 7.75 prim_mm -0.7249 sec_um -2.39 next True False True
EI {'max_no_ei_mm': 0.0028702223741614748, 'max_ei_mm': 0.0028800264757404036, 'delta_um': 0.009804101578929069, 'R': 14000.0, 'mode': 'open', 'chi': 2.0, 'M': 2}
EI {'max_no_ei_mm': 0.007168600688946902, 'max_ei_mm': 0.007627893176094575, 'delta_um': 0.45929248714767296, 'R': 14000.0, 'mode': 'open', 'chi': 5.0, 'M': 4}
EI {'max_no_ei_mm': 0.0028641004213808253, 'max_ei_mm': 0.002873917762273581, 'delta_um': 0.009817340892755896, 'R': 14000.0, 'mode': 'stuck', 'chi': 2.0, 'M': 2}
EI {'max_no_ei_mm': 0.00929214124415064, 'max_ei_mm': 0.0101024937664573, 'delta_um': 0.8103525223066601, 'R': 6000.0, 'mode': 'open', 'chi': 5.0, 'M': 3}
SLEW open chi 1.5 tau 0.0 M 9 prim 0.1278
```
