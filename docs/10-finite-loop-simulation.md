> **Provenance:** model, design scan and runs by **Claude Fable 5.2** (wave 3). Material numbers are taken from
> `docs/02`, `docs/05` (GPT-6.2 Astra), `docs/07` and `docs/09` (Kimi) and are named where used.

# A closed finite launch loop in the time domain

This note asks one question of one model: build a whole loop with ends, run it up from rest, put a vehicle on
it, and see what gives way first. The model is [`src/loop_sim.py`](../src/loop_sim.py); the linear scan that
chose its control law is [`src/track_design.py`](../src/track_design.py).

**What gave way, in order of appearance.**

1. *The junction between a turn and a track.* The repulsive suspension in the 14 km turn bounces at
   $\Omega_D = 626$ rad/s; the lofted track's bounces at 13.5 rad/s (horizontal) and 25.2 rad/s (vertical). A
   bounce of amplitude $A$ in the turn leaves it as a transverse velocity $\Omega_D A$ and becomes an excursion
   $(\Omega_D/\Omega_T)A$ on the track: 25 to 46 times larger. The track accepts a pointing error of
   $\Omega_T g_0/v = 4.8\times10^{-5}$ rad. Every run of the full loop, including one with
   perfect fields, lost its 50 mm gap on a track within 120 m of a station during spin-up, at speeds from 0.6 to
   11.9 km/s (results table below). No run reached full speed.
2. *Heat, on the first vehicle.* Thrust taken from the rotor by a vehicle moving more slowly releases
   $F(v_r - v_{veh})$. If it is released in the rotor, each metre of rotor receives $F$ joules: 150 kJ/m for a
   5 t vehicle at 3 g. The enthalpy of the 3 kg/m rotor between the 40 K bore and current sharing at 55.95 K is
   1.75 kJ/m (Debye, $\theta_D = 470$ K). One pass overshoots by a factor of 86, to about 246 K, and radiating
   it back at the 20.5 mW/m of `docs/05` takes 85 days. A cold screening rotor cannot be the reaction mass of an
   eddy-drag launcher. This is kinematics; no run was needed to find it, and no run reached a launch.

The lofted track by itself, away from stations, is held by the law below in the nonlinear model.

## The model

One closed rotor passes through `east track → east turn → west track → west turn`. The rotor is a Lagrangian
chain of 1 m material elements, so nothing is transported numerically and the expansion joints ride with the
material. The guideway is an Eulerian mesh of 1 m cells. They exchange force through cloud-in-cell weights: the
pair conserves transverse momentum and the magnetic force is the gradient of one potential. The tick is
$d/v_{\max} = 71.4$ µs. Both transverse planes are carried.

| Part | Law | Source of numbers |
|---|---|---|
| Rotor | $m_r\ddot\eta = m_r v^2\kappa(s) - m_r g + F_{mag} + F_{trim} + F_{sled} - (B\eta'')''$ in the material frame; $B$ reduced to $0.1B_r$ at a joint every 2 m | 3 kg/m, $B_r = 2.51\times10^4$ N m² |
| Shell | one $n=2$ mode, exact update of a driven oscillator; static squeeze $1.9\times10^{-9}$ m per N/m, 2,763.7 Hz | `docs/09` |
| Suspension | bilateral screening law $F_{mag} = -f_o e^{2x/b} + f_i e^{-2x/b}$, $b = 100$ mm, walls at $\pm 50$ mm; $f_o - f_i$ tracks $m_r(v^2\kappa - g)$ as the rotor speeds up, plus a centring preload of 0.2 of the full-speed load on both faces | `docs/05` §6 |
| Field error | static, per face, 0.5 % or 0.05 % rms, 10 m correlation | assumption |
| Screen | sheet current $B/\mu_0$ against the illustrative REBCO surface, thickness sized for a utilisation of 0.62 at 40 K on the turn (1.59 T, 2.65 mm) | `docs/05` §6 |
| Sheath | tensioned beam, 4.1 kg/m frame + 3 kg/m ballast, $T = 0.5$ MN, clamped at stations; unilateral cradle below it during spin-up | `docs/07` |
| Anchors | every 500 m, tension only, spread over a 100 m triangular footprint; they hold down a 30 % lift surplus (10.2 kN each) and the design path of the rotor curves more over each footprint to supply it | this note |
| Trim | force $-c_w m_r(\hat w - u)$, $c_w = 100$ /s, limit 35 N/m on tracks and 200 N/m in turns, 1 ms lag | this note |
| Ballast | force $-c_s m_s u$ on the frame, $c_s = 20$ /s, limit 80 N/m, stroke ±50 mm with inelastic stops | `docs/07` hardware |
| Thermal | Debye heat capacity, radiation to a 40 K bore ($\varepsilon A' = 0.05$ m), AC loss of the trim field scaled from the 20.53 mW/m at 647.7 µT and 140 kHz benchmark, vehicle drag | `docs/05` |
| Vehicle | 5 t sled, 50 m, 3 g; its weight on the rotor, its thrust from the rotor | `docs/04` |

Not in the model: the inclines and the 80 km of altitude (the track is treated as lofted along its whole length,
with gravity and vacuum), the anchor cables as delayed lines, axial dynamics of the rotor and its joints, any
loss in the rotor material, quench propagation. The turns are 14 km in radius, load and field; **the runs below
shorten each turn's arc from 44 km to 3 km** to fit one core per run, which shortens the time a rotor element
spends in a turn and the loop's recirculation time (1.3 s instead of 7.1 s) and nothing else. Spin-up is
compressed to 8 s; a slower ramp spends longer at every resonant speed, so the ramp used is optimistic.

## Choosing the control law

`track_design.py` scans the plane-wave symbol of the lofted track ($K = 1{,}901.5$ N/m², the bilateral law at
0.2 preload).

| Law | Rightmost growth |
|---|---|
| Open loop | **+10.09 /s at 2.45 km**; neutral below 0.9 km |
| Rotor-frame damping from stationary gap sensors, $(\partial_t + v\partial_x)(a-b)$ with a 1 m central difference, $c_w = 20$ | **+146 /s at 8 m** |
| Doppler material velocity, $c_w = 20$ | +7.42 /s at 2.67 km; damped below 0.9 km |
| Doppler, $c_w = 200$ | +2.30 /s at 4.0 km |
| Doppler $c_w = 100$ with sheath damping $c_s = 20$ | +0.40 /s at 9.2 km |
| the same with anchors every 500 m (1,000 m) | **−0.54 /s** (−0.04 /s) |
| Doppler $c_w = 20$ alone with anchors every 250 m | +5.15 /s |

Three things follow.

*The material derivative cannot be assembled from stationary gap sensors.* The error of a finite difference,
$v(\sin kd/d - k) \approx -vk^3d^2/6$, is multiplied by 14 km/s and acts as lab-frame damping, which pumps the
rotor's slow wave (`lab_damping_growing_planeWave` in the Lean file). A laser Doppler measurement of the rotor
surface reads the material velocity directly.

*Rotor-frame damping alone never stabilises the lofted track.* The unstable band is a flutter between the
rotor's slow wave, which carries negative energy, and the sheath's bounce. With coupling rate $g$ and damping
$\gamma_r$ on the rotor wave and $\gamma_s$ on the sheath, the pair obeys $(s+\gamma_r)(s+\gamma_s) = g^2$ and
is stable only if $\gamma_r\gamma_s > g^2$. With $\gamma_s = 0$ the root is positive for every $\gamma_r$. The
sheath needs loss against something that is not the rotor, and anchors alone do not supply it (the mode puts
nodes on them). The model uses moving ballast.

*A lagging stationary actuator anti-damps short rotor waves.* A force computed at a coil lands, one lag later,
on rotor that has moved on. In the time-domain model a law that fed each coil from its own cell grew at
+0.8 /s at short wavelength. The law used instead keeps one velocity estimate per rotor element,
low-passed along the rotor over 10 m with zero phase, hands it downstream at rotor speed, and lets each coil
read the estimate of the element that will be over it one lag later. That is one hop per tick.

## Checks of the simulator

| Check | Expected | Simulated |
|---|---|---|
| Periodic 5.114 km track, no control, growth of the gap from a 1 µm seed | +10.06 /s (symbol at 2.557 km) | +9.6 to +10.0 /s over 0.9–1.5 s, then wall contact at 1.60 s |
| Periodic 20.5 km track with 41 anchors, full law | stable (−0.54 /s) | gap stays at the 3 µm seed for the 7 s run |
| Periodic 5.114 km track, full law, no anchors | slow long-wave growth | +0.9 /s at 5.1 km after 5 s; no short-wave growth |

## Runs of the whole loop

All runs: 14 km turns with 3 km arcs, two 6 km tracks (18,000 cells), spin-up from rest over 8 s after a 1 s
dwell, one core each on the build box.

| Run | Field error | Junction | Outcome |
|---|---|---|---|
| A | 0.5 % | abrupt | **wall contact at 2.61 s, 1,481 m/s**, horizontal plane, on the west track 66 m after the east turn; ballast on its stops from 2.5 s |
| B | 0.05 % | abrupt | **wall contact at 5.23 s, 7,616 m/s**, vertical plane, 91 m after the east turn. 7,630 m/s is the speed at which centrifugal force equals the rotor's weight on the track's design path: the scheduled load passes through zero and only the preload is left |
| C | 0.05 % | 500 m stiffness taper | **wall contact at 1.98 s, 584 m/s**, vertical plane, 109 m from the west station inside the taper; the sheath had moved 74 mm |
| G | none, cradle 100× stiffer | 500 m stiffness taper | **wall contact at 2.11 s, 740 m/s**, horizontal plane, 77 m into the taper |
| H | none, cradle 100× stiffer | abrupt | **wall contact at 7.06 s, 11,939 m/s**, vertical plane, on the east track 116 m after the west turn; clean (gap error under 3 mm) up to 8.5 km/s, then the sheath moved 18 mm and the ballast used 42 of its 50 mm |

Three earlier runs that started at full speed from a state that was not an equilibrium (the sheath resting
1 mm low on its cradle) are not counted: a 0.6 mm bounce in the turns became 36 mm on the tracks within 1.5 s,
which is the magnification above and nothing else.

Runs G and H have perfect fields and differ only in the taper, so the taper is itself destabilising. Runs A
and B differ only in field error, and a tenfold tighter field moves the failure from 1.5 to 7.6 km/s and from
the horizontal to the vertical plane. No run reached full speed, so the anchors never carried their design load
and no vehicle was launched. The failure of H, with nothing to excite it but a 10 µm seed and the ramp itself,
has not been diagnosed; the 8 s ramp, the 3 km arcs and the junction are all candidates.

## What fails first, and the margins

- **Junction pointing.** Acceptance $\Omega_T g_0/v$: $4.8\times10^{-5}$ rad horizontally, $9.0\times10^{-5}$ rad
  vertically. Amplitude magnification from turn to track: 46 and 25. To keep a track excursion under half the
  gap, the bounce leaving the turn must stay under 0.5 mm (horizontal) and 1 mm (vertical) of a 50 mm gap, at
  every speed of the spin-up, while static field errors of wavelength $2\pi v/\Omega_D$ (up to 140 m at full
  speed) drive it resonantly. A geometric stiffness taper over 500 m of track did not help in the run that
  tried it: stiffening the suspension of a 7 kg/m sheath raises the flutter coupling there.
- **Cold rotor against launch heat.** Margin −86× on one pass; 85 days to recover by radiation.
- **Vehicle weight.** A 5 t sled turns the rotor by $W/(m_r v^2) = 8.1\times10^{-5}$ rad whatever the sled's
  length, so the rotor leaves it descending at 1.14 m/s. Against the vertical bounce of 25.2 rad/s that is
  45 mm of a 50 mm gap before the sheath gives way: no margin at 0.2 preload. No run reached this test.
- **Shell.** Static ovalisation in the turn is 147 µm at full speed, a wall bending stress of 169 MPa.
- **Screen current.** Utilisation in the turn is 0.62 by construction and did not move in any run; no run
  heated the rotor.
- **Joints, axially.** Not simulated. The closing speed across a joint at the edge of a vehicle's wake is
  $F/(m_r(v_r - v_{veh}))$: 3.6 m/s at the start of a launch and 16.7 m/s at 11 km/s, a bar-impact stress
  $\rho c\,\Delta v/2$ of 70 to 325 MPa.

## Reproduce

```
python3 src/track_design.py
python3 src/loop_sim.py --layout ring --L_track 5114 --c_w 0 --c_s 0 --l_a 0 --m_b 0.01 --bias_error 0 --rough 1e-6 --t_end 3
python3 src/loop_sim.py --layout ring --L_track 20456 --bias_error 0 --rough 1e-6 --t_end 7
python3 src/loop_sim.py --arc 3000 --t_ramp 8 --t_settle 2 --t_end 14 [--bias_error 0.0005] [--taper 500]
```

Each run prints one JSON line per 0.1 s and one per event. `loop_sim.py` needs NumPy, SciPy and Numba.
