# Outside review of the finite-array results (docs/07, docs/08)

**Claude Fable 5.2**, wave 3. This is the adversarial read that `docs/04`–`docs/07` never had. It covers
`docs/07` and the head-servo audit of `docs/08` in depth. Each number below is printed by
[`src/review_wave3.py`](../src/review_wave3.py), which imports the reviewed code unchanged and attacks each claim
by a route the original suite did not use. `docs/04`, `docs/05` and `docs/06` were read but not re-derived
here; the two-frame threshold and the rigid-span buckling condition of `docs/06` are now proved over ℂ in
[`lean/LaunchLoop/PlaneWave.lean`](../lean/LaunchLoop/PlaneWave.lean).

All eight `src/` suites exit 0 on the build box from the merged tree (the longest, `fault_and_startup.py`, in
669 s).

## 1. Birch ring: is "zero exterior poles" a stability certificate?

The claim (`docs/07`): with two-hop rail-tilt steering, ballast dampers and active ladder heads, the 13-state
closed-loop symbol has no pole outside $|z| = e^{-10^{-4} h_t}$ at ladder spacings of 1, 2.5, 5 and 10 km and
nine slope/speed corners.

**The count is correct. It is not an artefact of the pole count or of the 5 m mesh.**

| Attack | Command | Result |
|---|---|---|
| The suite tests 3 to 21 Bloch phases of a 40 km ring plus one planetary phase. Sweep 79 phases from $10^{-4}$ to $\pi$ at five corners and four spacings. | `ors-phases 40` | 0 exterior poles in all 1,580 cases |
| Replace residues and winding numbers by direct eigenvalues of a real-space ladder period with a twisted boundary (2,601 states at 1 km, 6,501 at 2.5 km). | `ors-dense 1000 φ`, `ors-dense 2500 φ` | direct count 0 = winding count 0 at φ = 0, 0.3, π (1 km) and φ = 0, 1 (2.5 km) |
| Replace the lattice beam symbols by the continuum $k^2$, $k^4$. | `ors-mesh` | `[0, 0, 0, 0]` at five corners |
| Halve the cell and the tick with the gains frozen. | `ors-mesh` | `[0, 0, 0, 0]` at 2.5 m, 278 µs |
| Double the cell and the tick with the gains frozen. | `ors-mesh` | `[28, 72, 143, 286]` exterior poles at 10 m, 1,112 µs |

So the result holds for the linear model at ticks of 556 µs or faster and fails at 1.1 ms.

**It is a small-signal statement with a thin margin, and the model's own hardware limits make its basin
almost empty.**

- *Decay rate.* The rightmost pole of the 1 km ladder period at φ = 0 is $-0.0100 \pm 0.089i$ /s: a 70 s
  oscillation that decays with a 100 s time constant. At φ = 0.3 it is $-0.108$/s and at φ = π $-0.160$/s.
  On 2.5 km ladders the φ = 0 pole is $-0.0040 \pm 0.057i$ /s (a 250 s time constant). Dense checks at 5 and
  10 km were not completed.
- *Amplitude.* A common-mode sinusoid of rotors and rail, wavelength 5 km, zero initial velocity
  (`ors-basin`, the suite's own nonlinear `advance` and tether heads, 2.5 km ladders):

  | Amplitude | Outcome |
  |---:|---|
  | 0.1 mm | recovers (trim at its 40 A limit); final gap error $10^{-6}$ mm at 60 s |
  | 0.2 mm | gap contact at 5.15 s |
  | 0.5 mm | gap contact at 2.50 s |
  | 1 mm | gap contact at 1.72 s |
  | 10 mm | gap contact at 1.03 s |

  The clearance is 50 mm. The basin for this shape is between 0.1 and 0.2 mm: a rail slope of about
  $2\times10^{-7}$. The cause is trim authority: $b I_{\max} = 80$ N/m is 0.32 % of the 25 kN/m bias, while
  the tilt term $C_x v\,\partial_x y$ asks for 80 N/m at a slope of $1.1\times10^{-6}$. Once the trim clips,
  the open-loop instability takes over. With ten times the bridge rating (800 N/m) 1 mm recovers and 3 mm
  fails in 0.84 s; with a hundred times, 10 mm still fails in 0.89 s, so authority is not the only limit.
- *Static load.* A uniform load on the frame, ramped over 60 s (`ors-basin slowload`):

  | Load | Fraction of the 50 kN/m carried | Outcome |
  |---:|---:|---|
  | 0.02 N/m | $4\times10^{-7}$ | gap contact at 58.5 s |
  | 0.1 N/m | $2\times10^{-6}$ | gap contact at 37.3 s |
  | 0.5 N/m | $10^{-5}$ | gap contact at 23.5 s |

  The fixed point of the unsaturated linear loop (`ors-static`) explains it: 1 N/m asks for 7,003 A of trim at
  the head cell on 2.5 km ladders (2,801 A at 1 km, 14,010 A at 5 km), against a 40 A limit. The largest uniform
  load inside every limit is 0.0057 N/m, $1.1\times10^{-7}$ of what the streams carry. A head reaction is a
  point force on one 5 m cell of a rail with no tension; the rail kinks there by $2\times10^{-4}$ rad and the
  tilt law multiplies that slope by $C_x v = 7.2\times10^{7}$ N/m.
- *What the count leaves out by construction.* The head is an ideal force source with a 12 /s lag; the 300 km
  cable, its 85.7 s return and the ±0.25 m ram do not enter the characteristic polynomial. The original 15 s
  trajectory ends before the first cable return. Rail position and rotor position are fed back as absolute
  displacements from a surveyed datum, and the rotor's material velocity is assumed measured.

**Verdict.** `docs/07` proves that a local sampled law exists whose linearisation is stable at the tested ticks.
It does not show that Birch's ring is held: the same model, run with its own limits, loses the gap for a
0.2 mm long wave or a static load of four parts in ten million. "Constructively proves him right" in
`HORSESHIT.md` was an overclaim and has been replaced.

## 2. The 3 km terminated track

**The +0.8169 /s defect mode is real in the model.** Independent of the shift-invert that found it:
`track-time att 8 12` runs the *trajectory* code (nonlinear gap law, finite-rate rams, delayed cables, no
payload) from a 0.1 µm bump at the eight dead half-cells and fits the growth of the rail displacement there:
**+0.8214 /s** over 2–5 s and **+0.8189 /s** over 5–8 s.

**It is not the fastest instability of that model, and "absent on the repulsive guideway" does not make the
repulsive track stable.**

- `track-lm` (ARPACK, largest modulus, on the unchanged wave-2 `finite_track_map`): three conjugate pairs at
  $|z| = 1.00021130$, **+5.92 /s at 376.18 Hz**, each 1.58 m wide and centred on a tether head. They are
  present for both polarities and with or without the dropout. Wave 2 reported the +0.82 /s mode of a map
  whose dominant modes grow seven times faster.
- The same trajectory run reaches **gap contact at 8.80 s** from the 0.1 µm seed, by the head tone and not by
  the defect. On the intact track of either polarity the rail velocity at the heads rings at 369–376 Hz and
  grows. The original trajectories lasted 0.68 s.
- The bulk symbol of the track law (no heads, `bulk_matrices`) is unstable for wavelengths above about 1.5 km,
  with a maximum of **+1.19 /s at 2.57 km**, identical for both polarities. This is the family `docs/08` calls
  marginal and `docs/09` measures at +1.12 /s.

**Devin's 376 Hz pair: the frequency is right, the rate is wrong, and the mode is a lattice mode.**

- `track-lm-devin 1e5` reproduces the reported number exactly as what it is: after 30,000 power-iteration
  steps $\lVert Mx\rVert/\lVert x\rVert = 1.04407266$, whose logarithm over one tick is +1207.6 /s. That ratio
  is not an eigenvalue modulus of a non-normal map. ARPACK on the same wave-3 map gives $|z| = 1.00021130$:
  **+5.916 /s at 376.18 Hz**.
- With 1.0 m cells (and the tick that goes with them) the pair moves to **184.76 Hz, +15.69 /s**, 1.13 m wide.
  The frequency is inversely proportional to the cell size: it is the resonance of the single cell that carries
  the point head against its neighbours, driven by a stiff head law across a one-tick delay. A point force on a
  tensioned beam sees a wave impedance, not a 2 kg lump. The retune to `tether_c = 1e4` in `docs/08` treats
  a discretisation artefact; the fix is to spread the head over a footprint, as `src/loop_sim.py` does.

## 3. What follows for the hard problem

The wave-2 and wave-3 track controllers do not hold a lofted repulsive track at long wavelength, and their
heads cannot be judged on a one-cell attachment. `docs/10` starts again from the dispersion relation with a
different measurement (the rotor's Doppler velocity) and reports what the full nonlinear loop does.
