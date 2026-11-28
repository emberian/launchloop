# 8. Fault-Bridging the Attractive Dropout Mode, and Continuous 0 → 14 km/s Farrow Spin-Up

This note is the technical companion to `src/fault_and_startup.py`.  Every
number quoted below is printed or asserted by that file; running

```
python3 src/fault_and_startup.py
```

exits 0 only if every assertion in this document holds on the exact
60 000-state, non-periodic, sparse operator of the 3 000 m terminated track
(6 000 half-cells at d = 0.5 m, active tether heads at 750, 1500, 2250 m).

---

## 8.1 The localized attractive-dropout defect

### 8.1.1 Mechanism

`finite_array_sim.defect_mode` trips a contiguous pocket of attractive trim
half-cells by zeroing their trim current and voltage (`live = 0`) while leaving
the unpinned attractive bias slope

```
    slope_dead = +2 f_0 / g_0        [N/m per half-cell]
```

fully active inside the pocket.  The dead cells keep the destabilizing
open-loop stiffness but lose the stabilizing feedback, so the pocket behaves
like a free span of length `M_half * d` clamped only through rotor bending
stiffness `B_r` and the two live cells flanking each end.

The 60 000-state closed-loop map `track_map` is assembled column-wise by
7-coloring the strictly local stencil (each output depends only on states
within ±3 half-cells) and pushing unit vectors through the *same* tick function
`advance_fault(..., linear=True)` used by the time-domain code, so the sparse
operator is the literal linearization of the simulated dynamics.

### 8.1.2 Baseline reproduction

Rightmost real pole by shift-invert inverse iteration (`splu`, NATURAL
pivoting), residual `||Mv − λv||`:

| configuration | rate [1/s] | mode centre | participation width |
|---|---|---|---|
| M_half = 8, matched stations | **+0.816915** | x = 1689 m | 51.05 m |
| M_half = 8, clamped ends     | **+0.816915** | x = 1689 m | 50.98 m |

residuals ≈ 1.6e-15 and 1.1e-15 respectively.  These reproduce the wave-2
numbers exactly.  The participation width `w = 1 / Σ c_j²` (over per-cell
energy-normalized eigenvector mass) localizes the mode at the pocket, ~51 m —
about 13× the 4.0 m pocket.

### 8.1.3 Critical pocket length

Sweeping `M_half` (probes at rates {0.9, 0.4, 0.1, 0.0, −0.05}/s, matched
stations):

| M_half | rate [1/s] | width [m] | comment |
|---|---|---|---|
| 1  | −0.579918 | 353 | rightmost pole is a boundary mode |
| 2  | −0.427028 | 194 | boundary mode |
| 3  | −0.100156 | 368 | boundary mode |
| **4** | **+0.200324** | 294 | **first unstable pole** |
| 5  | +2.268600 | 72  | fast pocket mode |
| 6  | +0.178670 | 49  | |
| 8  | +0.816915 | 51  | documented mode |
| 10 | +2.630767 | 52  | |
| 12 | +1.748675 | 55  | |

**M_half,crit = 4 half-cells = 2.0 m.**  Below it the free span is short
enough that rotor bending stiffness reaches across; above it, pocket-interior
compliance isolates the dead bias region and the attractive slope wins.

The spectrum is non-monotone (M = 5 is *worse* than M = 6) because several
pocket resonances compete; the envelope grows with pocket length.

### 8.1.4 Mitigation A — strictly local 2-hop fault-bridging gain boost

Each healthy cell already exchanges packets within 2 hops
{j−2, j−1, j+1, j+2}.  A 1-bit `live` flag in that packet lets a healthy cell
detect dead neighbours within 2 hops and apply a local gain multiplier
(`rotor_boost`, `rail_boost`) on the cells flanking the pocket — raising the
requested rotor restoring stiffness/damping and rail feedback on those cells
only.  Rightmost real pole vs. pocket length and boost:

| M_half | 3× | 10× | 30× | 100× | 300× |
|---|---|---|---|---|---|
| 4  | +1.247 | +0.525 | −0.491 | −0.554 | −0.606 |
| 8  | +0.673 | +0.172 | +0.154 | −0.582 | −0.722 |
| 12 | +1.606 | +1.152 | +0.083 | −0.466 | −0.789 |
| 16 | −0.612 | +1.906 | +0.875 | +0.866 | +0.773 |
| 20 | −0.620 | −0.626 | +1.509 | +0.631 | +0.759 |
| 24 | −0.617 | −0.616 | +2.087 | +0.117 | +0.243 |
| 32 | +0.498 | +0.429 | −0.649 | +1.159 | +1.271 |

Reading honestly:

* Edge clamping **does** eliminate the +0.816915/s mode at M_half = 8, but only
  at boost ≥ 100×, where the surviving rightmost pole (−0.582/s) is a global
  boundary mode, not a pocket mode.
* The failure boundary is **M_half ≈ 12–16 half-cells (6–8 m)**: at M = 12 a
  100× boost suffices (−0.466/s); at M = 16 even 300× leaves +0.773/s; at
  M = 24 a 100× boost leaves +0.117/s and 300× leaves +0.243/s.
* Non-monotone columns (e.g. M = 16 at 3× showing −0.612 while 10× shows
  +1.906) are mode competition — different pocket resonances take over as the
  flanking stiffness changes.  The map was verified by reprobing each landing.
* Physical statement: two-hop edge clamping cannot deliver restoring force to
  the middle of a dead span longer than ~6–8 m; interior compliance defeats it.
  It is a *short-pocket* mitigation, not a universal one.

### 8.1.5 Mitigation B — co-tripped OPEN pocket vs. persistent-bias leakage

Two alternatives pin the destabilizing term instead of bridging around it:

* **OPEN (co-trip):** `slope_dead = 0` — the bias magnet is safed together with
  the trim.  Rightmost poles: M = 8: −0.523154/s, M = 16: −0.536754/s,
  M = 32: −0.565498/s — all spectrally stable (residual poles are boundary
  modes, width > 300 m).  **But** the OPEN pocket also removes the static
  `f_0` the bias was supplying to the rotor (`static_drop = f_0` in the
  pocket).  Nonlinear trajectories then hit the inner wall:

| M_half | wall contact | peak gap | stroke | trim current |
|---|---|---|---|---|
| 8  | t = 91.8 ms | 10.01 mm | 50 mm | clips at 15 A |
| 16 | t = 81.3 ms | 10.01 mm | 50 mm | 15 A |
| 32 | t = 80.6 ms | 10.01 mm | 50 mm | 15 A |

  The trim cannot statically bridge `f_0` dropped across a dead span within
  ±15 A — spectral stability does not imply static-force capability.

* **Persistent-bias leakage ℓ = 0.05:** `slope_dead = 0.05 * 2 f_0 / g_0` — a
  leaky auxiliary winding keeps 5 % of the slope (and, physically, the bulk of
  the static bias flux).  Spectra: M = 8: −0.546885/s, M = 16: −0.600681/s,
  M = 32: −0.656525/s — stable for all pocket lengths tested.  Nonlinear
  trajectories for M = 8, 16, 32 all complete the 0.68 s transit without
  contact or overcurrent:

  peak |q| = 0.261 mm, final gap ≈ 0.209 mm, stroke 13.79 mm,
  peak trim current 3.63 A, peak voltage 3.15 V, peak |V·I| = 3.67 W.

**Verdict for P1:** the verified short-pocket mitigation is the 2-hop
fault-bridging boost (up to ~6 m dead span), and the verified long-pocket
mitigation is the ℓ = 0.05 persistent-bias co-trip, which preserves static
capability where the true OPEN pocket cannot.

### 8.1.6 Head-servo audit (a second, independent defect)

The same sparse operator exposed an instability unrelated to the pocket: with
the shipped head damping `tether_c = 1e5 N·s/m` the dominant eigenvalue is

```
    |λ| = 1.04407266   →   rate +1207.6 /s,
```

a head-localized pair near 376 Hz driven through the tether's rail-velocity
channel (`tether_c = 0` removes it).  Retuning to `tether_c = 1e4` collapses
the dominant residual to |λ| = 1.00000153 (+0.043/s).  The retuned value is
used in every P2 verification below and is a **design change**, not a
diagnostic convenience; it is reported here as a wave-3 finding requiring a
head-servo redesign.

---

## 8.2 Fixed-clock Farrow fractional-delay transport

### 8.2.1 Architecture

The nominal sampled-data law locks Δt = d/|v₀| so characteristics land on
integer cells; it cannot spin up from rest.  The replacement fixes the
controller/ZOH clock at

```
    Δt = d / 14 000 m/s = 35.7143 µs      (28 kHz on d = 0.5 m)
```

for **all** rotor speeds, so the Courant number ν(t) = v_r(t)·Δt/d ∈ [0, 1].
Two families share the clock but not the transport:

* **Material transport** (rotor pose `r`, material velocity `w`): the strict
  characteristic shift is `ν` cells per tick — a fractional delay realized by
  the rolled local kernel

  ```
  I(s):  0 ≤ s < 1 : convex 2-tap blend (1−s, s) on upstream taps {0, 1}
         1 ≤ s ≤ 2 : 4-point Lagrange kernel on nodes {0,1,2,3} at ξ = s
  ```

  so the packet never exceeds **three upstream hops**.

* **Controller packet taps** (`r1`, `r2`, `wp` predictors): characteristic
  lookups `l·ν` cells upstream, evaluated through `cshift` with fixed integer
  horizons `l ∈ {1, 2}` — packet contents, not fractional material samples.
  (An earlier variant that fractionalized packet contents introduced a
  midband instability and was reverted; the delivered code fractionalizes
  material transport only.)

* **Rotor-loop boundary condition:** rotor material is a closed loop, so the
  upstream taps at the inflow boundary wrap (np.roll) — the return-leg state is
  approximated by the outflow end.  The zero-filled alternative deletes rotor
  state at x = 0 every tick once ν > 0 and injects a convected discontinuity.
  The sparse spectral map keeps the zero-filled interior stencil so its
  7-coloring remains a strict ±3 stencil; the difference is confined to the
  boundary cells and does not affect the localized modes reported here.

### 8.2.2 Symbol bounds (verified, not assumed)

A raw 4-point Lagrange kernel evaluated in its interpolation interval
ξ ∈ (0, 1) amplifies Fourier modes:

```
    max_ξ∈[0,3] max_θ |I_raw(ξ, e^{iθ})| = 1.187688     (+18.8 %)
```

The rolled kernel's measured symbol over its entire operating interval is
bounded by unity:

```
    max_s∈[0,2] max_θ |I(s, e^{iθ})| = 1.000000         (20 001-point θ grid)
```

The 2-tap branch is a convex combination of unit phasors (|I| ≤ 1 by the
triangle inequality).  The 4-point branch on s ∈ [1, 2] is *not*
coefficient-wise non-negative — two of the four Lagrange weights are negative —
so the bound there is empirical, dense-scanned, and asserted in the suite.

### 8.2.3 Multi-speed stability sweep

Bulk 9-state Bloch symbol `farrow_bulk_map` at
`v ∈ {0, 10, 50, 265.4, 1000, 3000, 5000, 8952, 11000, 14000}` m/s, θ-grid

```
    unique([linspace(0, π, 513)] ∪ [geomspace(3e-4, 5e-2, 24)])
```

which resolves both the midband and the track-scale/near-DC band.  Worst
|λ| per speed (rate = log|λ|/Δt), with trim-current participation `i-frac`
of the achieving eigenvector:

| v [m/s] | ν | slope | attractive rate | i-frac | repulsive rate | i-frac |
|---|---|---|---|---|---|---|
| 0     | 0.0000 | 0.200 | +0.0000/s | 0.947 | +0.0000/s | 0.823 |
| 10    | 0.0007 | 0.200 | +0.0000/s | 0.947 | +0.0000/s | 0.823 |
| 50    | 0.0036 | 0.200 | +0.0000/s | 0.947 | +0.0000/s | 0.823 |
| 265.4 | 0.0190 | 0.200 | +0.0000/s | 0.947 | +0.0000/s | 0.823 |
| 1000  | 0.0714 | 0.200 | +0.0102/s | 0.937 | +0.0551/s | 0.778 |
| 3000  | 0.2143 | 0.200 | +0.7565/s | 0.872 | +0.9165/s | 0.553 |
| 5000  | 0.3571 | 0.200 | +0.9178/s | 0.859 | +1.1145/s | 0.507 |
| 8952  | 0.6394 | 0.215 | +0.9990/s | 0.866 | +1.2104/s | 0.565 |
| 11000 | 0.7857 | 0.492 | +0.8072/s | 0.974 | +1.3026/s | 0.798 |
| 14000 | 1.0000 | 1.000 | +0.3943/s | 0.991 | +1.4975/s | 0.924 |

The exterior poles are *not* the localized mechanical defect family: their
eigenvectors sit ≥ 78 % (mostly ≥ 86 %) in the electrical/AMD states
(i, volts, bvel, drive) and live at θ → 0, i.e. wavelengths comparable to the
whole track.  This is the **latent zero-sequence trim-current/common-mode
family of the nominal sampled-data law** — it exists at ν = 1 with integer
transport, so it is not a Farrow artifact.  The sweep's hard assertion is:

> every exterior pole must have electrical participation > 0.95 *or* a
> participation width > 100 m (i.e. be non-localized); a localized mechanical
> exterior pole is a hard failure.

The terminated-track probe (60 000-state map, 750 m and 1000 m head spacings,
both suspensions, same speed list) likewise finds only global/boundary-family
exterior poles — every reported pole has participation width 137–651 m or is
electrically dominated; none is a localized mechanical instability.  The
residual common-mode family is reported honestly: it is marginal (rates
roughly +0.1…+1.5/s depending on speed and configuration), it cannot be
removed by any strictly-local scalar retune we tested (§8.3.3), and it does
not grow materially during the verified 11 s ramp because the spin-up carries
no static load through the trim (§8.3.4).

A verified retune that *is* in the suite: the deadbeat volts law subtracts
`I1_SUB·decay·i1` when predicting the next current.  The nominal factor 1.0
leaves the i↔V pair closest to the unit circle; over-subtracting at
`I1_SUB = 1.05` (P2 configuration only — all P1 numbers use the nominal law)
reduces the worst common-mode rate ~4× at ν = 1.  Larger detunes (≥ 1.15)
destabilize the high-ν band and are documented as rejected.

### 8.2.4 Continuous nonlinear spin-up

Ramp: 1.5 s dwell at v = 0 (the trim loop settles its static current), then a
C1 cubic ease-in/out `v(t) = v_max·(3s² − 2s³)` over 8 s to 14 000 m/s — the
trajectory crosses sheath Mach 1 (265.4 m/s) and the transonic lofting
threshold (8 952 m/s).  Verified configuration: `tether_c = 1e4`, clamped
track ends, `I1_SUB = 1.05`, velocity-scheduled bias stiffness
(`slope_cells = bias_schedule(v)`, floor 0.2·f_0), random track roughness
(2 µm rotor, 0.25 µm rail, plus a 3 µm 1500 m-wavelength bow), and **zero
static load carried through the trim** (§8.3).

| suspension | duration | peak gap | stroke | peak current | peak voltage | peak |V·I| |
|---|---|---|---|---|---|---|
| attractive | 11.0 s | 5.34 µm | 0.0999 mm | 0.366 A | 0.306 V | 0.024 W |
| repulsive  | 11.0 s | 5.32 µm | 0.0990 mm | 0.336 A | 0.109 V | 0.022 W |

No wall contact, no overcurrent, tether force ≤ 0.18 N, ram payout ≤ 0.28 µm.

---

## 8.3 The static-load boundary — a structural result, not a patch

### 8.3.1 The common-mode integrator

The bulk symbol at θ = 0 has **two eigenvalues exactly at λ = 1 for every ν**
(asserted at ν = 0, 0.2, 1.0).  They are the free common-mode directions of
the local law: uniform trim-current and drive states have no dissipative
channel — every cell regulates its own gap error and nothing references a
spatially-uniform current.  A sustained uniform differential load therefore
excites a Jordan-type common mode whose response grows secularly (∝ t … t²)
regardless of force balance; measured time-domain growth reaches the inner
wall within seconds.

### 8.3.2 Demonstrated boundary

With `STATIC_SHARE = 0.2` — i.e. asking the trim to carry 20 % of the
scheduled centrifugal lift `m_r·v²/R` — the identical ramp fails:

```
    inner wall contact at t = 3.864 s (v ≈ 2 950 m/s):
    |q| = 10.05 mm, stroke 50 mm, I clipped at 15 A
```

The failure is load-driven, not seed-driven: runs with roughness removed fail
at the same time.  Every strictly-local damping channel tested on the bulk
symbol is *screened* — proportional current feedback in ref, volts←i gain,
volts self-leak, inductive i-diffusion between adjacent windings, and
ref/admittance detunes each move the pole by ≲ 10 % before breaking another
band.  The mode is a marginal 2×2 i↔V pair whose eigenvalue is set by the
off-diagonal product; no local scalar diagonal reaches it.  Strong rotor
velocity feedback (`rotor_damping` ≫ nominal) reduces it to ≲ +0.1/s but does
not remove it.

### 8.3.3 Consequence for the verified architecture

The physically consistent allocation — and the one the verified spin-up
implements — is:

* **Catcher/contact support structure carries 100 % of static loads**
  (rest gravity balance and the centrifugal lift ramp).  Contact support
  forces do not enter the electromagnetic gap model; `STATIC_SHARE = 0`.
* **The bias schedule supplies the stiffness change**: `slope_cells` carries
  `bias_schedule(v)` = clip(m_r·(v²/R − g) + margin, 0.2·f_0, 1.2·f_0)/f_0 so
  the attractive stiffness follows the real lofting demand.
* The trim loop then only handles dynamics, which it does — §8.2.4.

This is stated as a design constraint discovered by the verification, not
assumed: **the local deadbeat trim law cannot carry sustained spatially-uniform
static load.**  A spin-up architecture that needs trim-carried statics requires
a nonlocal common-mode channel (a shared magnetization/bus reference or an
anchoring feedback on the uniform-current state) — that is future work, and it
is the same structural gap that makes the θ → 0 family marginal at cruise.

### 8.3.4 What is *not* claimed

* We do not claim global asymptotic stability of the nominal closed loop: the
  common-mode family is marginal at all speeds, and the suite reports it.
* We do not claim the 2-hop fault-bridge solves long dead spans: it fails
  honestly beyond ~6–8 m.
* We do not claim the shipped `tether_c = 1e5` is stable: it is not, and the
  retuned `1e4` is a measured design change.
* The wrapped-rotor boundary condition is a physical modeling choice (closed
  rotor loop); the spectral map uses the strict zero-filled interior stencil
  and the difference is confined to boundary cells.

---

## 8.4 Suite map

| section in `fault_and_startup.py` | verifies |
|---|---|
| `farrow_symbol_table` | raw 1.187688 vs rolled 1.000000 symbol bounds |
| baseline block | +0.816915/s, 51.05/50.98 m widths at x = 1689 m |
| `head_audit` | tether_c 1e5 → +1207.6/s pair; 1e4 → +0.043/s residual |
| `defect_sweep` | M_crit = 4 half-cells (2.0 m) |
| `bridging_sweep` | boost table; span limit 6–8 m |
| `cotrip_spectrum` / `cotrip_trajectories` | OPEN pocket stable in spectrum, fails statics ~80–92 ms |
| `leakage_trajectories` | ℓ = 0.05 survives 0.68 s at all pocket lengths |
| `speed_bulk_sweep` | per-speed max|λ|; exterior poles classified by participation |
| `speed_head_sweep` | terminated-track rightmost poles, both ladders and suspensions |
| `spinup_load_boundary` | λ = 1 pair at θ = 0; share = 0.2 hits wall at 3.864 s |
| `spinup_run` | 11 s continuous 0 → 14 km/s both suspensions, all rail limits met |

Experimental diagnostic knobs (`I1_SUB`, `ADM_EPS`, `I_POLE`, `V_FB_I`,
`DIFF_K`, `MUT_I`, `V_LEAK`) remain in the file with their measured effects
documented; all are zero in the verified path except `I1_SUB = 1.05` in P2.
