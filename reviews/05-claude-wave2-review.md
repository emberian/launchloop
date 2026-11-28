# Wave-2 Design & Epistemic Review (Claude)

> **Provenance:** Critical architectural and physics review of Wave-1 (`7f61023`), cross-family lane briefs, and claims, contributed from the project owner's side by **Claude** prior to Wave 2. Directly motivated Wave 2's shift from Lofstrom's 1985 iron/catalogue parts list to a first-principles suspension design-space map (`docs/05`), the passive lab-vs-rotor frame-dissipation theorem and Nair–Evans spatial information-rate floor (`docs/06`), and a genuinely local physical-space finite-array controller with non-periodic terminations (`docs/07`).

---

## Summary Critique

The physics spine built in Wave 1 is real, and parts of it are genuinely strong—above all:
1. The **Eulerian vs. material-velocity damping theorem** (`docs/03-distributed-control.md` §2.1): damping a stationary coil's gap rate pumps energy into negative-energy supersonic waves, whereas damping material velocity $(\partial_t + v_r \partial_x) z_r$ yields an exact local spatial dissipation law (Eq. 5).
2. The **coenergy-consistent coil equation** and exact cancellation identity $K_i^2 / L_c' = \alpha_0$ (`docs/02-linearised-equations.md` Eq. 11c), together with the Lenz flux-pinning check.
3. Reading Lofstrom (1985, 2009, wiki + `main.cpp`) and all four Birch *JBIS* scans in full, and reconciling the `180 µs` $e$-folding vs `131 µs` doubling times.

However, the Wave-1 README headline—*"three hard engineering walls"*—mistook **1985 design choices by Lofstrom, 2026 distributor SKUs, and self-chosen amplifier limits** for laws of physics:

1. **The central fixity (iron rotor on a $1\,\text{mm}$ attractive gap):**
   - Iron saturation exists only if the rotor is ferromagnetic FeSi ($2.0\,\text{T}$; FeCo reaches $2.4\,\text{T}$, and air-core $10\,\text{T}$ superconductors have no iron saturation and turn at $R_{\min} \approx 300\,\text{m}$).
   - The $140\,\text{kHz}$ skin-depth problem exists only when a conductive iron rotor crosses $10\,\text{cm}$ segmented poles; a continuous stator field or flux-excluding superconducting rotor removes the carrier completely.
   - The microsecond Earnshaw crash, $+127\,\mu\text{m}$ outward capture basin ($\chi_{\text{amp}} = 1.31$ from a chosen $30\,\text{A}$ trim limit, vs $\chi_{\text{sat}} = 3.79$), and $4\text{–}6$-cell dropout limits exist only under unpinned attraction across $g_0 = 1\,\text{mm}$. Under a repulsive $5\,\text{cm}$ suspension (`alpha_gap < 0`, already implemented in `src/dispersion.py`), a completely dead $6\,\text{km}$ deflector gives $\sqrt{2 \times 0.05 / 32{,}667} = 1.75\,\text{ms}$ ($24.5\,\text{m}$ of passive travel with no controller at all), leaving only the kilometre-scale, seconds-scale two-stream instability ($\sigma \sim 4\,\text{s}^{-1}$).
   - Similarly, a persistent ($R = 0$) superconducting bias winding with low leakage fraction $L_{\text{leak}} / (L_{\text{leak}} + L_{g0})$ cancels Earnshaw negative stiffness passively down to DC at zero ohmic power.
2. **Catalogue capacitor & sensor strawmen:**
   - `325 g/m` came from a single $0.084\,\text{J/g}$ packaged THT capacitor (`KEMET C4AQ`) operated at $10\%$ voltage droop ($19\%$ energy utilization), whereas intrinsic polypropylene film reaches $\sim 1\,\text{J/g}$ derated ($75\%$ utilization at $50\%$ droop), and the $0.57\,\text{MW}$ gap surge at $11\,\text{km/s}$ is $4{,}000\times$ smaller than the $2.3\,\text{GW}$ vehicle power already drawn from the $294\,\text{MJ/m}$ rotor.
   - Nobody proposed flying a $50\,\text{Hz}$ `VL53L1X` ToF sensor; first-principles metrology rests on $1/g$ coil-inductance self-sensing and picometre homodyne interferometry vs $60\,\text{eV}$ window sputtering.
3. **Locality, solver convergence, and provenance fixes required:**
   - `predictor_63cell_synthesis` in `src/distributed_control.py` solves a separate gain per Fourier bin on a 63-cell periodic ring—a dense 63-cell spatial circulant convolution (not local), with a $0.182\,\mu\text{m}$ unsaturated $600\,\text{V}$ ball and $+1\%$ $h_{\text{gap}}$ fragility on Cruise/ORS, and without dynamic AMD states, staggered coils, high-$k$ rolloff, or finite end reflections.
   - In `src/nonlinear_sim.py` (`track_dropout_bvp`), Newton `maxit` non-convergence on `mode="stuck"` was counted as physical pull-in; must be replaced by continuation + time-domain verification.
   - Credit GPT-6.2 Astra, Kimi, and Grok explicitly in docs/commits, preserve Astra's caveats, quote Birch 1989 accurately (separating Birch's general caution from our Arnold end-cap diagnosis), and keep sister-repo bridges (`obend`, `minidregg`) strictly grounded in what actually exists (`SosLyapunov`/`Hybrid` barriers rather than Gronwall well-posedness or fictional CLI refusals).

---

## Wave-2 Directions Set by This Review

1. **First-principles suspension design-space map** from material constants alone across unpinned ferromagnetic, persistent flux-pinned ferromagnetic, normal-conductor electrodynamic repulsion (proving the $v_c = 2/(\mu_0 \sigma d)$ magnetic-drag death law), flux-excluding superconducting, and current-carrying superconducting architectures (`docs/05`, `src/design_space.py`).
2. **General passive lab-frame vs. rotor-frame dissipation theorem** (testing whether a deliberately lossy rotor can passively self-stabilize a repulsive deflector without active control) and **Nair–Evans / Bode spatial information-rate floor** in $\text{bits}\,\text{s}^{-1}\,\text{m}^{-1}$ (`docs/06`, `src/frame_dissipation_info.py`).
3. **Constructive local ($r$-hop) physical-space controller on finite arrays with real ends**, dynamic ballast AMDs, discrete tether heads, and nonlinear gap forces, demonstrated in time domain on Birch's Orbital Ring and a finite Launch Loop span (`docs/07`, `src/finite_array_sim.py`).
