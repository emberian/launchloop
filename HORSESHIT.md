# HORSESHIT.md — What Was Horseshit, What Still Is, and How to Kill It

Active-support megastructures suffer from two opposite failure modes in public writing: breathless hand-waving (*"it's just active maglev, industrial magnetic bearings have worked since the 1970s"*) and lazy dismissal (*"active control over 2,000 km is obviously impossible"*). A third failure mode—which Wave 1 of this repository walked right into before [`reviews/05-claude-wave2-review.md`](reviews/05-claude-wave2-review.md) called it out—is **taking a 1985 baseline parameter or a 2026 distributor part and calling where it stops a law of physics**.

This file separates:
1. **Published & Wave-1 horseshit already refuted** by our derivations in `docs/01`–`07`,
2. **Idealizations that are *still* horseshit inside our six Python suites (`src/`)**, and
3. **External SOTA solvers and real sister-repo bridges** needed to close what remains.

---

## 1. Published & Wave-1 Horseshit (Refuted in `docs/01`–`07`)

1. **Birch's 1982 "dynamically neutral orbital ring" proof (*JBIS* 35, p. 491, Eqs. 144–146).**
   Birch imported Arnold's capped-firehose rebound tension $T = 2 m_s V_0^2$ (NASA SP-428, 1979) into a planet-encircling stationary skyhook sheath whose equilibrium axial tension is $T_s = 0$ (our structural diagnosis of Eqs. 144–148: if $T_s$ ever equaled $2 m_s V_0^2$, its inward hoop load $T_s / R$ would eat 100% of the ring's net radial lift). Birch himself cautioned in *JBIS* 42 (1989, p. 502) that *"some of the analysis was in error and that additional instabilities exist which must be countered"*—framing them as a control task, not an impossibility proof. And `docs/07` (`src/finite_array_sim.py`) now constructively proves him right on the control point: a strictly local 2-hop physical-space controller with counter-stream rail-tilt steering, $500\,\text{kg/m}$ ballast AMDs, and active Jacob's Ladder heads spaced up to **$10\,\text{km}$** apart eliminates every unstable pole across all nine $(\pm 10\%\text{ slope}) \times (\pm 10\%\text{ speed})$ drift corners!
2. **"Just damp local gap velocity $\dot{\eta}$ like a standard magnetic bearing" — vs. "passive damping can stabilize a lofted track."**
   - On a rigid guide (`docs/03` §2.1, `docs/06` §1), stationary Eulerian damping $c_{\text{lab}}\,\partial_t z_r$ pumps supersonic negative-energy waves ($\omega < v_r k$, blowing up D14 at $+3{,}041\,\text{s}^{-1}$), whereas rotor-frame damping $c_{\text{rot}}\,(\partial_t + v_r \partial_x) z_r$ damps them iff $c_{\text{lab}} |v_r k| < (c_{\text{lab}} + c_{\text{rot}})\Omega(k)$. Even better (`docs/06` §1), a rotor-carried shorted RL loop in an $x$-uniform quadrupole gradient achieves passive $D_t z_r$ damping at $k = 0$ with **zero steady axial drag**, passively stabilizing a rigid repulsive deflector!
   - **However** (`docs/06` §1), on a freely lofted sheath with $T < Q - P^2/M$ ($413.35\,\text{MN}$ on Launch Loop cruise, $1.28\,\text{TN}$ on Birch ORS), summing transverse momentum cancels *every* internal rotor–sheath damper, leaving long-wave buckling $s \propto |k|$ untouched. Passive internal loss never replaces external reaction on a lofted span.
3. **"Passive guy-wires every kilometre stabilize the span."**
   Passive guy-wires every $L = 1\,\text{km}$ ($K_g = 10^7\,\text{N/m}$, $C_g = 10^5\,\text{N}\cdot\text{s/m}$) leave inter-guy Bloch modes with nodes near the tether heads growing at $+24.13\,\text{s}^{-1}$ on the Launch Loop and $+3.95\,\text{s}^{-1}$ on Birch's Orbital Ring (`docs/03` §2.3)—and a $113\text{–}300\,\text{km}$ tether has a $32\text{–}86\,\text{s}$ acoustic round-trip delay. Stabilizing inter-ladder spans requires active rail-slope wave steering into the heads (`docs/07`).
4. **Wave 1's own catalogue strawmen ("three walls" that were 1985 choices) — AND the opposite utopian strawmen ("10 T superconductor turns in 296 m with no catch", "normal-metal EDS avoids active control"):**
   - *Turn radius, iron saturation & SC self-mass (`docs/05` §§2, 6):* $2.22\,\text{T}$ at $R_D = 6\,\text{km}$ on $w = 5\,\text{cm}$ exceeds $2.0\,\text{T}$ FeSi, **not** physics—$2.4\,\text{T}$ FeCo clears $5.13\,\text{km}$, and wider poles drop $B_0$. Conversely, quoting $R_{\min} = 296\,\text{m}$ at $10\,\text{T}$ without counting the moving superconductor's own mass is *also* horseshit: eliminating $w$ and $m_r$ (`docs/05` §6) proves $R_{\min,\text{self}}(T) = \frac{2\eta_{\text{ret}} v_r^2}{\zeta_m \eta_P \max_B [B J_e/\rho_{\text{sc}}]}$, setting full-return REBCO critical-current floors of **$1.36\,\text{km}$ ($20\,\text{K}$) and $2.62\,\text{km}$ ($40\,\text{K}$)** ($10.1\,\text{km}$ at $65\,\text{K}$, $36.2\,\text{km}$ at $77\,\text{K}$, and $5.5\times$ larger with engineering margins), on top of a **$12.4\text{–}20.5\,\text{mW/m}$** radiative ceiling against a $40\,\text{K}$ bore!
   - *Warm normal-metal EDS (`docs/05` §5):* Tempting because it avoids cryogenics and Earnshaw pull-in, **dead on high-load turns** because $P' \ge \frac{\rho |F'|^2}{\sigma m_c B_{\perp,\text{rms}}^2}$ forces $\ge 4.42\,\text{kW/m}$ on a $500\,\text{K}$ all-Al $6\,\text{km}$ turn even at $10\,\text{T}$ RMS against $154\,\text{W/m}$ of radiation.
   - *Microsecond dropouts, $325\,\text{g/m}$ capacitors, `VL53L1X` sensors, 63-cell "local" circulants, and Newton `maxit` pull-in:* All five Wave-1 shortcuts have now been replaced in `docs/04`–`07` ($50\,\text{mm}$ repulsion expands D14/D6 OPEN survival from `5/3` cells to `282/151` active and `192/125` passive cells; cyclic BOPP at $400\,\text{V}/\mu\text{m}, 50\%$ droop stores $1.30\,\text{kJ/kg}$; PWM $\partial_g \Delta I$ self-sensing + $0.37\,\text{pm}$ homodyne interferometry replace ToF placeholders; `src/finite_array_sim.py` replaces the 63-cell FFT circulant with a true 2-hop physical-space controller; and `src/nonlinear_sim.py` replaces fixed-drive Newton failure with center-gap pseudo-arclength fold continuation + mesh-refined Heun IVPs).

---

## 2. What Is *Still* Horseshit in Our Own `src/` Suites

Even after Wave 2's six verified suites (`dispersion.py`, `distributed_control.py`, `nonlinear_sim.py`, `design_space.py`, `frame_dissipation_info.py`, `finite_array_sim.py`), several real physical couplings remain idealized or exposed as open failure modes:

1. **Localized attractive-dropout instability & point-bolus saturation on the finite Launch Loop (`docs/07`):**
   - Our own 60,000-state sparse shift-invert check in `src/finite_array_sim.py` caught a **`+0.8169 /s` localized growing defect mode** trapped around an 8-half-cell ($4\,\text{m}$) open trim fault on the attractive $10\,\text{mm}$ track (`51.0 m` participation width), completely insensitive to whether West/East stations are clamped or impedance-matched! Neighboring healthy cells must actively re-bias or bridge across dead cells (or the track must use repulsive / low-leakage persistent suspension) rather than leaving disconnected attractive cells passive.
   - Likewise, an unspread $5\,\text{t}$ point load (`24.7 kN`) hits the $10\,\text{mm}$ stop in $26\,\text{ms}$ on nominal $\pm 15\,\text{A}$ track trim coils (`finite_array_sim.py` line 1015): vehicle support **must** be distributed over a $50\text{–}150\,\text{m}$ magnetic sled (`docs/04` §3.1) with dedicated bolus power electronics.
2. **Spatial aliasing and assumed $\tau_B = 3\,\text{ns}$ rotor bending damping on D14 (`docs/07`):**
   - `src/finite_array_sim.py` uncovered a **`+1,120.22 /s` lossless sideband-alias instability** at $k = 28.47\,\text{rad/m}$ on the interleaved $0.05\,\text{m}$ D14 array (`1.12 MHz` ZOH clock), damped in our 5-harmonic proof by postulating a Kelvin–Voigt bending relaxation time $\tau_B = 3\,\text{ns}$ ($Q^{-1} \approx 0.003$ at $1\,\text{Mrad/s}$). On a laminated or sleeved rotor, actual high-frequency mechanical/eddy loss must be measured or replaced by optical anti-alias spatial filtering, **and** Euler–Bernoulli $B_r k^4$ overpredicts phase speed above iron's $3{,}200\,\text{m/s}$ shear speed ($\lambda \lesssim 18\,\text{cm}$) while omitting **Brazier $n = 2$ shell ovalization** (`150 µm` lobar squeeze under unilateral $42\text{–}98\,\text{kN/m}$ pull!).
3. **Ignoring Lofstrom's 2.6 million sliding expansion joints (`2 m` pitch = `7 kHz` Floquet pumping):**
   - Lofstrom's rotor has sliding sleeve joints every $2\,\text{m}$ ($\pm 3\%$ travel, `AIAA-85-1368` §11, Fig. 7). Every joint interrupts $EI_r \partial_x^2 z_r$, can cock inside a $1\text{–}5\,\text{mm}$ gap, and modulates reluctance at $v_r / (2\,\text{m}) = 7.0\,\text{kHz}$—coinciding with the track-coil advective frequency. And on superconducting rotor branches (`docs/05` §§6–7), thermal expansion/contraction from $300\,\text{K}$ assembly to $20\text{–}55\,\text{K}$ operation plus launch drag cannot use resistive sliding sleeves without breaking persistent loop continuity ($1\,\mu\Omega$ already restores slow flux-creep divergence!).
4. **3D high-$\operatorname{Re}_m$ motional wakes, $800\text{–}1{,}000\,\text{K}$ $B(H, T)$ degradation, and $0 \to 14\,\text{km/s}$ startup:**
   - Warm FeCo clears $6\,\text{km}$ at $50\,\text{mm}$ width only if $B_{\text{sat}}(T_{\text{hot}}) \ge 2.219\,\text{T}$ (`docs/05` §6: just $5.6\text{–}7.5\%$ below room-temperature $2.35\text{–}2.40\,\text{T}$!), while Lofstrom's 15-sled burst (`§19`, Fig. 11) heats the rotor toward $1{,}000\,\text{K}$.
   - Our physical-space controllers lock $\Delta t = d / |v_0|$ to nominal speed ($\pm 10\%$ fractional speed drift verified on Birch ORS in `finite_array_sim.py`), whereas spinning up from $v_r = 0 \to 14\,\text{km/s}$ sweeps continuously through subsonic and transonic regimes and requires a fixed high clock with live encoder-driven Farrow fractional-delay advection interpolation.
5. **Unmodeled plasma/arc & $1.5\,\text{PJ}$ kinetic-containment hazards:**
   - Lofstrom's $4\,\text{MV}$ incline lightning diversion via thermionic cathodes (`§12`) and "graceful parachute dump" of $1.5 \times 10^{15}\,\text{J}$ ($360\,\text{kilotons}$ TNT kinetic equivalent) still lack quantitative arc-plasma or high-strain fragmentation models.

---

## 3. External SOTA Solvers Worth Pulling In Next

Each remaining idealization maps cleanly to established open-source solvers (run heavy 2D/3D meshes on Linux compute nodes):

- **Moving-conductor / critical-stateHTS 2D/3D FEM:** **[`NGSolve`](https://ngsolve.org/)**, **[`FEniCSx` (`dolfinx`)](https://fenicsproject.org/)**, or **[`GetDP`](https://getdp.info/)** ($H\text{–}\phi$ thin-shell critical-state striation AC loss for moving REBCO tapes under combined transport + $\mu\text{T}$ stator ripple, plus upwinded $\mathbf{A}\text{–}\phi$ nonlinear $B(H, T)$ wakes on hot FeCo/FeSi poles).
- **Timoshenko / Koiter cylindrical-shell + $2\,\text{m}$ joint Floquet monodromy + $0 \to 14\,\text{km/s}$ Farrow startup:** **Rust (`faer` + `nalgebra` + `rayon`)** or **`JAX` + `diffrax` + `lineax`** sparse banded symplectic integrators.
- **Sampled-data IQC / $H_\infty$ & rational SOS barrier synthesis:** **[`Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs)** + **`cvxpy` / `SumOfSquares`** for multi-harmonic anti-aliased D14 controllers (without relying on $\tau_B = 3\,\text{ns}$) and active fault-tolerant neighbor re-biasing that kills the `+0.817 /s` attractive dropout defect mode.

---

## 4. Real Bridges to Sister Repositories (`obend`, `spice-smt-bench`) — Without Formalist LARP

Rule zero: **keep connections real or absent.** Putting BFT consensus or a STARK prover inside a $0.89\,\mu\text{s}$ D14 magnetic loop is pure theater, and symmetric-hyperbolic Gronwall bounds prove PDE well-posedness, *not* Lyapunov stability of an indefinite firehose Hamiltonian.

The concrete bridges to verified modules in sister repositories are:

1. **[`obend`](https://github.com/emberian/obend) (`lean/Obend`) — Polynomial Control Barrier Certificates & Fixed-Point Power-Stage RTL:**
   - *Control Barrier & Hybrid Flowpipe Certificates (`Obend.Analysis.SosLyapunov`, `Obend.Analysis.Flowpipe`, `Obend.Analysis.Hybrid`):* Clearing $(g_0 + \eta)^2$ or $(1 + \ell x)^2$ turns the nonlinear attractive / persistent-pinned + voltage-saturated RL capture-basin problem (`docs/04` §§1, 2.3) into a polynomial/rational hybrid barrier obligation matching `sos-lyapunov-cbf@1` (`checkSosCbf_sound`) and `hybrid-flowpipe@1` (`hybrid_flowpipe_safety_admits_contract`). Likewise, the discrete Lyapunov certificate $P - M^T P M \succ 0$ computed in `src/finite_array_sim.py` (`verify_d14`) maps directly to rational PSD certification.
   - *Port-Hamiltonian Interconnection (`Obend.Geometry.DiracDoubleCat`, `Obend.Category.OpenSystem`):* Formalizes power-conserving gyrator coupling (`dirac_power_conservation`, `horizComp_preserves_power_balance`) matching our reciprocal winding/EMF and moving-loop energy identities (`docs/02` Eq. 11c, `docs/06` §1).
   - *Fixed-Point SiC Drive & 1-Cycle Fault Dominance (`Obend.Apps.FocHil`, `evalQ32Reciprocal`, `Obend.Hardware.YosysLec`):* Provides a verified SystemVerilog pattern (`focHilSequentialRtlModule`) for LUT-free fixed-point reciprocals $(g_0/g)^2$ (`evalQ32Reciprocal_residual_bound`) and 1-cycle overcurrent/desat trip verified via Yosys + Bitwuzla SMT-LIB2 LEC.
2. **[`spice-smt-bench`](https://github.com/emberian/spice-smt-bench) — GaN/SiC H-Bridge Netlist & Electro-Thermal Enclosures:**
   - Lowers $48\,\text{V}$ ORS, $400\,\text{V}$ GaN (`gan_sic` PDK), and $600\text{–}1200\,\text{V}$ SiC H-bridge netlists and sled-bolus pulse electro-thermal ODEs into SMT/rational interval certificates.
