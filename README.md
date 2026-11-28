# launchloop

Structures held up by a moving stream: primary-source audits, coupled electro-mechanical PDEs, first-principles suspension physics, frame-dissipation & information-rate bounds, and distributed control synthesis for Keith Lofstrom's **Launch Loop** and Paul Birch's **Orbital Ring**.

A launch loop is a $2{,}000\,\text{km}$ mass stream moving at $14\,\text{km/s}$ inside a vacuum sheath, held $80\,\text{km}$ up by momentum deflection. Wave stability wants axial tension *above* the stream's momentum flux ($T > \rho_r v_r^2 = 588\,\text{MN}$) and lofting wants it *below* ($T_s \approx 0.5\,\text{MN}$), so the structure flies in the Kelvin–Helmholtz / firehose unstable regime—compounded, in Lofstrom's 1985 iron baseline, by an attractive $1/g^2$ Earnshaw instability across a $1\text{–}10\,\text{mm}$ airgap. Birch's 1982 static balance for an orbital ring imported a capped-tube rebound tension $T = 2 m_s V_0^2$ (our structural diagnosis of Eqs. 144–148) that does not exist on a closed ring; in 1989 Birch cautioned readers that *"some of the analysis was in error and that additional instabilities exist which must be countered."*

**The question:** *what suspension physics should hold a hypervelocity momentum stream from material constants alone, what instabilities survive every parts list, is there a genuinely local distributed controller on a finite span with real ends that holds it, and what does it cost in bits/s, power, and mass?*

---

## Current Findings (Wave 1 Verified + Wave 2 In Progress)

1. **Primary-source audit ([`docs/01-primary-sources.md`](docs/01-primary-sources.md), audited with GPT-6.2 Astra):**
   - **Lofstrom's `180 µs` figure:** Genuine in AIAA-85-1368 (§7, p. 9) and the 2009 SEC edition (§8, p. 12), where it conflates his rounded fixed-current $e$-folding time $\tau_D = \sqrt{g_0/(2 a_0)} = 188.98\,\mu\text{s}$ ($2.65\,\text{m}$ at $14\,\text{km/s}, R_D = 14\,\text{km}, g_0 = 1\,\text{mm}$) with the exponential doubling time $\tau_D \ln 2 = \mathbf{131.0\,\mu\text{s}}$ ($1.83\,\text{m}$; $\cosh$ doubling from rest is $248.9\,\mu\text{s}$; at `ShortIntro`'s $6\,\text{km}$ ambit, $\tau_D = 123.7\,\mu\text{s}$, doubling in $85.8\,\mu\text{s}$). Also documents a $10\times$ arithmetic slip on `launchloop.com/Stability`, two minor slips in Eqs. (36) & (45), and Kristian Andresen's explicit-Euler divergence in `NumericalSimulation`'s `main.cpp`.
   - **Birch's four *JBIS* papers (1982 Parts I–III, 1989):** Read in full from facsimile scans. With Table 8 Note (3)'s per-ring load ($25\,\text{kN/m}$ per ring, $V_0 = 8{,}992.8\,\text{m/s}$) and $5\,\text{cm}$ repulsive superconducting levitation (`docs/02`, `src/dispersion.py`), short waves ($\lambda < 1.58\,\text{km}$) are passively isolated, an oscillatory resonant quartet grows on $[1.58, 3.43]\,\text{km}$ ($\sigma_{\max} = 4.37\,\text{s}^{-1}$), and standing-wave buckling destabilizes every $\lambda > 7.10\,\text{km}$ ($\sigma \sim 8{,}356\,|k|$ as $k \to 0$).
2. **Wave-energy passivity, sampled-data obstructions, and separating physics from 1985 parts lists ([`docs/03-distributed-control.md`](docs/03-distributed-control.md), [`src/distributed_control.py`](src/distributed_control.py)):**
   - **Four physical no-go theorems:** (i) stationary Eulerian gap-rate damping $\dot{\eta}$ destabilizes supersonic negative-energy waves ($+3{,}041\,\text{s}^{-1}$ on D14), whereas material-velocity feedback $w = (\partial_t + v_r \partial_x) z_r$ yields an exact spatial dissipation law; (ii) purely internal rotor–sheath forces conserve total momentum and cannot stabilize $k \to 0$; (iii) passive guy-wires every $1\,\text{km}$ fail on inter-guy Bloch modes ($+24.13\,\text{s}^{-1}$ Launch Loop, $+3.95\,\text{s}^{-1}$ Birch ORS); (iv) uniform boxcar coils vanish at $\operatorname{sinc}(k a / 2) = 0$ and blow up inside the first Brillouin zone without ZOH delay prediction.
   - **Conditional limits of Lofstrom's 1985 iron/catalogue choices (not universal walls):**
     * *Turn radius & saturation:* $R_{\min} = \frac{m_r v_r^2}{w B_{\max}^2 / (2\mu_0)}$ gives $B_0 \ge 2.22\,\text{T}$ at $R_D = 6\,\text{km}$ on a $5\,\text{cm}$ single-pole footprint—leaving no margin in $2.0\,\text{T}$ FeSi (and requiring $827\,\text{V}$ on a $35\,\text{kHz}, 100\,\mu\text{m}$ ripple vs a $600\,\text{V}$ bus), whereas $2.4\,\text{T}$ FeCo, dual $10\,\text{cm}$ poles ($1.57\,\text{T}$), $1200\,\text{V}$ SiC, or a $10\,\text{T}$ superconducting repulsive guideway ($R_{\min} \approx 300\,\text{m}$, $5\,\text{cm}$ passive gap, $24.5\,\text{m}$ dead-section ballistic margin!) lift that constraint.
     * *Eddy skin depth:* The $140\,\text{kHz}$ ($25\,\mu\text{m}$ skin depth) lag exists only for a conductive iron rotor crossing $0.10\,\text{m}$ segmented poles; a continuous stator guideway or flux-excluding SC rotor removes the carrier. Likewise, a lossless ($R = 0$) persistent bias winding cancels $\frac{L_{g0}}{L_{\text{leak}} + L_{g0}}$ of Earnshaw negative stiffness passively down to DC (`docs/02` Eq. 11c).
     * *Bolus buffering:* The $325\text{–}1{,}585\,\text{g/m}$ capacitor figure assumes commercial $0.084\,\text{J/g}$ packaged THT parts at $10\%$ droop ($19\%$ utilization), whereas intrinsic polypropylene film ($\sim 0.86\,\text{J/g}$ at $400\,\text{V}/\mu\text{m}$, $75\%$ utilization at $50\%$ droop) needs $< 8\,\text{g/m}$ of active dielectric, and the $0.57\,\text{MW}$ gap surge at $11\,\text{km/s}$ is $4{,}000\times$ smaller than the $2.3\,\text{GW}$ vehicle draw from the $294\,\text{MJ/m}$ rotor.
   - **Honest scope of Wave 1's 63-cell predictor:** `predictor_63cell_synthesis` proved modal stabilizability ($|\mu_{\max}| < 1$) on a periodic ring, **but** is a non-local 63-cell Fourier circulant with a $0.181\,\mu\text{m}$ unsaturated $600\,\text{V}$ ball and $+1\%$ $h_{\text{gap}}$ fragility on Cruise/ORS. Wave 2 (`docs/07`) builds and tests a genuinely local ($r$-hop) physical-space controller on finite spans with real boundary terminations.
3. **Nonlinear $1/g^2$ reluctance, contiguous dropouts, and $7\,\text{t}$ sled transit ([`docs/04-nonlinear-dynamics-and-faults.md`](docs/04-nonlinear-dynamics-and-faults.md), [`src/nonlinear_sim.py`](src/nonlinear_sim.py)):**
   - Under Lofstrom's $1\,\text{mm}$ unpinned attractive baseline and chosen $30\text{–}40\,\text{A}$ trim limits ($\chi_{\text{amp}} = 1.31$ on D14 vs $\chi_{\text{sat}} = 3.79$), the outward capture basin is bounded by $\eta_{\text{sep}} = g_0(\sqrt{\chi}-1)$ ($+127.4\,\mu\text{m}$ on D14, $+103.0\,\mu\text{m}$ on D6), with closed-form first-integral dropout theorems matching PDE sweeps (`M = 6, 9, 16, 24, 30` on D14 for $\chi = 1.3, 1.5, 2.0, 3.0, 4.0$). Wave 2 extends `src/nonlinear_sim.py` directly to persistent flux-pinned and $5\,\text{cm}$ repulsive suspensions.

---

## Repository Map & Cross-Family Attribution

Model names and independent cross-family reviews are credited openly throughout the repository:
- **Core Derivations & Solvers (`docs/`, `src/`):**
  - [`docs/01-primary-sources.md`](docs/01-primary-sources.md): primary-source audit of Lofstrom and Birch *(Gemini 4 Carbon + GPT-6.2 Astra)*.
  - [`docs/02-linearised-equations.md`](docs/02-linearised-equations.md) & [`src/dispersion.py`](src/dispersion.py): coupled PDEs, Faraday motional back-EMF, energy identity, and Launch Loop / Birch ORS dispersion *(Gemini 4 Carbon + GPT-6.2 Astra)*.
  - [`docs/03-distributed-control.md`](docs/03-distributed-control.md) & [`src/distributed_control.py`](src/distributed_control.py): sampled-data ZOH + RL synthesis, Bloch/Bode obstructions, C wire/state structs, eddy diffusion, and hardware diagnostics *(GPT-6.2 Astra, Kimi, Gemini 4 Carbon, with Wave-2 framing corrections from Claude)*.
  - [`docs/04-nonlinear-dynamics-and-faults.md`](docs/04-nonlinear-dynamics-and-faults.md) & [`src/nonlinear_sim.py`](src/nonlinear_sim.py): nonlinear $1/g^2$ + coenergy RL dynamics, exact dropout separatrix theorems, and $5\,\text{t}$/$7\,\text{t}$ sled bolus transit *(Gemini 4 Carbon + Grok deflector cross-check; Wave-2 repulsive/flux-pinned & continuation extension by GPT-6.2 Astra)*.
  - *(Landing in Wave 2 via GPT-6.2 Astra)*: `docs/05-first-principles-design-space.md` (`src/design_space.py`), `docs/06-frame-dissipation-and-info-floor.md` (`src/frame_dissipation_info.py`), and `docs/07-local-finite-array-controller.md` (`src/finite_array_sim.py`).
- **Candid Critiques & Independent Reviews (`HORSESHIT.md`, `reviews/`):**
  - [`HORSESHIT.md`](HORSESHIT.md): refuted literature claims, Wave-1 framing mistakes, and idealizations still open in our 1D models.
  - [`reviews/01-astra-audit-wave1.md`](reviews/01-astra-audit-wave1.md): blind equation & primary-source audit (**GPT-6.2 Astra**).
  - [`reviews/02-astra-control-wave1.md`](reviews/02-astra-control-wave1.md): blind sampled-data suspension derivation & `suspension.py` (**GPT-6.2 Astra**).
  - [`reviews/03-kimi-eddy-wave1.md`](reviews/03-kimi-eddy-wave1.md): eddy-current harmonic drag & commercial capacitor ledger (**Kimi**).
  - [`reviews/04-grok-dropout-wave1.md`](reviews/04-grok-dropout-wave1.md): nonlinear deflector dropout runs & errata (**Grok**).
  - [`reviews/05-claude-wave2-review.md`](reviews/05-claude-wave2-review.md): Wave-2 critique separating material constants from 1985 parts lists (**Claude**).
- [`START.md`](START.md), [`TERMINAL.md`](TERMINAL.md), & [`sources/`](sources/): problem seed and forum/Orion's Arm finds from [nextember](https://github.com/emberian/nextember).

---

## Real Technical Bridges to Sister Repositories

Keeping connections strictly limited to verified capabilities that already exist in sister repositories ([`whatember`](https://github.com/emberian/whatember)):

- **[`obend`](https://github.com/emberian/obend) (`lean/Obend`):**
  - *Rational Control Barrier & Hybrid Flowpipe Certificates (`Obend.Analysis.SosLyapunov`, `Obend.Analysis.Flowpipe`, `Obend.Analysis.Hybrid`):* Clearing $(g_0 + \eta)^2$ turns the nonlinear $1/g^2$ + voltage-saturated RL capture-basin problem into a polynomial/rational hybrid barrier obligation directly matching `sos-lyapunov-cbf@1` and `hybrid-flowpipe@1`.
  - *Port-Hamiltonian Interconnection & Fixed-Point SiC RTL (`Obend.Geometry.DiracDoubleCat`, `Obend.Apps.FocHil`, `Obend.Hardware.YosysLec`):* Formalizes power-conserving gyrator coupling (`dirac_power_conservation`) and LUT-free fixed-point $(g_0/g)^2$ reciprocals (`evalQ32Reciprocal_residual_bound`) with 1-cycle hardware fault dominance verified by Yosys + Bitwuzla LEC.
- **[`spice-smt-bench`](https://github.com/emberian/spice-smt-bench):**
  - Lowers $400\,\text{V}$ GaN (`gan_sic` PDK) and $600\text{–}1200\,\text{V}$ SiC H-bridge netlists and pulse electro-thermal ODEs to SMT/interval certificates.
