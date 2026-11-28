# Distributed Control: Obstructions, Constructive Synthesis, Data Structures, and Cost Ledger

This document analyses the sampled-data obstructions, passivity laws, node data structures, and hardware sizing for Keith Lofstrom's Launch Loop and Paul Birch's Orbital Ring, backed by the executable calculations in [`src/distributed_control.py`](../src/distributed_control.py).

> **Provenance & Attribution:** The sampled-data ZOH + reciprocal-EMF formulation, Eulerian vs. material-velocity contraction theorem, periodic guy-wire Bloch counterexample, discrete Jensen/Bode sensitivity integral, 63-cell periodic predictor (and its caveats below), `96 B` lane state / `48 B` neighbor frame, and baseline engineering allowances were derived by **GPT-6.2 Astra** ([`reviews/02-astra-control-wave1.md`](../reviews/02-astra-control-wave1.md)). The spatial-harmonic solid-iron eddy-drag formula, finite-sheet $\tanh(q)/q$ diffusion transfer, and commercial $400\,\text{V}$ GaN / KEMET film-capacitor ledger were derived by **Kimi** ([`reviews/03-kimi-eddy-wave1.md`](../reviews/03-kimi-eddy-wave1.md)). Critical separation of Lofstrom's 1985 iron/catalogue choices from first-principles physics, and identification of the non-locality of the 63-cell Fourier predictor, are due to **Claude** ([`reviews/05-claude-wave2-review.md`](../reviews/05-claude-wave2-review.md)).

---

## 1. Summary Verdict (and What Wave 1 Proved vs. Left Open)

1. **Four sharp physical no-go theorems (independent of parts lists):**
   - **Stationary Eulerian damping blowup:** Damping a fixed coil's local gap rate $\dot{\eta}(x, t)$ rather than the material rotor velocity $w = (\partial_t + v_r \partial_x) z_r$ injects negative damping into negative-energy supersonic waves ($\omega < v_r k$), driving $\operatorname{Re}(s) = \mathbf{+3{,}041\,\text{s}^{-1}}$ even on a rigidly anchored $14\,\text{km}$ D-deflector. Conversely, material-velocity feedback obeys the exact spatial dissipation law $\partial_t e + \partial_x J = -2 m_r \zeta_r \omega_r w^2 \le 0$.
   - **Free-span internal-force conservation:** Without an external transverse reaction $u_e$ on the sheath, internal magnetic forces conserve combined rotor+sheath transverse momentum ($k = 0$ translation/drift is uncontrollable and unobservable from $\eta, \ddot{z}_s, i_c$), and every local gap+accelerometer law leaves long waves growing at $\sigma \approx 6{,}393\,|k|\,\text{s}^{-1}$ (Launch Loop) and $8{,}356\,|k|\,\text{s}^{-1}$ (Birch ORS).
   - **Inter-guy Bloch-wave blowup & the 16-second Kevlar acoustic delay:** Adding passive guy-wires or skyhook tethers every $L = 1\,\text{km}$ with stiffness $K_g = 10^7\,\text{N/m}$ and damping $C_g = 10^5\,\text{N}\cdot\text{s/m}$ leaves inter-guy Bloch modes ($q L = 0.8\pi$, with near-nodes at the tether heads) growing at **$\mathbf{+24.13\,\text{s}^{-1}}$** on the Launch Loop and **$\mathbf{+3.95\,\text{s}^{-1}}$** on Birch's Orbital Ring (Table 8 Note 3 parameters). Moreover, a $113\,\text{km}$ diagonal Kevlar guy from $80\,\text{km}$ altitude has a **$16\,\text{s}$** axial wave transit time.
   - **Blind-wavelength theorem ($\operatorname{sinc}(k a / 2) = 0$) and ZOH Brillouin instability:** Uniform coils/sensors of pitch $a$ apply **identically zero modal force** and read **zero motional EMF** at every harmonic $k_j = 2\pi j / a$ ($j \ne 0$). Under exact zero-order hold (ZOH), reciprocal RL coil lag, and a single tick $\Delta t = a / v_r$ of compute delay, an unpredicted 1-neighbor finite-difference law stabilizes long waves ($k \le 0.1\text{–}0.2\,\text{m}^{-1}$) but blows up inside the first Brillouin zone ($k \approx 4.50\,\text{m}^{-1}$ on D14 at $+5{,}088\,\text{s}^{-1}$; $k \approx 0.58\,\text{m}^{-1}$ on the cruise track at $+74.3\,\text{s}^{-1}$).

2. **Honest scope of the 63-cell periodic predictor (`predictor_63cell_synthesis`):**
   - Solving a 1-tick ZOH state predictor bin-by-bin across a 63-cell periodic ring places every resolved eigenvalue strictly inside the unit disk ($|\mu_{\max}| < 1$), **proving sampled-data modal stabilizability** with finite RL inductance, motional EMF, and 1-tick compute delay.
   - **What it does NOT yet show (resolved in Wave 2, `docs/07`):** Because `predictor_63cell_synthesis` assigns a separate $K(k)$ per Fourier mode on a periodic ring, its physical-space realization is a **non-local 63-cell circulant convolution**, not a 1- or 2-neighbor stencil; its normalized eigenvector matrices are poorly conditioned ($4.69 \times 10^{10}$ on Cruise), causing a **$+1\%$ shift in $h_{\text{gap}}$** to destabilize Cruise ($+2.76\,\text{s}^{-1}$) and ORS ($+1.27\,\text{s}^{-1}$); flattening short bending modes on D14/D6 restricts the **unsaturated $600\,\text{V}$ ball to at most $0.182\,\mu\text{m}$ (D14) / $0.320\,\mu\text{m}$ (D6)** even along a single initial state direction (*unsuitable for tens of micrometres of arbitrary runout* without high-$k$ rolloff); and it assumes an ideal external force port $u_e$ on a periodic ring rather than explicit AMD ballast stroke, staggered coils, and finite end reflections.

3. **Three conditional limits of Lofstrom's 1985 iron/catalogue baseline (and the physics escape routes; see `docs/05`):**
   - **Conditional limit 1 ($6\,\text{km}$ Ambit under FeSi + $5\,\text{cm}$ single-pole footprint + $600\,\text{V}$ bus):** First-principles magnetic pressure gives $R_{\min} = \frac{m_r v_r^2}{w B_{\max}^2 / (2\mu_0)}$. For Lofstrom's $5\,\text{cm}$ projected width at $R_D = 6\,\text{km}$ ($98\,\text{kN/m}$), $B_0 \ge \mathbf{2.22\,\text{T}}$ before trim (vs $1.45\,\text{T}$ at $R_D = 14\,\text{km}$), leaving no demonstrated magnetic margin in $2.0\,\text{T}$ FeSi (`R_min = 7.4 km` at $2.0\,\text{T}$), and a $100\,\mu\text{m}, 0.4\,\text{m}$ ($35\,\text{kHz}$) ripple demands **$827\,\text{V}$ / $40.7\,\text{A}$** (exceeding a $600\,\text{V}, 40\,\text{A}$ bridge, though cleared by $1200\text{–}1700\,\text{V}$ SiC). *Escape routes:* $2.4\,\text{T}$ FeCo (Permendur), widening/splitting the pole footprint ($1.57\,\text{T}$ on $10\,\text{cm}$), or switching to a $10\,\text{T}$ superconducting repulsive guideway ($R_{\min} \approx 300\,\text{m}$, zero iron saturation, $5\,\text{cm}$ passive gap!).
   - **Conditional limit 2 ($140\,\text{kHz}$ skin depth under $0.10\,\text{m}$ segmented poles + iron rotor):** Crossing $0.10\,\text{m}$ poles at $14\,\text{km/s}$ creates a $140\,\text{kHz}$ carrier ($\delta_{\text{skin}} = 24.6\,\mu\text{m}$ at $\mu_r = 1{,}500$; $43.1^\circ$ force lag and $12.3\,\text{GW}$ drag over $88\,\text{km}$ in solid iron at $1\%$ mismatch; $7.3^\circ$ in flux-aligned $0.25\,\text{mm}$ FeSi; $0.26^\circ$ in $25\,\mu\text{m}$ nanocrystalline tape). *Escape route:* An azimuthally continuous stator guideway or flux-excluding superconducting rotor eliminates the $v_r / a$ segmented carrier entirely, leaving only the control band.
   - **Conditional limit 3 (Commercial $0.084\,\text{J/g}$ film capacitors at $10\%$ droop vs. Lofstrom's $300\,\text{g/m}$ line):** Using packaged $40\,\mu\text{F}, 450\,\text{V}, 38.19\,\text{g}$ THT film capacitors (`KEMET C4AQ`, $3.2\,\text{J}$ at $400\,\text{V} = 0.084\,\text{J/g}$) with $10\%$ bus droop ($19\%$ energy utilization) requires **$325\,\text{g/m}$** ($5\,\text{J/m}$ recovered) to **$1{,}585\,\text{g/m}$** ($25\,\text{J/m}$ raw; **$76\,\text{g/m}$** at full discharge). *Escape routes:* Intrinsic polypropylene film stores $\frac{1}{2}\varepsilon_0 \varepsilon_r E^2 / \rho \approx 0.6\text{–}1.7\,\text{J/g}$ at $350\text{–}600\,\text{V}/\mu\text{m}$ ($75\%$ utilization at $50\%$ droop $\implies$ **$< 15\,\text{g/m}$** of active dielectric), $25\,\text{g/m}$ is only $0.35\%$ of the $7.1\,\text{kg/m}$ sheath, and the $0.57\,\text{MW}$ gap surge at $11\,\text{km/s}$ is $4{,}000\times$ smaller than the $2.3\,\text{GW}$ vehicle power already drawn from the $294\,\text{MJ/m}$ rotor (accessible via longer sleds, inductive wave recovery, or cock-and-release counterweights). For gap metrology, $1/g$ coil-inductance self-sensing and sub-picometre homodyne interferometry easily clear the $140\,\text{kHz}$ bandwidth floor; the real engineering threat is $60\,\text{eV}$ sputter coating on optical windows, not sensor chip bandwidth.

---

## 2. Exact Passivity, Wave-Energy Contraction, and Sampled-Data Limits

### 2.1 Why Eulerian damping fails and material-velocity decoupling succeeds

Let $r_i(x, t)$ denote the transverse displacement of stream $i$ (moving at speed $v_i$), $y(x, t)$ the sheath displacement, $q_i = r_i - y$ the airgap perturbation, and $w_i = D_i r_i = (\partial_t + v_i \partial_x) r_i$ the **material transverse velocity** of a rotor element. Under bilateral incremental magnetic force $F_i = h_i q_i + b_i i_i$ (positive pushing rotor $+r$ and sheath $-y$) and external sheath reaction $u_e$:

$$m_i D_i^2 r_i + B_i \partial_x^4 r_i - T_i \partial_x^2 r_i = F_i + d_i, \qquad m_s \partial_t^2 y + B_s \partial_x^4 y - T_s \partial_x^2 y = -\sum_i F_i + u_e + d_s. \tag{1}$$

Choosing target natural frequencies $\omega_i, \omega_s > 0$ and damping ratios $\zeta_i, \zeta_s \in (0, 1)$, command:

$$F_i^* = -m_i (\omega_i^2 r_i + 2 \zeta_i \omega_i w_i), \qquad i_i^* = \frac{F_i^* - h_i q_i}{b_i}, \qquad u_e^* = \sum_i F_i - m_s (\omega_s^2 y + 2 \zeta_s \omega_s \partial_t y), \tag{2}$$

using delivered magnetic force $F_i$ in $u_e^*$. In the ideal force-tracking limit ($F_i = F_i^*$, $u_e = u_e^*$), the closed-loop characteristic polynomials decouple completely:

$$\text{Rotor } i:\ \ (s + i k v_i)^2 + 2\zeta_i \omega_i (s + i k v_i) + \omega_i^2 + \frac{T_i k^2 + B_i k^4}{m_i} = 0, \tag{3a}$$

$$\text{Sheath}:\ \ s^2 + 2\zeta_s \omega_s s + \omega_s^2 + \frac{T_s k^2 + B_s k^4}{m_s} = 0. \tag{3b}$$

Every wavenumber $k \in \mathbb{R}$ (including $k = 0$) decays exponentially with $\operatorname{Re}(s) = -\zeta_i \omega_i < 0$ (underdamped regime) and $-\zeta_s \omega_s < 0$. Better yet, defining the rotor wave energy density and spatial energy flux

$$e_i = \frac{1}{2}\big(m_i w_i^2 + m_i \omega_i^2 r_i^2 + T_i (\partial_x r_i)^2 + B_i (\partial_x^2 r_i)^2\big), \qquad J_i = v_i e_i - T_i w_i \partial_x r_i + B_i (w_i \partial_x^3 r_i - \partial_x w_i \partial_x^2 r_i), \tag{4}$$

multiplying the closed-loop rotor PDE by $w_i = D_i r_i$ yields the **exact spatial dissipation law**:

$$\frac{\partial e_i}{\partial t} + \frac{\partial J_i}{\partial x} = -2 m_i \zeta_i \omega_i w_i^2 \le 0. \tag{5}$$

Time-averaged wave power flux $J_i$ strictly contracts across every segment ($\|S_{\text{wave}}(i\omega)\|_2 \le 1$): downstream spatial wave amplification ("string instability" in the matched wave-energy norm) is impossible! Conversely, replacing material velocity $w_i = D_i r_i$ with local Eulerian velocity $\partial_t r_i$ on a fixed D14 guide shifts Eq. (3a) to $(s + i k v_r)^2 + 1.4 \omega_r s + \omega_r^2 + B_r k^4 / m_r = 0$, which crosses into the right half-plane as soon as $v_r |k| > \omega_r$ ($\operatorname{Re} s = \mathbf{+3{,}041\,\text{s}^{-1}}$ at $k = 1\,\text{m}^{-1}$).

### 2.2 Sampled-data RL + ZOH + delay verification and Bode waterbed integral

For cells of pitch $a$ sampled at the advective CFL period $\Delta t = a / |v_r|$, a single upstream neighbor hop computes $\hat{w}_{j,n} = (\bar{r}_{j,n} - \bar{r}_{j - \operatorname{sgn}(v), n-1}) / \Delta t$ exactly along the characteristic! However, three physical non-idealities enter simultaneously (`src/distributed_control.py`):

1. **Terminal coil inductance & stationary back-EMF:** $V_c = R_c i_c + L_c \dot{\imath}_c + a b\, \dot{\bar{q}}$, where motional EMF depends on **Eulerian** $\dot{\bar{q}}$ while damping requires **Lagrangian** $w$.
2. **One-tick digital compute + ZOH hold delay** ($1.5 \Delta t$ effective low-frequency phase lag).
3. **Galerkin boxcar aperture** $S_a(k) = \operatorname{sinc}(k a / 2)$ on both sensing and actuation, creating exact controllability/observability zeros at $k_j = 2\pi j / a$ ($j \ne 0$) unless two staggered coil layers offset by $a/2$ (or $0.4a / 0.6a$ unequal pitch) are interleaved.

Breaking the discrete loop at the $k = 0$ bridge-voltage port confirms Jensen's discrete Bode sensitivity theorem $\frac{1}{\Delta t}\int_0^\pi \ln |S_d(e^{i\theta})|\,d\theta = \pi \sum_{|p_d|>1} \frac{\ln |p_d|}{\Delta t}$ to four decimal places:

| Zone | Cell pitch $a$ | Sample rate $f_s$ | Open-voltage RHP rate $p_{\text{open}}$ | Bode waterbed area $\pi p_{\text{open}}$ | Peak sensitivity $\|S_d\|_\infty$ | 1-tick predictor $\max_k |\mu(k)|$ | Peak $V$ per $1\,\mu\text{m}$ short mode | Unknown fault gap ratio (DC / $0.1 f_s$) | $+1\%$ $h_{\text{gap}}$ drift rate |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **LL Cruise ($80\,\text{km}$)** | $1.0\,\text{m}$ | $14.0\,\text{kHz}$ | — | — | — | **$0.999925$** | $0.22\,\text{V}$ | **$2.17\times$** / $1.13\times$ | $+2.76\,\text{s}^{-1}$ *(needs rolloff)* |
| **LL D-Deflector ($14\,\text{km}$)** | $0.10\,\text{m}$ | $140.0\,\text{kHz}$ | $2{,}662.2\,\text{s}^{-1}$ | $8{,}363.4\,\text{rad/s}$ | **$1.345$** | **$0.986858$** | $3{,}319\,\text{V}$ | **$1.20\times$** / $0.98\times$ | **$-1{,}748.8\,\text{s}^{-1}$** |
| **LL Ambit ($6\,\text{km}$)** | $0.10\,\text{m}$ | $140.0\,\text{kHz}$ | $4{,}154.7\,\text{s}^{-1}$ | $13{,}052.5\,\text{rad/s}$ | **$1.348$** | **$0.979996$** | $1{,}892\,\text{V}$ | **$1.59\times$** / $1.39\times$ | **$-2{,}665.5\,\text{s}^{-1}$** |
| **Birch ORS ($300\,\text{km}$)** | $5.0\,\text{m}$ | $1.80\,\text{kHz}$ | — | — | — | **$0.999805$** | $0.032\,\text{V}$ | **$0.83\times$** / **$1.16\times$** | $+1.27\,\text{s}^{-1}$ *(needs rolloff)* |

*Key takeaway from the table:* Notice four facts revealed by the sampled-data multi-branch calculation (`src/distributed_control.py` & [`reviews/02-astra-control-wave1.md`](../reviews/02-astra-control-wave1.md)):
- First, **non-locality and $600\,\text{V}$ saturation radius:** `predictor_63cell_synthesis` computes a distinct $K(k)$ per Fourier mode, corresponding in physical space to a **63-cell circulant convolution** (not a local 1- or 2-neighbor law). Moreover, on D14/D6, flattening unresolved short bending waves demands $3{,}319\,\text{V}/\mu\text{m}$ and $1{,}892\,\text{V}/\mu\text{m}$, restricting the **unsaturated $600\,\text{V}$ ball to at most $0.181\,\mu\text{m}$ (D14) and $0.317\,\mu\text{m}$ (D6)** even along a single initial state direction—unsuitable for tens of micrometres of runout unless high-$k$ gains are rolled off above $k_{c,\text{Earn}}$ ($7.6\text{–}21.6\,\text{m}^{-1}$) so passive bending $B_r k^4$ and Lenz flux-pinning carry short waves.
- Second, **eigenvector ill-conditioning on two-timescale spans:** On Cruise ($4.69 \times 10^{10}$ condition number) and ORS ($8.75 \times 10^4$), full-band modal pole placement loses stability under a $+1\%$ shift in $h_{\text{gap}}$ ($+2.76\,\text{s}^{-1}$ and $+1.27\,\text{s}^{-1}$), motivating the rolled-off physical-space controller in `docs/07`.
- Third, **multi-branch fault peaking:** Even when every travelling eigenchannel has strict norm contraction $|\rho| < 1$, an unknown static or low-frequency voltage fault on a single coil excites a linear combination of branches whose interference produces a **$1.16\times\text{–}2.17\times$** physical gap overshoot downstream before decaying.
- Fourth, **all dollar and component-mass totals in §4.2 below are illustrative engineering design allowances**, not flight-qualified hardware quotes; see `src/distributed_control.py` (`hardware_and_field_diagnostics`) for the executable formulas behind every magnetic field, ripple voltage, cryogenic COP, and packaged-vs-intrinsic dielectric comparison.

---

## 3. Realizing the External Sheath Reaction $u_e$ (Split-Band AMD + Tether Architecture)

Where does the external force $u_e$ in Eq. (2) physically come from on an $80\,\text{km}$ track or $300\,\text{km}$ Orbital Ring?

1. **Why passive guy-wires, wings, and thrusters cannot carry the AC loop alone:**
   - *Guy-wires ($80\,\text{km}$):* Axial acoustic wave speed in Kevlar-epoxy is $\sim 7.0\,\text{km/s}$ ($16\,\text{s}$ transit over a $113\,\text{km}$ diagonal cable), and point attachments every $1\,\text{km}$ leave inter-guy Bloch modes growing at $+24.1\,\text{s}^{-1}$.
   - *Aerodynamic surfaces ($80\,\text{km}$):* Ambient mesopause density $\rho_{\text{air}} = 1.9 \times 10^{-5}\,\text{kg/m}^3$ has zero lift in calm air and requires $111\,\text{m}^2/\text{m}$ of wing area at $100\,\text{m/s}$ just to generate $10\,\text{N/m}$.
   - *Reaction thrusters ($I_{\text{sp}} \approx 300\,\text{s}$):* Even $1\,\text{N/m}$ of continuous alternating thrust burns $28.8\,\text{kg/m/day}$ of propellant ($57{,}600\,\text{tonnes/day}$ over $2{,}000\,\text{km}$) and $2.5\,\text{kW/m}$ ($5\,\text{GW}$).
2. **Viable split-band physical realization:**
   - **AC band ($\omega > \omega_{\text{AMD}} \approx 1\text{–}2\,\text{rad/s}$): Suspended Ballast Active Mass Dampers (AMDs).** Both designs already carry massive non-magnetic deadweight aloft: on the Launch Loop, $3.1\,\text{kg/m}$ of cable/hardware spine + $0.7\,\text{kg/m}$ outer envelope sits alongside the $2.4\,\text{kg/m}$ magnet rail; on Birch's ORS, $2{,}500\,\text{kg/m}$ of skyhook structure, cryostats, and power buses sits below the superconducting coils. Mounting the magnet rail on a $\pm 50\,\text{mm}$-stroke linear voice-coil suspension against this ballast mass $m_b$ realizes $u_{e,\text{AC}}(s) = \frac{m_b s^2}{m_b s^2 + c_b s + k_b} u_{\text{cmd}}$ with zero propellant and zero ground latency! Sizing check: cancelling $1.52\,\text{N/m}$ at $10\,\text{Hz}$ on the Launch Loop requires only **$0.008\,\text{mm}$** stroke on $m_b = 3\,\text{kg/m}$ ($0.77\,\text{mm}$ at $1\,\text{Hz}$); cancelling $36.1\,\text{N/m}$ at $1\,\text{Hz}$ on Birch's twin-ring ORS requires $\pm 50\,\text{mm}$ stroke on $m_b = 18.3\,\text{kg/m}$ ($< 1\%$ of Birch's $2{,}500\,\text{kg/m}$ skyhook mass).
   - **DC / sub-Hz band ($\omega < \omega_{\text{AMD}}$):** Slow drift below $0.2\,\text{Hz}$ ($\lambda \gtrsim 2\text{–}10\,\text{km}$) is offloaded to **active force-controlled tether heads** on diagonal Kevlar anchor cables (spaced every $2\text{–}5\,\text{km}$ on inclines/tracks, or Jacob's Ladders every $\le 1.5\,\text{km}$ on an ORS unless adjacent skyhooks actively damp the $2.1\,\text{km}$ and $>7.1\,\text{km}$ unstable bands via differential ring deflection within the $50\,\text{mm}$ gap).

---

## 4. Concrete Node Architecture, Memory/Wire Data Structures, and Cost Ledger

### 4.1 Per-cell processor state and deterministic neighbor packet

Each control lane executes on a local deterministic MCU/FPGA slice (`STM32G474`-class per $1\text{–}2\,\text{m}$ track cell at $14\,\text{kHz}$; one radiation-tolerant / industrial FPGA per $1\,\text{m}$ D-deflector block driving ten parallel $0.10\,\text{m}$ SiC H-bridge lanes at $140\,\text{kHz}$). Local positions are stored as `binary32` offsets from a surveyed tile origin so nanometer precision is never lost to Earth-radius floating-point cancellation:

```c
#include <stdint.h>

/* 96-byte cache-line-aligned per-lane real-time control state */
typedef struct {
    uint64_t stamp_ns;              /* 0..7:   disciplined White-Rabbit / fiber clock [ns] */
    uint32_t sequence;              /* 8..11:  monotonic sample counter */
    uint32_t fault_flags;           /* 12..15: desat, overcurrent, missed-pkt, range-gate */
    float    gap_m;                 /* 16..19: current cell-averaged gap q_{j,n} [m] */
    float    gap_prev_m;            /* 20..23: previous gap q_{j,n-1} [m] */
    float    upstream_rotor_prev_m; /* 24..27: neighbor r_{j-sgn(v), n-1} [m] */
    float    rotor_m;               /* 28..31: reconstructed rotor pose r_{j,n} [m] */
    float    sheath_m;              /* 32..35: tile-relative sheath pose y_{j,n} [m] */
    float    sheath_vel_mps;        /* 36..39: inertial/truss-fused dy/dt [m/s] */
    float    sheath_acc_mps2;       /* 40..43: local MEMS accelerometer [m/s^2] */
    float    acc_bias_mps2;         /* 44..47: estimated accelerometer bias [m/s^2] */
    float    coil_current_a;        /* 48..51: measured trim current i_{j,n} [A] */
    float    coil_current_ref_a;    /* 52..55: target trim current i*_{j,n} [A] */
    float    voltage_next_v;        /* 56..59: ZOH bridge voltage queued for n+1 [V] */
    float    voltage_held_v;        /* 60..63: ZOH bridge voltage active on [n, n+1) [V] */
    float    mat_vel_mps;           /* 64..67: material velocity w_{j,n} [m/s] */
    float    amd_stroke_m;          /* 68..71: local AMD reaction-mass stroke [m] */
    float    ext_force_next_npm;    /* 72..75: queued AMD/tether force command [N/m] */
    float    ext_force_meas_npm;    /* 76..79: load-cell / voice-coil force [N/m] */
    uint32_t tile_epoch;            /* 80..83: laser-truss survey epoch */
    uint32_t missed_packets;        /* 84..87: upstream drop counter */
    int32_t  tile_id;               /* 88..91: spatial segment index */
    uint32_t crc_error_count;       /* 92..95: link integrity counter */
} ControlLaneState;                 /* sizeof == 96 bytes */

/* 48-byte network-byte-order point-to-point neighbor wire frame (one per tick) */
typedef struct __attribute__((packed)) {
    uint64_t stamp_ns;              /* 0..7:   sample timestamp [ns] */
    uint32_t tile_epoch;            /* 8..11:  datum epoch */
    uint32_t sequence;              /* 12..15: tick sequence */
    uint32_t source_cell;           /* 16..19: sender cell ID */
    uint16_t status_flags;          /* 20..21: health / saturation bits */
    uint8_t  stream_lane;           /* 22:     stream index (0 or 1) */
    uint8_t  proto_version;         /* 23:     wire format version */
    int32_t  gap_nm;                /* 24..27: q_{j,n} in nanometres */
    int32_t  sheath_nm;             /* 28..31: y_{j,n} in nanometres */
    int32_t  mat_vel_umps;          /* 32..35: w_{j,n} in micrometres/s */
    int32_t  current_ma;            /* 36..39: i_{j,n} in milliamperes */
    int32_t  sheath_acc_umps2;      /* 40..43: a_{s,j,n} in micrometres/s^2 */
    uint32_t crc32c;                /* 44..47: Castagnoli CRC-32C over bytes 0..43 */
} NeighborFrame48;                  /* sizeof == 48 bytes */
```

- **Memory footprint per node:** `96 B` lane state + `64 × 24 B = 1,536 B` pose ring buffer (for delayed laser-truss / satellite range fusion) + `192 B` double-buffered neighbor RX + `64 B` calibration coefficients = **`1,888 bytes` SRAM** (`2,240 bytes` on dual-ring ORS)—fits entirely in zero-wait-state tightly coupled SRAM/BRAM with zero cache misses.
- **Point-to-point optical/LVDS link bandwidth (8b/10b coded, 54-byte framed):**
  * **LL Cruise ($1\,\text{m}$, $14\,\text{kHz}$):** $7.56\,\text{Mb/s}$ per direction ($5\,\text{ns}$ fiber flight vs $71.4\,\mu\text{s}$ rotor flight).
  * **LL D-Deflector ($0.10\,\text{m}$, $140\,\text{kHz}$, 10 lanes/m):** $75.6\,\text{Mb/s}$ per lane, $756\,\text{Mb/s}$ aggregated per $1\,\text{m}$ FPGA block ($1.25\,\text{Gbaud}$ transceiver serializes one frame in $0.432\,\mu\text{s}$, well inside the $7.14\,\mu\text{s}$ tick; clock jitter must stay $< 50\,\text{ns}$ so $14\,\text{km/s}$ axial tag slip stays $< 0.70\,\text{mm}$).
  * **Birch ORS ($5\,\text{m}$, $1.80\,\text{kHz}$):** $0.97\,\text{Mb/s}$ per ring direction.

### 4.2 Mass, power, and capital-cost ledger (exposing the capacitor & cryogenics bottlenecks)

| Metric | LL Cruise Track ($4{,}000\,\text{km}$ fwd+ret) | LL D-Deflectors ($2 \times 44\,\text{km}$ at $R_D = 14\,\text{km}$) | Birch Twin-Ring ORS ($41{,}959\,\text{km}$ circumference) |
|---|---:|---:|---:|
| **Cell pitch / total cells** | $1.0\text{–}2.0\,\text{m}$ / $2\text{–}4 \times 10^6$ | $0.10\,\text{m}$ / $8.80 \times 10^5$ | $5.0\,\text{m}$ / $8.39 \times 10^6$ |
| **Power stage** | $650\,\text{V}$ GaN/SiC H-bridge on $400\,\text{V}$ bus | $1200\,\text{V}$ SiC H-bridge (`21 mOhm`) on $600\,\text{V}$ bus | $100\,\text{V}$ Si MOSFET H-bridge on $48\,\text{V}$ warm trim bus |
| **Electronics + DC-link cap mass** | **$369\,\text{g/m}$** ($80\%$ bolus recovery) to **$1{,}630\,\text{g/m}$** (raw $25\,\text{J/m}$, $10\%$ droop) vs Lofstrom's $300\,\text{g/m}$ budget! | **$1.80\,\text{kg/m}$** (electronics/caps/cooling) + $9.6\,\text{kg/m}$ coils/poles = **$11.4\,\text{kg/m}$** | **$0.39\,\text{kg/m}$** electronics/caps + $3.63\,\text{kg/m}$ trim copper/frame = **$4.02\,\text{kg/m}$** (plus $5.73\,\text{kg/m}$ main SC composite) |
| **Quiescent + nominal trim power** | $0.5\,\text{MW}$ logic standby; **$33\,\text{MW}$** active PWM + copper ($8.2\,\text{W/m}$ at $100\,\mu\text{m}, 10\,\text{Hz}$) | **$32\,\text{MW}$** active SiC switching + copper ($365\,\text{W/m}$ at $10\,\mu\text{m}, 500\,\text{Hz}$) + **$14\,\text{MW}$** FeSi eddy drag ($0.25\,\text{mm}$ lam, $1\%$ mismatch) | **$277\,\text{MW}$** warm trim + **$138\,\text{GW}$** cryo plant ($10\,\text{W/m}$ cold load at $4.5\,\text{K}$, $20\%$ Carnot COP; drops $\sim 15\times$ with $77\,\text{K}$ REBCO!) |
| **Controller + magnet hardware cost** | **$\approx \$1.48\,\text{B}$** ($\sim \$370/\text{m}$ incl. coils/poles; $\$391\,\text{M}\text{–}\$1.53\,\text{B}$ electronics/caps depending on bolus recovery) | **$\approx \$300\,\text{M}$** ($\sim \$3{,}410/\text{m}$ for both $14\,\text{km}$ semicircles, excl. ocean/civil foundation) | **$\approx \$13.4\,\text{B}$** warm trim hardware + **$\approx \$72\,\text{B}$** superconducting composite (excl. launch/bootstrap & cryo plant) |

*(Radiative cooling check at $80\,\text{km}$ vacuum: blackbody emission at $350\,\text{K}$ against a $250\text{–}300\,\text{K}$ radiative sink with $\varepsilon = 0.90$ sheds $352\,\text{W/m}^2$, requiring $234\,\text{cm}^2/\text{m}$ of $0.25\,\text{mm}$ Al fin [$15.8\,\text{g/m}$] for $8.2\,\text{W/m}$ continuous track dissipation.)*
