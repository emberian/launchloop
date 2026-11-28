> **Provenance:** Wave-1 attractive $1/g^2$ + coenergy RL capture, analytical dropout theorems, and $7\,\text{t}$ sled transit derived by **Gemini 4 Carbon** (with deflector cross-checks by **Grok**, [`reviews/04-grok-dropout-wave1.md`](../reviews/04-grok-dropout-wave1.md)); Wave-2 persistent flux-pinned and $50\,\text{mm}$ repulsive capture/reentry envelopes, center-gap pseudo-arclength continuation + transient IVP cruise fault verification, and bilateral distributed sled sizing derived and implemented by **GPT-6.2 Astra** (`codex`, Wave 2), verified by **Gemini 4 Carbon**.

# Nonlinear suspension capture, contiguous faults and sled transit

The capture basin, contiguous dead length and sled pulse depend on suspension physics, clearance, alloy or superconducting stress limit, and amplifier headroom. This chapter compares the original attractive winding with persistent-flux and repulsive guideways on D14, D6 and the cruise track. The [nonlinear solver](../src/nonlinear_sim.py) reports the assumptions and runs underlying the tables. The long-wave reaction problem is treated separately in [the frame and information analysis](06-frame-dissipation-and-info-floor.md).

---

## 1. Coenergy-Consistent Nonlinear $1/g^2$ + RL Capture Basin

Let $g(x, t) = g_0 + \eta(x, t)$ denote the mechanical airgap between the rotor and the attractive pole face ($\eta = -g_0$ is inner pole impact; $\eta = +g_0$ is outer catch-rail impact). In the unsaturated regime with slot/end-turn leakage inductance $L_{\text{leak}}$ and airgap inductance $L_g(g) = L_{g0} (g_0 / g)$, where $L_{g0} = \frac{2 a f_0 g_0}{I_0^2} = \frac{a b_{\text{cur}}^2}{2 f_0 / g_0}$, the cell magnetic coenergy is:

$$W^*(g, I) = \frac{1}{2}\left(L_{\text{leak}} + L_{g0} \frac{g_0}{g}\right) I^2. \tag{1}$$

Differentiating $W^*(g, I)$ with respect to $g$ and $I$ simultaneously guarantees exact electromechanical energy conservation without sign ambiguity, capped at ferromagnetic saturation $B_{\text{sat}} = 2.0\,\text{T}$ ($\chi_{\text{sat}} = (B_{\text{sat}} / B_0)^2$, where $B_0 = \sqrt{2 \mu_0 f_0 / w_{\text{pole}}}$):

$$f_{\text{mag}}(g, I) = f_0 \min\!\left(\left(\frac{\max(I, 0)}{I_0} \frac{g_0}{g}\right)^2,\; \chi_{\text{sat}}\right), \tag{2a}$$

$$\left(L_{\text{leak}} + L_{g0} \frac{g_0}{g}\right)\frac{dI}{dt} = V_{\text{total}} - R_c I + L_{g0} I \frac{g_0}{g^2} \frac{d\eta}{dt}, \qquad |V_{\text{total}} - R_c I_0| \le V_{\text{bus}}. \tag{2b}$$

### 1.1 Crash times vs. closed-loop capture basin (`600 V` SiC bus)

Integrating Eqs. (2a)–(2b) across the $14\,\text{km}$ D-deflector ($a_0 = 14{,}000\,\text{m/s}^2$, $f_0 = 42\,\text{kN/m}$, $g_0 = 1.0\,\text{mm}$, $w_{\text{pole}} = 0.10\,\text{m} \implies B_0 = 1.027\,\text{T}$, $L_{g0} = 0.1905\,\text{mH}$, $L_{\text{leak}} = 0.0495\,\text{mH}$, $I_0 = 210\,\text{A}$, $I_{\text{trim,max}} = 30\,\text{A}$) and the $6\,\text{km}$ Ambit ($a_0 = 32{,}667\,\text{m/s}^2$, $f_0 = 98\,\text{kN/m}$, $B_0 = 1.569\,\text{T}$ on $0.10\,\text{m}$ or $2.219\,\text{T}$ saturated on $0.05\,\text{m}$, $I_{\text{trim,max}} = 40\,\text{A}$) exposes two stark nonlinear asymmetries:

| Plant ($g_0 = 1{,}000\,\mu\text{m}$) | $\chi_{\text{sat}}$ ($2\,\text{T}$) | $\chi_{\text{amp}}$ ($I_{\max}$) | $-100\,\mu\text{m}$ const-$I$ crash | $+100\,\mu\text{m}$ const-$I$ crash | Linear $\cosh$ estimate | $-100\,\mu\text{m}$ shorted-coil Lenz crash | Closed-loop **inward** capture basin | Closed-loop **outward** capture basin |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **D14 ($R_D = 14\,\text{km}$)** | $3.79$ | **$1.31$** | **$466.9\,\mu\text{s}$** | $659.2\,\mu\text{s}$ | $565.7\,\mu\text{s}$ | **$639.8\,\mu\text{s}$** | **$-560.1\,\mu\text{m}$** | **$+127.4\,\mu\text{m}$** |
| **D6 Ambit ($R_D = 6\,\text{km}$)** | $1.62$ | **$1.26$** | **$361.3\,\mu\text{s}$** | $431.5\,\mu\text{s}$ | $370.3\,\mu\text{s}$ | **$416.2\,\mu\text{s}$** | **$-531.7\,\mu\text{m}$** | **$+103.0\,\mu\text{m}$** |

1. **Passive Lenz flux-pinning slows inward crashes:** Clamping the H-bridge terminals ($V_{\text{trim}} = 0$) instead of holding constant current $I_0$ forces $I(g)$ down as $g \to 0$, stretching the $-100\,\mu\text{m}$ inward wall-impact time from $466.9\,\mu\text{s}$ to $639.8\,\mu\text{s}$ on D14 (and $2.20\times$ slower initial growth rate at small amplitude).
2. **Severe outward capture-basin truncation ($\mathbf{+127.4\,\mu\text{m}}$ vs. $\mathbf{-560.1\,\mu\text{m}}$):** Moving inward ($\eta < 0$), cutting coil current to zero provides a full $+1.0\,a_0$ centrifugal restoring acceleration regardless of gap, bounded only by the $600\,\text{V}$ RL current ramp-down time. Moving outward ($\eta > 0$), maximum inward pull falls off as $(g_0/g)^2$: once $\eta$ crosses the **Earnshaw escape separatrix**
   $$\eta_{\text{sep}} = g_0\big(\sqrt{\chi_{\text{eff}}} - 1\big) \qquad (+142.9\,\mu\text{m}\text{ on D14 at }\chi_{\text{eff}} = 1.31;\ +122.0\,\mu\text{m}\text{ on D6 at }\chi_{\text{eff}} = 1.26), \tag{3}$$
   even maximum coil current cannot overcome $a_0$! Accounting for finite $600\,\text{V}$ RL current rise shrinks the recoverable outward basin to **$+127.4\,\mu\text{m}$** on D14 and **$+103.0\,\mu\text{m}$** on D6. Widening D14's outward basin to $+500\,\mu\text{m}$ requires raising peak bridge current headroom to $\chi \ge 2.25$ ($I_{\max} \ge 1.5 I_0$).

---

## 2. Exact Contiguous Failed-Coil Dropout Theorems ($M_{\max}$)

Suppose $M$ contiguous D-magnet cells of pitch $a = 0.10\,\text{m}$ ($L = M a$, transit time $t_f = M a / v_r$) fail simultaneously while upstream/downstream healthy cells apply nonlinear recovery up to force ceiling $u = (I/I_0)^2 \in [0, \chi]$.

### 2.1 Closed-form first-integral limits (OPEN vs. STUCK-ON)

Let $s = g / g_0 = 1 + \eta / g_0$ denote the normalized gap:

- **Theorem 1 (Contiguous OPEN dropout, $u = 0$ on $[0, t_f]$ then $u = \chi$):** Ballistic outward drift over $M$ dead cells reaches $s_1 = 1 + \frac{M^2 a^2}{2 R_D g_0}$ with kinetic energy $\frac{1}{2} w_1^2 = a_0 g_0 (s_1 - 1)$. Integrating $\ddot{s} = \frac{a_0}{g_0}(1 - \chi / s^2)$ under full downstream braking $u = \chi$ yields an exact quadratic for the turn-around crest $s_{\text{peak}}$:
  $$s_{\text{peak}}^2 - \left(1 + \frac{\chi}{s_1}\right) s_{\text{peak}} + \chi = 0. \tag{4}$$
  * **For $1 < \chi \le 4$:** Escape across the Earnshaw saddle $s_{\text{sep}} = \sqrt{\chi} \le 2$ occurs **before** outer-wall contact, requiring real roots below $\sqrt{\chi}$:
    $$\frac{\eta_1}{g_0} \le \frac{(\sqrt{\chi} - 1)^2}{2\sqrt{\chi} - 1} \implies L_{\max,\text{open}}(\chi) = \sqrt{2 R_D g_0 \frac{(\sqrt{\chi} - 1)^2}{2\sqrt{\chi} - 1}}. \tag{5a}$$
    *(At $\chi = 2$, constant-force linearisation predicts $\eta_1 / g_0 = 0.500$, overstating the true $1/g^2$ energy limit $0.0939$ by **$5.3\times$**!)*
  * **For $\chi > 4$:** Outer-wall contact $s_{\text{peak}} = 2$ ($\eta = +g_0$) binds before the saddle, giving $\frac{\eta_1}{g_0} \le \frac{\chi - 2}{\chi + 2}$ (matching Eq. 5a continuously at $\chi = 4$, where $\eta_1 / g_0 = 1/3$).
- **Theorem 2 (Contiguous STUCK-ON dropout, $u = \chi$ on $[0, t_f]$ then $u = 0$):** Inward acceleration under $u = \chi$ from $s = 1$ to $s_1 < 1$ followed by full downstream shutoff ($u = 0$, $\ddot{s} = +a_0 / g_0$) arrests at minimum normalized gap $s_{\text{min}} = \chi + 1 - \frac{\chi}{s_1}$. Inner-pole impact ($s_{\text{min}} \le 0$) is avoided **if and only if**
  $$s_1 > \frac{\chi}{\chi + 1} \iff \eta_1 > -\frac{g_0}{\chi + 1}, \qquad L_{\max,\text{stuck}}(\chi) = v_r \sqrt{\frac{g_0}{2 a_0}} \int_{\frac{\chi}{\chi+1}}^{1} \sqrt{\frac{s}{(1 - s)(\chi - s)}}\,ds. \tag{5b}$$

### 2.2 Verified dropout survival table (D14, D6, and 80 km Cruise Track)

The “PDE+EI” column below is a local streaming-trajectory IVP followed by one implicit linear bending correction over the first 12 m. The scale $\sqrt{EI_r/(m_r v_r^2)}=6.53$ mm is short compared with the 10 cm pitch. For the displayed cases the integer results agree with the unbent first integral to within one cell. This calculation uses an ideal uncapped inverse-square fault and selectable drive ceiling; the next section applies the field and amplifier limits separately.

| Force ceiling $\chi$ | D14 OPEN $M_{\max}$ (analytical / PDE+EI / $71\,\mu\text{s}$ slew) | D14 STUCK $M_{\max}$ | D6 OPEN $M_{\max}$ (analytical / PDE+EI / $71\,\mu\text{s}$ slew) | D6 STUCK $M_{\max}$ | Feasibility against $I_{\max}$ & $B_{\text{sat}} = 2.0\,\text{T}$ |
|---:|---:|---:|---:|---:|---|
| **$1.3$** | **$6$** ($0.60\,\text{m}$) / **$6$** / **$6$** | **$50$** ($5.0\,\text{m}$) | **$4$** ($0.40\,\text{m}$) / **$4$** / **$5$** | **$32$** ($3.2\,\text{m}$) | Within baseline D14 limits ($\chi_{\text{eff}} = 1.31$), requires more current on D6 ($1.26$) |
| **$1.5$** | **$9$** ($0.90\,\text{m}$) / **$9$** / **$8$** | **$39$** ($3.9\,\text{m}$) | **$6$** ($0.60\,\text{m}$) / **$6$** / **$5$** | **$26$** ($2.6\,\text{m}$) | Feasible on D14 & D6 ($0.10\,\text{m}$ pole) if $I_{\max}$ raised |
| **$2.0$** | **$16$** ($1.60\,\text{m}$) / **$16$** / **$13$** | **$27$** ($2.7\,\text{m}$) | $10$ / $10$ / $8$ | $17$ | **Feasible on D14** ($\chi_{\text{sat}} = 3.79$); **blocked by $2\,\text{T}$ iron sat on D6!** |
| **$3.0$** | **$24$** ($2.40\,\text{m}$) / **$24$** / **$21$** | **$17$** ($1.7\,\text{m}$) | $16$ / $16$ / $13$ | $11$ | **Feasible on D14**; blocked by iron sat on D6 |
| **$4.0$** | $30$ ($3.00\,\text{m}$) / $30$ / $27$ | $13$ ($1.3\,\text{m}$) | $20$ / $19$ / $16$ | $8$ | Exceeds $2.0\,\text{T}$ saturation on both $0.10\,\text{m}$ poles |

### 2.3 D14 and D6 under alternative suspension laws

Use $x=\eta/g_0$ positive in the direction of centrifugal drift, so the **attractive** face sits at $x=-1$ and the **repulsive** face at $x=+1$. With $\theta=t\sqrt{a_0/g_0}$ the local parcel equation is $x''=1-F(x)/f_0$. The three suspensions share the deflector radii and 10 cm pitch.

- For unpinned attraction retain the voltage-mode winding in §1, with $F/f_0=\min[\chi_{\rm sat},(I/I_0)^2/(1+x)^2]$. At actual baseline current limits $\chi_{\rm amp}$ is 1.3061 on D14 and 1.2599 on D6. The illustrative $\chi=1.3$ table above uses ideal, uncapped inverse-square fault forces. Applying the measured or assumed ceiling before calculating whole cells changes the limit.
- For a persistent attractive bias winding, $R_c=0$, $V_c=0$ and $L(g)I(g)=L(g_0)I_0$. Thus $I/I_0=(1+x)/(1+\ell x)$ and $F_b/f_0=(1+\ell x)^{-2}$, with $\ell=L_{\rm leak}/L(g_0)$. The destabilizing slope falls by $\ell$. Changing the persistent bias current by feedback would violate this invariant. Instead an independent trim applies inward force $b_{\rm cur}i_t$.
- For repulsion choose $g_0=50$ mm and $F_b/f_0=1/(1-x)$. The force rises toward the repulsive face. The illustrative trim winding takes its parameters from the corresponding historical D design, with $L_t=0.24$ mH, $R_t=0.040\,\Omega$, $b_{\rm cur}=400/600$ N/(m A), $|i_t|\le30/40$ A and a 600 V bridge (D14/D6). Define $A=b_{\rm cur}I_{\max}/f_0$. The requested net inward force is clipped to $[0,\chi_{\rm sat} f_0]$ with $\chi_{\rm sat}=(B_{\rm sat}/B_0)^2=3.79/1.62$ on a 0.10 m footprint. This is a phenomenological field/force ceiling. For a superconducting guide it specifies the chosen equivalent magnetic stress, independent of whether an iron return yoke is used. The finite trim model uses the nominal motional EMF $-a b_{\rm cur}\dot\eta$, current protection and a 40 krad/s current servo. Magnetic saturation across the full stroke would require a measured nonlinear flux map.

**Rest capture and contiguous faults.** OPEN in the comparison means complete loss of force, including destruction or removal of the persistent bias. STUCK means fixed maximum drive, with the bias still present. At the exit the parcel encounters a healthy cell at nominal bias and zero trim. Optimal instantaneous control and the specified voltage-limited controller answer different questions. For the former let $F_\pm$ be the minimum/maximum available inward force (subscripts $-$/$+$ respectively), and put $U_\pm(x)=\int_0^x(F_\pm/f_0-1)\,dx$. For attraction the zero-speed bounds occur at a wall or the loss of inward/outward control authority. For repulsion, an initial position can also throw the parcel into the *opposite* wall. Its threshold satisfies $U_-(x)=U_-(-1)$ on the right or $U_+(x)=U_+(1)$ on the left. This gives the rest interval $(x_L,x_R)$.

A ballistic OPEN exit has $x_1=L^2/(2R_Dg_0)$ and kinetic energy $x_1$ in units $m_ra_0g_0$. The marginal downstream turn satisfies $x_1+U_+(x_1)=U_+(x_R)$. A STUCK trajectory starts on $x'^2/2=-U_+(x_1)$ and the marginal opposite-braking condition is $U_-(x_1)-U_+(x_1)=U_-(x_L)$. Integrating $dx/|x'|$ gives its transit time. A bounded stuck orbit that returns to nominal displacement and velocity can be held for any number of cells with suitably timed recovery. Rest bounds and lengths are strict at a wall or separatrix.

| Section and physics | Ideal rest interval (mm) | Finite-drive rest offsets (mm) | OPEN cells, ideal / finite | STUCK cells, ideal / finite |
|---|---:|---:|---:|---:|
| D14, unpinned 1 mm | (−1, +0.143) | −0.560, +0.127 | 6 / 5 | 49 / 45 |
| D14, pinned 1 mm, $\ell=0.206$ | (−0.573, +0.889) | −0.541, +0.838 | 16 / 15 | 37 / 36 |
| D14, pinned 1 mm, $\ell=0.05$ | (−1, +1) | −1.000, +1.000 rounded | 22 / 22 | 62 / 60 |
| D14, repulsive 50 mm | (−50, +40.56) | −49.99, +40.56 | 283 / 282 | unbounded* |
| D6, unpinned 1 mm | (−1, +0.122) | −0.532, +0.103 | 3 / 3 | 42 / 31 |
| D6, pinned 1 mm, $\ell=0.206$ | (−0.504, +0.732) | −0.462, +0.670 | 9 / 8 | 25 / 23 |
| D6, pinned 1 mm, $\ell=0.05$ | (−1, +1) | −0.999, +1.000 rounded | 13 / 13 | 43 / 41 |
| D6, repulsive 50 mm | (−50, +50) | −49.99, +49.99 | 151 / 151 | unbounded* |

The finite-drive columns integrate the fault and recovery intervals separately. For the two alternative suspensions the recovery requests $F/f_0=1+x+2x'$ and is counted when both normalized displacement and speed are below $10^{-3}$ at $\theta=38$ with no wall event. The unpinned winding retains its §1 controller and 5 ms, 10 µm terminal displacement test. The reported rest intervals exclude contact at either endpoint wall. These parcel results condition on the local gap law, entry state, stress cap and trim winding. They omit intercell beam coupling and the extra sensor, voltage and communication delay of a particular implementation.

*For these two repulsive designs $U_+(-1)>0$, so a full-drive trajectory turns before the inner stop and returns to its initial state on each cycle. Switching off trim at any phase leaves passive energy at most $A|x|\le A<\min(U_b(-1),U_b(1))$, where $U_b$ uses the bias alone. Thus passive reentry remains clear at every phase. The finite servo also settles the 10-, 100- and 300-cell examples. The all-length statement is a clearance result for this conservative stuck law.*

**How much time does the 50 mm gap buy with no active control?** From nominal rest, a *completely field-free* D6 reaches its stop at $\sqrt{2R_Dg_0}=24.495$ m, **1.750 ms** or 244 whole cells without impact. D14 gives 37.417 m and 2.673 ms. Passive reentry requires more margin. For these caps the nearer energy barrier in the restored repulsive guide is $U_b(-1)=1-\ln2$. At a ballistic exit in the uncapped region the total energy is $-\ln(1-x_1)$. The strict bound $x_1<1-2/e$ permits **12.591 m (125 cells)** on D6 or **19.234 m (192 cells)** on D14, after which the undamped guide supports a bounded oscillation. Friction that dissipates parcel energy can settle it. Coasting to the last fraction of a millimeter leaves too much transverse velocity for passive recovery.

An electrical outage can instead leave the bias rail intact. At precisely nominal entry the ideal trajectory then remains at equilibrium indefinitely in all three laws. A **+100 µm** entry error with zero transverse speed makes the distinction measurable. With trim off throughout, unpinned D14/D6 remain clear for **92/60** cells, pinned $\ell=0.206$ for **180/118**, and pinned $\ell=0.05$ for **357/233**. The corresponding repulsive orbit stays clear indefinitely. These are wall-free passage counts for the specified perturbation.

### 2.4 Cruise faults on the 10 mm attractive track

The fault occupies $M$ adjacent 2 m cells on the 1.6 km local model of the 80 km-altitude track. The steady equations use $m_r v_r^2 \partial_x^2 z_r+B_r\partial_x^4 z_r=-\delta f$ and $-T_s\partial_x^2 z_s+B_s\partial_x^4 z_s+9m_s z_s=\delta f$. Healthy cells smoothly limit $f_0+K\eta+C_r v_r z_r'$ to $[0,\chi f_0]$, with $K=16 f_0/g_0$, $C_r=1.6\sqrt{m_rK}$ and $T_s=500$ kN. Failed cells have force $u f_0$ for OPEN or $u f_0/(1+\eta/g_0)^2$ for STUCK. Here $\chi$ limits **current squared at nominal gap** in a stuck cell. The fault law extrapolates unsaturated reluctance up to contact. An independent field ceiling or current trip would change it.

| Fault drive | Last clear static equilibrium | What happens next |
|---|---:|---|
| OPEN, $1\to0$, $\chi=2$ | 8 cells, peak 8.957 mm | Branch reaches the outer wall at 9 cells |
| OPEN, $1\to0$, $\chi=4$ | 10 cells, peak 9.938 mm | Branch reaches the outer wall at 11 cells |
| STUCK, $1\to2$ | **2 cells**, peak 1.576 mm | 3-cell branch folds at $u=1.51409$, peak closure 1.914 mm |
| STUCK, $1\to4$ | **0 cells** | 1-cell branch folds at $u=3.64411$, closure 2.125 mm |

The table uses 0.5 m samples inside the 2 m fault cells, retaining the 2 m upstream difference. A single sample per coil gives a two-cell STUCK fold at $u=1.93556$ and underestimates the static limit. With 1, 0.5 and 0.25 m sampling, the two-cell equilibrium at $u=2$ has peak closure 1.687, 1.576 and 1.552 mm. At 0.25 m the three-cell, $\chi=2$ fold is at 1.51644 and the one-cell, $\chi=4$ fold at 3.66247. Both STUCK integer limits survive the last refinement.

The continuation follows the equilibrium starting at $u=1$. Using the middle cell's gap as a continuation coordinate lets the drive turn around. Both the fixed-drive Jacobian determinant and $du/d\eta_{\rm center}$ change sign. The bordered equations locate the stationary drive on that branch. A fold occurs with clearance still available. Failed Newton steps are retried and an exhausted solve reports **unresolved**. Only a converged state or a transient trajectory establishes a wall crossing.

For an independent sudden-fault check, the time solver advects fresh rotor into the domain, advances material transverse velocity and sheath velocity, and applies the same elastic and magnetic laws. The temporal realization uses $C_r(D_t z_r-\dot z_s)$ and a sheath foundation damper $4.8m_s\dot z_s$. At steady state this gives the same rate term as the BVP. At 1 m mesh resolution, $(M,\chi)=(1,2)$ stays clear for 3 s, peaks at 5.428 mm and ends at 0.418 mm. At $(2,2)$ and $(1,4)$ actual inner-wall crossings occur at 86.5 and 47.3 ms. At 0.5 m the corresponding contact times are 94.9 and 50.6 ms, and at 0.25 m they are 97.6 and 51.5 ms. Ramping the same two cells from $u=1$ to $u=2$ over 1 s instead keeps the 1 m IVP clear for 2 s, with a 1.750 mm peak and a 1.722 mm final gap excursion. At 0.5 m resolution the ramp peaks at 1.621 mm and ends at 1.602 mm, close to the 1.576 mm static closure. The boundary conditions (incoming rotor for the IVP, fixed ends for the BVP) and cell-edge discretization affect peak values. These runs distinguish the existence of a static branch, finite-time excursion, and infinite-time stability.

There is no controller-independent one-cell survival rating. For example, omitting $-C_r\dot z_s$ leaves the BVP identical, but the sudden $(1,2)$ fault on the 1 m grid excites a downstream wave which reaches a wall 648 m away after 269.5 ms. At twice nominal drive, **two cells have a static equilibrium and one survives the sudden step** with relative-rate damping over the simulated horizon. At four times nominal drive, **zero cells** pass either test. Two-cell sudden contact at twice drive is a transient excursion beyond the basin of the available equilibrium. The numerical model does not set a component trip rating without a measured force ceiling, sensor/drive response and track boundary design.

---

## 3. Hypervelocity $7\,\text{t}$ Vehicle + Sled Bolus Transit ($V_p \in [0, 11]\,\text{km/s}$)

In Lofstrom's Launch Loop (`AIAA-85-1368` §18, Eqs. 58–66), the vehicle+sled rides on the **moving iron rotor** (above the lower support track). Letting $+z$ be upward and $f_{\text{mag}} = (1 + \chi_{\text{Lof}}) f_0 \ge 0$ the attractive force between rotor and track:

1. **Exact verification & reconciliation of Lofstrom's primary numbers:**
   - Evaluating Eq. (65) at Lofstrom's sub-orbital worst speed $\beta = V_p / V_o = 0.658$ ($\alpha = 1.75, \mu = 2.0$) reproduces his Eq. (66) coefficient $0.007089 \approx 0.0071$ identically, giving $|\Delta z| = 6.04\,\text{mm}$ over $\Delta x = 397.5\,\text{m}$ at $\chi_{\text{Lof}} = -0.50$ (rounded by Lofstrom to `-0.5 cm` and `420 m`, or requiring $\chi_{\text{Lof}} = -0.604$ over $329.4\,\text{m}$ for a strict $5.00\,\text{mm}$ budget).
   - At $V_p = 10.5\,\text{km/s}$ with $M_p = 5\,\text{t}$, $V_o = 7.5\,\text{km/s}$, and rigid-track mass ratio $\mu = 4.0 / 3.0 = 1.333$ (§13), Eq. (65) yields **$\chi_{\text{Lof}} = +35.5$** over $\Delta x = 31.2\,\text{m}$ ($t_{\text{rise}} = 1.49\,\text{ms}$) — matching Lofstrom's §18 *"a $\chi$ of 36 is needed... about 40 meters long"*; at $V_p = 11.0\,\text{km/s}$ ($\mu = 7.1/3.0$), the gap field-energy jump reaches **$\Delta U_{\text{gap}} = 28.6\,\text{J/m}$ in $1.74\,\text{ms}$**, reproducing §10's *"25 Joules per meter... in 2 milliseconds"* from first principles.

2. **Full $7\,\text{t}$ bolus ($5\,\text{t}$ vehicle + $2\,\text{t}$ magnet sled) on an equatorial rotating Earth ($V_{\text{zero}} = 7{,}385.3\,\text{m/s}$, $m_s = 7.1\,\text{kg/m}$, $|\Delta z| \le 5.0\,\text{mm}$):**

| Sled speed $V_p$ | Vertical load $F_{zp}$ | Required $\chi_{\text{Lof}}$ | Bolus length $\Delta x$ | Peak gap energy $U_{\text{gap}}$ | Raw reactive burst $P_{\text{raw}}$ | Stabilized Cerenkov wave drag $F_{\text{wave}}$ | Physical regime |
|---:|---:|---:|---:|---:|---:|---:|---|
| **$100.0\,\text{m/s}$** | $+66.55\,\text{kN}$ | $-0.004$ | $348.4\,\text{m}$ | $0.68\,\text{J/m}$ | $0.00\,\text{kVA/m}$ | $0.4\,\text{N}$ | Subsonic wrt sheath $c_s = 265.4\,\text{m/s}$; $588\,\text{MN}$ rotor carries load |
| **$265.4\,\text{m/s}$** | $+66.31\,\text{kN}$ | $-0.025$ | $341.4\,\text{m}$ | $0.67\,\text{J/m}$ | $0.00\,\text{kVA/m}$ | $1.0\,\text{N}$ | **Sheath Mach 1** ($V_p = \sqrt{T_s / m_s}$); damped smoothly by active control |
| **$4{,}850.0\,\text{m/s}$** | $+36.21\,\text{kN}$ | **$-0.770$** | $277.4\,\text{m}$ | $0.15\,\text{J/m}$ | $0.02\,\text{kVA/m}$ | $2.5\,\text{N}$ | **Worst sub-orbital unloading** ($0.23 f_0$; unipolar fails above $M_{\text{tot}} = 8.0\,\text{t}$!) |
| **$7{,}385.3\,\text{m/s}$** | **$0.00\,\text{kN}$** | $0.000$ | — | $0.68\,\text{J/m}$ | $0.00\,\text{kVA/m}$ | $0.0\,\text{N}$ | **Equatorial orbital zero-crossing** ($V_p + V_{\text{eq}} = V_{\text{orb}}$); lift reverses sign! |
| **$9{,}000.0\,\text{m/s}$** | $-30.33\,\text{kN}$ | $+4.01$ | $98.9\,\text{m}$ | $3.39\,\text{J/m}$ | $0.50\,\text{kVA/m}$ | $5.3\,\text{N}$ | Super-orbital hold-down; vehicle requires attractive upper/trim poles |
| **$10{,}500.0\,\text{m/s}$** | $-63.56\,\text{kN}$ | **$+38.83$** | $23.1\,\text{m}$ | **$26.93\,\text{J/m}$** | **$23.8\,\text{kVA/m}$** | $40.1\,\text{N}$ | **Nominal $10.5\,\text{km/s}$ release:** $39.8\times$ normal force over $1.10\,\text{ms}$ rise |
| **$11{,}000.0\,\text{m/s}$** | $-75.72\,\text{kN}$ | **$+76.13$** | $14.3\,\text{m}$ | **$52.15\,\text{J/m}$** | **$79.4\,\text{kVA/m}$** | $68.8\,\text{N}$ | **High-energy $11\,\text{km/s}$ release:** **$2\times$ Lofstrom's $25\,\text{J/m}$ capacitor surge!** |

### 3.1 A finite sled on a 50 mm bilateral, repulsive guide

A single repelling face is unilateral. Here two opposed faces can furnish either sign of net vertical force. With $y$ positive toward the outer face, take $F/f_0=A_+/(1-y/g_0)-A_-/(1+y/g_0)$, $A_\pm\ge0$. At bias $A_+=1,A_-=0$ the force increases as the rotor approaches the outer wall, giving a restoring incremental stiffness. For any required signed ratio $r=1+\chi$, energizing the appropriate face with $A_+=(1-y/g_0)\max(r,0)$ and $A_-=(1+y/g_0)\max(-r,0)$ realizes that ratio within clearance. This sizing run prescribes force. It does not assume the historical bridge can deliver those field amplitudes.

For a point load let $D_0$ be the two-wing support length from Eq. (65) at the allowed excursion $\delta$, and $\chi_0$ its force increment. A point solution of width $D$ has constant increment $\chi_0D_0/D$ inside the wings and gap magnitude $(\delta D/D_0)(1-2|\xi|/D)_+^2$. The linear transverse momentum equations allow both prescribed fields to be convolved with a normalized rectangular sled load of length $l$ at the same speed. This preserves the total force impulse. Writing $r_l=l/D$, the peak gap after convolution is $(\delta D/D_0)H(r_l)$, with $H(r_l)=1-r_l+r_l^2/3$ for $r_l\le1$ and $1/(3r_l)$ otherwise. Solve $D H(l/D)=D_0$ to use the available gap. The peak command becomes $\chi=\chi_0D_0/\max(D,l)$ over a total support $D+l$. Its linear ramp lasts $\min(D,l)/V_p$. These are bounded-gap moving-load solutions with transverse inertia and prescribed magnetic forces. The spectral calculation above supplies the tension and bending wake.

For power comparison the following table uses the same **nominal-gap Maxwell stress estimate** for both designs. A switched face stores approximately $g_0 |F|$ per meter of uniform airgap at nominal clearance. The gross field-energy change along the ramp is $g_0 f_0|\chi|$ per meter, including discharge and recharge if the active face changes. Dividing by the actual ramp time gives the tabulated kW/m. The point-load table above uses the half-wing passage time for its burst estimate. Absolute winding energy, fringing, local gap changes, conversion losses and regeneration need a magnetic circuit and converter model. An inverse-gap force law alone does not specify wall-plug power.

| Speed | Gap / permitted excursion | Sled length | Signed $\chi$ | Field-energy change (J/m) | Ramp rate (kW/m) |
|---|---|---:|---:|---:|---:|
| 4.85 km/s | 10 / 5 mm, attractive | 10 m | −0.744 | 0.503 | 0.244 |
| 4.85 km/s | 50 / 25 mm, bilateral | 10 m | −0.153 | 0.518 | 0.251 |
| 10.5 km/s | 10 / 5 mm, attractive | 10 m | +27.98 | 18.92 | 19.87 |
| 10.5 km/s | 50 / 25 mm, bilateral | 10 m | +7.16 | 24.21 | 25.42 |
| 10.5 km/s | 50 / 25 mm, bilateral | 50 m | +5.60 | 18.92 | 3.97 |
| 11 km/s | 10 / 5 mm, attractive | 10 m | +47.62 | 32.20 | 35.42 |
| 11 km/s | 50 / 25 mm, bilateral | 10 m | +13.42 | 45.37 | 49.91 |
| 11 km/s | 50 / 25 mm, bilateral | 50 m | +9.52 | 32.20 | 7.08 |
| 11 km/s | 50 / 25 mm, bilateral | 150 m | +6.05 | 20.45 | 1.50 |

All runs use the same equatorial 7 t vehicle plus sled. At the usual 5 and 25 mm excursion budgets the required force stays above the historical $\chi=-1$ unloading floor. A 2 mm excursion budget at 4.85 km/s with the same 10 m sled actually demands $F/f_0=-0.772$ from the opposite repulsive face. At 11 km/s the wider guide cuts the force multiplier, but its larger field volume **increases** the nominal energy swing for the same 10 m sled. Spreading the 7 t over 50 m on that guide lowers the estimated ramp power from 49.9 to 7.08 kW/m. At the center of the 10 m sled's 11 km/s wide-gap pulse, $|F|/f_0=14.42$ and $y/g_0=-0.5$, requiring $A_+=21.63$. These are necessary stress and drive checks for a candidate guide. At a common pole footprint a Maxwell field limit requires $(B_{\max}/B_0)^2\ge14.42$ there. Either a higher stress ceiling or a larger amplifier alone leaves the other constraint in place.
