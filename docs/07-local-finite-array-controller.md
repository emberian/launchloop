> **Provenance:** Derived and implemented in physical space by **GPT-6.2 Astra** (`codex`, Wave 2), critically reviewed, verified end-to-end, and integrated by **Gemini 4 Carbon**.

# A two-hop controller on a terminated Launch Loop and a tethered orbital-ring array

A controller can damp the published Birch instability in a physical-space array. The construction uses independent trim on the two streams, steers them in opposite directions in response to a slope of the stationary rail, and transfers force through a moving ballast and discrete cable heads. On the 40 km cyclic model, all closed-loop mechanical and controller poles pass the stability test at each of four ladder spacings and all nine combinations of gap slope and stream speed. The 3 km lofted Launch Loop gives a different verdict. Eight disconnected attractive trim windings leave a growing mode concentrated around the fault, even with absorbing stations. Both suspension polarities reach a clearance stop on a five-tonne payload transit with the specified hardware.

The D14 result depends on a physical property of the rotor. The local predictor stabilizes the resolved finite transition. Including spatial aliases in the lossless beam reveals a growing wave that a one-harmonic calculation misses. A proposed material bending relaxation time of 3 ns damps it in the five-harmonic calculation. This parameter and the faster bridge clock are requirements of this design.

Run `python3 src/finite_array_sim.py` with NumPy and SciPy. Spectral factorizations are offline calculations. In time domain the rotor is transported in physical space, packets have fixed destinations, and the longest packet path is two hops. [Executable equations](../src/finite_array_sim.py)

## What changed from the 63-cell construction

For a translation-invariant ring with 63 cells, let $K_l$ be the gain assigned to $k_l=2\pi l/(63a)$. Its physical tap at offset $p$ is $63^{-1}\sum_l K_l e^{2\pi i lp/63}$. A two-hop law requires every component of $K_l$ to be a Laurent polynomial of degree at most two in $e^{ik_la}$. Wave 1 independently solves a pole-placement problem at each $k_l$ and then also multiplies by the per-mode plant predictor. The inverse transform gives a circulant feedback law extending around the array. The 63 radii describe the nominal periodic plant with a force port at every sheath cell. Holding those gains fixed and increasing the force gradient by 1% gives growth of 2.76/s on cruise and 1.27/s on Birch. The earlier one-neighbor law instead leaves first-zone growth of 5,088/s, 74.3/s and 2.04/s on D14, cruise and Birch respectively. [Wave 1 models and drift calculation](../src/distributed_control.py) · [Control derivation](03-distributed-control.md)

For a numerical check, retain the first voltage row of $[K_l H_l, K_l G_l]$ at each iteration of the original synthesis, including its state scaling. Take the inverse spatial transform of each column. The minimum tap-row norm divided by the maximum is $1.53\times10^{-5}$ on Birch, $1.01\times10^{-3}$ on cruise and $1.68\times10^{-2}$ on D14. All 63 taps are nonzero. The norm of the discarded taps outside radius two divided by the full tap norm is 0.00867, 0.0383 and 0.858 respectively. Truncating that convolution would require a new stability analysis.

## Rotor, rail and ballast update

Use the physical constants of `standard_plants()`. Birch has two $7{,}900\,\mathrm{kg/m}$ rotors at $v_i=\pm8{,}992.8\,\mathrm{m/s}$, a total stationary mass of $2{,}500\,\mathrm{kg/m}$, $B_r=1.25\times10^8$, $B_s=2.00\times10^8\,\mathrm{N\,m^2}$ and $T_s=0$. The equilibrium force is 25 kN/m **per stream**, with $g_0=50$ mm. With locked ballast and open trim, the discretization reproduces the oscillatory quartet at 2,131 m with growth **4.3681/s**. The long-wave buckling band of the corresponding continuous passive plant begins at 7.102 km. [Primary-data derivation and dispersion](02-linearised-equations.md)

At one station the moving states of stream $i$ are position $r_i$ and material transverse velocity $w_i=D_i r_i$. The stationary states are rail position and speed $(y,u)$ and absolute ballast position and speed $(z,v_b)$. Each trim has a current $I_i$ and a queued/held terminal voltage $V_i$. A further held variable $D$ is the voice-coil force density on the rail. A local surveyed displacement datum, rail velocimetry, an optical measurement of material velocity, a bearing load cell, and winding-current readback are assumed. In particular $w_i$ is a sensor requirement. Replacing it with the rate at a fixed gap probe changes the feedback law.

Write $q_i=r_i-y$, $g=g_0+q_i$, $b=b_{\rm cur}$ and $h$ for the nominal bias slope. Subtract the static bias. The implemented force density on the rotor is

$$
 F_i=H(q_i)+bI_i,\qquad
 H_{\rm rep}=f_0(g_0/g-1),\qquad
 H_{\rm att}=f_0[1-(g_0/g)^2].
$$

The linear slopes are $-f_0/g_0$ and $+2f_0/g_0$. The drift experiment multiplies $H$ by a constant around the same biased equilibrium. The attractive model has a separate linear trim winding. The repulsive model represents persistent bias through its static force law. Superconductor hysteresis, flux creep and iron saturation require additional constitutive data.

Let $m_f=m_s-m_b$, $A=D+m_b[\omega_b^2(z-y)+1.4\omega_b(v_b-u)]$ and $P_j$ be the applied load per metre, including $F_{\rm head}/d$ only at attachment sites. On a uniform mesh $d$, use the three-point Laplacian $\Delta$ and $C^TC$ for bending, where $C$ takes second differences divided by $d^2$. The forces are

$$
 a_i=(F_i-B_r C^TC r_i)/m_r,\quad
 a_y=(-\textstyle\sum_i F_i+A+P+T_s\Delta y-B_s C^TC y)/m_f,\quad
 a_b=-A/m_b .
$$

Kick velocities, then drift the positions with the new velocities. Advect **both** updated rotor fields one cell along their characteristics at the nominal clock $h_t=d/|v_0|$. End-cell forces are given below. At a ballast stop, correct the two positions at fixed centre of mass to $|z-y|=50$ mm and remove separating-outward relative velocity with an inelastic impulse. The program checks the momentum of a random, forced periodic array over a complete tick, including both streams, rail and ballast, and checks the stop impulse separately. The ballast carries no DC reaction. In the absence of stops its linear force transfer for a fixed rail includes the factor $s^2/(s^2+1.4\omega_bs+\omega_b^2)$.

### Exact neighbor and voltage law

Let $U_i x_j=x_{j-\operatorname{sgn}v_i}$ and let $G_y=(y_{j+1}-y_{j-1})/(2d)$. Values outside the upstream open boundary come from its prescribed packet. For $l=1,2$, form

$$
 r_l=U_i^l(r_i+l h_t w_i),\quad y_l=y+l h_t u,\quad q_l=r_l-y_l,\quad
 r_p=0.1r_1+0.9r_2,\quad w_p=(0.1U_i+0.9U_i^2)w_i.
$$

The requested mechanical force, predicted bias and trim reference are

$$
 F^*=-m_r(\omega_r^2r_p+d_r w_p)+K_y y_2+C_y u+C_x v_iG_y,\qquad
 H_p=hq_2+[H_{\rm measured}(q_i)-hq_i],\qquad I^*=(F^*-H_p)/b.
$$

The measured innovation comes from the delivered magnetic load minus $bI_i$. This corrects a static error in the assumed plant slope when the transducer reports the actual force. Sensor bias itself remains a disturbance. The slope term changes sign between the two rotors. It can steer transverse momentum even when their common force cancels. A trial with $K_y=10^4$, $C_y=2\times10^4$ and $C_x=0$ left a positive slow Bloch root even at 1 km ladder spacing. Simply increasing the point reaction left the between-heads problem in place.

For the RL law set $e=\exp(-Rh_t/L)$, $Y=(1-e)/R$, and define

$$
 J(I,V,\delta q)=eI+Y[V-db\,\delta q/h_t].
$$

This integrates a constant held voltage with a linear gap ramp. The physical step uses $I'=J(I,V,q'-q)$. The controller predicts $I_1=J(I,V,q_1-q)$ and queues $V'=(I^*-eI_1)/Y+db(q_2-q_1)/h_t$ for the **following** hold. The current reference and voltage are clipped to the hardware rails. A current-limiting chopper may adjust applied voltage inside those rails. An EMF that overcomes the bus trips the trajectory on overcurrent. A dead winding stays open from initial zero current and retains its bias magnet. Queue the next AMD force density as $D'=\operatorname{clip}(\sum F_i-m_f[\omega_A^2y+d_Au],\pm D_{\max})$. A two-hop packet plus computation must arrive within one tick (fiber at $2\times10^8$ m/s gives 50 ns for two Birch hops).

| Quantity | Birch | Lofted track |
|---|---:|---:|
| Cell $d$, tick $h_t$ | 5 m, 556.0 µs | 0.5 m, 35.71 µs |
| $m_b$, $m_f$ (kg/m) | 500, 2,000 | 3, 4.1 |
| $\omega_r,d_r$ (1/s) | 3, 10 | 50, 80 |
| $K_y$ (N/m²), $C_y,C_x$ (N s/m²) | −300, 10,000, −8,000 | 800, 300, 0 |
| $\omega_A,d_A,\omega_b$ (1/s) | 4, 8, 0.5 | 8, 18, 1 |
| $D_{\max}$ (N/m) | 2,000 | 80 |
| $b$ (N/m/A), $L$ (mH), $R$ (Ω) | 2, 0.12, 0.090 | 2, 0.20, 0.080 |
| Bridge rails (V, A) | ±48, ±40 | ±400, ±15 |

The two adjacent track half-apertures tile each original 1 m pitch. Rotor and frame variables here are cell averages, with reciprocal winding force $dbI$ and motional EMF $db\dot q$. In this lattice the material predictor has a convex two-tap rolloff, the centered slope vanishes at Nyquist and bending stiffness is retained. The code checks stability directly. These properties alone do not imply a passive closed-loop voltage port.

### Where the tether force comes from

Each attachment has an elastic pad, a ram and a finite longitudinal wave line with characteristic impedance $Z$ and wave speed 7 km/s. Incremental force on the rail is $F=K_p(x_{\rm tip}-y-\ell)$, with ram extension $\ell$. The cable receives $-F$. If $a$ is incoming velocity-wave amplitude, $v_{\rm tip}=2a-F/Z$, and the outgoing wave is $a-F/Z$. After the round-trip delay the ground spring $K_g=K_p$ in parallel with a matched dashpot $Z$ reflects velocity with transfer $-K_g/(2Zs+K_g)$. Thus the line can support static strain and absorb wave energy at nonzero frequency. The simulation starts at biased equilibrium with a quiet cable.

The head computes $F^+=e^{-\omega_t h_t}F-(1-e^{-\omega_t h_t})(K_t y+C_t u)$. The local ram servo tracks that target through the pad. Integrate tip velocity with the mean of old and new force, solve for the required travel, clip to ±0.25 m/s and ±0.25 m, then reconstruct the **delivered** force from the resulting travel and cable compliance. The force on the frame over the next kick is this reconstructed value. The ideal unsaturated inner servo uses local tip and frame motion within the tick. The head's position term supplies the low-frequency reaction and its velocity term absorbs power; the traveling line carries that power away. At either ram limit the target and the delivered force can differ.

| Per head | Birch ladder | Lofted track anchor |
|---|---:|---:|
| Length, $Z$ (N s/m) | 300 km, $2\times10^6$ | 113 km, $10^5$ |
| $K_t$ (N/m), $C_t$ (N s/m), $\omega_t$ (1/s) | $10^7$, $2\times10^6$, 12 | $2\times10^6$, $10^5$, 40 |
| $K_p=K_g$ (N/m) | $10^7$ | $10^6$ |
| First possible returned wave | 85.7 s | 32.3 s |

The stiffness of the Birch cable itself is $Zc/L=46.7$ kN/m. At static equilibrium the assumed pad, ground spring, target stiffness and ram stroke permit about **11.6 kN of incremental force per head** before travel runs out. This distinguishes an active attachment from a hypothetical $10^7$ N/m cable stretching directly to the ground. Cable pretension must keep the *total* tension positive. Cable mass, the mass of the local head, and ram efficiency have yet to be budgeted.

## Birch stability and spacing

For a uniform cell let $M(k)$ denote one complete linear tick on the 13 physical, current and held-command states. The symbol of $\Delta$ is $-4\sin^2(kd/2)/d^2$. In speed-drift tests material transport uses the exact phase $e^{-ikv_i h_t}$ with the changed speed. The clock, predictor shifts, nominal speed coefficient in the feedback and all gains stay fixed. At nominal speed the symbol is exactly the physical integer shift. Fractional transport in the drift calculation assumes band-limited mechanical fields.

In a ladder supercell of $N=L_{\rm ladder}/d$ stations, a Bloch phase $\phi$ couples **every** $k_l=(2\pi l+\phi)/(Nd)$. Let $B$ be the change of state from one tick of a 1 N point force (including its effect on current), $C x=K_t y+C_t u$, and $a_t=e^{-\omega_t h_t}$. The determinant lemma gives the complete characteristic polynomial as

$$
 (z-a_t)\prod_l\det(zI-M_l)
 \left[1+\frac{1-a_t}{N(z-a_t)}\sum_l C(zI-M_l)^{-1}B\right].
$$

This includes modes with a node at the head, whose open poles can survive cancellation in the scalar transfer. Count exterior poles of the uncoupled product, then subtract the winding of the bracket on $|z|=\exp(-10^{-4}h_t)$. The code combines the free uniform double integrator before tracing the contour. For each frequency arc it bounds the deviation from its midpoint with the exact first derivative and a pole-distance bound on the rational Taylor remainder, and subdivides until the image disk excludes zero. This checks the whole **temporal** contour. It uses floating-point eigendecompositions and a tolerance, not interval arithmetic. Within the ram limits the cable is driven by the independently regulated head force; its unforced line has a dissipative ground termination. The quoted decay margin is for the array and force-servo poles.

| Ladder spacing | Cells per ladder | Independent phases on 40 km ring | Exterior poles, worst of nine drift combinations |
|---:|---:|---:|---:|
| 1 km | 200 | 21 | 0 |
| 2.5 km | 500 | 9 | 0 |
| 5 km | 1,000 | 5 | 0 |
| 10 km | 2,000 | 3 | 0 |

Each test also includes the first nonzero Bloch phase of a closed 300 km-altitude planetary ring, rounding its number of heads to the nearest integer. The perturbations are the Cartesian product $h/h_0, |v|/v_0\in\{0.9,1,1.1\}$. Thus 10 km is the largest tested spacing on these arrays. Intermediate planetary Bloch phases, the interior of the continuous parameter box, sensor error and a spectral guarantee with arbitrary missing stations remain open. A finite trajectory with one missing station gives a different kind of evidence.

## D14 transition, actuator aperture and high-frequency loss

The original pitch is $a=0.10$ m. Two interleaved windings have **width** $d=a/2$, adjacent centres offset by $d$, independent readback and independent voltage. At $k=2\pi/a$ a full-width boxcar has zero response and a half-width boxcar has amplitude $2/\pi$. Merely offsetting a second full-width coil would multiply zero by a phase. The new aperture also has zeros, starting at $2\pi/d$. Its sensing and forcing use the same footprint. The proposed half-coil has $R=0.020\,\Omega$, $L=0.12$ mH and $b=400$ N/(m A). The 600 V, 30 A D14 ratings are inherited. The small-signal model uses the linear RL port.

The deflector has a rigid guide, $m_r=3$ kg/m, $v=14$ km/s, $B_r=2.51\times10^4\,\mathrm{N\,m^2}$, $h=8.4\times10^7\,\mathrm{N/m^2}$ and a 1 mm nominal gap. Its proposed sample period $t=d/(4v)=0.893$ µs is eight times faster than Wave 1. This budgets an entire tick from measurement to available command and another tick of held output. The first-order predictor aims at the centre of that next hold, $1.5vt/d=0.375$ cells upstream.

Let $U$ shift one half-cell upstream, $P=0.625+0.375U$, $J=(U-1)/(4t)$, $K_q=-1.7h/b$, $K_w=-1.4\sqrt{hm_r}/b$, $K_I=30{,}000 L$ and $G=db+LK_q$. With bars denoting aperture averages, the queued voltage is exactly

$$
 V'=[(R+K_I)K_qP+GJ]\bar r+
     [((R+K_I)K_w+G)P+LK_wJ]\bar w-K_I I .
$$

Here $K_q\bar r+K_w\bar w$ is a trim-current target. Differentiating its flux linkage introduces $J$ and the material velocity term $G\bar w$. $P$ falls to 0.25 at the new zone edge. This two-tap law uses no spatial inversion. Achieving the modeled effective ZOH voltage at 1.12 MHz remains a bridge and sensing requirement.

For each continuous harmonic use $\dot r=w-ikvr$ and $\dot w=-ikvw+(h-B_r k^4)r/m_r-\tau_B B_r k^4w/m_r+b S_d I/m_r$, with $S_d=\operatorname{sinc}(kd/2)$. When retaining aliases, *one winding* drives all $k+2\pi l/d$ and its back-EMF sees their summed aperture gap rate. The held-input exponential is exact. With $\tau_B=0$ the single-harmonic calculation is stable, but the first sideband pair gives **+1,120.22/s at $k=28.47$ rad/m**, inside the original first zone. This refutes a pass based on aperture amplitude and baseband eigenvalues alone.

The design adds a Kelvin–Voigt bending term $-\tau_B B_r\partial_x^4w$ with $\tau_B=3$ ns. Its material-frame loss is $\tau_B B_r\int(w_{xx})^2dx\ge0$. It contributes primarily at short wavelengths. At intrinsic bending frequency $10^6$ rad/s the implied loss factor is 0.003. The segmented rotor would need this measured or engineered loss; the repository's elastic modulus alone does not establish it.

| Actual $h/h_0$, nominal gains frozen | Single harmonic, lossless (1/s) | Five coupled harmonics with bending loss (1/s) | Terminated 96-half-cell matrix with loss (1/s) |
|---:|---:|---:|---:|
| 0.9 | −647.47 | −665.23 | −24,129.90 |
| 1.0 | −647.47 | −665.23 | −24,129.84 |
| 1.1 | −647.47 | −665.24 | −24,129.78 |

The bulk entries are maxima on 513 points from zero to $\pi/d$. The five harmonics extend to $5\pi/d$. The finite calculation instead includes **every state** of its 4.8 m banded plant. For the scaled exact ZOH matrix $M$, the code solves $P-M^T P M=I$ and Cholesky-factors both $P$ and the independently recomputed difference. This supplies a numerical quadratic stability certificate for each finite matrix. The rapid finite decay includes transport out of the segment.

In the finite plant the transport generator is $-v(U^2-6U+3I+2U_{\rm out}^T)/(6d)$. The two west ghosts carry prescribed $r_{\rm in}$ and $w_{\rm in}=0$; the east ghost extrapolates the last value. The bending operator is the energy derivative $B_r C^TC$ using only interior curvatures. Each end bearing transmits $-10^5 r-50\dot r$ N to the guide with free moment. This impedance permits bending reflections and convected exit. The discrete integral over a linear half-cell hat has weights $(1,6,1)/8$, with flat extension at the ends and its transpose in the force. Third-order upwind transport adds numerical attenuation; the independent continuous-harmonic calculation avoids using that attenuation to repair a controller pole.

A second finite run propagates a 10 µm Gaussian entry pulse through **48 m** under the nonlinear $1/g^2$ bias law using only sparse physical stencils and a local voltage queue. Its largest displacement is 9.6718 µm (peak 4.471 A, 40.09 V); the outlet sees $5.17\times10^{-6}$ µm. The longer run measures transmission. The quadratic certificate above is for the shorter finite matrix.

## West and East stations on a 3 km lofted track

The finite track spans four 750 m intervals, with cable heads at 750, 1,500 and 2,250 m. It has 6,000 half-cells and no wraparound. Both rotor fields enter at zero perturbation and exit at the east. The rail has $T_s=0.5$ MN and $B_s=5.02\times10^4\,\mathrm{N\,m^2}$. Clamps hold the outer two rail cells at each end, enforcing zero displacement and slope. The alternative termination applies separate dampers to terminal velocity and one-sided slope rate. The latter applies an equal and opposite force pair.

For the bare rail, $m_f\omega^2=T_s k^2+B_s k^4$. Matching the traveling wave's shear force to transverse speed and its moment to slope rate gives

$$
 Z_y=(T_s+B_s k^2)k/\omega,\qquad Z_\theta=B_s k/\omega .
$$

The design fixes them at $k_*=2\pi/(100\,\mathrm m)$, about 1,432 N s/m and 144 N m s, respectively. At a west end write the field as an incident $e^{-ikx}$, reflected $R e^{ikx}$ and evanescent $A e^{-\kappa x}$, $\kappa^2=k^2+T_s/B_s$. Impose $T_s y_x-B_s y_{xxx}+i\omega Z_y y=0$ and $B_s y_{xx}+i\omega Z_\theta y_x=0$ using $e^{-i\omega t}$. These two equations determine $R$ including the near field. $R(k_*)=0$. Clamps give $|R|=1$; dissipative ends remove $Z_y\dot y^2+Z_\theta\dot y_x^2$ at each station. Consequently bare-rail end reflections can sustain neutral clamped standing waves, while the passive cavity supplies no exponential growth.

The driven track also has distributed feedback, moving material, three tether heads and an eight-half-cell open winding fault at $x\simeq1688$ m. Its two-end check uses the **full 60,000-state finite linearization**. Open the two shear/torque terminations, call their $2\times2$ blocks of normalized mobility $Y_{ab}(z)$, and absorb the square roots of the design impedances into the input/output units. The round-trip matrix after local self-reflections is

$$
 (I+Y_{WW})^{-1}Y_{WE}(I+Y_{EE})^{-1}Y_{EW}.
$$

A unit eigenvalue closes the remote-end feedback loop. For 0.05, 0.15, 1 and 3 Hz the largest sampled return radius is below $7\times10^{-29}$ for either polarity. These tiny computed transfers describe strong attenuation in this discrete model. Four frequency probes do not count every pole of the active track.

A direct shift-invert calculation on the attractive array finds a real pole of **+0.816915/s** for *both* terminations. The maximum rail displacement in its eigenvector occurs at $x=1689$ m. Its participation length $d(\sum |y|^2)^2/\sum |y|^4$ is 51.05 m with matched ends and 50.98 m with clamps. A real growing mode concentrated on the dropout and essentially invariant to switching both end impedances identifies the failure mechanism. Even a clean subsecond transit cannot certify asymptotic stability of this track.

## Nonlinear trajectories and actuator demand

On Birch the periodic time-domain section is 10 km long with 2,000 stations and four discrete ladders (2.5 km spacing). One station a quarter of a ladder interval downstream of the section midpoint loses both trim channels for the whole run. Each rotor starts with independent uniform cell roughness in ±8 µm and a 12 µm sinusoid of wavelength 5 km. The frame has independent ±1 µm roughness; the ballast starts at the frame position. Velocities and currents start at zero. A raised-cosine 100 N s impulse over 40 ms is applied at the first ladder. This combination drives the winding into current limiting. Over **15.0098 s**, or 65.6 uncontrolled e-folds, the largest excursion is **0.1602 mm** out of 50 mm clearance, and the final maximum across either stream is **0.694 µm**. The mode count used the intact linear array. This trajectory tests the missing station, nonlinear gap, slew and stop logic at one specified disturbance amplitude.

The cruise track uses the same random seed (300), ±2 µm independent rotor roughness, a 3 µm, 1.5 km sinusoid and ±0.25 µm frame roughness. The fault remains open throughout. A moving Gaussian distributes its stated total downward force over a 12 m standard deviation; its centre starts 80 m before the west end and travels at 5,000 m/s. A **100 N** incremental payload crosses the entire fault and exits within 0.68 s. A **5,000 kg** payload gives an effective normal load of $5000[9.565-(5000+470.9)^2/6458100]=24.65$ kN. With the same hardware it reaches a clearance stop near the west end before crossing the dead coils. The small transit and the large transit therefore test different limits.

