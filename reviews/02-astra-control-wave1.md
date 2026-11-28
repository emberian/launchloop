> **Provenance:** Independent blind control-synthesis derivation and executable companion (`suspension.py`) by **GPT-6.2 Astra** (`codex`, Wave 1). Derived the Eulerian vs material-velocity wave-energy contraction law, periodic guy-wire Bloch instability, discrete Jensen/Bode sensitivity integral, 63-cell periodic ZOH predictor (and its $+1\%$ $h_{\text{gap}}$ drift fragility and $0.182\,\mu\text{m}$ unsaturated $600\,\text{V}$ ball), $96\,\text{B}$ lane state / $48\,\text{B}$ neighbor frame, and initial design allowances.

# Distributed control of a launch loop and a continuous orbital ring

## Result

**The four proposed resources solve different parts of the problem. None of the specified physical systems comes with an all-wavelength, nonamplifying clearance controller.** There are exact obstructions, including an uncontrollable free common mode and, for the segmented hardware below, harmonics to which the actuators apply exactly zero force. There is also a constructive positive result. With an independent transverse reaction and an absolute reference, a material-velocity feedback law makes the ideal continuum exponentially stable and dissipative for every real wavenumber. Its energy flux gives a downstream scattering bound. A second ideal law synthesizes two oppositely directed wave speeds and provably attenuates the measured gap caused by any localized force waveform. Finite inductance, sensing aperture, voltage and delay change this conclusion substantially.

| Available resources | Cruise track | D deflector | Counter-rotating ring |
|---|---|---|---|
| Gap, sheath acceleration and coil current with internal force only | Free common translation/drift survives. Ordinary stiff gap control leaves a growing long wave. | A **fixed** guide supplies the reaction and position reference. One can stabilize the uniform gap locally. A fixed-station velocity damper can excite traveling waves. A movable guide adds structural modes. | Two repulsive gaps oscillate at zero wavenumber. At long, nonzero wavelengths the two equal and opposite streams drive a common growing mode in the tension-free local model. |
| Add track communication | Material velocity and preview become available. Individual nonzero Fourier modes can be controlled with internal forces. Momentum balance still constrains the mean. | A causal finite-array predictor below stabilizes every **resolved** mode and contracts each incident wave channel. A specific one-micrometre short wave requires 3.29 kV on the 14 km design. | Each stream needs its own upstream direction. The antisymmetric rotor motion must be sensed as well as the sheath motion. |
| Add Earth guys or independent external force | A point reaction can control the mean. Guy spacing, cable impedance and inter-guy modes determine the result. | A foundation is part of the control plant. | There is a finite-mode active-tether solution. A specific passive periodic tether array still has a growing Bloch wave. Continuous external reaction yields the ideal all-mode solution. |
| Add laser truss, curvature or satellite range | Absolute **position** can close a slow common-motion loop if a reaction exists. Curvature alone loses translation. | Short-baseline local gap metrology and a rigid or measured base are needed at deflector rates. | Geodetic referencing helps distinguish orbit/plane motion from clearance. Self-ranging has rigid-body nulls. |

For a laboratory comparison, a sampled 63-cell design has all closed-loop eigenvalues strictly inside the unit circle in each of the four cases. A second calculation injects an unknown voltage disturbance into the same design. For the cruise case the downstream clearance reaches **2.17 times** the clearance at the disturbed cell at DC. These are compatible results. A specification of string stability must name the disturbance, the measured output, the direction, the boundary loads and the norm.

All mechanical analysis below uses the problem data, the four specified papers and force/momentum balance. Winding values, cost allowances, bandwidths, test disturbances and boundary conditions introduced here are design assumptions. The numerical deliverable is [suspension.py](./suspension.py). Its complete source is also appended. It requires Python, NumPy and SciPy. From this directory run `OPENBLAS_NUM_THREADS=1 python3 -B suspension.py`. No project checkout or external data files are needed.

## 1. Plant, equilibria and the meaning of a mode

Use one transverse polarization in a locally straight frame fixed to the sheath. Measure displacements from the biased equilibrium in metres. Let $r_i$ be rotor displacement, $y$ sheath displacement, $q_i=r_i-y$, $D_i=\partial_t+v_i\partial_x$, and $w_i=D_i r_i$. Signs of coil current are chosen so positive trim pushes the rotor in the positive coordinate direction. Per unit track length the equations are

$$
m_iD_i^2r_i+E_iI_i r_{i,xxxx}-T_i r_{i,xx}=F_i+d_i,\qquad
m_s y_{tt}+E_sI_s y_{xxxx}-T_s y_{xx}=-\sum_i F_i+u_e+d_s .
$$

$F_i=h_iq_i+b_i i_i$ is the **incremental** force, $i_i$ the trim current about bias, $d_i,d_s$ applied disturbances and $u_e$ external reaction. Units of $h$ are N/m², of $b$ N/(m A), and of $u_e$ N/m. $T$ is true axial tensile force. The term $m v^2r_{xx}$ already occurs on the inertial side. Adding an axial tension $m v^2$ for rebound of the same stream would change the plant. A control volume open at both ends has momentum flux there. This is not an independent tensile load at those ends.

* **A, cruise.** Use the specified $m=3$, $m_s=7.1$, $v=14000$, $T_s=500000$, $T_r=0$, $EI_r=25000$, $EI_s=50000$ in SI. Constant magnetomotive force across a dominant air gap gives $B\propto1/g$, $f\propto B^2$, hence $h=+2f_0/g_0=13720$. Permanent magnet recoil, pole leakage and saturation can change this incremental slope. The 2,000 km span is one cruise run. Real endpoints couple to ramps and the return path. On a periodic surrogate $k_n=2\pi n/(2\times10^6)$. Hinged beam sine modes alone do not diagonalize the convective derivative.
* **A, D.** Prescribe $y=0$ first. The bias is $m v^2/R_D=42000$ or $98000$ N/m and $h=8.4\times10^7$ or $1.96\times10^8$ N/m². Use the given rotor bending rigidity in both cases. A movable ground station requires a base transfer function. An upper deflector on flexible cables is a different boundary. At a pole near saturation even the fixed-guide model requires a measured force map.
* **B.** Use two independent copies with $v=\pm8385$, $m=7900$, $m_s=2500$, $T_s=0$. For a long conductor above a planar superconducting image, $f=\mu_0 I_b^2/(4\pi g)$. Thus $h=-f_0/g_0=-250000$, with about 79.1 kA effective bias per ring. A different strip geometry changes $h$. The single datum $(g_0,f_0)$ alone gives no derivative. The nominal flux is persistent. The finite-resistance control winding below is a *separate* actuator. For calculations on B take unspecified true ring tensions and bending rigidities to be zero (Birch's stream limit). The formulae retain their dependence so a measured value can be inserted. The two gaps are independently sensed and driven. Common drive alone loses a differential channel at $k=0$.
* **Global equilibrium.** $2\pi R=41,959.1$ km, $k_n=n/R$. At 6678 km, taking $GM=3.9860\times10^{14}$ SI gives $g=8.938$ m/s². Each ring has $m(V^2/R-g)=12563$ N/m excess lift. The bare sheath weighs $22345$ N/m and the specified two bias loads supply $25000$ N/m. A static downward load of about $2.65$ kN/m on the sheath closes that version of the budget. Using the speed-derived lift gives $2.78$ kN/m. Interpret the rounded numbers as a loaded equilibrium. Earth's rotation, latitude and the reference used for the two speeds matter at global accuracy. A zero-preload free flat model is not an orbit calculation.

For $e^{st+ikx}$ write $P_i=m_i(s+ikv_i)^2+T_i k^2+E_iI_i k^4$, $P_s=m_s s^2+T_s k^2+E_sI_s k^4$. Then $P_i r_i=F_i$, $P_s y=-\sum F_i+u_e$. In A at imposed bias current the dispersion determinant is $P_r P_s-h(P_r+P_s)$. In B it is

$$
P_s(P_+-h)(P_--h)-h\,[P_+(P_--h)+P_-(P_+-h)] .
$$

These determinants include rotor and sheath dynamics independently, across unlocked as well as locked gaps. The script integrates this Fourier PDE directly in the material-velocity variables and use point-support Bloch sidebands where translation symmetry is broken.

**Three different tests.** Temporal decay uses $\Re s(k)<0$ for real $k$ or $|\mu(k)|<1$ at a sample. A spatial wave at real $\omega$ uses $s=0^++i\omega$ and complex $k$ or spatial Floquet multipliers. With $e^{ikx}$, $\Im k>0$ attenuates toward increasing $x$. Branch selection is by incoming/outgoing boundary conditions, including upstream waves on B. A third test drives one location and measures successive physical gaps, e.g. $\sup_{j,\omega}|G_{q_j d_0}/G_{q_0 d_0}|\le1$. Temporal spectral radius alone implies neither this inequality nor contraction of a multichannel spatial transfer in singular value. On a closed ring a traveling wave must also satisfy the round-trip map. For an open track one needs the reflection/conversion matrices at both ends. A sufficient robust return condition is a round-trip induced norm below one. Exact resonances follow from $\det(I-\mathcal R(s))=0$. The papers do not supply those matrices.

### The imposed-current instability scale

For a clamped attractive guide $m D^2r+EI r_{xxxx}=h r$. Growth in the material frame is $p(k)=\sqrt{(h-EI k^4)/m}$. Rigidities give a **short-wave** cutoff. Zero growth above cutoff is neutral oscillation. The e-fold time is $1/p$ and the doubling time is $\ln(2)/p$. The table uses the supplied constants rather than either paper's rounded prose.

| Fixed guide | $p(0)$ /s | e-fold | doubling | e-fold distance | $2\pi(EI/h)^{1/4}$ |
|---|---:|---:|---:|---:|---:|
| Cruise (scale only) | 67.63 | 14.79 ms | 10.25 ms | 207.0 m | 7.30 m |
| D, 14 km | 5291.5 | 189.0 µs | 131.0 µs | 2.646 m | 0.825 m |
| D, 6 km | 8082.9 | 123.7 µs | 85.75 µs | 1.732 m | 0.668 m |

At $k=0$ a free cruise sheath gives the **relative** pole $\sqrt{h(1/m+1/m_s)}=80.66$ /s. For B the two relative natural frequencies are $\sqrt{|h|/m}=5.625$ rad/s (opposed displacements) and $\sqrt{|h|(1/m+2/m_s)}=15.220$ rad/s (in-phase rings). A clamped D without feedback supports downstream growth on the long, tension-free stream: a parcel on the unstable eigenvector grows as $\exp(p x/v)$. Even retaining bending, at zero laboratory frequency $EI\lambda^4+m v^2\lambda^2-h=0$ has a positive spatial root for $e^{\lambda x}$. An end termination and the incident state determine its excitation.

## 2. Obstructions with local measurement and internal actuation

**Conservation and indistinguishability.** Integrate the sum of the equations over a periodic length. All internal forces, spatial derivatives and convective cross terms integrate out. With no external disturbance,
$$
\frac{d^2}{dt^2}\int (m_s y+\sum_i m_i r_i)\,dx=\int u_e\,dx .
$$
With $u_e=0$, initial common displacement and velocity persist. Adding $a+bt$ to every displacement leaves gaps, sheath acceleration and currents identical. No causal controller fed those histories can distinguish the two experiments. Internal actuators cannot drive both means to the same prescribed origin even with perfect absolute measurements. A local accelerometer double integration has two integration constants. Bias $b_a$ adds $b_a t^2/2$. Neighbor messages built from the same invariant observations retain the symmetry. Even an independently powered thruster with only these invariant observations applies the same command in both experiments. A passive tether attached to Earth breaks the symmetry mechanically and can make the common mode observable in acceleration. On a finite track the boundary terms are real forces and momentum flux. Anchoring an end changes this proof's hypothesis.

**Failure at nonzero $k$.** Suppose a gap loop has finite, nonzero static stiffness and a regular low-frequency response, and the only common-motion measurement fed back is bounded-gain sheath acceleration. On an acoustic branch $s=O(k)$, the inertial forces are $O(k^2)$, hence $q_i=O(k^2)y$ for an ordinary local stiff gap. To leading order all bodies have the same displacement. Write $M=m_s+\sum m_i$, $P=\sum m_i v_i$, $Q=\sum m_i v_i^2$, $T=T_s+\sum T_i$. Summation gives
$$
 M(s+iPk/M)^2 + (T-Q+P^2/M)k^2= o(k^2).
$$
There is a root with $\Re s=|k|\sqrt{(Q-P^2/M-T)/M}+o(|k|)$ if the numerator is positive. This is compression from relative mass flux. Stiffening a gap or differentiating it in time does not change its leading coefficient.

| Locked long-wave model | $P/M$ m/s | $Q-P^2/M$ N | growth divided by $\lvert k\rvert$, m/s |
|---|---:|---:|---:|
| A | 4158.42 | $4.13347\times10^8$ | 6393.43 |
| B | 0 | $1.11087\times10^{12}$ | 7791.23 |

For A, $Q-P^2/M$ is the reduced mass times $v^2$, not the gross $5.88\times10^8$ N. For B the convective cross terms cancel and the squared-velocity terms add. The first periodic cruise wavelength gives about $0.0201$ /s in the local approximation. B at $k=10^{-5}$ rad/m has a 628 km wavelength, $kR=66.8$, and a resolved positive rate of $0.0779$ /s. Gravity-gradient frequencies of order $0.0012$ /s do not explain that rate. This supplies a counterexample away from both the global translation and the continuum short-wave limit.

| $k$ rad/m | A, ideal restoring gap $h_{net}=-13720$, max $\Re s$ /s | B, physical restoring gap, max $\Re s$ /s |
|---:|---:|---:|
| 0.00001 | 0.063934 | 0.077883 |
| 0.0001 | 0.63928 | 0.75087 |
| 0.001 | 6.3287 | zero to $2\times10^{-14}$ |
| 0.01 | 19.025 | zero to $2\times10^{-14}$ |

For the undamped, zero-bending two-ring model the open instability has an **exact finite interval**. Set $a_r=|h|/m$, $b_s=|h|/m_s$, $u=(Vk)^2$, and $X=s^2$. Eliminating the separate rotor amplitudes gives the real cubic
$$
 (X+2b_s)[(X+a_r-u)^2+4Xu]-2a_r b_s(X+a_r-u)=0 .
$$
Its leading coefficient is positive and its value at zero is $2b_s u(u-a_r)$. Every $0<|k|<\sqrt{a_r}/V=0.00067089$ rad/m therefore admits a **positive real** $s$, by the intermediate value theorem. The upper end corresponds to a wavelength of 9.37 km. Many allowed ring harmonics lie far inside this interval in the local model.

A real-space check reconstructs initially common, zero-gap wave packets on the specified 2000 km periodic A span and full B circumference. All initial **Eulerian** velocities vanish, so the initial material velocities have Fourier coefficients $ikv_i r_i$. The positive-harmonic Gaussian amplitudes have central index/width $(6,1.5)$ on A and $(67,8)$ on B, truncated at four widths, with conjugate negative harmonics. The script propagates each retained mode with its matrix exponential and reconstructs 4096 spatial samples. Both have 1 µm peak initial sheath motion. A uses the ideal restoring gap in the preceding table.

| Case | time s | peak sheath µm | peak relative gap µm |
|---|---:|---:|---:|
| A | 10 | 2.1625 | 0.0000341 |
| A | 20 | 7.9410 | 0.0001176 |
| B | 15 | 1.7865 | 0.0006394 |
| B | 30 | 5.4695 | 0.0023939 |

The common displacement grows while the clearance signal remains extremely small. Reducing the static gap error alone would miss precisely the motion that a long-baseline reference or a ground reaction needs to address.

The theorem has hypotheses. Perfect cancellation of DC gap stiffness, spatial integrators, absolute feedback proportional to $y$, or additional external force can invalidate the locked-gap expansion. Cancellation without restoring force also gives up static clearance robustness. The local expansion is not an impossibility proof for each individual nonzero $k$. For example, on A the internal force-to-gap response of the free bodies has numerator $P_r+P_s$, which itself has a right-half-plane zero at long wavelength. Modal stabilization remains possible. Inversion of this relative-motion port to achieve arbitrary causal tracking is obstructed.

**Explicit nonzero-mode internal controller.** Put the Fourier equations in $\dot x=Ax+Bu$, $q=Cx$ for states $(r_i,w_i,y,\dot y)$. Use actual trim amps and scale velocity by $1/100$. At a fixed $k$ solve $A^*P+PA-PBB^*P+I=0$ and the dual equation for $O$. Apply $u=-B^*P\hat x$, $\dot{\hat x}=A\hat x+Bu+OC^*(q-C\hat x)$. Pair the conjugate coefficients at $-k$ to obtain real forces. At $k=0.001$ the control/observer rightmost poles are $(-6.457,-6.294)$ /s for A and $(-3.17\times10^{-5},-5.294)$ /s for B. The B controller using these arbitrary unit weights is very slow. These are ideal-current selected-mode calculations. Realizing Fourier coefficients needs distributed information or a finite spatial filter. A gap transducer at one station cannot label an arbitrary wave's $k$.

**Where orbital geometry matters.** The free-mean proof is exact for the flat periodic model. A uniform radial breathing displacement on a complete orbit is different. For fixed mass per material angle, conserved angular momentum gives centrifugal support proportional to $r^{-3}$, gravity to $r^{-2}$. At balanced equilibrium their force derivative is $-Mg/R$ per unit reference length. The symmetric breathing frequency under these assumptions is $\sqrt{g/R}=0.00116$ rad/s. Plane orientation in a central field has rotational symmetry, and longitudinal phase also requires a datum. Separate Earth-relative geodesy, Coriolis terms, axial transport, tether forces and bending about both axes are needed for the low spherical harmonics. Birch 1982 §6.2 first derives neutrality by assigning an end tension from stream rebound, then analyzes breathing. The 1989 paper explicitly flags errors and additional instabilities in the previous stability analysis. A true independently tensioned member *would* enter $T$. The stated system has no such sheath tension. The local finite-$k$ counterexample suffices to reject a deduction of global stability from breathing.

**Blind wavelengths.** A realistic winding applies constant incremental force over one pitch $a$ and an area-averaging head returns a gap over that pitch. Galerkin projection of either footprint onto $k$ contains $S_a(k)=\sin(ka/2)/(ka/2)$. For $k=2\pi j/a$, $j\ne0$, every translated winding has zero projection. In a homogeneous, lossless periodic plant at such a harmonic, even arbitrary independently commanded cell voltages cannot change its mechanical state. The motional EMF integrated over each coil also vanishes for this mode. A clamped lossless D bending oscillation at these wavelengths is an exact undamped solution. The ring stream example likewise has uncontrolled free modes. Piecewise-constant external force on the same cells shares the zeros. Position metrology with infinite resolution cannot create a missing force coefficient. This is a proof for the specified realizable segmentation, stronger than merely quoting Nyquist. Multiple staggered apertures with different widths, measured passive material loss or another distributed physical actuator change the argument. Merely stating that electronics sample finitely does **not** establish a general theorem that passive high modes can never decay. The papers give no passive damping bound or complete short-wave plant. Joints, shear deformation, magnetic diffusion, cryostat modes and finite wave speed eventually replace the Euler beam.

For the symmetric ring there is also an exact blind subspace **with point guys** when $L/a$ is an integer. At $k=2\pi j/a$ the distributed windings have zero projection on both $+k$ and $-k$. The free equations are invariant under reflection $x\mapsto-x$ combined with swapping the two streams. In the reflection-odd sector the sheath is proportional to $\sin(kx)$ and vanishes at every guy. Conversely, any collection of point sheath forces at $x=lL$ has equal Fourier coefficients at $+k$ and $-k$ and zero projection on this odd sector. Even independently commanded guy heads and perfect metrology cannot damp that sector in the ideal lossless comb model. This proof uses counter-rotation symmetry, commensurate spacing and identical rings. The same parity argument does not apply to the single moving cruise rotor. For A with arbitrary point supports, deciding all-mode stabilizability would require their actual impedances and end conditions. A prescription of spacing alone does not fix that problem.

## 3. A stabilizing distributed law, and its spatial port

First give the controller a position datum, one bilateral incremental force per gap and a collocated independent external force on the sheath. A permanent bias permits signed small corrections about a unidirectional attractive or repulsive force. Select positive rates $\omega_i,\omega_s$ and damping ratios $\zeta_i,\zeta_s$. Command
$$
 F_i^*=-m_i(\omega_i^2 r_i+2\zeta_i\omega_i w_i),\quad
 i_i^*=(F_i^*-h_i q_i)/b_i,\quad
 u_e^*=\sum F_i-m_s(\omega_s^2 y+2\zeta_s\omega_s\dot y).
$$
Use the **delivered** force in the last equation. A rigid D foundation supplies the reaction directly and the sheath equation drops out. A known preload or gravity gradient can be trimmed separately. The ideal closed-loop rotor polynomial is
$$
(s+ikv_i)^2+2\zeta_i\omega_i(s+ikv_i)+\omega_i^2+(T_i k^2+E_iI_i k^4)/m_i=0 .
$$
The sheath polynomial has $v=0$. For $T,EI\ge0$ and $0<\zeta<1$, all roots have real part $-\zeta\omega$ at every $k$, including zero. The shifted imaginary part and the eigenvectors still depend on $k$. In the natural energy norm exponential decay is uniform here: scale each oscillator's displacement by its undamped frequency $\Omega_k\ge\omega$. Its normalized damped sinusoidal propagator is bounded by a constant depending only on $\zeta$ times $e^{-\zeta\omega t}$, since $\Omega_k/\sqrt{\Omega_k^2-(\zeta\omega)^2}\le1/\sqrt{1-\zeta^2}$.

For each decoupled body, let
$$
 e=\tfrac12(m w^2+m\omega^2r^2+T r_x^2+EI r_{xx}^2),\quad
 J=v e-Tw r_x+EI(w r_{xxx}-w_xr_{xx}).
$$
Multiplication by $w=Dr$ and integration by parts gives $e_t+J_x=-2m\zeta\omega w^2$. For a periodic-in-time response, incident minus outgoing time-averaged energy flux across a section equals its nonnegative dissipation. Matched power-wave ports with all incident channels counted therefore have scattering norm at most one. On B with $T=EI=0$ this is particularly direct: the material oscillator propagator takes the state from the incoming to the outgoing side in time $\Delta x/|v|$ and contracts the norm $m(w^2+\omega^2r^2)$. It works in both directions, each along its own stream. These bounds concern mechanical wave energy in the controlled model. The electronics exchange real energy with the bias supply.

A stronger scalar example is available in the stream limit. With critical damping, $w=-\omega r$ is an invariant incoming characteristic. On it, measured rotor displacement above a stationary sheath has the *exact* spatial transfer $H(\Delta x,s)=\exp[-(s+\omega)\Delta x/|v|]$ along the stream. Its gain is less than one at every temporal frequency. For a general incident state, no such scalar transfer from **gap alone** exists. Two input histories can have identical boundary gap but different incoming material velocity or bending moment. In particular, zero boundary displacement and nonzero material velocity give nonzero downstream displacement. A finite bound relative to zero input gap is then impossible. This distinction matters for a broken coil, a moving base and a reflected bending wave.

For the underdamped settings used below, the ideal fixed-frequency spatial calculation solves $EI\lambda^4/m+v^2\lambda^2+v(2s+1.4\omega_r)\lambda+s^2+1.4\omega_r s+\omega_r^2=0$ for $e^{\lambda x}$. Select the outgoing bounded roots on a matched half-line by continuation from $\Re s>0$. The largest individual transmitted factors at 0, 10 and 1000 Hz are as follows. Each of the three frequencies has two bounded roots for the positive-speed rotor in these cases. The beam also has oppositely directed or evanescent spatial solutions that a boundary condition must handle.

| Rotor | distance | DC | 10 Hz | 1 kHz |
|---|---:|---:|---:|---:|
| A | 100 m | 0.77880 | 0.77880 | 0.77931 |
| D14 | 1 m | 0.88250 | 0.88250 | 0.88250 |
| D6 | 1 m | 0.81873 | 0.81873 | 0.81873 |
| B, one stream | 1 km | 0.81163 | 0.81163 | 0.81163 |

Replacing $w$ by a stationary gap derivative is consequential. On a fixed D with the same restoring force and a local $-1.4m\omega_r r_t$ damper the polynomial is $(s+ikv)^2+1.4\omega_r s+\omega_r^2+EI k^4/m=0$. D14's maximum real parts at $k=0,0.25,1$ rad/m are $-1750,+426,+3041$ /s. D6 gives $-2800,-244,+3144$ /s. A controller that stabilizes a magnet on the bench can amplify a rotor wave in service.

### An ideal controller that also contracts the physical gap from a point load

A stronger constructive result is possible if the spatial force profile can be shaped. Consider a localized transverse force $d(t)\delta(x)$ on a rotor and a fixed guide, or the fully actuated sheath of this section with zero sheath disturbance. Then $y=0$ from rest and the measured gap is $r$. Choose $c>|v|$ and $\alpha>0$. Use the following *total* rotor force, realized by subtracting $h q$ from the trim request:
$$
F^*= (m c^2-T)r_{xx}+EI r_{xxxx}-m(2\alpha D r+\alpha^2 r).
$$
The resulting equation is $m[(D+\alpha)^2-c^2\partial_x^2]r=d(t)\delta(x)$. Virtual tension sends one characteristic each way. B in the stream limit requires only slope change (curvature) and material velocity in addition to pose. A and D require cancellation of the modeled bending force. This is a causal ideal differential law on smooth fields. An alternative physical implementation of the tension term would require an independent true tension of the indicated magnitude. Neither implementation comes free.

Temporal roots are $-\alpha-ik(v\pm c)$ for **every** real $k$. At $k=0$ the double root produces $(a+bt)e^{-\alpha t}$. The causal outgoing solution on the infinite line has roots $\lambda_\pm=-(s+\alpha)/(v\pm c)$. Continuity of gap and integration over the source give $m(v^2-c^2)[r_x]_{0^-}^{0^+}=d$. Hence
$$
G_{qd}(0,s)=\frac{1}{2mc(s+\alpha)},\qquad
\frac{G_{qd}(x,s)}{G_{qd}(0,s)}
=\exp\!\left[-(s+\alpha)\frac{x}{v+c}\right]\quad(x\ge0).
$$
For $x<0$ replace $v+c$ by $v-c$. Thus *any* time waveform of this physical point force gives a delayed, attenuated copy of the source gap at each successive receiver. There is no restriction to a prepared eigenchannel. The reverse stream obeys the same result toward its own downstream side. This is a simultaneous all-$k$ temporal and all-frequency **scalar string** result for a specified force port and matched boundaries.

| Case | chosen $c$ m/s | virtual tension $mc^2$ N | transmission distance | downstream gap/source gap magnitude at DC, 10 Hz and 1 kHz |
|---|---:|---:|---:|---:|
| A | 15000 | $6.75\times10^8$ | 100 m | 0.88631 at all three |
| D14 | 15000 | $6.75\times10^8$ | 1 m | 0.94144 at all three |
| D6 | 15000 | $6.75\times10^8$ | 1 m | 0.90796 at all three |
| B | 9000 | $6.399\times10^{11}$ per ring | 1 km | 0.90424 at all three |

Here $\alpha=0.7\omega_r$ with rates from §4. The script independently solves the spatial quadratic and the two jump equations. The normalized residual in source compliance is below $10^{-15}$. A 100 µm cruise wave of wavelength 100 m needs about **266 N/m** from the virtual tension term alone, against 12 N/m peak electrical trim. A 100 µm ring wave of wavelength 1 km needs about **2526 N/m** against 80 N/m. Exact bending cancellation additionally requires growing $k^4$ gain. Finite sensing, finite voltage and a measured curvature-noise floor rule out this ideal law over an unlimited amplitude/wavenumber set. The result identifies both a sufficient physical mechanism for string stability and the force it would cost.

### Communication, guys and position references

At optical group speed $2\times10^8$ m/s a 1 m hop takes 5 ns, against 71.43 µs rotor flight. A 0.1 m D cell has 0.5 ns optical time and 7.14 µs rotor time. A 5 m B cell has 25 ns and 596.3 µs. At cruise, the 2000 km end-to-end comparison is 10 ms versus 142.9 s. Around B it is 0.210 s versus 5004 s. A measurement $d$ upstream provides net preview $d/|v|-d/c-\tau_{\rm electronics}$. With 10 µs electronics delay the minimum cruise/D baseline for positive preview is 0.140 m. Timestamp both samples and advect by measured rotor speed. Fixed-position disturbances and bending waves have different speeds. One shift register cannot predict them all. Store-and-forward at every cell can dominate fiber delay. A disturbance born locally after the last measurement has no upstream preview.

For guys at $x=jL$ add $-\sum_j\delta(x-jL)(K_g y_j+C_g\dot y_j-u_j)$ to the sheath equation. $K_g$ is N/m and $u_j$ is N **at the head**. Bending shear has the corresponding point-load jump. Bloch components $k_l=q+2\pi l/L$ are coupled through the same $-(K_g+C_g s)\sum_l y_l/L$. A continuous foundation with stiffness $K_g/L$ approximates only wavelengths long compared with $L$ and low compared with the cable resonances. In the locked approximation it shifts the common characteristic by $+K_g/L$. The quasi-static stabilizing inequality for that branch is $K_g/L>(Q-P^2/M-T)k^2$. At $L=1$ km and $K_g=10^7$ N/m the formal cutoffs are $0.00492$ rad/m for A and $9.49\times10^{-5}$ rad/m for B. The first lies outside the long-wave homogenization regime. A mode with nodes at every actuator does no work against those actuators. With advection and multiple bodies, exact nodal modes must be checked with the coupled Bloch equations, not assumed to be sines.

Here is a finite-element-in-frequency check using a Fourier Galerkin expansion of the point force, $qL=0.8\pi$, $C_g=10^5$ Ns/m, and ideal internal restoring gradients $-|h|$. Entries are the maximum real part in /s for sidebands $-J,\dots,J$.

| Case | $J=2$ | $J=4$ | $J=8$ | $J=16$ |
|---|---:|---:|---:|---:|
| A | 21.87 | 23.09 | 23.77 | 24.13 |
| B | 2.876 | 2.867 | 2.857 | 2.859 |

This quantifies the failure of this particular tether design. There is also a constructive active-guy example. On a 1 km periodic segment retain $k=0,\pm2\pi/L$, use one independent internal gap current per retained rotor harmonic and one point-force command at $x=0$. The latter has coefficient $1/(m_sL)$ in each sheath acceleration row. Measure the gaps and the sum of the sheath displacements at the tether head. Use the Riccati control and observer law of §2, with point-force input units 100 kN. The rightmost controller/observer poles are $(-2.646,-6.176)$ /s for A and $(-2.25\times10^{-5},-4.850)$ /s for B. The example includes control of the otherwise free mean. It assumes a local force servo, neglects cable resonances and makes no spillover claim for omitted sidebands.

The dimensions of a guy are consequential. Two straight, pretensioned diagonals at angle $\theta$ from the controlled axis contribute approximately $2[EA\cos^2\theta+T_0\sin^2\theta]/\ell$ at zero frequency. At 80 km altitude, $45^\circ$, $E=70$ GPa and negligible geometric stiffness, $K_g=10^7$ N/m requires roughly **16 m² per cable**. The 113 km cable has an axial propagation time near 16 s for density 1440 kg/m³. A dynamic axial cable clamped at the foot presents a head stiffness $EA\gamma\coth(\gamma\ell)$, $\gamma=s/\sqrt{E/\rho}$, before projection, taper, sag, damping and transverse modes. A foot servomotor cannot impose the prescribed high-bandwidth head force. A locally powered head actuator can exchange momentum with cable impedance subject to force and stroke. For two uniform 16 m² cables the mass is about $5.2\times10^9$ kg per pair. Even at an assumed raw USD 25/kg that is about USD 130 billion per site before anchors. This illustrates why the numerical spring cannot be costed as a winch. At 300 km a uniform cable is an even worse approximation. Taper, allowable stress and swing require a separate load path.

External aerodynamic force scales as $\rho U^2 C_L A/2$. For example, with **assumed** local density $1.8\times10^{-5}$ kg/m³, relative air speed 100 m/s and $C_L=1$, a 10 N/m continuous transverse command needs 111 m² of lifting area per metre. At zero wind stationary surfaces have no static authority. At orbital altitude useful aerodynamic reaction depends on rarefied flow and the sheath's velocity relative to the atmosphere. For a thruster, $\dot m=|F|/v_e$, ideal jet power $|F|v_e/2$, electrical power greater by the inverse efficiency. A modest 1 N/m at $v_e=3000$ m/s consumes 28.8 kg/day/m and 1.5 kW/m ideal (2.5 kW/m at 60%). These scale with mean *absolute* thrust, including alternating thrust from opposite nozzles. Reaction wheels or proof masses are finite impulse/stroke buffers. A 1 kg/m proof mass delivering a constant 1 N/m reaches 0.5 m of stroke in 1 s from rest. A distributed $u_e$ is a mathematical input until a momentum sink with this bandwidth and duty is provided.

For a symmetric optical triangle of fixed base $A$ and sag $D$, the total arm path is $S=2\sqrt{(A/2)^2+D^2}$ and $D=\tfrac12\sqrt{S^2-A^2}$. The derivatives $\partial D/\partial S=S/(4D)$ and $\partial D/\partial A=-A/(4D)$ apply to that definition. Using a single slant arm $a=S/2$ gives $\partial D/\partial a=a/D\simeq A/(2D)$, the conditioning in the question. Specify which observable the range noise belongs to. At $A=1$ km and $D=1$ m, a 1 µm single-arm systematic maps to about 0.50 mm of height error. A 10 µm height allocation requires about 20 nm arm accuracy, including baseline and refractive path. Independent errors add in quadrature with their respective Jacobian, while a shared clock or base error can correlate them. For an 80 km nearly Earth-following chord of radius 6450 km, $D\simeq A^2/(8R)=124$ m and the single-arm multiplier is about 323. Multi-angle external ranging with well separated sight lines improves the smallest singular value of the geometry matrix. A straight, collinear self-truss has zero first-order transverse sensitivity. A curvature measurement $\kappa\simeq y_{xx}$ gives $\sigma_y=\sigma_\kappa/k^2$. For three elevation measurements of independent noise $\sigma_z$ a centered difference gives $\sigma_\kappa=\sqrt6\,\sigma_z/a^2$. Translation and, on an open line, a straight-line tilt require independent datums. The inverse spatial Laplacian implicit in Lofstrom's $(\omega/vk)^2$ feedback is singular at $k=0$. Evaluating acceleration alone does not implement it.

An 80 km optical range at the stipulated signal speed already costs 0.40 ms one-way, 0.80 ms round-trip, before integration. A 300 km path costs 1.5/3 ms. Satellite orbit/clock error, common-mode attitude, atmosphere and cycle slips belong in the range covariance. The fast loop can propagate local pose with acceleration and reconcile timestamped slow ranges later. For example a $10^{-4}$ m/s² unestimated bias exhausts 10 µm in 0.447 s from a perfect initial fix. Neither a fast satellite link nor nanometre phase resolution removes the geometry factor. An unanchored optical lattice can measure shape while every node translates together.

## 4. Electrical plant, waterbed and clearance

One independent equivalent winding covers pitch $a$. In small signal its flux linkage is $L_ci+a b\bar q$, where the bar denotes a cell average. Reciprocity follows by differentiating magnetic coenergy with respect to current and displacement. The terminal equation is
$$
 V=R_c i+L_c\dot i+a b\dot{\bar q},\qquad |V|\le V_{max},\quad |i|\le I_{pk}.
$$
The last term uses **stationary** gap rate. The force law uses **material** velocity for damping. Leakage, frequency dependence and iron/eddy-current loss require measurement. Adding $L\dot i$ but omitting induced voltage can even get the sign of incremental terminal power wrong. For a simple biased attractive reluctance without leakage, $a b^2/L_{mag}=h$. The chosen A and D inductances exceed $a b^2/h$, as expected with leakage. For B the image field, mutual inductance and persistent bias circuit need separate identification.

| Per winding, one transverse axis | A | D14 | D6 | B, each ring |
|---|---:|---:|---:|---:|
| Pitch $a$ m | 1 | 0.1 | 0.1 | 5 |
| $b$ N/(m A) | 2 | 400 | 600 | 2 |
| $L_c$ mH / $R_c$ Ω | 0.400 / 0.160 | 0.240 / 0.040 | 0.240 / 0.040 | 0.120 / 0.090 |
| Available signed bridge voltage / peak amps | 48 / 6 | 600 / 30 | 600 / 40 | 48 / 40 |
| $L/R$ ms | 2.50 | 6.00 | 6.00 | 1.33 |
| Sample rate Hz | 14000 | 140000 | 140000 | 1677 |
| $\omega_r$, $\omega_s$ rad/s | 50, 3 | 2500, fixed base | 4000, fixed base | 2.5, 1 |
| Current tracking $\omega_c$ /s | 4000 | 30000 | 30000 | 350 |
| External first-order force rate $\omega_e$ /s | 450 | foundation | foundation | 150 |

Bias supply is separate from trim. The effective bias currents $2 f_0/b$ referred to the trim winding are 68.6, 210, 326.7 and 12500 A respectively. They convert field perturbations into trim amperes. They are **not** DC copper currents in the listed winding. On B, approximately six effective trim turns per bias-conductor turn give the assumed slope. Winding length, mutual coupling, screening and cold losses determine the actual value. At high frequency a conducting shield can attenuate the trim field as well as disturbances.

**Bode limits.** For a scalar loop with stable closed loop, no unstable cancellations, and sufficient rolloff (relative degree at least two for an ordinary rational loop), $S=(1+L_o)^{-1}$ obeys
$$\int_0^\infty\log |S(i\omega)|\,d\omega=\pi\sum_{\Re p_j>0}\Re p_j.$$
This follows by integrating the real part of the log of the sensitivity with its right-half-plane zeros removed by all-pass factors, closing the contour in the right half-plane and evaluating the high-frequency coefficient. For stable rational closed loop the equivalent real pole/zero calculation integrates $\log|(i\omega-z)/(i\omega-p)|$ using $\int_{-\infty}^{\infty} a/(a^2+x^2)\,dx=\pi\operatorname{sign}a$. Poles on the axis require a limiting contour or a separate free-mode treatment. The relative-degree-one correction and unstable controller poles must be included when present. A pure delay has unit modulus on the axis and consumes phase. It is not an extra positive term proportional to delay in this unweighted integral. For a loop with total transport delay $\tau_d$, $T=1-S=e^{-s\tau_d}T_0$ and $T(p)=1$ at an unstable real pole. If $T_0$ is bounded and stable then $\|T\|_\infty=\|T_0\|_\infty\ge e^{p\tau_d}$ by the maximum-modulus principle. A predictor can change disturbance sensitivity, not restore information about a new disturbance during the dead time.

For the actual sampled D loop of §5, break the **voltage** port at $k=0$. Breaking the feedback loop leaves the bridge voltage as an independent input. At zero incremental applied voltage its mechanical/electrical pole satisfies
$$
(ms^2-h)(L_c s+R_c)+a b^2 s=0 .
$$
It differs from the imposed-current pole. For a strictly causal discrete return, Jensen's formula gives $\int_0^\pi\log|S_d(e^{i\theta})|d\theta=\pi\sum_{|p_d|>1}\log|p_d|$. Here $S_d$ is the ratio of open and closed characteristic determinants, and $\theta=\omega\Delta t$. The measured integral below uses 65,537 ordinates from DC to Nyquist, the actual hold and a whole sample of computation delay.

| $k=0$ voltage loop | Unstable rate /s | Integral in rad/s | $\pi p$ | peak $\lvert S_d\rvert$ | peak frequency |
|---|---:|---:|---:|---:|---:|
| D14 | 2662.15 | 8363.40 | 8363.40 | 1.345 | 14.74 kHz |
| D6 | 4154.72 | 13052.45 | 13052.45 | 1.348 | 14.39 kHz |

The area is a constraint on rejection, not a unique peak or a gap in millimetres. For instance, rejection $|S|\le 0.1$ throughout a band $[0,W]$ requires at least $\pi\sum\Re p+W\ln10$ of positive log area elsewhere under the stated continuous-time assumptions. A first-order uncompensated coil contributes $-\arctan(\omega L/R)$ and a delay $-\omega\tau_d$ radians. If 45° is allocated to delay alone, $\omega_x\tau_d\le\pi/4$ is a design budget. At low frequency a one-tick calculation plus held output costs roughly $1.5\Delta t$, yielding illustrative crossover budgets 7330, 73304 and 878 rad/s on A, D and B. The eigenvalue calculation uses the exact sampled plant instead of that approximation.

Holding the D gains fixed while changing the command queue to 1, 2, 4 and 8 samples gives uniform-gap growth rates of −1298, −1302, −1310 and **+2259** /s on D14, and −1625, −1642, −1677 and **+2401** /s on D6. Eight D ticks are 57.1 µs. A controller can lose stability from queueing well before one open-loop e-fold has elapsed.

**Constrained capture.** For a mode $r=\hat r e^{i(\omega t+kx)}$, the required phasors on a rigid guide are
$$
 I^*=\frac{-[m\omega_r^2+h+2i\zeta m\omega_r(\omega+vk)]\hat r}{b},\qquad
 V^*=(R+i\omega L)I^*+i\omega a b\hat r .
$$
These are commands to realize the target dynamics. An independently imposed displacement may also require a disturbance force. At $k=0$ static authority is exhausted at $|r|=bI_{pk}/(h+m\omega_r^2)$, about 0.566 mm on clamped A, 0.117 mm on D14 and 0.0984 mm on D6. On B with fixed sheath it is $bI_{pk}/|h+m\omega_r^2|=0.399$ mm for this cancellation-based design, well inside the nominal 50 mm clearance. An optimized ring design might retain more of the natural repulsive spring and save trim authority. Saturating the electronic cancellation of a restoring bias does not itself imply mechanical contact.

A convected 100 µm ripple of wavelength 0.4 m passes a D station at 35 kHz with zero material frequency. Before footprint losses the demands are 25.69 A and 476 V for D14, 40.67 A and 827 V for D6. The 6 km case exceeds both limits. Position and EMF terms partly cancel in this test. Adding their magnitudes would overestimate the voltage. Cell averaging multiplies the measured amplitude by $\mathrm{sinc}(\pi a/\lambda)$ and a piecewise output has images. A sinusoidal current ceiling at fixed gap is $I_{pk}(\omega)\le\min[I_{max},V_{max}/\sqrt{R^2+(\omega L)^2}]$. More generally $|L\dot i|\le V_{max}+|Ri+a b\dot{\bar q}|$ and a guaranteed slew in the desired direction has at most $V_{max}-|Ri+a b\dot{\bar q}|$ of headroom. A DC bias receiver also needs an independent overvoltage clamp for forced motion.

An initially pure unstable imposed-current component $q_0$ multiplies by $e^{p\tau_d}$ before correction. Starting at 10 µm, reaching 1 mm takes 0.870 ms (12.18 m) on D14 and 0.570 ms (7.98 m) on D6. For zero initial material velocity use $q=q_0\cosh(pt)$ instead. A stopped or open trim channel has a different electrical boundary condition from a shorted channel. For bounded disturbance, clearance requires a peak displacement budget, for example $|q_{bias}|+q_{runout}+q_{est}+\sum_l\|g_{q d_l}\|_1\|d_l\|_\infty<g_0$ for stable impulse responses including intersample motion. Also require peak voltage, current, external impulse and travel within their limits on the same trajectories. Sensor noise enters through its own transfer. Output gain in an $L_2$ Bode calculation alone does not bound peak excursion. No initial-condition envelope, disturbance spectrum or contact law was supplied. Arbitrarily large impulses defeat a finite-force, finite-gap controller by stopping distance, regardless of its linear poles.

## 5. Two realizations with inductance and delay

### A one-neighbor control law

Use $\Delta t=a/|v|$ and synchronized clocks. At tick $n$ compute
$$
 \hat w_{i,j}=(\bar r_{i,j,n}-\bar r_{i,j-\operatorname{sgn}v_i,n-1})/\Delta t,\quad
 \hat{\dot q}_{j}=(\bar q_{j,n}-\bar q_{j,n-1})/\Delta t.
$$
For a moving guide, $\bar r=\bar q+\bar y$. Estimate sheath velocity from successive poses in this calculation. Use the force commands of §3 with $\zeta_r=0.7$, $\zeta_s=0.8$. The next voltage is $R i+L\omega_c(i^*-i)+ab\hat{\dot q}$ and the next external command is $\sum(h\bar q+b i)-m_s(\omega_s^2\bar y+1.6\omega_s\hat{\dot y})$. Hardware clips both the current request and the voltage and has a separate analog current trip. As candidate head-command limits set ±20 N/m on A and ±200 N/m total on B (±1 kN per 5 m B station). These limits bound a command, while cable impedance or available thrust determines delivery. Linear verification is about a zero-trim operating point. The external servo obeys $\dot u_e=\omega_e(u_{cmd}-u_e)$, with commands in N/m. Applied commands are the ones computed **one tick earlier**. No infinite-bandwidth current source or zero-latency force loop is hidden in the eigenvalues.

For a Fourier or Bloch section construct the plant $\dot x=A x+B u$, including currents and the external actuator state. Exact zero-order hold uses the leading blocks $H,G$ of $\exp(\Delta t\left[\begin{smallmatrix}A&B\\0&0\end{smallmatrix}\right])$. If $P$ extracts averaged poses and $K_x,K_o$ compute the next command from present states and old poses, the sampled matrix on $(x,p_{old},u_{held})$ is
$$
 M(k)=\begin{bmatrix}H&0&G\\P&0&0\\K_x&K_o&0\end{bmatrix}.
$$
The upstream history has multiplier $e^{-ik a\operatorname{sgn}v_i}$. The script also retains modes $k+2\pi l/a$ with their actual, signed sinc factors, one shared current per cell, and one reciprocal induced voltage. This distinguishes a filtered design calculation from physical spatial sampling.

| Case | scanned narrow band $0\le k\le$ rad/m | range of $\log\rho(M)/\Delta t$ in band, /s | worst sampled first-zone rate, /s | $k$ at that sample |
|---|---:|---:|---:|---:|
| A | 0.100 | −2.419 to −2.407 | **+74.37** | 0.5809 |
| D14 | 0.200 | −1298 to −566 | **+5089** | 4.500 |
| D6 | 0.200 | −1625 to −536 | **+7852** | 4.909 |
| B | 0.003 | −0.8081 to −0.7982 | **+1.813** | 0.1260 |

The first two numerical columns use 129 real $k$ samples and the first-zone search uses 385 samples from 0 to $\pi/a$ with one mechanical Fourier mode per spatial frequency. An unstable sample falsifies the proposed controller. A negative maximum on a grid alone does not certify an interval. Recovering aliases at the *upper edge of the narrow band* gives the following maximum growth rates. These very slow rates are much closer to neutral than the desired damping. They are sensitive to parasitic damping and the high-frequency model.

| Case | $l=-1\ldots1$ | $l=-2\ldots2$ | $l=-3\ldots3$, /s |
|---|---:|---:|---:|
| A | +0.0000725 | +0.0000725 | +0.0000725 |
| D14 | −0.0000427 | +0.0000457 | +0.0000457 |
| D6 | −0.0000616 | +0.0000661 | +0.0000661 |
| B | +0.00000301 | +0.00000375 | +0.00000409 |

For D, continue the *two long-wave* spatial solutions of $\det(e^{i\omega\Delta t}I-M(k))=0$ in complex $k$. Both have positive slope of $\Im k$ when a small positive real part is added to $s$, consistent with propagation toward increasing $x$. Individual amplitude factors over **one metre** are below. These describe the selected branches of a plant whose other frequencies can be unstable, so they are not a closed-loop disturbance norm.

| D case | DC, both branches | 100 Hz | 500 Hz |
|---|---:|---:|---:|
| 14 km | 0.8811, 0.8811 | 0.8707, 0.8917 | 0.8337, 0.9331 |
| 6 km | 0.8154, 0.8154 | 0.8014, 0.8298 | 0.7514, 0.8877 |

### Finite-array predictor with prescribed spatial propagation

Here is an existence construction with actual $R,L$, footprint and sample delay that addresses *every* mode of a stated finite plant. Take an odd, periodic array of 63 cells and retain its 63 resolved wavenumbers. A and B use a distributed external servo and pose reference. D uses the fixed foundation. This models a periodic section, with a prescribed boundary. Joining such sections or coupling to the deflectors changes that boundary. Each free rotor has three states (position, material velocity, current), and a free sheath three (position, velocity, external force). Use the same $H(k),G(k)$ as above.

For each body $i$ prescribe three multipliers $\mu_{it}(k)=\rho_{it}e^{-ikv_i\Delta t}$, $\rho_{it}=\exp[-t\,p_i\Delta t]$ for $t\in\{0.35,1.2,3\}$. Here $p_i=\omega_i$ except on D where $p_i=\sqrt{h/m}$, and $v_s=0$. In each frequency bin form columns
$$
 X_{it}=(\mu_{it}I-H)^{-1}G e_i,\quad U_{it}=e_i,\quad K=U X^{-1}.
$$
Then $(H+GK)X=X\operatorname{diag}(\mu)$. Use the conjugate at negative $k$. If register $u_n$ already drives the current interval, issue $u_{n+1}=K(Hx_n+G u_n)$. The augmented closed-loop matrix is $\left[\begin{smallmatrix}I\\ K\end{smallmatrix}\right][H\ G]$ in block-column notation. Its nonzero spectrum is exactly that of $H+GK$. The delay adds zeros. For a known longer delay use the corresponding finite sum of already committed inputs. Predictor accuracy and saturation deteriorate with prediction horizon.

Winding currents, pose and delivered external force can be measured. Unmeasured velocities follow from the previous step's known input, measured positions, currents and external force: solve the position rows of $x_n=H x_{n-1}+G u_{n-1}$ for the previous velocities and propagate forward. Minimum singular values of the unscaled averaged-position/velocity blocks are $4.61\times10^{-5},4.33\times10^{-6},4.33\times10^{-6},3.86\times10^{-4}$ seconds for A, D14, D6, B. This proves observability for these finite arrays and quantifies noise amplification. To enact the law, inverse Fourier transform the gains once and convolve the 63 cell states on the periodic network. Available past samples suffice. The computation can also be done by a regional FPGA with a deterministic optical fan-in/fan-out.

For a single excited branch normalized to unit measured clearance, the gap profile at the next tick is exactly $\rho$ times a one-cell shift for either rotor, or a stationary decay for a sheath channel. The shift is unitary. The spatial transfer for a rotor channel is $\rho z^{-1}$ per cell along the stream and has induced norm $\rho$ at **all digital frequencies**. In branch coordinates the traveling-channel bank is therefore contractive. Linear translation invariance preserves the shift relation at the same phase of successive held intervals on a prepared eigenchannel. Physical displacement, velocities, magnetic effort and external force need not have small norms when transformed back from those coordinates.

| 63-cell case | maximum $\lvert\mu\rvert$ | largest target-to-spectrum error | first rotor channel gain/cell | maximum computed next V for 1 µm pure first-rotor Fourier displacement¹ |
|---|---:|---:|---:|---:|
| A | 0.99992501 | $7.7\times10^{-9}$ | 0.998751 | 0.221 V |
| D14 | 0.98685836 | $2.0\times10^{-12}$ | 0.986858 | 3289 V |
| D6 | 0.97999554 | $5.2\times10^{-13}$ | 0.979996 | 1874 V |
| B | 0.99979132 | $3.8\times10^{-12}$ | 0.999478 | 0.0154 V |

¹ All other initial physical states and the queued input are zero. This tests **one** state direction, not worst-case gain over arbitrary state combinations. The inverse-DFT propagation of a cell-localized gap pulse prepared in the first channel reproduces the shifted, attenuated pulse to $2.3\times10^{-16}$ or better. The D gains flatten the short bending waves by spending voltage. Even the single initial direction above restricts the 600 V unsaturated radius to at most 0.182 µm or 0.320 µm respectively for the worst resolved Fourier bin. Local mathematical stability with a finite bus is possible in a sufficiently small neighborhood. The proposed full-band pole assignment is unsuitable for tens of micrometres of arbitrary runout.

The normalized eigenvector bases are poorly conditioned. In the script's dimensionless state scales, normalizing each column of $X$ to unit length gives worst 2-norm condition numbers of $4.69\times10^{10}$ (A), $4.41\times10^5$ (D14), $8.09\times10^4$ (D6) and $8.75\times10^4$ (B). As a direct robustness check, increase the magnitude of the physical force gradient by 1%, freeze the nominal predictor gains and still give it perfect state at each tick. The largest rates become **+2.755**, −1748.8, −2665.4 and −0.3500 /s respectively. That single plausible error destabilizes the cruise design. It does not establish a two-sided margin on the other three.

**Test using physical gaps.** Inject an unknown held voltage error at cell 0 on winding 1, adding $\left[\begin{smallmatrix}G e_1\\0\end{smallmatrix}\right]$ to the delayed state equation. For a unit input compute $(zI-M_{cl})^{-1}$ at each spatial Fourier bin, inverse transform the first measured gap, then take $\max_{1\le j\le31}|q_j/q_0|$. This is a forced periodic array, including the return path. The predictor uses correct state at the tick. Unmeasured actuation errors in a practical state reconstruction would add estimator dynamics.

| Measured downstream/source gap | DC | $0.02 f_s$ | $0.10 f_s$ |
|---|---:|---:|---:|
| A | **2.170** | **1.045** | **1.128** |
| D14 | **1.197** | 0.986 | 0.983 |
| D6 | **1.593** | **1.427** | **1.390** |
| B, first ring | 0.555 | 0.980 | **1.156** |

The disturbance excites multiple branches. Differential arrival, phase cancellation at the source, circulation and the voltage-to-force dynamics affect the ratio. If the requirement means no increase in the physical gap due to an arbitrary single failed driver, **neither pole placement nor lossless optical preview establishes it**. The table directly rejects that interpretation for these designs. The power-port theorem and the explicitly matched gap channel give positive results under specified boundary/incident conditions.

## 6. Node architecture and timing

The baseline unit controls one transverse force axis. A cruise cell has one winding, a D block has ten individually switched 0.1 m cells per metre, and a 5 m orbital node has two winding lanes sharing one sheath estimate. Opposed pole faces on one force axis are aggregated into the equivalent $b,L,R$ above. A second polarization with separate drivers, axial control, redundant nodes and tilt sensing require additional hardware. D's mechanically available pole area limits this aggregation.

**Acquisition and actuation.** Use differential gap heads with a local calibration reference, synchronous 16-bit conversion and sample timestamps. Example bipolar spans are ±16 mm A, ±2 mm D, ±64 mm B, giving 0.488, 0.061 and 1.95 µm/code. A 16-bit ±50 A shunt channel has a 1.53 mA code. Use closely synchronized dual rotor heads on B and compare the two gaps. Use an accelerometer on the sheath, a DC-link/current shunt and winding temperature per bridge, and measure external force at its head. A sampled pose difference is the velocity channel in the numerical model. A real D head with 0.1 µm independent rms position noise in each of two material-velocity samples injects about 0.52 A rms into the D14 damping request before EMF feedforward. Aperture, analog filtering and group delay must all be measured. 16-bit coding by itself does not establish that optical accuracy.

A low-voltage cell can use an STM32G474-class timer/ADC controller plus external synchronized conversion to achieve the specified 16 bits. A D metre uses a shared FPGA with ten concurrent current/force lanes, hardware timestamps, analog cycle-by-cycle overcurrent and desaturation detection. Drive four-quadrant H bridges into a regenerating DC link. Independent dump choppers absorb power if the feeder cannot accept regeneration. Select 100 V silicon MOSFETs (example CSD19536KCS, 2.3 mΩ typical at 10 V gate drive) for 48 V A/B buses, with cell limits 6 and 40 A. Use four 1200 V SiC MOSFETs per equivalent D bridge (example C3M0021120K, 21 mΩ nominal, catalog 100 A) on a 600 V bus with 30/40 A software limits. Thermal design uses higher hot resistance below. Voltage overshoot, safe operating area, junction temperature and bus transients require load-line and double-pulse tests. An industrial part rating is insufficient to establish orbital radiation tolerance. [TI data sheet](https://www.ti.com/lit/ds/symlink/csd19536kcs.pdf) · [Wolfspeed device](https://www.wolfspeed.com/products/power/sic-mosfets/1200v-silicon-carbide-mosfets/c3m0021120k/) · [ST controller](https://www.st.com/en/microcontrollers-microprocessors/stm32g474qb.html)

The following is the baseline feedback lane's **96-byte mutable state**, natural alignment with 32-bit IEEE-754 binary32 and a 64-bit timestamp. Positions are local perturbations about a surveyed tile origin. Storing an Earth-radius coordinate in binary32 would lose the clearance. Arrays of immutable gains, history and transport buffers are accounted for separately.

```c
#include <stdint.h>
#include <stddef.h>

typedef struct {
    uint64_t stamp_ns;                         // 0
    uint32_t sequence, faults;                 // 8, 12
    float gap, gap_old, upstream_pose_old, rotor_old; // 16..31, m
    float sheath, sheath_velocity, accel, accel_bias; // 32..47, SI
    float current, current_ref, voltage_next, voltage_held; // 48..63
    float material_velocity, rotor, external_next, external_measured; // 64..79
    uint32_t epoch, missed_packets;            // 80, 84
    int32_t reference_tile;                    // 88
    uint32_t bad_crc;                          // 92
} Lane;
typedef struct {
    uint64_t stamp_ns;
    float sheath, velocity, accel, bias;
} PoseHistory;
_Static_assert(sizeof(float)==4 && sizeof(Lane)==96, "lane layout");
_Static_assert(offsetof(Lane, external_measured)==76, "force offset");
_Static_assert(sizeof(PoseHistory)==24, "pose history layout");
```

The external force fields are N/m, unused on a fixed guide. Keep 64 pose records (1536 bytes/shared node), two 48-byte receive buffers per neighbor/lane (192 bytes/lane for two neighbors), and 16 binary32 calibration/limit coefficients (64 bytes/lane). With one lane, that is 1888 bytes of state, coefficients and receive storage. A B node with two lanes and shared history uses 2240 bytes. Transmit DMA descriptors, stack, firmware and long-haul navigation buffers are additional. The 64 records cover 4.57 ms on A or 38.2 ms on B. A longer optical integration/latency requires more history or a slower separate navigation filter. For D a surveyed rigid base can omit the pose history.

For a slow external fix at timestamp $t_m$, propagate between samples with $y\gets y+\dot y\Delta t+(a_s-\hat b)\Delta t^2/2$, $\dot y\gets\dot y+(a_s-\hat b)\Delta t$. An implementable complementary update uses residual $e=y_{range}-y_{history}(t_m)$, corrects position by $0.6e$, velocity by $0.2e/T_f$ and bias by $-0.02 e/T_f^2$, then replays stored acceleration to now ($T_f$ is time between fixes). Gate on cycle-slip flags, geometry and plausible innovation. These illustrative navigation gains and the analog measurement chain were **not** included in the perfect-pose eigenvalue calculations. Reference dropouts leave an inertial holdover bound, not an absolute-position guarantee.

**Neighbor wire record.** Fixed 48 bytes, network byte order. CRC-32C over bytes 0–43 using the reflected Castagnoli polynomial 0x82F63B78, initial and final XOR 0xFFFFFFFF. Do not transmit a padded native struct. One record per stream per tick in the direction that stream travels. Reciprocal links carry the other direction and status. Duplicate full-duplex provision can send both records both ways.

| Bytes | Wire type and content |
|---|---|
| 0–7 | U64 sample epoch timestamp in ns, disciplined regional clock |
| 8–15 | U32 calibration/tile epoch, U32 sequence |
| 16–23 | U32 source cell, U16 status, U8 rotor lane, U8 version |
| 24–31 | I32 gap deviation nm, I32 sheath deviation nm in agreed tile |
| 32–39 | I32 material velocity µm/s, I32 winding current mA |
| 40–43 | I32 sheath acceleration µm/s², saturating with overflow flag |
| 44–47 | U32 CRC-32C |

At 48 payload bytes, A needs 5.376 Mb/s, D 53.760 Mb/s per lane, B 0.644 Mb/s per stream. A deterministic point-to-point framing allowance of six more bytes and 8b/10b coding yields 7.560, 75.600 and 0.906 Mb/s **per lane per link direction**. D ten-lane simultaneous aggregation requires 756 Mb/s before redundancy. A 1.25 Gbaud dedicated link can carry it. A D cell link benefits from at least 1 Gbaud to leave acquisition/processing time. At 1.25 Gbaud serialization of one such record is 0.432 µs. Preserve a common sample strobe, calibrated propagation offset and source identity. Ten sequential packets occupy 4.32 µs, a substantial part of the 7.14 µs D tick. Use parallel lanes inside a metre and a scheduled optical boundary link. A 50 ns timing error on D shifts a rotor tag by 0.70 mm **along** the track. Transverse error then equals local slope times that distance. Bound latency variation, reject stale epochs and do not retransmit stale control samples.

The 63-cell predictor is a different communication load. A regional collector can ingest one 64-byte record per cell with positions, measured currents and measured external force, epochs and timestamps, and retain its own queued commands. At D this is 4.52 Gb/s of inbound payload. Scheduled 25 Gb/s optical aggregation with a short local fanout allows a one-tick budget on a 6.3 m section. Use binary64 for the off-line gain solve and predictor accumulation. The convolution of $[KH,KG]$ needs 2016 bytes of real binary64 coefficients per D output station, 8064 for A, 18144 for B, before observer coefficients (63 taps, respectively $1\times4,2\times8,3\times12$ words). A D cell needs 252 real multiply-adds per tick for that convolution. A shared FPGA can instead perform the regional transform. Computing coefficients and communicating within one short section does not provide a one-tick global transform over a 44 km semicircle or a 41,959 km orbital ring. For this alternative allow another 0.5 kg and USD 2000 per 63-cell regional processor plus high-speed links. This is an engineering allowance without flight qualification.

## 7. Reactive power, dissipation, mass and cost

For a sinusoidal peak current $I$ and terminal voltage $V$, per-winding per-metre complex power is $V I^*/(2a)$. Copper heat is $R|I|^2/(2a)$ and purely inductive reactive power $\omega L|I|^2/(2a)$. The motional term can also contribute real and quadrature power. Instantaneously $Vi=Ri^2+d(Li^2/2)/dt+ab\dot{\bar q}\,i$. The listed $L$ is incremental. Bias-gap energy and main-field power conversion are separate. The characteristic gap-field energy per metre for a uniform attractive gap is $f_0 g_0$ (A 0.686 J/m, D14 42 J/m, D6 98 J/m). The image force on B has logarithmic separation energy and needs an outer reference geometry.

The following harmonic operating points use the phasor equation in §4 at $k=0$, $y=0$, i.e. a specified sinusoidal transverse displacement. They are force/voltage **sizing points**. The actual disturbance needed to impose that motion, and its duty factor, are unspecified. Positive real terminal power is into the trim winding. B values in this table are per ring.

| Case, peak motion, frequency | $I_{pk}$ A | $V_{pk}$ V | winding heat W/m | terminal real W/m | terminal reactive var/m |
|---|---:|---:|---:|---:|---:|
| A, 100 µm, 10 Hz | 1.249 | 0.194 | 0.125 | 0.121 | 0.013 |
| D14, 10 µm, 500 Hz | 2.698 | 0.882 | 1.456 | −3.726 | 11.300 |
| D6, 10 µm, 500 Hz | 4.161 | 1.315 | 3.462 | −4.828 | 26.936 |
| B, 100 µm, 1 Hz | 13.270 | 1.190 | 1.585 | 1.579 | 0.020 |

For example the D14 bridge can return energy to its DC link while its winding heats. At peak current, the separate stored trim inductive energies $L I_{pk}^2/(2a)$ are 0.0072, 1.08, 1.92 and 0.0192 J/m (per B winding). The current limits would dissipate 5.76, 360, 640 and 28.8 W/m in winding copper if held continuously. They are **peak** ratings. A 600 V, 30 A D14 bridge handles up to 18 kVA of instantaneous voltage-current product per 0.1 m cell. Multiplying this rating by all cells is not its average electrical demand. For 1 J returned locally with an allowed 48 to 53 V bus rise, $C\ge2E/(53^2-48^2)=3.96$ mF. A 600 to 650 V D link needs 32 µF for the same 1 J plus pulse-current capability. Bias collapse or the energy of the rotor itself requires a separate absorption path.

Here is an explicit full-bus PWM **screening budget**. Use 112 kHz on A, 140 kHz on D and 26.832 kHz on B. With four switch transitions per carrier, use $2R_{hot}I_{rms}^2+4 f_{PWM}(V_{bus}I_{pk}t_{sw}/2+C_{eq}V_{bus}^2/2+E_{gate})$ per bridge. Assume $t_{sw}=40$ ns, $R_{hot}=5$ mΩ/35 mΩ (Si/SiC), $C_{eq}=2$ nF/150 pF, $E_{gate}=1.2/1.5$ µJ per device-cycle. These are design allowances for a hard-switched bridge, using peak current on every edge. The true $E_{oss}$ is nonlinear, and soft switching, multilevel supplies, dead-time/body-diode loss and rail clamping change these estimates. Unipolar PWM can reduce circulation near zero voltage. Its worst triangular current ripple is approximately $V_{bus}/(4L f_{PWM})$ peak-to-peak, 0.27, 4.46, 4.46 and 3.73 A respectively, with much smaller ripple at low duty. Switching ripple, dead time and quantization are absent from the averaged ZOH model.

| At the sinusoidal sizing point | bridge loss per winding W/m | shared logic/optical W/m | total warm heat W/m | real DC input W/m |
|---|---:|---:|---:|---:|
| A | 2.115 | 6.0 | 8.240 | 8.236 |
| D14 | 343.445 | 20.0 | 364.901 | 359.719 |
| D6 | 445.259 | 20.0 | 468.721 | 460.431 |
| B, two rings | 0.525 each | 2.4 | 6.619 | 6.608 |

Uniform operation at those points would require about 16.5 MW for the 2000 km A run, 15.8 MW per 14 km-radius D semicircle, 8.68 MW per 6 km-radius semicircle, or 277 MW for both B trim lanes around the Earth. These figures omit drive, vacuum, bias-field upkeep, refrigeration, external forces, and conversion/distribution losses beyond the bridge. The external force needed just to cancel the nominal test's **incremental** rotor reactions at $y=0$ can reach 1.52 N/m on A and 36.1 N/m for both B rings moving together. At 1 Hz a proof mass with ±50 mm stroke would need at least 18.3 kg/m to supply the latter sinusoid, and still could not supply DC. At an assumed USD 50/kg for assembled moving hardware that is at least USD 915/m before drive or support. On a fixed D the foundation supplies the reaction with zero velocity at the force application point. Ratings for coils cannot buy an external momentum sink.

For B, a 10 W/m cold load (order of Birch's Table 8) is about 420 MW of cold lift. For a chosen cold temperature of 4.5 K and a 300 K sink, even Carnot refrigeration takes about 657 W/m of input. A plant at 20% of Carnot COP takes about 3.28 kW/m, or 138 GW. A different superconductor temperature changes this sharply. Keep warm electronics losses on the warm side. A 300 K surface with emissivity 0.85 radiates at most 390 W/m² to a cold unobstructed sky, before terrestrial or solar loading. Refrigeration and radiator areas dominate the 0.020 var/m of reactive terminal power in the ring trim example above.

**Component ledger.** Values are engineering allowances in kg / assumed USD per installed cell for the one-axis local controller and local magnetic interface. The component allowances below determine the totals by cell count. The D allowance is the same prototype bill for both radii. Its magnet feasibility is checked separately below. The B cell includes both warm drive channels. Optical-head/ADC allowance covers local gap metrology. The long-baseline reference allowance appears below.

| Component | A, 1 m cell | D, 0.1 m cell | B, 5 m two-ring cell |
|---|---:|---:|---:|
| Winding copper, insulation, former | 1.150 / 25 | 0.120 / 9 | 13.50 / 360 |
| Bias pole and magnetic return on A/D, warm mounting interface on B | 1.750 / 30 | 0.600 / 22 | 4.00 / 140 |
| Gap optics, shunt and conversion | 0.055 / 80 | 0.020 / 36 | 0.18 / 400 |
| Processor share, acceleration sensor | 0.045 / 55 | 0.020 / 24 | 0.10 / 130 |
| Four switches per bridge, isolation, drivers | 0.110 / 45 | 0.080 / 120 | 0.45 / 150 |
| DC-link capacitor, clamp and fuse | 0.120 / 28 | 0.100 / 50 | 0.40 / 100 |
| Clock, fiber interfaces and short interconnect | 0.100 / 50 | 0.020 / 20 | 0.25 / 120 |
| Local heat spreader, enclosure, leads, assembly | 0.420 / 57 | 0.180 / 60 | 1.20 / 200 |
| **Total per cell** | **3.75 / 370** | **1.14 / 341** | **20.08 / 1600** |
| **Total per metre** | **3.75 / 370** | **11.4 / 3410** | **4.016 / 320** |

Copper consistency check using $\rho_{el}=1.72\times10^{-8}$ Ωm and density 8960 kg/m³: 32 m of 3.44 mm² wire gives about 0.16 Ω and 0.99 kg on A. Five metres of 2.15 mm² gives 0.04 Ω and 0.096 kg per D cell. Two 60 m windings of 11.5 mm² give about 0.090 Ω each and 12.4 kg combined on B. These estimates leave modest insulation/former allowance. Routing and bending radius are open mechanical constraints. They do not establish the joint values of $b,L$ and $h$ at operating temperature.

| Extent | cells | ledger mass | ledger cost |
|---|---:|---:|---:|
| One 2000 km A run | 2,000,000 | 7,500 t | USD 740 M |
| One $\pi R_D$ semicircle, 14 km | 439,823 | 501 t | USD 150.0 M |
| One $\pi R_D$ semicircle, 6 km | 188,496 | 215 t | USD 64.3 M |
| One complete B sheath, both rings | 8,391,823 | 168,508 t | USD 13.43 B |

A's local package must fit **inside** the stated 7.1 kg/m stationary mass, leaving only 3.35 kg/m for the remaining sheath, load-bearing members, vacuum envelope, power distribution, references and other equipment. Adding 3.75 kg/m on top of 7.1 changes the equilibrium. D's ledger excludes civil foundation and the large nominal magnetic reaction. The available total projected pole width matters: $f\le W_{proj}B_{max}^2/(2\mu_0)$ in an optimistic high-permeability surface-pressure model. Taking the 2009 tube diameter of 50 mm as usable projected width gives at least **1.45 T** for D14 and **2.22 T** for D6. Leakage, curvature, steel saturation, transient trim and incomplete pole coverage all worsen this requirement. A 6 km deflector with the same tube and cost allowance has no demonstrated magnetic margin. The foundation changes rotor momentum by $2mv^2=1.176$ GN per ideal 180° reversal. Increasing radius reduces local load but not the integrated resultant.

For B's main superconducting conductors an illustrative engineering current density $2.5\times10^8$ A/m² and composite density 4530 kg/m³ give 316 mm² and 1.43 kg/m per 79.1 kA path. Two feed paths with two equal return paths would contribute 5.73 kg/m or about 240,000 t of composite. At an assumed USD 300/kg that component alone is about USD 72 B. The real image sheet, strip layout, shielding, joints, protection and cryostat are separate. For an absolute-reference example, two non-collinear long-baseline heads plus surveyed monuments/readout allocated at USD 100,000 and 25 kg per kilometre add USD 100/m and 0.025 kg/m to the airborne inventory if all head mass is aloft. That buys the specified hardware allowance. It does not establish 20 nm long-path accuracy or pay for satellites. Optical head count, reaction plant, civil work, refrigeration and installation cannot be priced uniquely from $m,v,g_0,f_0$. The raw-guy, thrust-consumption and cold-power estimates above expose costs that a controller-only total would hide.

## 8. Operating limits and failures

| Failure | Physical consequence | Detection and locally available response |
|---|---|---|
| Open, shorted or stuck-on D bridge | A pure error grows one e-fold over 1.73–2.65 m at imposed current. A short can also induce substantial current. A long contiguous outage defeats downstream capture. | Independent hardware current limit, desaturation trip, isolated cell fusing, downstream alert with parcel timestamp and speed. Opening a driver removes trim authority. Model open/short terminal conditions separately. |
| Optical dropout, bad clock or wrong upstream lane | A damping force can acquire the wrong phase. Counter-rotation makes direction errors especially harmful. | Sequence, epoch, time and polarity checks. Analog current protection. Propagate a bounded holdover estimate and inhibit operation beyond its error budget. An indefinite hold-last command is unsafe. |
| Reference geometry degrades or an accelerometer saturates | Common position drifts while local gaps can initially look normal. | Independent reference geometry, innovation residuals and signed saturation flags. Mark absolute state unavailable. Internal forces still obey the conservation constraint. |
| Tether slack, broken cable, force or stroke saturation | Effective foundation impedance changes sign/phase or disappears. Neighboring spans inherit the load. | Head load cell, tension/stroke monitoring and delivered-force feedback. Recompute remaining force/impulse authority. A controller cannot replace a missing DC reaction by integration. |
| Regeneration into a full DC link or common feeder trip | Bus overvoltage or loss of many consecutive cells. Electrical faults can propagate faster than the rotor. | Segmented feeders, local capacitance, chopper and resistor, current trip independent of the processor. Size absorption for credible correlated faults, not one normal ripple cycle. |
| Superconducting quench or shield heating | Bias force and incremental slope can collapse together. Stored field energy heats the conductor. Warm trim lacks replacement authority. | Differential voltage/temperature sensing, segmented energy extraction, isolation and independent backup lift or controlled shutdown. Birch's two-ring example has no demonstrated one-ring-out support margin. |
| Beam joint, loose pole, endpoint reflection or timing drift during speed change | Real dispersion and reflection differ from the matched or periodic model. Wave conversion and repeated circulation can raise a local gap peak. | Identify force and boundary impedances, include joint modes and update transport timestamps from measured speed. A neutral high mode can damage clearance without exponential temporal growth. |

A complete full-scale certificate would require measured magnetic/electrical transfer functions over gap, temperature and bias, both transverse polarizations, the actual return boundary and deflector compliance, tether impedance and preload, an external-force/stroke budget, reference noise and delay, justified passive damping above the controlled band, and an explicit input-to-clearance envelope. Several of these missing quantities change controllability or equilibrium. Extrapolating the finite-array eigenvalues cannot supply them.

### Primary-paper cross-checks

* Lofstrom, *The Launch Loop*, AIAA 85-1368 (1985 paper in the supplied revised text), §§7–9 and 21. The flat ribbon example uses a roughly 31 cm bending cutoff, 10 cm deflector sections, 340 kHz processing and historical controller allowances of USD 100/1000/800 per low-power, high-power and D package. It identifies about 2.5 kW/m of temporary controller power for an assumed 5 J/m exchange in 2 ms on the heavily loaded track. This is a load case distinct from continuous winding heat.
* Lofstrom, *The Launch Loop*, 2009 Space Elevator Conference, §§7–12, especially equations (5)–(20), (23)–(39) and the anchor discussion. The tube has a different bending inertia from the earlier ribbon. The supplied text mixes rounded time and length estimates. The present D table recomputes both e-fold and doubling times from $g_0,a_0,EI$. The paper proposes spatial feedback and absolute/accelerometric sensing. Its ideal frequency shaping leaves sampling, the inverse spatial operator, terminal voltage and end reflections to be resolved.
* Birch, *Orbital Ring Systems and Jacob's Ladders—I*, JBIS 35 (1982), continuous skyhook description, equation (80), Table 8 and §6.2 equations (144) onward. Oppositely moving streams, a stationary superconducting bias system, image suspension and cryogenic burden are directly relevant. The input values in the question govern the per-ring forces in this report. Table 8's extracted superscripts and totals are ambiguous in places.
* Birch, *Dynamic Compression Members*, JBIS 42 (1989), p. 502. Birch describes neutral mirror/stream behavior, coupled instabilities, dependence on reflector suspension and the need for active feedback, and revises the earlier orbital-ring stability claim. The force-balance obstruction here is independently derived for the stated tension-free system.

## Appendix. Executable numerical derivation

The following source is identical to the companion file. Its matrix exponential integrates each retained Fourier/Bloch mode between voltage updates. All printed spectral rates are SI rates, and all angular wavenumbers are in radians per metre.

```python
"""Transverse suspension calculations. Run with python3 suspension.py (NumPy, SciPy)."""

from dataclasses import dataclass, replace

import numpy as np
from scipy.linalg import block_diag, eigvals, expm, solve_continuous_are
from scipy.optimize import linear_sum_assignment, root


@dataclass(frozen=True)
class Plant:
    name: str
    m: float
    v: tuple
    ms: float  # zero denotes a prescribed rigid guide
    tension: float
    er: float
    es: float
    h: float  # signed open-current force gradient per metre
    pitch: float
    b: float  # force/metre/ampere
    inductance: float
    resistance: float
    bus: float
    imax: float
    wr: float  # desired rotor natural frequency
    ws: float
    wc: float  # current tracking rate
    we: float  # external force tracking rate

    @property
    def step(self):
        return self.pitch / self.v[0]


A = Plant("cruise", 3, (14000,), 7.1, 5e5, 2.5e4, 5e4, 13720, 1, 2, 0.0004, 0.16, 48, 6, 50, 3, 4000, 450)
D = Plant("D14", 3, (14000,), 0, 0, 2.5e4, 0, 84e6, 0.1, 400, 0.00024, 0.04, 600, 30, 2500, 0, 30000, 0)
E = Plant("D6", 3, (14000,), 0, 0, 2.5e4, 0, 196e6, 0.1, 600, 0.00024, 0.04, 600, 40, 4000, 0, 30000, 0)
B = Plant(
    "ring", 7900, (8385, -8385), 2500, 0, 0, 0, -250000, 5, 2, 0.00012, 0.09, 48, 40, 2.5, 1, 350, 150
)


def mechanical(p, k):
    """Eulerian positions and material velocities in interleaved pairs."""
    moving = len(p.v)
    count = moving + bool(p.ms)
    free = np.zeros((2 * count, 2 * count), complex)
    incidence = np.eye(count)[:, :moving]
    if p.ms:
        incidence[-1, :] = -1
    masses = np.array([p.m] * moving + ([p.ms] if p.ms else []))
    for j, vel in enumerate([*p.v] + ([0] if p.ms else [])):
        stiffness = p.er * k**4 if j < moving else p.tension * k**2 + p.es * k**4
        free[2 * j : 2 * j + 2, 2 * j : 2 * j + 2] = [
            [-1j * vel * k, 1],
            [-stiffness / masses[j], -1j * vel * k],
        ]
    forces = np.zeros((2 * count, moving))
    forces[1::2, :] = incidence / masses[:, None]
    gap = np.zeros((moving, 2 * count))
    gap[:, ::2] = incidence.T
    return free + p.h * forces @ gap, forces, gap


def common_packet(p):
    """Real-space Fourier PDE evolution of a smooth, initially gap-free wave packet."""
    length, center, width, times = (
        (2e6, 6, 1.5, (0, 10, 20)) if p == A else (2 * np.pi * 6678e3, 67, 8, (0, 15, 30))
    )
    count = len(p.v) + 1
    grid = 4096
    modes = np.arange(max(1, int(center - 4 * width)), int(center + 4 * width) + 1)
    weights = np.exp(-0.5 * ((modes - center) / width) ** 2)
    weights *= grid * 1e-6 / (2 * sum(weights))
    results = []
    for t in times:
        positions = np.zeros((count, grid), complex)
        for n, weight in zip(modes, weights):
            k = 2 * np.pi * n / length
            A0, b, c = mechanical(p, k)
            A0 += (-abs(p.h) - p.h) * b @ c
            state = np.ones(2 * count, complex) * weight
            state[1::2] = 1j * k * np.array([*p.v, 0]) * weight  # zero Eulerian velocities
            pos = (expm(A0 * t) @ state)[::2]
            positions[:, n] = pos
            positions[:, -n] = pos.conjugate()
        field = np.fft.ifft(positions, axis=1).real * 1e6
        results.append((t, max(abs(field[-1])), np.max(abs(field[:-1] - field[-1]))))
    return results


def cell_model(p, k, side=0):
    """Exact ZOH of a Bloch-Galerkin projection, with actual current and reciprocal emf."""
    dt = p.step
    mov = len(p.v)
    ext = int(bool(p.ms))
    n = 2 * (mov + ext)
    modes = k + 2 * np.pi * np.arange(-side, side + 1) / p.pitch
    end = len(modes) * n
    size = end + mov + ext
    dyn = np.zeros((size, size), complex)
    ports = np.zeros((size, mov + ext), complex)
    rotor = np.zeros((mov, size), complex)
    sheath = np.zeros((1, size), complex)
    for j, kj in enumerate(modes):
        sl = slice(n * j, n * (j + 1))
        mech, force, gap = mechanical(p, kj)
        box = np.sinc(kj * p.pitch / (2 * np.pi))
        dyn[sl, sl] = mech
        dyn[sl, end : end + mov] = box * p.b * force
        rotor[:, n * j : n * j + 2 * mov : 2] = box * np.eye(mov)
        if ext:
            sheath[0, n * j + n - 2] = box
            dyn[n * j + n - 1, -1] = box / p.ms
    current = np.eye(size)[end : end + mov]
    gap = rotor - sheath
    dyn[end : end + mov, :] = (-p.resistance * current - p.pitch * p.b * gap @ dyn) / p.inductance
    ports[end : end + mov, :mov] = np.eye(mov) / p.inductance
    if ext:
        dyn[-1, -1] = -p.we
        ports[-1, -1] = p.we
    step = expm(np.block([[dyn, ports], [np.zeros((mov + ext, size + mov + ext))]]) * dt)
    return step[:size, :size], step[:size, size:], rotor, sheath, current


def lifted(p, k, side=0):
    H, G, rotor, sheath, current = cell_model(p, k, side)
    dt = p.step
    size = len(H)
    mov = len(p.v)
    ext = int(bool(p.ms))
    gap = rotor - sheath
    # History stores the previous spatially averaged positions. Upstream at the
    # preceding sample is exactly one cell away for each signed stream.
    pose = np.vstack((rotor, sheath)) if ext else rotor
    mem = len(pose)
    keep = np.hstack((np.eye(size), np.zeros((size, mem))))
    old = np.eye(size + mem)[size:]
    spatial = np.diag(np.exp(-1j * np.sign(p.v) * k * p.pitch))
    matvel = (rotor @ keep - spatial @ old[:mov]) / dt
    gap_old = old[:mov] - (old[-1:] if ext else 0)
    gdot = (gap @ keep - gap_old) / dt
    wanted = -p.m * (p.wr**2 * rotor @ keep + 1.4 * p.wr * matvel)
    iref = (wanted - p.h * gap @ keep) / p.b
    volt = (
        p.resistance * current @ keep + p.inductance * p.wc * (iref - current @ keep) + p.pitch * p.b * gdot
    )
    cmd = volt
    if ext:
        support = np.sum((p.h * gap + p.b * current) @ keep, axis=0, keepdims=True)
        support -= p.ms * (p.ws**2 * sheath @ keep + 1.6 * p.ws * (sheath @ keep - old[-1:]) / dt)
        cmd = np.vstack((volt, support))
    # At t_n apply last cycle's computed voltages and force; compute next ones.
    nu = len(cmd)
    return np.block(
        [[H, np.zeros((size, mem)), G], [pose, np.zeros((mem, mem + nu))], [cmd, np.zeros((nu, nu))]]
    )


def rate(p, k, side=0):
    return np.log(max(abs(eigvals(lifted(p, k, side))))) / p.step


def delay_sweep(p):
    """Rightmost growth rate for additional whole samples of command latency."""
    M = lifted(p, 0)
    ports = len(p.v) + int(bool(p.ms))
    plant = len(M) - ports
    rates = []
    for depth in (1, 2, 4, 8):
        size = plant + depth * ports
        delayed = np.zeros((size, size), complex)
        delayed[:plant, : plant + ports] = M[:plant, :]
        delayed[-ports:, :plant] = M[-ports:, :plant]
        delayed[plant:-ports, plant + ports :] = np.eye((depth - 1) * ports)
        rates.append(np.log(max(abs(eigvals(delayed)))) / p.step)
    return rates


def exact_target(p, k):
    vals = []
    for vel in p.v:
        vals.extend(-1j * vel * k + np.roots([1, 1.4 * p.wr, p.wr**2 + p.er * k**4 / p.m]))
    if p.ms:
        vals.extend(np.roots([1, 1.6 * p.ws, p.ws**2 + (p.tension * k * k + p.es * k**4) / p.ms]))
    return max(np.real(vals))


def spatial(p, f, distance):
    """Real-frequency downstream decaying rotor roots of the ideal matched target.
    e^(i*w*t+lambda*x); count roots by continuation from Re(s)>0."""
    s = 1e-9 + 2j * np.pi * f
    v = p.v[0]
    roots = np.roots([p.er / p.m, 0, v * v, (2 * s + 1.4 * p.wr) * v, s * s + 1.4 * p.wr * s + p.wr**2])
    forward = roots[roots.real < 0]
    return len(forward), max(np.exp(forward.real * distance))


def force_to_gap_wave(p):
    """Outgoing physical point-force Green function, two-sided tension target."""
    v = p.v[0]
    c = 9000 if p == B else 15000
    alpha = 0.7 * p.wr
    distance = {A: 100, D: 1, E: 1, B: 1000}[p]
    gains = []
    jump_errors = []
    for f in (0, 10, 1000):
        s = 2j * np.pi * f
        roots = np.roots([v * v - c * c, 2 * v * (s + alpha), (s + alpha) ** 2])
        left, right = sorted(roots, key=lambda r: r.real, reverse=True)
        # Continuity and the integrated equation for a unit point force.
        gl, gr = np.linalg.solve(
            [[1, -1], [-p.m * (v * v - c * c) * left, p.m * (v * v - c * c) * right]], [0, 1]
        )
        gains.append(abs(gr * np.exp(right * distance) / gl))
        jump_errors.append(abs(2 * p.m * c * (s + alpha) * gr - 1))
    return c, p.m * c * c, gains, max(jump_errors)


def local_d(p, k):
    # Net restoring spring plus stationary derivative instead of material derivative.
    v = p.v[0]
    return max(np.roots([1, 2j * v * k + 1.4 * p.wr, -((v * k) ** 2) + p.wr**2 + p.er * k**4 / p.m]).real)


def sampled_wave(p, f):
    """Continue the two long-wave D rotor branches into complex spatial k."""
    w = 2 * np.pi * f

    def solve_branch(s, k0):
        def equations(z):
            k = z[0] + 1j * z[1]
            mu = np.exp(s * p.step)
            residual = eigvals(lifted(p, k)) - mu
            r = residual[np.argmin(abs(residual))] / p.step
            return [r.real, r.imag]

        z = root(equations, [k0.real, k0.imag], tol=1e-10)
        if np.linalg.norm(equations(z.x)) > 1e-6:
            raise ValueError(z.message)
        return complex(*z.x)

    branches = []
    for sign in (-1, 1):
        k = (sign * np.sqrt(0.51) * p.wr + 1j * 0.7 * p.wr) / p.v[0]
        k = solve_branch(0, k)
        for wj in np.linspace(0, w, 61)[1:]:
            k = solve_branch(1j * wj, k)
        moved = solve_branch(1 + 1j * w, k)
        branches.append((k, (moved.imag - k.imag)))
    if abs(branches[0][0] - branches[1][0]) < 1e-6:
        raise ValueError("duplicate wave")
    return branches


def traveling_array(p, n=63):
    """Finite periodic, principal-band pole assignment with a one-tick predictor."""
    dt = p.step
    mov = len(p.v)
    rates = [(np.sqrt(abs(p.h) / p.m) if not p.ms else p.wr)] * mov
    vels = list(p.v)
    if p.ms:
        rates.append(p.ws)
        vels.append(0)
    pose_count = len(rates)
    # States in units of 1 um, natural material velocity, equilibrium trim or
    # external force; one input column per winding plus the external port.
    units = [item for w in rates for item in (1e-6, 1e-6 * w)]
    units += [1e-6 * abs(p.h) / p.b] * mov
    if p.ms:
        units.append(1e-6 * p.ms * p.ws**2)
    scale = np.diag(units)
    worst_error = max_volt = max_radius = max_condition = 0
    min_observe = np.inf
    drift_radius = 0
    drifted = replace(p, h=1.01 * p.h)
    realised_gains = []
    disturbances = [[], [], []]
    freq = [0, 0.02 / dt, 0.1 / dt]
    for k in 2 * np.pi * np.fft.fftfreq(n, d=p.pitch):
        hold, ports, rotor, sheath, _ = cell_model(p, k)
        box = np.sinc(k * p.pitch / (2 * np.pi))
        H = np.linalg.solve(scale, hold @ scale)
        G = np.linalg.solve(scale, ports)
        targets = []
        vectors = []
        commands = []
        for j, (w, vel) in enumerate(zip(rates, vels)):
            unit = np.eye(len(rates))[:, j]
            for factor in (0.35, 1.2, 3):
                mu = np.exp((-factor * w - 1j * vel * k) * dt)
                targets.append(mu)
                vectors.append(np.linalg.solve(mu * np.eye(len(H)) - H, G @ unit))
                commands.append(unit)
        X = np.column_stack(vectors)
        U = np.column_stack(commands)
        K = np.linalg.solve(X.T, U.T).T
        delayed = np.block([[H, G], [K @ H, K @ G]])
        drift_hold, drift_ports, *_ = cell_model(drifted, k)
        drift_matrix = np.block(
            [
                [np.linalg.solve(scale, drift_hold @ scale), np.linalg.solve(scale, drift_ports)],
                [K @ H, K @ G],
            ]
        )
        drift_radius = max(drift_radius, max(abs(eigvals(drift_matrix))))
        vals = eigvals(delayed)
        expected_poles = np.r_[targets, np.zeros(len(rates))]
        errors = abs(vals[:, None] - expected_poles[None, :])
        match = linear_sum_assignment(errors)
        worst_error = max(worst_error, max(errors[match]))
        max_condition = max(max_condition, np.linalg.cond(X / np.linalg.norm(X, axis=0)))
        max_radius = max(max_radius, max(abs(vals)))
        max_volt = max(max_volt, abs((K @ H)[0, 0]))
        pos = np.arange(0, 2 * pose_count, 2)
        observed = box * hold[np.ix_(pos, pos + 1)]
        min_observe = min(min_observe, np.linalg.svd(observed, compute_uv=False)[-1])
        # Measured first clearance is normalized to one in the first channel.
        gap = (rotor[0] - sheath[0]) @ scale
        shape = X[:, 0] / (gap @ X[:, 0])
        realised_gains.append(gap @ (H + G @ K) @ shape)
        injection = np.r_[G[:, 0], np.zeros(len(rates))]
        for j, f in enumerate(freq):
            z = np.exp(2j * np.pi * f * dt)
            response = np.linalg.solve(z * np.eye(len(delayed)) - delayed, injection)
            disturbances[j].append(gap @ response[: len(H)])
    out = np.fft.ifft(realised_gains)
    expected = np.zeros(n)
    expected[1] = np.exp(-0.35 * rates[0] * dt)
    measured = [np.fft.ifft(values) for values in disturbances]
    return (
        max_radius,
        worst_error,
        max_volt,
        min_observe,
        max(abs(out - expected)),
        [max(abs(q[1 : 1 + n // 2] / q[0])) for q in measured],
        max_condition,
        np.log(drift_radius) / dt,
    )


def guys(p, q, spacing, order, K, C):
    """Point support on sheath, physical states projected on 2J+1 sidebands."""
    blocks = []
    for j in range(-order, order + 1):
        mech, force, gap = mechanical(p, q + 2 * np.pi * j / spacing)
        # Ideal independent gap servos making each suspension a restoring spring.
        blocks.append(mech + (-abs(p.h) - p.h) * force @ gap)
    mat = block_diag(*blocks)
    n = len(blocks[0])
    mat[n - 1 :: n, n - 2 :: n] -= K / (p.ms * spacing)
    mat[n - 1 :: n, n - 1 :: n] -= C / (p.ms * spacing)
    return max(eigvals(mat).real)


def waterbed(p):
    # Break the return path at the applied bridge voltage, k=0.
    M = lifted(p, 0)
    opened = M.copy()
    opened[:3, -1] = 0
    po = eigvals(opened)
    pc = eigvals(M)
    theta = np.linspace(0, np.pi, 65537)
    z = np.exp(1j * theta)
    logS = sum(np.log(abs(z - a)) for a in po) - sum(np.log(abs(z - a)) for a in pc)
    idx = np.argmax(logS)
    return (
        max(np.log(abs(a)) / p.step for a in po if abs(a) > 1),
        np.trapezoid(logS, theta) / p.step,
        np.exp(logS[idx]),
        theta[idx] / (2 * np.pi * p.step),
    )


def active_guy(p, order=1):
    # Retain a finite sideband set on a periodic segment of length L. All
    # phase-resolved gap currents act independently, one external force at x=0.
    length = 1000
    As = []
    Bs = []
    Cs = []
    for j in range(-order, order + 1):
        mech, b, c = mechanical(p, 2 * np.pi * j / length)
        As.append(mech)
        Bs.append(b * p.b)
        Cs.append(c)
    a = block_diag(*As)
    b = block_diag(*Bs)
    n = len(As[0])
    point = np.zeros((len(a), 1))
    point[n - 1 :: n, 0] = 1 / (p.ms * length)
    b = np.hstack((b, 1e5 * point))  # input units are A and 100 kN
    measure = np.zeros((1, len(a)))
    measure[0, n - 2 :: n] = 1  # tether-head absolute displacement
    c = np.vstack((block_diag(*Cs), measure))
    scale = np.diag([1 if j % 2 == 0 else 0.01 for j in range(len(a))])
    a = scale @ a @ np.linalg.inv(scale)
    b = scale @ b
    c = c @ np.linalg.inv(scale)
    P = solve_continuous_are(a, b, np.eye(len(a)), np.eye(b.shape[1]))
    O = solve_continuous_are(a.conj().T, c.conj().T, np.eye(len(a)), np.eye(len(c)))
    return max(eigvals(a - b @ b.conj().T @ P).real), max(eigvals(a - O @ c.conj().T @ c).real)


def example_budget(p, amp, f):
    # Rigid sheath, uniform-in-x sinusoidal rotor position. Include emf phase.
    w = 2 * np.pi * f
    req = (-p.m * (p.wr**2 + 1.4j * p.wr * w) - p.h) * amp / p.b
    z = p.resistance + 1j * w * p.inductance
    emf = 1j * w * p.pitch * p.b * amp
    v = z * req + emf
    # Complex terminal power, real part includes work at electromechanical port.
    power = v * req.conjugate() / (2 * p.pitch)
    return abs(req), abs(v), p.resistance * abs(req) ** 2 / (2 * p.pitch), power.real, power.imag


def bridge_loss(p, amps):
    # Screening allowance per physical winding. Peak current at every edge
    # deliberately overestimates switching overlap on a sine wave.
    high = p in (D, E)
    pwm = 1 / p.step * (1 if high else 8 if p == A else 16)
    ron = 0.035 if high else 0.005
    cap = 150e-12 if high else 2e-9
    gate_energy = 1.5e-6 if high else 1.2e-6
    return (
        ron * amps**2 + 4 * pwm * (0.5 * p.bus * amps * 40e-9 + 0.5 * cap * p.bus**2 + gate_energy)
    ) / p.pitch


ledger = [
    ("winding/former", (1.15, 25), (0.12, 9), (13.5, 360)),
    ("bias poles/interface", (1.75, 30), (0.60, 22), (4, 140)),
    ("gap head/ADC", (0.055, 80), (0.02, 36), (0.18, 400)),
    ("control/acceleration", (0.045, 55), (0.02, 24), (0.10, 130)),
    ("bridge/drivers", (0.11, 45), (0.08, 120), (0.45, 150)),
    ("link capacitor/clamp", (0.12, 28), (0.10, 50), (0.40, 100)),
    ("fiber/clock", (0.10, 50), (0.02, 20), (0.25, 120)),
    ("cooling/enclosure/leads", (0.42, 57), (0.18, 60), (1.20, 200)),
]


def internal_example(p, k):
    """Standing-frame conjugate pair at +/-k; real periodic sine/cosine realization."""
    a, b, c = mechanical(p, k)
    b = b * p.b
    # Scale velocity states by 1/100 for numerical conditioning. Penalize scaled
    # states and amps with unit weights. Separate dual Riccati observer.
    sc = np.diag([1 if i % 2 == 0 else 0.01 for i in range(len(a))])
    a = sc @ a @ np.linalg.inv(sc)
    b = sc @ b
    c = c @ np.linalg.inv(sc)
    P = solve_continuous_are(a, b, np.eye(len(a)), np.eye(b.shape[1]))
    K = b.conj().T @ P
    P = solve_continuous_are(a.conj().T, c.conj().T, np.eye(len(a)), np.eye(len(c)))
    H = P @ c.conj().T
    return max(eigvals(a - b @ K).real), max(eigvals(a - H @ c).real)


def main():
    grids = {A: 0.10, D: 0.20, E: 0.20, B: 0.003}
    print(
        "sampled PDE: ideal at band edge, min/max sampled rate in band, maximum first-zone rate and k, alias test"
    )
    for p, limit in grids.items():
        scan = np.array([rate(p, k) for k in np.linspace(0, limit, 129)])
        zone = np.linspace(0, np.pi / p.pitch, 385)
        vals = np.array([rate(p, k) for k in zone])
        print(
            p.name,
            limit,
            exact_target(p, limit),
            min(scan),
            max(scan),
            max(vals),
            zone[np.argmax(vals)],
            [rate(p, limit, j) for j in (1, 2, 3)],
        )
    print("open imposed-current rate for A/B with passive restoring gaps")
    for p in (A, B):
        for k in (1e-5, 0.0001, 0.001, 0.01):
            a, b, c = mechanical(p, k)
            print(p.name, k, max(eigvals(a + (-abs(p.h) - p.h) * b @ c).real))
    for p in (A, B):
        print("common packet: time, peak sheath and gap in um", p.name, common_packet(p))
    print("internal feedback/observer spectral abscissae")
    for p in (A, B):
        print(p.name, internal_example(p, 0.001))
    print("rigid D local stationary derivative, ideal spatial target")
    for p in (D, E):
        for k in (0, 0.25, 1, 4):
            print(p.name, k, local_d(p, k))
    for p, dist in ((A, 100), (D, 1), (E, 1), (B, 1000)):
        print(p.name, dist, [spatial(p, f, dist) for f in (0, 10, 1000)])
    for p in (A, D, E, B):
        print("two-sided point-force gap response", p.name, force_to_gap_wave(p))
    print("periodic guys: spacing 1000 m, Bloch phase 0.8*pi, K=1e7 N/m, C=1e5 Ns/m")
    for p in (A, B):
        print(p.name, [guys(p, 0.8 * np.pi / 1000, 1000, j, 1e7, 1e5) for j in (2, 4, 8, 16)])
    for p in (D, E):
        for f in (0, 100, 500):
            print(
                "sampled waves",
                p.name,
                f,
                [
                    (complex(round(k.real, 6), round(k.imag, 6)), round(np.exp(-k.imag), 6), round(dk, 8))
                    for k, dk in sampled_wave(p, f)
                ],
            )
    for p in (A, D, E, B):
        print("63-cell predictor", p.name, traveling_array(p))
    for p in (D, E):
        print("waterbed", p.name, waterbed(p))
        print("k=0 delay sweep, 1/2/4/8 ticks", p.name, delay_sweep(p))
    for p in (A, B):
        print("one active guy and internal coils", p.name, active_guy(p))
    print("load point: peak A,V; Wcu, real W, reactive var per metre per channel")
    for p, amp, f in [(A, 1e-4, 10), (D, 1e-5, 500), (E, 1e-5, 500), (B, 1e-4, 1)]:
        point = example_budget(p, amp, f)
        bridge = bridge_loss(p, point[0])
        logic = {A: 6, D: 20, E: 20, B: 2.4}[p]
        heat = len(p.v) * (point[2] + bridge) + logic
        real = len(p.v) * (point[3] + bridge) + logic
        print(p.name, point, "bridge W/m per winding, heat and DC W/m per station", bridge, heat, real)
    print(
        "component kg, USD per cell for A, D, B",
        [np.sum([row[i] for row in ledger], axis=0).tolist() for i in (1, 2, 3)],
    )


if __name__ == "__main__":
    main()
```
