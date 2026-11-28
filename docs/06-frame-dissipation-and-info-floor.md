> **Provenance:** Derived and implemented by **GPT-6.2 Astra** (`codex`, Wave 2), critically reviewed, verified end-to-end, and integrated by **Gemini 4 Carbon**.

# Passive dissipation in two frames and the spatial information-rate floor

## 1. Which velocity does the loss measure?

Take disturbances proportional to $e^{st+ikx}$, with $s=-i\omega$ on the neutral axis. The guide is initially rigid. Write $m=m_r$, $q=v_r k$, $d=s+iq$ and $m\Omega^2=K+T_r k^2+B_r k^4$. The bias force balances curvature. Its **incremental** stiffness $K=-\alpha_{\rm gap}>0$ restores the gap. A persistent attractive winding with ordinary positive leakage still has a *destabilizing* residual slope. An additional restoring element would be needed to use this theorem for that winding.

### Exact viscous threshold

Let $b=c_{\rm lab}(k)$, $h=c_{\rm rot}(k)$ be nonnegative real, even viscous coefficients per unit length. A stationary loss acts on $s z$ and a material loss acts on $d z$. The characteristic equation and both roots are

$$m(d^2+\Omega^2)+(b+h)d-ibq=0,\qquad
s_\pm=-iq-D\pm\sqrt{D^2-\Omega^2+i b q/m},\quad D=(b+h)/(2m).$$

A fixed stator loop sampling local flux measures an Eulerian gap rate. A stationary sheath's Kelvin–Voigt term measures its own strain rate and generally carries powers of $k$. For gas friction the traction law determines which velocity enters. Drag on an individual parcel can sample its material velocity. Normal motion of a sloped surface translating through stationary gas can sample $D_t z-v_r z_x=z_t$ at first order. The location of the heat sink alone does not determine $b$ versus $h$.

For small losses the two real parts, ordered from largest to smallest, are $-D\pm b|q|/(2m\Omega)+O((b+h)^2)$ at fixed $k$. For $q>\Omega$, the slow wave has $\omega=q-\Omega>0$ and intrinsic frequency $-\Omega$. Its canonical lab energy has the sign of $\omega(\omega-q)$. A lab dashpot removes lab energy while the amplitude of this negative-energy wave increases. A material dashpot removes positive kinetic-plus-elastic energy in the stream frame. On a rigid, uniform guide both statements follow by multiplying the equation by the respective velocity and integrating over a period.

For $D>0$, use $(\Re\sqrt{X+iY})^2=(\sqrt{X^2+Y^2}+X)/2$. Comparing this with $D^2$ and squaring positive quantities gives the **exact**, finite-loss condition

$$\max\Re s<0\quad\Longleftrightarrow\quad b|v_r k| < (b+h)\Omega(k).$$

Equality gives a neutral pole. With $b=h=0$ both poles are neutral. Strict modal decay requires the inequality at every $k$. For constant $b>0,h$, the required ratio is $h/b>G-1$, where minimizing $\Omega^2/k^2=K/(m k^2)+T_r/m+B_r k^2/m$ gives

$$k_*=(K/B_r)^{1/4},\qquad G=\frac{|v_r|\sqrt m}{\sqrt{T_r+2\sqrt{K B_r}}}.$$

At zero tension this is $|v_r|/(\sqrt 2\,\Omega_0^{1/2}(B_r/m)^{1/4})$. For $K=f_0/(50\,{\rm mm})$ the 1985 D14 ribbon gives $k_*=6.830\,{\rm m}^{-1}$ and $h/b>126.78$. The D6 tube gives $2.972\,{\rm m}^{-1}$ and $h/b>35.40$. These ratios specify a damper requirement. No as-built coefficient is assumed. With frequency- or wavenumber-dependent coefficients a DC ratio alone cannot certify the band.

**Internal loss.** Translating a free beam bodily produces no strain. Kelvin–Voigt bending dissipates $B_r\tau\int|D_t z_{xx}|^2dx$, giving $h=B_r\tau k^4$. In a Timoshenko beam the shear *stress resultant* is proportional to $D_t(z_x-\psi)$, its spatial derivative enters the transverse force and its conjugate moment enters the rotation equation. Neither supplies a uniform transverse drag. A free internal resonator can exchange momentum with a parcel transiently, with a frequency-dependent impedance and a conserved total center of mass.

With $K>0,B_r>0$ the supersonic set is a **bounded interval separated from zero**, if it exists. Its endpoints solve $B_r k^4+(T_r-m v_r^2)k^2+K=0$. Internal bending alone fails wherever $B_r\tau k^4<b(k)(|q|/\Omega-1)$. For bounded continuous $b$, sufficiently large finite $\tau$ beats the maximum of the right hand side divided by $B_r k^4$ on that interval. Thus $b(0)>0$ does **not** imply inevitable failure for every Kelvin–Voigt coefficient. For example, at $k_*$ the D6 tube requires $B_r\tau k_*^4/b>35.40$. Ordinary material loss may be far too small. At $K=0$ the small-$k$ argument changes.

For example, take the D6 tube, $b=1$ N s/m² constant, $B_r=25{,}109$ N m², $K=1.96$ MN/m². Its supersonic interval is $(0.05774,153.03)$ rad/m. Maximizing the required bending relaxation time gives **0.37804 s at 0.07698 rad/m**. A smaller $\tau$ fails on part of this interval, even though it damps the short waves strongly. This threshold is a property of the assumed Kelvin–Voigt model, with no assumed material achieving it.

### A rotor-carried shorted loop in a DC gradient

For a rigid loop of fixed orientation let $\Phi(x,z)=\int_S\mathbf B_0\cdot d\mathbf S$ be its impressed **flux linkage**, $H=\partial_z\Phi$, and $R,L>0$ its resistance and self-inductance. A gradient of field magnitude alone need not link the winding. In an $x$-uniform guide a nonzero $H$ is compatible with Maxwell's equations, for example a local transverse quadrupole and a suitably oriented small loop. A uniform transverse translation of the loop relative to that external magnet changes the linked flux.

The moving-circuit Faraday law $\oint(\mathbf E+\mathbf u\times\mathbf B)\cdot d\mathbf l=-d\Phi_{\rm total}/dt$ gives $L\dot i+Ri=-H D_t z_r$. Integrating $i\,d\mathbf l\times\mathbf B_0$ around the same loop gives $F_j=i\partial_j\Phi$ (virtual translation at fixed current). Thus $F_x=0$, $F_z=iH$, and **including longitudinal work**,

$$F_x v_r+F_z D_t z_r=-Ri^2-\frac{d}{dt}\frac{Li^2}{2}.$$

There is no steady axial drag at constant gap and zero current, and no axial extraction from uniform forward motion even during a transverse oscillation in this ideal guide. The loop damps transverse motion against the stator. A corrugated, tilted or jointed field can have $\partial_x\Phi\ne0$ and then $F_x v_r$ must be retained. With $\Phi=\Phi(z_r-z_s(x,t))$ the parcel samples $D_t(z_r-z_s)$, the rotor feels $F_x=-iH\partial_x z_s$ and the stator takes the opposite transverse reaction. Internal strain damping and this externally referenced loop obey different translation symmetries.

For loop density $n$, the mechanical impedance is $Z(d)=nH^2/(R+Ld)$. In the resistive band $|Ld|\ll R$ it gives $h=nH^2/R$ even at $k=0$. A lossless superconducting loop adds stiffness on its fixed-flux manifold and generates no Joule damping. For finite $L$ the exact dispersion is $(R+Ld)[m(d^2+\Omega^2)+b(d-iq)]+nH^2d=0$. For $b>0$ and $nH^2>0$, substituting $d=iy$ at a marginal root gives

$$ m(y^2-\Omega^2)=\frac{nH^2L y^2}{R^2+L^2y^2},\qquad
 |q|=y\left[1+\frac{nH^2R}{b(R^2+L^2y^2)}\right],\quad y>0.$$

The first equation is a quadratic in $y^2$ with exactly one positive solution, $y>\Omega$. At $q=0$ the positive oscillator-plus-inductor energy decays and all poles are strictly stable. The sole positive crossing bounds the stable interval (for large $q$ a root grows as $\sqrt{ibq/m}$). Outside the supersonic band $|q|\le\Omega$ is already safe. Inside its compact closure, a strict constant-resistance design margin persists by continuity for sufficiently small $L/R$. Passive stabilization of the rigid repulsive deflector is therefore possible in this model, subject to linkage, electrical bandwidth, mass and heat rejection.

An explicit sufficient finite-bandwidth example on that same D6 plant is $nH^2/R=40$ N s/m² with $L/R=0.1$ µs and $b=1$ N s/m². A possible crossing needs $y\le |q|\le q_{\max}=v_r k_{\rm high}$ in the supersonic band, so $\Re Z(iy)\ge40/[1+(10^{-7}q_{\max})^2]>35.40$. The marginal equations exclude every crossing. Keeping the same DC impedance and increasing $L/R$ to 2 ms produces an unstable pole at $k_*$. No actual loop dimensions, cryogenic heat budget or flux gradients are inferred from this example.

### A freely moving sheath changes the theorem

Let $j$ enumerate streams, $v_j=v_r$ or $\pm v_r$, and define $M=m_s+\sum m_j$, $P=\sum m_j v_j$, $Q=\sum m_j v_j^2$, $T=T_s+\sum T_j$. With a positive finite gap stiffness and bounded, regular internal dissipative coefficients, a long common wave has $z_j=z_s[1+O(k)]$ for $s=O(k)$. This follows from the nonzero static gap stiffness in each rotor equation. A loop measuring $D_j z_r-\partial_t z_s$ adds an $O(k)$ tilt term and gives the same leading balance. Summing transverse equations cancels *all* mutual forces. On dividing by $k^2 z_s$ one obtains

$$M(s/k)^2+2iP(s/k)+T-Q=O(k),\qquad
s=-i(P/M)k\pm |k|\sqrt{(Q-P^2/M-T)/M}+O(k^2).$$

Consequently no choice of finite passive **internal** losses stabilizes all sufficiently long waves if $T<T_{\rm crit}=Q-P^2/M$. For the LL cruise track this threshold is $413.35\,{\rm MN}$ against $0.50\,{\rm MN}$. For the balanced ORS it is $2m_r v_r^2\simeq1.28\,{\rm TN}$ against zero. Strain-rate losses vanish still faster. This proves instability on an interval adjoining zero. Locating the finite-$k$ band edges requires the dispersion equation.

For the single stream, gyroscopic transport allows two real wave speeds for $T_{\rm crit}<T<Q$ even though the static coefficient $T-Q$ is negative. A test based solely on static energy would misclassify this interval. There is a separate case if gas or a dashpot transfers momentum to an **external stationary bath** with finite nonzero common-translation coefficient $C$. On the slow branch $s=O(k^2)$ the summed equation becomes $Cs+(T-Q)k^2=o(k^2)$, giving growth for $T<Q$. Foundation stiffness, extra axial tension, or external reaction control changes the conclusion. At the stated tensions and without external stiffness, damping the gap cannot replace the long-wave reaction in [the distributed design](03-distributed-control.md).

## 2. Information crossing a feedback cut

On a periodic length $L$, take the finite-dimensional unstable subspace of the open plant. Uncertainty volume expands by $\exp(t\sum_{\Re s>0}\Re s)$ on that subspace. An ideal error-free digital channel at rate $R$ can distinguish at most $2^{Rt}$ histories. Bounded estimation/control uncertainty therefore requires $R\ge\sum(\Re s)_+/\ln2$. This is an infimum for the appropriate stabilizable, detectable plant and channel assumptions. It is a necessary cut bound if the remote actuator needs all unstable state information across that cut. With local sensing and local feedback, the traffic that must cross a particular neighbor link can be smaller. See [Nair and Evans](https://doi.org/10.1137/S0363012902402116) and [Tatikonda and Mitter](https://doi.org/10.1109/TAC.2004.831187).

Modes $k_n=2\pi n/L$ are spaced by $2\pi/L$. For a real field each $k>0$ and $-k$ pair represents two real quadratures. Divide the sum by $L$ and take the large-period limit. On the band-limited cell plant of pitch $a$, the autonomous transition under ZOH is $e^{A(k)\Delta t}$, hence $\log_2|\lambda|=\Delta t\,\Re s/\ln 2$. This gives

$$\mathcal I_{\min}=\frac1{\pi\ln2}\int_0^\infty\sum_j(\Re s_j(k))_+\,dk,\qquad
I_{\rm cell}=\frac{a}{\pi\Delta t}\int_0^{\pi/a}\sum_j(\log_2|\lambda_j(k)|)_+\,dk.$$

Input hold and delay affect controllability. The autonomous eigenvalues depend only on the free evolution during the hold. The second integral uses a spectral cell discretization with one resolved spatial band and local distributed bias physics. A coil averaging the *bias* flux over a finite footprint, subcell aliases, a resistive short or a powered current loop defines a different plant. Sensor noise, finite delay, uniform drift at zero frequency, fault identification and current/voltage authority are outside this pole-volume count.

For a rigid rotor at $T_r=0$, $h=\alpha_{\rm eff}>0$, write $k_c=(h/B_r)^{1/4}$ and $\gamma=\sqrt{h/m_r}$. Advection shifts only frequency. Substitution $u=(k/k_c)^4$ in the unstable band gives

$$\mathcal I_{\rm rigid}=\frac{\gamma k_c}{4\pi\ln2}\,\mathrm B(1/4,3/2),\qquad
I_{\rm cell}=\frac{a\gamma k_c}{4\pi\ln2}\,\mathrm B_{\min(1,(\pi/(a k_c))^4)}(1/4,3/2),$$

where the incomplete beta argument uses $\pi/(a k_c)$. Attenuating the slope by $\ell$ reduces this rate by $\ell^{3/4}$. A rigid repulsive guide with zero losses, or with losses satisfying §1, gives zero exponential rate.

### Coupled spectra and results

The calculations below use the [mechanical parameters of the dispersion model](../src/dispersion.py). D14 has the 1985 ribbon, D6 the 2009 tube. Both have a movable $3{,}000$ kg/m frame braced by $10^9$ N/m². Cruise and ORS have free sheaths, ORS with both rings acting on the same sheath. All four have $T_r=0$. There is no trim command, added damper or background electrical loss in this comparison. The electrical boundary conditions enter through the incremental force law.

- Fixed bias current gives slope $h=2 f_0/g_0$. At $R_c=V=0$, $\delta\lambda=L_0\delta I+I_0L'_0\eta$ is conserved. Eliminating current at fixed flux gives $h=(2f_0/g_0)L_{\rm leak}/L_0$ exactly. Allowing an independent initial flux perturbation adds a zero pole per winding and an offset force. Multiplying an already reduced slope by a second Lenz transfer function would count the same winding twice.
- For repulsion use $h=-f_0/(0.05\,{\rm m})$. In both cases each stream and the sheath receive equal and opposite incremental forces $\pm h(z_j-z_s)$. With $\ell=0$, attractive flux pinning cancels the gap slope altogether. Free rotor and sheath modes decouple and the rate vanishes, including on the free spans. Clearance and neutral modes still require attention. Repulsion instead *locks* the longest waves and leaves a positive free-span rate.

The [companion calculation](../src/frame_dissipation_info.py) isolates changes of root type before quadrature. It forms the single-stream quartic discriminant or the twin-stream cubic-in-$\omega^2$ discriminant and constant term, using rational coefficients. Bernstein subdivision brackets band edges, including very narrow high-$k$ flexural resonances. Beyond the upper cutoff the lab stiffness matrix is positive definite by diagonal dominance. Within each unstable interval the integrand sums the positive real parts of **all** eigenvalues of the material-velocity state matrix. The integration includes the Brillouin edge as a separate breakpoint. The last digits below describe this idealized beam model.

Each entry is **bits/s/m · bits/s/cell**, with cell pitches $0.1,0.1,1,5$ m respectively. All attractive columns in this comparison use a common **1 mm** gap. The 50 mm repulsive column uses the same equilibrium load per stream.

| Section | Unpinned | Flux 0.206 | Flux 0.05 | Flux 0.01 | Flux 0 | Repulsive |
|---|---:|---:|---:|---:|---:|---:|
| D14 | 45,874 · 4,587 | 14,027 · 1,403 | 4,851 · 485 | 1,451 · 145 | 0 · 0 | 0.00661 · 0.000661 |
| D6 | 30,494 · 3,049 | 9,324 · 932 | 3,224 · 322 | 964 · 96.4 | 0 · 0 | 0.0235 · 0.00235 |
| LL 80 km | 156.23 · 156.23 | 45.32 · 45.32 | 15.14 · 15.14 | 4.402 · 4.402 | 0 · 0 | 0.00975 · 0.00975 |
| Birch 300 km | 117.55 · 495.51 | 36.02 · 180.09 | 12.47 · 62.35 | 3.733 · 18.67 | 0 · 0 | 0.00745 · 0.0373 |

At the LL's native **10 mm** gap the corresponding attractive densities are 25.86, 7.655, 2.593, 0.7631 and 0 bits/s/m, also the per-cell numbers to this precision. For attraction at Birch's **50 mm** gap they are 6.276, 1.921, 0.6645, 0.1988 and 0 bits/s/m, or 31.38, 9.603, 3.322, 0.994 and 0 bits/s/cell. The repulsive rates for the braced D frames come from dynamics of the finite frame. The perfectly rigid calculation gives zero. High-$k$ predictions depend on extrapolating the beam model to those wavelengths.

### Finite winding aperture on the actual ZOH control cells

A persistent winding that averages flux over a cell changes the **autonomous** plant. For the uniform boxcar and reciprocal force distribution in the [ZOH implementation](../src/distributed_control.py), put $S=\operatorname{sinc}(ka/2)=\sin(ka/2)/(ka/2)$. With linkage perturbation $L\delta i+abS\eta=0$ and force $bS\delta i$, the fixed-flux slope is

$$h_{\rm cell}(k)=h_0-\frac{a b^2}{L}S^2=h_0[1-(1-\ell)S^2].$$

Thus even a perfectly persistent cell cancels only its *mean* gap perturbation. At $\ell=0$, $h_{\rm cell}(k)=h_0(ka)^2/12+O(k^4)$ near zero. This can exceed a bending stiffness proportional to $k^4$. The continuum local-flux limit and the finite-cell implementation give measurably different information floors.

The following are **bits/s/cell** for the native control geometries and sample periods $\Delta t=a/|v_r|$. D14 and D6 now use the rigid tube from the control design, LL uses its 10 mm attractive gap and ORS a 50 mm attractive comparison. Repulsion always has a 50 mm gap. Unpinned means constant bias current, while the persistent cases set $R_c=0$ and choose $L$ for the indicated leakage. The open-circuit repulsive comparison uses the specified independent negative slope. We integrate the fixed-linkage mechanical poles on the single resolved band, checking against the eigenvalues of the actual ZOH matrix including the winding state. Adding aliased mechanical sidebands changes the discretization.

| Control cell | Unpinned | Flux 0.206 | Flux 0.05 | Flux 0.01 | Flux 0 | Repulsive |
|---|---:|---:|---:|---:|---:|---:|
| D14, 0.1 m | 1,615 | 508.5 | 183.4 | 60.6 | 6.52 | 0 |
| D6, 0.1 m | 3,050 | 974.7 | 359.9 | 125.6 | 23.2 | 0 |
| LL, 1 m | 25.86 | 7.925 | 2.830 | 0.944 | 0.136 | 0.00975 |
| ORS, 5 m | 31.38 | 10.82 | 4.498 | 2.048 | 1.049 | 0.0373 |

### Comparison with wire traffic

[The distributed controller](03-distributed-control.md) serializes 75.6 Mb/s per D lane per direction, 7.56 Mb/s per cruise link and 0.97 Mb/s per ORS ring direction. The unpinned D14 control tube needs 1.62 kb/s of ideal unstable-mode information per cell, about 1/46,800 of the D wire rate. The braced ribbon comparison gives 4.59 kb/s per cell. Native unpinned LL needs 25.86 bits/s/cell against 7.56 million. Repulsive Birch needs 0.0373 bits/s/cell for its **joint** vertical plant against 970,000 bits/s on each directional link. At 1% leakage the D floor falls about 32-fold. Changing from 1 mm attraction to 50 mm repulsion cuts the LL vertical-channel floor from 156.23 to 0.00975 bits/s/m, about 16,000-fold. These ratios compare two budgets with different jobs. The wire carries fixed-size timestamped observations and commands on every deadline, including during quiet periods. The entropy integral charges only for expanding uncertainty. It cannot set a safe packet interval, supply reaction momentum, or deliver sled pulse power.
