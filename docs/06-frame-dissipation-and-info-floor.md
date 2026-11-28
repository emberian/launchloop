# Passive dissipation in two frames and the spatial information-rate floor

## 1. Which velocity does the loss measure?

Take disturbances proportional to $e^{st+ikx}$, with $s=-i\omega$ on the neutral axis. The guide is initially rigid. Write $m=m_r$, $q=v_r k$, $d=s+iq$ and $m\Omega^2=K+T_r k^2+B_r k^4$. The bias force balances curvature. Its **incremental** stiffness $K=-\alpha_{\rm gap}>0$ restores the gap. A persistent attractive winding with ordinary positive leakage still has a *destabilizing* residual slope. An additional restoring element would be needed to use this theorem for that winding.

### Exact viscous threshold

Let $b=c_{\rm lab}(k)$, $h=c_{\rm rot}(k)$ be nonnegative real, even viscous coefficients per unit length. A stationary loss acts on $s z$ and a material loss acts on $d z$. The characteristic equation and both roots are

$$m(d^2+\Omega^2)+(b+h)d-ibq=0,\qquad
s_\pm=-iq-D\pm\sqrt{D^2-\Omega^2+i b q/m},\quad D=(b+h)/(2m).$$

For small losses the two real parts, ordered from largest to smallest, are $-D\pm b|q|/(2m\Omega)+O((b+h)^2)$ at fixed $k$. For $q>\Omega$, the slow wave has $\omega=q-\Omega>0$ and intrinsic frequency $-\Omega$. Its canonical lab energy has the sign of $\omega(\omega-q)$. A lab dashpot removes lab energy while the amplitude of this negative-energy wave increases. A material dashpot removes positive kinetic-plus-elastic energy in the stream frame. On a rigid, uniform guide both statements follow by multiplying the equation by the respective velocity and integrating over a period.

For $D>0$, use $(\Re\sqrt{X+iY})^2=(\sqrt{X^2+Y^2}+X)/2$. Comparing this with $D^2$ and squaring positive quantities gives the **exact**, finite-loss condition

$$\max\Re s<0\quad\Longleftrightarrow\quad b|v_r k| < (b+h)\Omega(k).$$

Equality gives a neutral pole. With $b=h=0$ both poles are neutral. Strict decay of every Fourier mode requires the strict test at every $k$; this is a modal result. For constant $b>0,h$, the required ratio is $h/b>G-1$, where minimizing $\Omega^2/k^2=K/(m k^2)+T_r/m+B_r k^2/m$ gives

$$k_*=(K/B_r)^{1/4},\qquad G=\frac{|v_r|\sqrt m}{\sqrt{T_r+2\sqrt{K B_r}}}.$$

At zero tension this is $|v_r|/(\sqrt 2\,\Omega_0^{1/2}(B_r/m)^{1/4})$. For $K=f_0/(50\,{\rm mm})$ the 1985 D14 ribbon gives $k_*=6.830\,{\rm m}^{-1}$ and $h/b>126.78$. The D6 tube gives $2.972\,{\rm m}^{-1}$ and $h/b>35.40$. These ratios specify a damper requirement. No as-built coefficient is assumed. With frequency- or wavenumber-dependent coefficients a DC ratio alone cannot certify the band.

**Internal loss.** Translating a free beam bodily produces no strain. Kelvin–Voigt bending dissipates $B_r\tau\int|D_t z_{xx}|^2dx$, giving $h=B_r\tau k^4$. In a Timoshenko beam the shear *stress resultant* is proportional to $D_t(z_x-\psi)$, its spatial derivative enters the transverse force and its conjugate moment enters the rotation equation. Neither supplies a uniform transverse drag. A free internal resonator can exchange momentum with a parcel transiently, with a frequency-dependent impedance and a conserved total center of mass.

With $K>0,B_r>0$ the supersonic set is a **bounded interval separated from zero**, if it exists. Its endpoints solve $B_r k^4+(T_r-m v_r^2)k^2+K=0$. Internal bending alone fails wherever $B_r\tau k^4<b(k)(|q|/\Omega-1)$. For bounded continuous $b$, sufficiently large finite $\tau$ beats the maximum of the right hand side divided by $B_r k^4$ on that interval. Thus $b(0)>0$ does **not** imply inevitable failure for every Kelvin–Voigt coefficient. For example, at $k_*$ the D6 tube requires $B_r\tau k_*^4/b>35.40$. Ordinary material loss may be far too small. At $K=0$ the small-$k$ argument changes.

### A rotor-carried shorted loop in a DC gradient

For a rigid loop of fixed orientation let $\Phi(x,z)=\int_S\mathbf B_0\cdot d\mathbf S$ be its impressed **flux linkage**, $H=\partial_z\Phi$, and $R,L>0$ its resistance and self-inductance. A gradient of field magnitude alone need not link the winding. In an $x$-uniform guide a nonzero $H$ is compatible with Maxwell's equations, for example a local transverse quadrupole and a suitably oriented small loop. A uniform transverse translation of the loop relative to that external magnet changes the linked flux.

The moving-circuit Faraday law $\oint(\mathbf E+\mathbf u\times\mathbf B)\cdot d\mathbf l=-d\Phi_{\rm total}/dt$ gives $L\dot i+Ri=-H D_t z_r$. Integrating $i\,d\mathbf l\times\mathbf B_0$ around the same loop gives $F_j=i\partial_j\Phi$ (virtual translation at fixed current). Thus $F_x=0$, $F_z=iH$, and **including longitudinal work**,

$$F_x v_r+F_z D_t z_r=-Ri^2-\frac{d}{dt}\frac{Li^2}{2}.$$

There is no steady axial drag at constant gap and zero current, and no axial extraction from uniform forward motion even during a transverse oscillation in this ideal guide. The loop damps transverse motion against the stator. A corrugated, tilted or jointed field can have $\partial_x\Phi\ne0$ and then $F_x v_r$ must be retained. With $\Phi=\Phi(z_r-z_s(x,t))$ the parcel samples $D_t(z_r-z_s)$, the rotor feels $F_x=-iH\partial_x z_s$ and the stator takes the opposite transverse reaction. Internal strain damping and this externally referenced loop obey different translation symmetries.

For loop density $n$, the mechanical impedance is $Z(d)=nH^2/(R+Ld)$. In the resistive band $|Ld|\ll R$ it gives $h=nH^2/R$ even at $k=0$. A lossless superconducting loop adds stiffness on its fixed-flux manifold and generates no Joule damping. For finite $L$ the exact dispersion is $(R+Ld)[m(d^2+\Omega^2)+b(d-iq)]+nH^2d=0$. For $b>0$ and $nH^2>0$, substituting $d=iy$ at a marginal root gives

$$ m(y^2-\Omega^2)=\frac{nH^2L y^2}{R^2+L^2y^2},\qquad
 |q|=y\left[1+\frac{nH^2R}{b(R^2+L^2y^2)}\right],\quad y>0.$$

The first equation is a quadratic in $y^2$ with exactly one positive solution, $y>\Omega$. At $q=0$ the positive oscillator-plus-inductor energy decays and all poles are strictly stable. The sole positive crossing bounds the stable interval (for large $q$ a root grows as $\sqrt{ibq/m}$). Outside the supersonic band $|q|\le\Omega$ is already safe. Inside its compact closure, a strict constant-resistance design margin persists by continuity for sufficiently small $L/R$. Passive stabilization of the rigid repulsive deflector is therefore possible in this model, subject to linkage, electrical bandwidth, mass and heat rejection.

### A freely moving sheath changes the theorem

Let $j$ enumerate streams, $v_j=v_r$ or $\pm v_r$, and define $M=m_s+\sum m_j$, $P=\sum m_j v_j$, $Q=\sum m_j v_j^2$, $T=T_s+\sum T_j$. With a positive finite gap stiffness and bounded, regular internal dissipative coefficients, a long common wave has $z_j=z_s[1+O(k)]$ for $s=O(k)$. This follows from the nonzero static gap stiffness in each rotor equation. It also covers a loop measuring $D_j z_r-\partial_t z_s$: its extra shear-tilt term is $O(k)$. Summing transverse equations cancels *all* mutual forces. On dividing by $k^2 z_s$ one obtains

$$M(s/k)^2+2iP(s/k)+T-Q=O(k),\qquad
s=-i(P/M)k\pm |k|\sqrt{(Q-P^2/M-T)/M}+O(k^2).$$

Consequently no choice of finite passive **internal** losses stabilizes all sufficiently long waves if $T<T_{\rm crit}=Q-P^2/M$. For the LL cruise track this threshold is $413.35\,{\rm MN}$ against $0.50\,{\rm MN}$. For the balanced ORS it is $2m_r v_r^2\simeq1.28\,{\rm TN}$ against zero. Strain-rate losses vanish still faster. This proves instability on an interval adjoining zero; the finite-$k$ band edges require the dispersion equation.

The static coefficient $T-Q$ alone cannot prove this single-stream result: gyroscopic transport can give two real wave speeds for $T_{\rm crit}<T<Q$. There is a separate case if gas or a dashpot transfers momentum to an **external stationary bath** with finite nonzero common-translation coefficient $C$. On the slow branch $s=O(k^2)$ the summed equation becomes $Cs+(T-Q)k^2=o(k^2)$, giving growth for $T<Q$. Foundation stiffness, extra axial tension, or external reaction control changes the conclusion. At the stated tensions and without external stiffness, damping the gap cannot replace the long-wave reaction in [the distributed design](03-distributed-control.md).

