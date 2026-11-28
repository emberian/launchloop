# Cylindrical-shell ovalization, exact Timoshenko dispersion, D14 aliasing, and 2 m joint Floquet maps

## Scope and status

This note replaces the uniform 1D Euler–Bernoulli rotor with two missing mechanical models: inextensional cylindrical-shell ovalization and the two-field Timoshenko beam. It also repeats the D14 spatial-alias calculation on those rotors and constructs a periodic sampled-data model of the sliding expansion joints.

The results are not all positive. The shell correction and Timoshenko speed bound are explicit and verified. A triangular aperture greatly reduces the original Euler–Bernoulli alias growth, and finite shear stiffness reduces it further, but neither aperture replacement nor the tested local three-tap/RL retuning establishes the requested strictly decaying, strictly lossless five-harmonic closed loop. In fact, strict decay of the **full** state at $k=0$ is impossible with an aperture having exact alias zeros and no mechanical loss: the invisible aliases remain free neutral oscillators. The Timoshenko model additionally has a transversally unforced rotation/shear oscillator at $k=0$. The executable therefore certifies these neutral modes and reports the remaining positive rates; it does not mislabel them as a stability proof.

The D14 joint maps remain asymptotically stable over the complete tested physical modulation interval $0\leq\epsilon_j\leq0.95$ and the tested hinge range $0\leq\gamma_h\leq2$. The existing Cruise controller already has a long-wave growing pole before joint modulation is added, so no global Cruise Floquet stability claim is made. Conditional margins on a stable wavenumber subset are reported separately.

Run the matching executable with

```sh
OPENBLAS_NUM_THREADS=1 python3 src/shell_alias_and_joints.py
```

Every table below is produced by that file. Matrix exponentials are exact zero-order-hold discretizations of each piecewise-constant tick generator; eigenvalues and dense-grid maxima are numerical, not interval-arithmetic theorems.

## 1. Rotor section and shell coordinates

The exact annular geometry uses outer radius $R_o=0.025$ m, wall $t_w=0.0024$ m, inner radius $R_i=0.0226$ m, and mean radius $R_m=0.0238$ m. With $\rho=7800$ kg/m³, $E=200$ GPa and $\nu=0.29$,

$$
A=\pi(R_o^2-R_i^2)=3.588955447\times10^{-4}\ {\rm m^2},
$$
$$
I=\frac{\pi}{4}(R_o^4-R_i^4)=1.019048010\times10^{-7}\ {\rm m^4},
$$
$$
\rho A=2.799385249\ {\rm kg/m},\qquad EI=20{,}380.960195\ {\rm N\,m^2}.
$$

These are the exact-section values used for Timoshenko dispersion. The legacy D14 alias benchmark deliberately retains its published $m_r=3$ kg/m and $B_r=25{,}100$ N m² on its Euler–Bernoulli branch; this makes the baseline comparable with `finite_array_sim.py`. The Timoshenko alias branch uses the exact section above.

For plane-strain shell bending,

$$
D_w=\frac{Et_w^3}{12(1-\nu^2)}=251.555846708\ {\rm N\,m},
\qquad \rho t_w=18.72\ {\rm kg/m^2}.
$$

Take axial length unity and outward radial displacement $w(\theta)=q_n\cos n\theta$. Inextensionality gives the tangential displacement $v_n=(q_n/n)\sin n\theta$, since $(v_{n,\theta}-w)/R_m=0$. The curvature change is

$$
\Delta\kappa_\theta=\frac{w+w_{,\theta\theta}}{R_m^2}
=-\frac{n^2-1}{R_m^2}q_n\cos n\theta .
$$

Consequently,

$$
U_n=\frac{D_wR_m}{2}\int_0^{2\pi}(\Delta\kappa_\theta)^2d\theta
=\frac{\pi D_w(n^2-1)^2}{2R_m^3}q_n^2,
$$

and, including tangential as well as radial kinetic energy,

$$
T_n=\frac{\rho t_wR_m}{2}\int_0^{2\pi}(\dot w^2+\dot v^2)d\theta
=\frac{\pi\rho t_wR_m}{2}\left(1+\frac1{n^2}\right)\dot q_n^2.
$$

If $p_n$ is the cosine coefficient of outward normal pressure, the generalized load is $\pi R_mp_n$. Thus

$$
\rho t_w\left(1+\frac1{n^2}\right)\ddot q_n+
\frac{D_w(n^2-1)^2}{R_m^4}q_n=p_n,
$$

so that

$$
q_n^{static}=\frac{p_nR_m^4}{D_w(n^2-1)^2},\qquad
\omega_n^2=\frac{n^2(n^2-1)^2}{n^2+1}\frac{D_w}{\rho t_wR_m^4}.
$$

For $n=2$ this is exactly

$$
\boxed{\omega_2^2=\frac{36D_w}{5\rho t_wR_m^4}},\qquad
\boxed{f_2=2763.737246\ {\rm Hz}}.
$$

The factor $5$ in the denominator is the tangential-inertia factor $1+1/2^2=5/4$; omitting tangential motion would not give the requested frequency.

## 2. Statically balanced unilateral magnetic squeeze

### 2.1 Exact Fourier equilibrium

Let a centred inward magnetic arc occupy $|\theta|<\theta_p$ and carry total line load $f_0$. Its outward-pressure signature is

$$
p_m(\theta)=-\frac{f_0}{2R_m\theta_p},\qquad |\theta|<\theta_p.
$$

The uniform outward centrifugal body load is $p_c=\rho t_wa_0$. Exact $n=0$ radial equilibrium requires

$$
2\pi R_m\rho t_wa_0=f_0.
$$

For D14 this gives $a_0=15{,}003.294032$ m/s². This reaction changes only $n=0$. A centred top arc has zero $n=1$ cosine and sine coefficients, so there is no fictitious $n=1$ ring deformation or residual rigid-body force. The net harmonic used in the ring equation is therefore exactly $-p_{m,n}$; the uniform reaction cannot cancel $n=2$.

For a set of arcs centred at $\theta_\alpha$, carrying shares $F_\alpha=s_\alpha f_0$ with $\sum_\alpha s_\alpha=1$, the outward cosine coefficient is

$$
p_n=\frac{1}{\pi}\int_{-\pi}^{\pi}(p_c+p_m)\cos n\theta\,d\theta
=-\frac{f_0}{\pi R_m}\operatorname{sinc}\left(\frac{n\theta_p}{\pi}\right)
\sum_\alpha s_\alpha\cos n\theta_\alpha ,
$$

where $\operatorname{sinc}x=\sin(\pi x)/(\pi x)$ and the point-arc limit is $\operatorname{sinc}(0)=1$. Define $\delta R_2>0$ as **inward** squeeze at $\theta=0,\pi$, so $q_2=-\delta R_2$. Then

$$
\boxed{\delta R_2=\frac{f_0R_m^3}{9\pi D_w}
\operatorname{sinc}\left(\frac{2\theta_p}{\pi}\right)
\sum_\alpha s_\alpha\cos2\theta_\alpha}.
$$

A 50 mm full pole arc corresponds to $\theta_p=0.05/(2R_m)=1.050420168$ rad. The alternative specified $\pi/3$ arc is $1.047197551$ rad.

| Total unilateral load | Point arc $\delta R_2$ | 50 mm arc | $\theta_p=\pi/3$ |
|---:|---:|---:|---:|
| D14, 42 kN/m | 79.607386 µm | 32.693605 µm | 32.917389 µm |
| D6, 98 kN/m | 185.750567 µm | 76.285079 µm | 76.807241 µm |

Equal splitting of the **same total** load over opposed arcs at $0,\pi$ leaves $p_2$ unchanged: the doubled harmonic sum is offset by the factor one-half in each share. If $f_0$ is instead the load on each side, multiply the unilateral result by two. Four equal inward arcs at $0,\pi/2,\pi,3\pi/2$ have $\sum\cos2\theta_\alpha=0$ and produce no static $n=2$ term. Internal equal-and-opposite inner/outer-surface tractions likewise must first be resolved into the net normal pressure seen by the shell; their labels alone do not determine a ring load.

### 2.2 Gap and capture-basin consequence

At zero centre displacement, a top-only sensor interprets the point-arc squeeze as gap reductions from 1000 µm to 920.392614 µm on D14 and 814.249433 µm on D6. D14 point squeeze consumes 79.607386 µm of the 127.4 µm outward capture-basin scale, leaving 47.792614 µm. The D6 point value exceeds that scale by 58.350567 µm. This does not by itself prove capture failure, because capture dynamics and shell equilibrium are coupled, but a 1D centre-coordinate model cannot represent the disturbance.

Let $z_c$ be upward centre displacement and $\delta$ the inward lobar amplitude. The two physical gaps are

$$
g_t=g_0-z_c-\delta,\qquad g_b=g_0+z_c-\delta.
$$

Hence one top sensor has the non-unique error $g_t=g_0-z_c-\delta$, whereas differential sensing gives

$$
\boxed{z_c=\frac{g_b-g_t}{2}},\qquad
\boxed{\delta=g_0-\frac{g_t+g_b}{2}}.
$$

The code checks recovery with $z_c=37$ µm and $\delta=79.607386019$ µm. Differential top/bottom sensing is therefore a mechanical observability requirement, not merely redundant instrumentation.

### 2.3 Axial dispersion and Doppler coincidence

For the Love–Kirchhoff extension with axial harmonic $e^{-ikx}$, retaining axial and circumferential curvature gives the material-frame lobar branch

$$
\Omega_2(k)=\sqrt{\frac{D_w}{\rho t_w(1+1/4)}}
\left(k^2+\frac{3}{R_m^2}\right).
$$

In the stationary frame the two branches are $\omega_\pm=14{,}000k\pm\Omega_2(k)$. At the 2 m joint wavenumber $k=\pi$,

$$f_{mat}=2768.887506\ {\rm Hz},\quad f_-=4231.112494\ {\rm Hz},\quad f_+=9768.887505\ {\rm Hz}.$$

At the 0.10 m pole-passing wavenumber $k=20\pi$,

$$f_{mat}=4823.841256\ {\rm Hz},\quad f_-=135176.158744\ {\rm Hz},\quad f_+=144823.841256\ {\rm Hz}.$$

Thus neither the bare 2763.737246 Hz ring frequency nor those carrier-wavenumber Doppler pairs equals 7 kHz or 140 kHz. This is not a global non-resonance theorem: the continuous branches do cross the target frequencies at other axial wavenumbers. Numerical root solution gives

| Laboratory target | Lower root $k$ | Upper root $k$ |
|---:|---:|---:|
| 7 kHz | 1.900384485 m⁻¹ | 4.386461223 m⁻¹ |
| 140 kHz | 60.727803677 m⁻¹ | 65.063635964 m⁻¹ |

A joint or pole-passing excitation with those axial spectral components can therefore drive a Doppler-shifted lobar branch even though the nominal carrier frequencies are unequal.

## 3. Exact two-field Timoshenko operator

Let $r$ be transverse displacement and $\psi$ cross-section rotation. In the rotor material frame,

$$
\rho A\,\ddot r=C_s(r''-\psi'),\qquad
\rho I\,\ddot\psi=EI\psi''+C_s(r'-\psi),
$$

where

$$
G=\frac{E}{2(1+\nu)},\qquad
\kappa=\frac{2(1+\nu)}{4+3\nu}=0.5297741273,
\qquad C_s=\kappa GA.
$$

The asymptotic shear phase speed is

$$
c_s=\sqrt{\frac{\kappa G}{\rho}}=\sqrt{\frac{C_s}{\rho A}}
=2294.580063\ {\rm m/s}.
$$

For $e^{st-ikx}$ the coupled dynamic matrix is

$$
\begin{bmatrix}
\rho A s^2+C_sk^2&-iC_sk\\
iC_sk&\rho Is^2+EIk^2+C_s
\end{bmatrix}
\begin{bmatrix}r\\\psi\end{bmatrix}=0.
$$

Its determinant is

$$
(\rho A s^2+C_sk^2)(\rho Is^2+EIk^2+C_s)-C_s^2k^2=0.
$$

Setting $s=i\Omega$ gives a quadratic in $\Omega^2$; the code retains both positive material branches and propagates the flexural branch in the four-state alias model as $(r,D_tr,\psi,D_t\psi)$. Laboratory advection adds $-ivk$ to each diagonal.

Euler–Bernoulli has $c_{EB}=\sqrt{EI/(\rho A)}\,k$ and is unbounded. The exact flexural Timoshenko phase speed $c_T=\Omega_-/k$ instead approaches $c_s$:

| $k$ | Wavelength | $c_T/c_{EB}$ | $c_T$ | $c_{EB}$ |
|---:|---:|---:|---:|---:|
| $\pi/0.10=31.415927$ m⁻¹ | 0.20 m | 0.633534805 | 1698.248882 m/s | 2680.592871 m/s |
| $\pi/0.05=62.831853$ m⁻¹ | 0.10 m | 0.387452851 | 2077.206700 m/s | 5361.185741 m/s |
| $5\pi/0.05=314.159265$ m⁻¹ | 0.02 m | 0.085208702 | 2284.098394 m/s | 26805.928705 m/s |

The last Euler–Bernoulli value is more than eleven times the physical shear limit, while Timoshenko remains below it.

## 4. Lossless D14 spatial aliases

### 4.1 Five-harmonic sampled-data operator

For base wavenumber $k\in[0,\pi/d]$, $d=0.05$ m, retain

$$
k_j=k+\frac{2\pi j}{d},\qquad j=-2,-1,0,1,2.
$$

The Euler–Bernoulli material equations are

$$
\dot r=w,\qquad \dot w=(slope\,h_gap-B_rk_j^4)r/m_r+bS_jI/m_r
$$

with $\tau_B=0$. The Timoshenko replacement uses the four-state determinant above. Advection contributes $-ivk_j$. One winding drives all five harmonics, and its back-EMF contains the same aperture-weighted sum,

$$
\frac{L}{2}\dot I+\frac{R}{2}I=V-db\sum_jS_j(w_j-ivk_jr_j).
$$

The held-input matrix exponential uses the existing $t_s=0.893$ µs tick. This reciprocal force/EMF coupling is essential: filtering only the displayed sensor while leaving force or EMF unfiltered would be a different plant.

For the original boxcar of width $d$,

$$S_{box}(k)=\operatorname{sinc}(kd/2\pi),$$

which has $O(1/k)$ sidebands. For a unit-height triangular coil and optical aperture supported on $[-d,d]$, tiled on centres $d$,

$$S_{tri}(k)=\operatorname{sinc}^2(kd/2\pi).$$

The width is $2d=0.10$ m, $S_{tri}(0)=1$, $S_{tri}(2\pi m/d)=0$ for every nonzero integer $m$, and the sidebands decay as $O(k^{-2})$. The raised-cosine alternative implemented in the code is

$$
S_{rc}(x)=\operatorname{sinc}(2x)+\tfrac12[
\operatorname{sinc}(2x-1)+\operatorname{sinc}(2x+1)],\quad x=kd/2\pi,
$$

corresponding to $\cos^2(\pi x_{physical}/2d)$ on the same support. It has the same exact alias zeros.

### 4.2 Measured effect and the strict-decision obstruction

The original `d14_alias_rate(28.47, 1.0, 0.0, 2)` witness is $+1120.379650$/s; the dense 257-point maximum with the original box law is $+1121.773386$/s. The five-harmonic results with the original controller are:

| Rotor | Box maximum | Triangular maximum |
|---|---:|---:|
| Euler–Bernoulli | +1121.773386/s | +32.973849/s |
| Exact-section Timoshenko | +190.324515/s | +185.595418/s |

Finite shear stiffness therefore reduces but does not remove lossless alias instability. The triangular aperture reduces the Euler–Bernoulli maximum by a factor about 34 but does not stabilize it with untuned gains.

There is also an exact pointwise obstruction to the requested statement

$$\max_{0\leq k\leq\pi/d}\ rate(k)<0.$$

At $k=0$, all four $j\ne0$ aliases have $S_j=0$. They have no force, no back-EMF, no sensor path and $\tau_B=0$. Their free mechanical transition matrices therefore have eigenvalues on $|\mu|=1$. No causal feedback using the specified winding and aperture can give those states strict exponential decay. In the Timoshenko central harmonic, the $k=0$ rotation/shear mode is also transversally unforced and neutral. The numerical free radii are $1.000000000000001$ (EB) and $1.000000000000003$ (Timoshenko), consistent with unit modulus to roundoff. The transverse coupled blocks decay at $-161.467217$/s and $-167.170479$/s respectively under the retuned law below.

Accordingly, the requested strict full-state inequality is mathematically unavailable, independently of gain optimization. A meaningful revised requirement is non-expansion of the exactly invisible lossless modes plus strict decay of every controllable/observable coupled mode.

The best tested three-tap/RL candidate has position factor $1.12466952$, damping factor $0.0608243102$, current-loop bandwidth $81{,}510.685413$ s⁻¹, difference scale $0.280401169$, and the shared local predictor

$$
P(U)=0.652612403162+0.000752712838U+0.346634884U^2,
\qquad U=e^{-ikd}.
$$

Its difference stencil is $0.280401169(U-1)/(4t_s)$. This is a fixed local law with no spatial inverse. Nevertheless, the dense five-harmonic maxima on $0<k\leq\pi/d$ are:

| Rotor | Slope 0.9 | Slope 1.0 | Slope 1.1 |
|---|---:|---:|---:|
| Euler–Bernoulli | +0.150164454/s | +0.150164827/s | +0.150165197/s |
| Timoshenko | +0.006449185/s | +0.006449213/s | +0.006449220/s |

The limiting Euler–Bernoulli point is $k=32.643111$ m⁻¹; the Timoshenko maximum is at $39.269908$ m⁻¹. Thus the present retune does **not** establish even the revised strict-coupled-mode requirement away from $k=0$. These are open positive rates, not a constructive stability result promoted by relaxing $\tau_B$ or dropping a sideband.

## 5. Sliding-joint kinematics and hinge compliance

### 5.1 Periodic reluctance modulation

The joint period and angular frequency are

$$
T_j=\frac{2}{14{,}000}=142.857142857\ \mu{\rm s},
\qquad \omega_j=2\pi/T_j=43{,}982.297150\ {\rm rad/s}.
$$

The joint source does not specify a unique gap-profile harmonic or $K_\theta$; those must remain parameters. For the Mathieu reduction used here, a localized joint fundamental is filtered by a boxcar bias-pole aperture $a$:

$$
\chi(a)=\operatorname{sinc}(a/L_j),\qquad
\phi_a(t)=\chi(a)\cos\omega_jt.
$$

The incremental stiffness and single-gap inductance model are

$$
h(t)=h_0[1+\epsilon_j\phi_a(t)],\qquad
L(t)=\frac{L_0}{1+\epsilon_j\phi_a(t)}.
$$

This is a one-harmonic, piecewise-constant-within-each-controller-tick model, not a claim to know the unreported sleeve geometry. D14 uses $a=0.05$ and $0.10$ m. Cruise uses $a=0.5$ and $2.0$ m. At $a=L_j=2$ m, $\chi=0$ exactly: the full-pitch aperture averages the 7 kHz fundamental to zero. This is an aperture null, not proof that higher joint harmonics or nonlinear gap effects vanish.

### 5.2 Exact hinge transfer and the low-wave-number reduction

A sleeve of rotational stiffness $K_\theta$ imposes

$$
\Delta r_x=M/K_\theta,\qquad M=B_rr_{xx},
\qquad \gamma_h=\frac{B_r}{K_\thetaL_j}.
$$

For a static uniform-curvature cell, beam and hinge flexibilities add:

$$
\frac1{B_{eff}}=\frac1{B_r}+\frac1{K_\thetaL_j}
=\frac{1+\gamma_h}{B_r},\qquad
\boxed{B_{eff}=\frac{B_r}{1+\gamma_h}}.
$$

The periodic closed-loop maps below adopt $B_{eff}$ as a controlled reduced-model surrogate at every tabulated $k$. The resulting monodromy products are exact for that surrogate, and the reduction is physically exact for static/low-$k$ curvature; the full-baseband sweep is a sensitivity study, **not** an exact high-$k$ jointed-beam dispersion.

For the separate exact spatial band check, define

$$q^4=\frac{\rho A\,\Omega^2L_j^4}{B_r}$$

and the dimensionless state $y=(r,L_jr_x,L_j^2r_{xx},L_j^3r_{xxx})$. Segment propagation is $\exp J$, where

$$
J=\begin{bmatrix}
0&1&0&0\\0&0&1&0\\0&0&0&1\\q^4&0&0&0
\end{bmatrix},
$$

and the hinge is $H=I_4$ except $H_{12}=\gamma_h$ (zero-based row 1, column 2). The exact cell transfer is $H\exp J$, with unit determinant. Its Bloch eigenvalues identify passbands when a multiplier has unit modulus and stopbands otherwise. For $\gamma_h=0.5$, the first computed stopband in $0<q<2\pi$ is approximately

$$2.644583\lesssim q\lesssim3.135457,$$

using the executable's 1025-sample grid. Thus a real hinge stopband exists even though the low-$k$ closed-loop reduction remains stable.

### 5.3 Exact monodromy of the periodic sampled model

For each tick $n$, let $M_n$ be the complete scaled linear transition, including rotor, sheath/ballast where present, current and held command. The one-joint monodromy is ordered chronologically,

$$
\mathcal M=\prod_{n=N-1}^{0}M_n,\qquad
\sigma_F=\frac1{T_j}\log\max_\ell|\mu_\ell(\mathcal M)|.
$$

D14 has exactly 160 ticks per joint period. Cruise at $a=0.5$ m has four ticks; at $a=2$ m it has one. The D14 calculation uses the existing local boxcar controller and one baseband mechanical harmonic to isolate temporal joint pumping from the separate, unresolved spatial-alias failure. The Cruise calculation uses the existing nine-state single-stream `advance` law, including rail and ballast. The gains are not retuned with the phase of a passing joint.

### 5.4 Floquet results and limits

For D14, the table gives $\max_k\sigma_F$ in s⁻¹ over 65 baseband wavenumbers $10^{-3}\leq k\leq\pi/0.05$. Every maximum occurs at $k=62.831853$ m⁻¹. The largest multiplier modulus is recovered as $\max|\mu|=\exp(\sigma_FT_j)$.

| $\gamma_h$ | $\epsilon_j$ | $a=0.05$ m | $a=0.10$ m |
|---:|---:|---:|---:|
| 0.0 | 0.00 | −647.469035408 | −647.469035408 |
| 0.0 | 0.50 | −649.686755110 | −649.673101283 |
| 0.0 | 0.95 | −655.477965639 | −655.428638953 |
| 0.5 | 0.00 | −692.336783796 | −692.336783796 |
| 0.5 | 0.50 | −694.871023953 | −694.855421007 |
| 0.5 | 0.95 | −701.489389213 | −701.433013480 |
| 2.0 | 0.00 | −749.825004522 | −749.825004522 |
| 2.0 | 0.50 | −752.704382008 | −752.686653961 |
| 2.0 | 0.95 | −760.224316765 | −760.160260073 |

No unit-circle crossing occurs for either aperture over $0\leq\epsilon_j\leq0.95$ and $0\leq\gamma_h\leq2$. Thus the **tested lower bound** on the parametric-pumping margin is $\epsilon_j>0.95$, not a claim that the true threshold has been located above that value. Increasing $\gamma_h$ makes the dominant baseband pole more damped in this model; this low-$k$ result does not remove the separate hinge stopband.

For Cruise, the following conditional maxima use $\epsilon_j=0.95$ and $k\in\{0.1,0.5,1.0,1.5\}$ m⁻¹:

| Aperture | $\gamma_h=0$ | $\gamma_h=0.5$ | $\gamma_h=2$ |
|---|---:|---:|---:|
| 0.5 m | −0.700108076/s | −0.700108076/s | −0.700108076/s |
| 2.0 m | −0.701158389/s | −0.701158389/s | −0.701158389/s |

The dominant slow pole is insensitive to bending on this subset at the printed precision. For $a=2$ m, $\chi(2)=0$, and the code verifies that the complete multiplier set is unchanged between $\epsilon_j=0$ and $0.95$ at the same $k,\gamma_h$.

For Cruise, $\epsilon_j=0,\gamma_h=0,a=0.5$ m already gives $\sigma_F=+1.119147546$/s at $k=0.001$ m⁻¹. Joint stability cannot repair or be inferred independently of that background long-wave instability. Positive margins quoted on $k\in\{0.1,0.5,1.0,1.5\}$ m⁻¹ are conditional on that subset only.

The exact multiplier products apply to the stated Mathieu/low-$k$ hinge model. They are not a finite-element qualification of sleeve contact, friction, cocking, impact, higher gap harmonics, or the full frequency-dependent jointed Timoshenko PDE. Those require additional source geometry and constitutive data.

## 6. Verification meaning and remaining work

The script uses hard assertions for the ring Fourier equilibrium, the $36/5$ frequency identity, sensor reconstruction, Timoshenko determinant/speed limit, exact aperture zeros, neutral-mode radii, hinge determinant and stopband, and every reported monodromy stability or instability sign. It exits zero when those statements reproduce. One assertion intentionally records the still-positive alias result; a future controller that actually solves the revised coupled-mode problem must replace it rather than weaken the test.

The immediate open engineering tasks are therefore:

1. Add independent damping or actuation for exactly invisible modes, or revise strict stability to input–output stability of the observable subsystem with a Lyapunov/non-expansion certificate for neutral internal modes.
2. Find a genuinely stabilizing lossless multi-harmonic controller and certify all coupled modes with a discrete Lyapunov inequality; the aperture alone is insufficient.
3. Close Cruise's pre-existing long-wave pole before assigning it a global joint-pumping margin.
4. Replace the low-$k$ hinge reduction with a frequency-dependent jointed-shell/beam model when approaching the computed spatial stopband, and measure the actual joint gap waveform and sleeve rotational stiffness.
