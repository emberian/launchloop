> **Provenance:** Derived blind from fundamental physical constants and intrinsic material properties (without access to Wave-1 `docs/` or 1985 parts lists) by **GPT-6.2 Astra** (`codex`, Wave 2 Passes 1 & 2), critically reviewed, verified, and integrated by **Gemini 4 Carbon**.

# Suspension and actuation of momentum-supported structures

## Pressure, clearance, and the cost of maintaining a moving field boundary

A stream with line density $m_r$ and speed $v_r$ transports axial momentum at $m_r v_r^2$. A guide turns that flux. The design problem is to supply the transverse force, keep the stream inside the guide, and reject the heat where the losses occur. Those three conditions lead to different choices of material.

For a $3\ {\rm kg/m}$, $14\ {\rm km/s}$ stream and a 50 mm effective pole width, the 14 km and 6 km turns require **1.453 T and 2.219 T**. The first lies within the induction range of silicon steel. The second favors FeCo or an air-core field at this width. A persistent bias circuit can reduce the divergent gap stiffness of an attractive guide by two orders of magnitude at 1% leakage. A field-excluding rotor or opposed-current pair can give restoring stiffness outright. A 50 mm clearance buys **1.75 ms** of unsupported travel at the tighter turn. Normal-metal induction also gives restoring stiffness, but the rotor must dissipate heat throughout the turn. Even an ideal, full-width, all-aluminium reference rotor at room temperature dissipates at least **3.73 GW per semicircle** in the one-sided planar sheet model. Opposed null-flux circuits can beat this figure. At a specified field, a separate Lorentz-force bound still excludes the 500 K reference radiator at both turnaround loads for Al or Cu and fields up to 10 T rms.

For a superconducting screening rotor, the maximum specific force $\max_B(BJ_e/\rho_{\rm sc})$ bounds centripetal acceleration. With an equal moving return, the illustrative critical surface gives minimum radii of **1.36 km at 20 K** and **2.62 km at 40 K** when width per unit mass can be chosen freely. The stationary persistent winding with a warm iron rotor avoids this moving-winding mass requirement and can reject far more heat, at the cost of an attractive gap and a lower usable induction.

For a planetary ring the local gravity subtraction matters more than the choice of pole material. A 3 kg/m stream delivers **9–62 N/m** at the specified endpoint radii and speeds. Supporting 50 kN/m requires a different stream mass, speed, or load path. The slow transverse modes of the stream and sheath must be designed together. Neither a strong pole nor a locally restoring suspension establishes stability of the whole ring.

### Scope and numerical conventions

All forces, field inventories, heat flows, and masses referring to a guide are per unit arc length unless a total, area density, or discrete payload is specified. $g$ denotes a **gap**. $g_P$ denotes local gravitational acceleration. $w$ is total effective active width per metre of path. For the numerical pressure limits $w=0.050$ m and the pressure utilization is one. Material constants below and explicit constitutive examples suffice for the calculations. Leakage, critical current of a fabricated winding, cyclic breakdown, and attainable heat flux require geometry or material state as additional inputs. The companion module [`src/design_space.py`](../src/design_space.py) evaluates the equations in SI. Running `python3 src/design_space.py` prints the numerical tables and evaluates limiting identities.

## 1. Physical and material inputs

“Exact” in the input tables means the exact value **used in the calculation**. Material properties are representative values unless a range or an explicit constitutive scenario is given.

The module uses $\hbar=h/(2\pi),\ \varepsilon_0=1/(\mu_0c^2)$, and $\sigma_{\rm SB}=2\pi^5 k_B^4/(15h^3c^2)$. The SI defining constants here are $c,h,k_B,e$.

| Quantity | SI value in module |
| --- | --- |
| c (m/s) | 299792458 |
| h (J s) | 6.62607015e-34 |
| ℏ (J s) | 1.0545718176461565e-34 |
| k_B (J/K) | 1.380649e-23 |
| e (C) | 1.602176634e-19 |
| μ₀ (H/m) | 1.25663706127e-06 |
| ε₀ (F/m) | 8.854187818789433e-12 |
| σ_SB (W m⁻² K⁻⁴) | 5.6703744191844314e-08 |
| u (kg) | 1.66053906892e-27 |
| m_e (kg) | 9.1093837139e-31 |
| GM (m³/s²) | 398600441800000.0 |

| Material or property | Numerical input or defining relation |
| --- | --- |
| Fe–3%Si, Fe–49Co–2V, nanocrystalline FeSiBNbCu | Saturation inductions 2.00, 2.35–2.40, 1.25 T. Representative Curie temperatures 1015 K for the Si steel and 1200 K for the Co alloy. |
| Al and Cu | $(\rho,\rho_{e,293.15},\Theta_{\rm tr})=(2700,2.82\,10^{-8},395)$ and $(8960,1.72\,10^{-8},315)$ in kg/m³, Ω m, K. Both conductivity scenarios use residual resistivity ratio 100. |
| Low-temperature superconductors | NbTi at 4.2 K, $B_{c2}\simeq10$–11 T. Nb₃Sn at 4.2 K, 16 T upper **operating-field scenario**. At $B_{c2}$ the bulk superconducting state disappears. Usable current requires a margin below it. |
| REBCO | Nominal $T_c=92$ K. The 20–77 K critical-surface scenario, strain condition, and whole-tape area convention are specified in §6. |
| BOPP | $\varepsilon_r=2.2,\ \rho=900\ {\rm kg/m^3}$. Cyclic comparison stresses 250–400 MV/m. Short-test intrinsic breakdown comparison 650–750 MV/m. Numerically 1 MV/m = 1 V/µm. |
| Antiferroelectric PLZT example | $\rho=7800\ {\rm kg/m^3},\ \varepsilon_b=400,\ \Delta P=0.25\ {\rm C/m^2}$. The illustrative discharge transition spans 20–30 MV/m, with a top field of 50 MV/m. |
| Mechanical material, density / tensile limit / axial modulus | Maraging steel 8000 / 2.0 / 190, UD carbon/epoxy 1600 / 2.4 / 150, PBO high-modulus fiber 1560 / 5.8 / 270, aramid 49 fiber 1440 / 3.6 / 112. Units kg/m³ / GPa / GPa. Steel uses yield, composites and fibers use longitudinal ultimate strength. |

The permeability value uses the rounded 2022 adjustment. Property ranges in the problem are carried as ranges. Numerical illustrations of pinning, minor loops, and polarization use stated inputs so that a measured material curve can replace each example. [NIST vacuum permeability](https://physics.nist.gov/cgi-bin/cuu/Value?mu0)

**Normal conductivity.** A phonon-scattering model permits continuous temperature sweeps without extrapolating a room-temperature linear coefficient through 77 K. Define $G(T)=(T/\Theta_{\rm tr})^5\int_0^{\Theta_{\rm tr}/T} x^5 e^{-x}(1-e^{-x})^{-2}\,dx$. Matthiessen addition gives

$$
 \rho_e(T)=\rho_{e,293.15}
 \left[\frac{1}{\mathrm{RRR}}+
 (1-\mathrm{RRR}^{-1})\frac{G(T)}{G(293.15\,{\rm K})}\right],\qquad
 \sigma(T)=1/\rho_e(T).
$$

The high-temperature integral gives a term linear in $T$, the low-temperature phonon term scales as $T^5$, and the residual term limits the low-temperature conductivity. Purity, strain, alloying, and magnetoresistance can change the result substantially. The table gives model conductivities in **MS/m**, at zero applied magnetic field.

| Metal | 77 K | 150 K | 293.15 K | 400 K | 500 K |
| --- | --- | --- | --- | --- | --- |
| Al | 362 | 88.73 | 35.46 | 24.91 | 19.58 |
| Cu | 434.7 | 133.1 | 58.14 | 41.5 | 32.85 |

**Mechanical scales.** Axial stress waves in a slender bar obey $\rho u_{tt}=E u_{zz}$, hence $c_e=\sqrt{E/\rho}$. A free thin hoop has $\sigma_\theta=\rho v_{\rm rim}^2$. Its ideal stored kinetic energy per mass is at most $\sigma_{\rm lim}/(2\rho)$. A uniformly stressed linear elastic element stores $\sigma_{\rm lim}^2/(2E\rho)$. These are constituent or axial laminate ceilings. Creep, matrix shear, transverse loading, terminations, cyclic life, and containment reduce usable values. A continuous free tensile hoop made from any listed material cannot supply its own curvature at 14 km/s. Distributed magnetic guidance supplies the missing force. Axial stress-wave speed and allowed free-hoop speed measure different things.

| Axial material | Strength/density (MJ/kg) | Wave speed (km/s) | Ideal hoop (kJ/kg) | Elastic (kJ/kg) |
| --- | --- | --- | --- | --- |
| Maraging steel | 0.25 | 4.873 | 125 | 1.316 |
| UD carbon/epoxy | 1.5 | 9.682 | 750 | 12 |
| PBO HM fiber | 3.718 | 13.16 | 1859 | 39.93 |
| Aramid 49 fiber | 2.5 | 8.819 | 1250 | 40.18 |

## 2. A common force and stability convention

A flux $m_r v_r$ of mass changes direction by $ds/R_D$ on an arc $ds$. The resulting local force magnitude and the stream's kinetic inventory and flux are

$$
 f_0=m_r v_r^2/R_D,\qquad u_k=\tfrac12m_rv_r^2,\qquad
 {\cal P}_k=\tfrac12m_rv_r^3 .
$$

The reference values are 42 and 98 kN/m, 294 MJ/m, and 4.116 TW. Forces around a semicircle have different directions. Their vector resultant is $2m_rv_r^2$, while a scalar heat load proportional to local force integrates with $\pi R_D f_0$.

In vacuum the magnetic Maxwell stress is $T_{ij}=(B_iB_j-\delta_{ij}B^2/2)/\mu_0$. Its normal traction on a plane is $(B_n^2-B_t^2)/(2\mu_0)$. A nearly normal field at a soft magnetic pole, or a tangential field on one side of a screening surface, produces a pressure magnitude $P=B^2/(2\mu_0)$. Integrate the **difference** of tractions across the body. For the one-loaded-face comparison, let $\eta_P$ capture filling, projection, fringing, and imperfect response, and let $B_{\rm use}$ be the supported field at the active face. Then

$$
 f_{\rm max}=w\eta_P P(B_{\rm use}),\quad
 R_{\rm min}=\frac{2\mu_0m_rv_r^2}{w\eta_P B_{\rm use}^2},\quad
 B_{\rm req}=\sqrt{\frac{2\mu_0m_r v_r^2}{w\eta_P R_D}}.
$$

All radii below scale as $(m_r/3)(v_r/14000)^2(0.050/w)/\eta_P$ in SI. This also covers 10–15 km/s. For unequal core and gap areas, the core saturates at $B_{\rm core}\simeq B_g A_g/A_{\rm core}$. Equal areas and a high-permeability return give the iron pressure comparison. An overdriven saturated pole can still carry vacuum field at a steep ampere-turn cost. The table gives the end of efficient iron concentration, and the ideal field-pressure envelope for air-core branches.

| Field case | T | Pressure (MPa) | Minimum radius (km) |
| --- | --- | --- | --- |
| Fe–3Si | 2 | 1.592 | 7.389 |
| Fe–49Co–2V | 2.35 | 2.197 | 5.352 |
| FeSiBNbCu | 1.25 | 0.6217 | 18.92 |
| FeCo upper | 2.4 | 2.292 | 5.131 |
| Air core | 5 | 9.947 | 1.182 |
| Air core | 10 | 39.79 | 0.2956 |
| Air core | 16 | 101.9 | 0.1155 |

Let $Q$ be **signed force in the direction of increasing gap**, $f=|Q|$, $K_g=\partial Q/\partial g$, and $\alpha_{\rm gap}=g_0 K_g/f_0$. Linearizing against a constant opposing load with a rigid stator gives $m_r\ddot x=K_gx$. A positive $K_g$ gives a divergent mode $\sigma=\sqrt{K_g/m_r}$. A negative $K_g$ gives an undamped oscillation of frequency $\Omega=\sqrt{-K_g/m_r}$ in a conservative one-coordinate model. If both guide and rotor move, the local relative inertia can become $m_rm_s/(m_r+m_s)$. Distributed motion requires §8. Each formula below gives an equilibrium **family**. A load specifies a gap only once current, linkage, field profile, or source dimension has been chosen.

The following table uses a 1 mm attractive gap, leakage ratio 0.01, a 30 mm Al EDS gap with a 1 m traveling spatial period, a 50 mm exclusion gap with 100 mm transverse flux-decay length, and a 50 mm opposed-current separation. Guiding clearance is set equal to gap solely for the dead-section column. Branch 5 uses the line-pair separation as the available clearance in this ideal comparison. A finite cable radius reduces it. The gap-growth column gives the unstable radial exponent for the conservative branches and the computed mechanical sideband pole for the finite plate (§5). The latter has a small **positive** real part. No column represents a maximum over unspecified lateral, structural, or distributed modes.

| R (km) | Branch | Gap (mm) | Signed slope (MN/m²) | Static rate magnitude (s⁻¹) | Gap growth (s⁻¹) | f₀g₀ (J/m) | Dead length (m) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 14 | 1 · Fe, current | 1 | 84 | 5292 | 5292 | 42 | 5.292 |
| 14 | 2 · Fe, linkage | 1 | 0.8317 | 526.5 | 526.5 | 42 | 5.292 |
| 14 | 3 · EDS, 1 m period | 30 | -0.5278 | 419.4 | 0.001136 | 1260 | 28.98 |
| 14 | 4 · Exclusion | 50 | -0.84 | 529.2 | 0 | 2100 | 37.42 |
| 14 | 5 · Opposed currents | 50 | -0.84 | 529.2 | 0 | 2100 | 37.42 |
| 6 | 1 · Fe, current | 1 | 196 | 8083 | 8083 | 98 | 3.464 |
| 6 | 2 · Fe, linkage | 1 | 1.941 | 804.3 | 804.3 | 98 | 3.464 |
| 6 | 3 · EDS, 1 m period | 30 | -1.232 | 640.7 | 0.00265 | 2940 | 18.97 |
| 6 | 4 · Exclusion | 50 | -1.96 | 808.3 | 0 | 4900 | 24.49 |
| 6 | 5 · Opposed currents | 50 | -1.96 | 808.3 | 0 | 4900 | 24.49 |

In a uniform gap the field inventory is exactly $U_g=w g B^2/(2\mu_0)=f_0g$. For a sinusoidal EDS field, screening winding, or current pair this product measures work against the equilibrium load over a clearance, in J/m. Actual stored energy requires $\int B^2/(2\mu_0)\,dA$ over the cross-section and can be much larger. A controller supplies the *change* in field energy, resistive losses, and mechanical work over the pulse.

### Loss of an entire section

A stream leaving a circular turn tangentially with zero initial radial velocity travels to radius $\sqrt{R_D^2+v_r^2t^2}$. Loss of all bending force gives

$$
 t_{\rm cross}=\frac{\sqrt{2R_D h+h^2}}{v_r},\qquad
 L_{\rm dead}=v_rt_{\rm cross}\simeq\sqrt{2R_Dh}.
$$

Here $h$ is usable **outward** clearance after subtracting the envelope of the stream, alignment error and the clearance needed to recapture it. The corresponding guide arc is $R_D\arctan(L_{\rm dead}/R_D)$. The table gives tangent travel. An initial outward velocity $u$ gives the short-time condition $h\simeq ut+\tfrac12(v_r^2/R_D)t^2$. Re-entry has an angle error of order $L_{\rm dead}/R_D$ even if there is no contact. In a central gravitational field the local ballistic acceleration becomes $v_r^2/R_c-g_P$ before any remaining axial stress is included.

| R (km) | Clearance (mm) | Time (ms) | Stream travel (m) |
| --- | --- | --- | --- |
| 14 | 1 | 0.378 | 5.292 |
| 14 | 5 | 0.8452 | 11.83 |
| 14 | 30 | 2.07 | 28.98 |
| 14 | 50 | 2.673 | 37.42 |
| 14 | 100 | 3.78 | 52.92 |
| 6 | 1 | 0.2474 | 3.464 |
| 6 | 5 | 0.5533 | 7.746 |
| 6 | 30 | 1.355 | 18.97 |
| 6 | 50 | 1.75 | 24.49 |
| 6 | 100 | 2.474 | 34.64 |

A 1 mm clearance on the 6 km turn already gives 3.46 m. Sub-metre travel requires $h<83.3$ µm there. The 50 mm result of 24.49 m is a factor of $\sqrt{50}$ longer. An instability e-fold time measures exponential amplification; ballistic clearance measures accumulated displacement after the field has vanished. Persistent excitation can survive a power interruption for seconds or longer while the **field remains present**.

## 3. Attractive iron at fixed current

Ampère's law around a one-gap high-permeability circuit gives $B_g\simeq\mu_0 NI/g$, before saturation. For area $A$, $L_g=\mu_0N^2 A/g$. An element of length $s_e$ has $A=w s_e$. In the following coenergy formulas, use that element's inductance and divide its force or energy by $s_e$ to obtain the line quantities. At prescribed current,

$$
 W^*=\tfrac12 LI^2,\qquad Q=\frac{1}{s_e}\left.\partial_g W^*\right|_I
 =-\frac{\mu_0N^2 A I^2}{2g^2s_e}\quad\text{(line force after division by $s_e$).}
$$

Thus $f=f_0(g_0/g)^2$, $df/dg=-2f/g$, $K_g=+2f/g$, and $\alpha_{\rm gap}=+2$. With ampere-turns specified, $g_0=NI\sqrt{\mu_0 w/(2f_0)}$. A 1 mm gap at 42 kN/m needs 1156 A-turn across the gap. A 5 mm gap multiplies gap ampere-turns and gap energy by five and divides the unstable rate by $\sqrt5$. Finite iron permeability adds reluctance $\int dl/(\mu A)$. Saturation alters incremental stiffness and current gain before the ideal force ceiling is reached. Curie heating destroys the permeability advantage. Closing-gap pull-in, amplifier saturation, local pole heating, and lateral escape are additional limits.

A static, azimuthally invariant field costs zero ideal electromagnetic **drag** on a homogeneous magnetized stream in steady translation. Motion through field ends, seams, pole slots, or a changing material-frame field orientation traces hysteresis loops. For a sinusoidal ripple of peak induction $b$ at $f_a=v_r/a$, laminations of thickness $t_l$ have $E(z)=-z\dot B$ away from edges. Averaging $E^2/\rho_e$ over thickness and time and adding the minor-loop area gives

$$
 P'_{\rm Fe}=V'_{\rm Fe}
 \left[f_a\oint H\,dB+\frac{\pi^2t_l^2f_a^2 b^2}{6\rho_e}\right].
$$

Use the positive dissipated loop area. The thin-lamination result needs $t_l\ll\sqrt{2\rho_e/(\mu_{\rm inc}2\pi f_a)}$ and the appropriate field orientation. For $a=0.1$ m, $b=1$ mT, $t_l=10$ µm, $\rho_e=4.7\,10^{-7}$ Ω m, $\mu_{\rm inc}=100\mu_0$, $V'_{\rm Fe}=4\,10^{-4}\ {\rm m^3/m}$, and an assumed minor-loop area 0.01 J/m³/cycle, the skin depth is 92 µm and the loss is 0.563 W/m. The example describes a small imposed ripple. Alternating a pole through its full working induction needs the measured large loop and its dynamic loss. Pitch alone specifies only frequency.

### Bandwidth and force authority

For a commanded trim $\delta Q=-k_p x-k_d\dot x$, the characteristic polynomial is $m_rs^2+k_ds+(k_p-K_g)$. Stabilizing an attractive pole requires $k_p>K_g$ and positive damping in this zero-delay model. Choosing closed-loop poles with natural frequency $\omega_n$ and damping $\zeta$ requires $k_p=K_g+m_r\omega_n^2,\ k_d=2\zeta m_r\omega_n$. The actuator must supply the force, voltage and current slew within the permitted error. A transport delay $\tau$ costs $\omega\tau$ radians at crossover. The table illustrates a crossover target of $3\sigma$ and a $\pi/4$ delay-phase allocation. These are design assumptions. A compulsory bandwidth factor cannot be derived without the disturbance, delay, authority, and error specifications.

| R (km) | Attractive law | 3σ (rad/s) | 3σ/(2π) (Hz) | Delay for π/4 at crossover (µs) |
| --- | --- | --- | --- | --- |
| 14 | Fixed I | 1.587e+04 | 2527 | 49.48 |
| 14 | Persistent, ℓ=0.01 | 1580 | 251.4 | 497.2 |
| 6 | Fixed I | 2.425e+04 | 3859 | 32.39 |
| 6 | Persistent, ℓ=0.01 | 2413 | 384 | 325.5 |

For the restoring conservative cases, this radial pole needs **zero active bandwidth for ideal local boundedness**. Damping, centering, disturbance rejection and capture still have finite requirements. A lightly anti-damped EDS oscillation requires damping with the correct phase at its oscillation frequency, even when the amplitude takes many seconds to grow.

## 4. Attractive iron with a persistent bias winding

This form of pinning fixes **circuit flux linkage**. It can use an ordinary soft iron pole. Vortex pinning inside a type-II superconductor is a separate material phenomenon.

Write $x=g/g_0,\ L_\ell=\ell L_{g0}$, and $L=L_{g0}(\ell+1/x)$. From $W^*=\tfrac12 LI^2$, $\lambda=LI$ and the instantaneous force remains $I^2L'/2$. A shorted, perfectly conducting winding has $d\lambda/dt=0$. Therefore

$$
 \frac{I}{I_0}=\frac{1+\ell}{\ell+1/x}
 =\frac{x(1+\ell)}{1+\ell x},\qquad
 \boxed{\frac{f(g)}{f_0}=\left(\frac{1+\ell}{1+\ell x}\right)^2}.
$$

Only the gap-dependent inductance contributes to the force derivative at fixed current. Substituting the persistent current **after** taking that partial derivative gives the same result as $Q=-\partial_g[\lambda^2/(2L)]|_\lambda$. Differentiating coenergy along the constrained path as if current were independently prescribed gives an erroneous sign or slope.

$$
 f'(g_0)=-\frac{2f_0}{g_0}\frac{\ell}{1+\ell},\quad
 K_g=+\frac{2f_0}{g_0}\frac{\ell}{1+\ell},\quad
 U_{\rm bias}(g_0)=(1+\ell)f_0g_0 .
$$

Large leakage recovers the fixed-current law, and zero leakage gives constant force for every $g$ within the linear model. Under its matching load the latter gap is neutral. Displacement or a velocity error can persist. For finite leakage and fixed linkage, $g/g_0=[(1+\ell)\sqrt{f_0/f}-1]/\ell$ where a physical positive-gap root exists. A persistent loop with $\ell=0$ needs a trim, geometry or another force to select a gap.

**Can a passive flux-conserving pole restore?** Let the total reluctance be $\mathcal R(g)$, so $U=\Phi^2\mathcal R/2$. At conserved flux, $Q=-\Phi^2\mathcal R'/2$, $K_g=-\Phi^2\mathcal R''/2$. A uniform gap has affine reluctance. A convex reluctance gives restoring stiffness about a load-balanced point. One realizable kinematic model puts a normal gap of fixed area in series with an auxiliary sliding overlap of fixed separation $b$ and area $A_o-a(g-g_0)>0$. Its reluctance contains $g/(\mu_0 A)+ b/[\mu_0(A_o-a(g-g_0))]$, whose second derivative is positive. A shaped pole or coupled motion must produce the actual area change. An arbitrary drawing of a wider pole supplies no sign guarantee. This result concerns one constrained coordinate and a flux-conserving system. Rotations, the lateral Hessian and the support loads on the shaped parts still matter.

**How little leakage?** In a linear circuit, parallel nonworking permeances contribute approximately

$$
 \ell\simeq\sum_j\frac{A_{\ell j}}{A_g}\frac{g_0}{l_{\ell j}}
$$

for air leakage paths linking all the turns. Partial linkage requires squared turns weighting. An effective bypass area $0.1A_g$ across 20 mm with a 1 mm working gap gives $\ell=0.005$ in this idealization. This is a plausible geometric order, not a measured limit for a long guide. For a pole dimension $D$, edge fields commonly occupy an area of order perimeter times gap; their contribution depends on $g/D$, pole returns and winding windows. Fringing that varies with gap belongs in $L(g)$ and its derivatives. Finite core reluctance in **series** belongs in the main path. A buildable value needs a field solution or measured $L,L',L''$ over the stroke at bias. Narrow gaps, broad returns and nearby windings can make small leakage possible at the cost of clearance or area. No alloy fixes a minimum $\ell$.

**Residual resistance and the slow root.** With an open-circuit supply failure and a closed bias loop, $\dot\lambda=-R I$. At a fixed gap the linkage e-fold time is $L/R$, and force decays as $e^{-2Rt/L}$. To define stationary small-signal poles for $R>0$, first compensate $RI_0$ with a fixed voltage and hold that voltage fixed during perturbations. Equivalently, a short-time local expansion of an unpowered slowly decaying bias needs its changing operating point accounted for. For the stationary case, $(L_0s+R)\delta I=-I_0L'_0s\,\delta g$. Put $K_I=2f_0/g_0,\ L_0=L_\ell+L_{g0}$. Then

$$
 K_g(s)=K_I\,\frac{L_\ell s+R}{L_0s+R},\qquad
 s^2(L_0s+R)-(K_I/m_r)(L_\ell s+R)=0 .
$$

The electrical pole is at $-R/L_0$, and the force transfer has a zero at $-R/L_\ell$. The **coupled** cubic also has a slow *decaying* root near $-R/L_\ell$ when that rate is well below the separated mechanical pair $\pm\sqrt{K_I L_\ell/(m_rL_0)}$. At $\ell=0$ the expansion is singular. For small $R$ the growing root scales as $[K_I R/(m_rL_0)]^{1/3}$. At very low perturbation frequency the biased circuit recovers fixed-current stiffness. Superconductor creep usually has nonlinear $E(J,B,T)$. Its small-signal resistance is differential, while joints can add nearly ohmic resistance. Neither maps to a universal $R/L_\ell$ flux lifetime.

At 14 km radius, $g_0=1$ mm, $L_{g0}=1$ mH for the chosen element, the times separate as follows.

| Leakage | Lossless growth (s⁻¹) | With 1 µΩ (s⁻¹) | Fixed-gap L/R (s) |
| --- | --- | --- | --- |
| 0 | 0 | 30.37 | 1000 |
| 0.0001 | 52.91 | 57.34 | 1000 |
| 0.01 | 526.5 | 526.6 | 1010 |
| 1 | 3742 | 3742 | 2000 |

With $L/R=1000$ s and the gap held fixed, the force takes 5.03 s to fall by 1%. With the rotor free, a residual force mismatch can use up clearance much earlier. A maintained field can outlast an electronics interruption, subject to current margin, recentering and trim power. A disconnected or quenched field section still has the dead lengths in §2. A persistent bias does little to a material-frame field ripple imposed by an unrelated seam unless the electromagnetic geometry also screens that ripple.


## 5. Normal-conductor EDS from a traveling spatial harmonic

Use a nonmagnetic slab of conductivity $\sigma$, thickness $d$, vacuum backing, and a source pattern periodic along motion with $k=2\pi/p$, $\omega=kv_r$. A Halbach arrangement or a coil array can supply that harmonic. Pitch $a$ gives $p=a$ when the field repeats once per pitch; a reversal on each pole can give $p=2a$. A discrete shorted track loop has its own $L/R$ and mutual coupling. The following exact solution concerns a **continuous sheet**, locally planar and wide enough that current can close transversely. Finite strips need edge and return-current analysis. It is especially optimistic to use an effectively infinite transverse sheet to estimate losses for very long periods on a 50 mm face.

In the conductor frame, write the transverse vector potential as $A_y(z)e^{ikx+i\omega t}$, with $z$ measured inward. With nonrelativistic speeds and negligible displacement current, $\nabla\times B=\mu_0J,\ J_y=-\sigma\partial_t A_y$, and $B=\nabla\times A$ give

$$
 A_y''=q^2 A_y,\quad q^2=k^2+i\mu_0\sigma\omega,\quad \Re q>0 .
$$

In a vacuum the equation has $q=k$. Continuity of $A_y,A'_y$ at both faces and a decaying field beyond the back face give the input logarithmic derivative

$$
 D=q\frac{k+q\tanh(qd)}{q+k\tanh(qd)},\qquad
 r=-A_{\rm refl}/A_{\rm inc}=\frac{D-k}{D+k}
 =\frac{(q^2-k^2)\tanh(qd)}{2kq+(q^2+k^2)\tanh(qd)} .
$$

The reflected field in phase with a perfect image supplies repulsion. The quadrature field produces longitudinal force. This follows directly by averaging $J_s B_x^*/2$ and $J_s B_z^*/2$ at the source, with $B_x=-\partial_z A_y,\ B_z=ik A_y$. Thus $F_{\rm lift}=F_{\rm image}\Re r,\ F_{\rm drag}=F_{\rm image}\Im r$ in magnitude and $P_{\rm drag}/F_{\rm lift}=v_r\Im r/\Re r$. For a fixed source $F_{\rm image}\propto e^{-2kg}$ since the incident and returning vacuum harmonics each traverse the gap. This Maxwell-force solution plays the role of the coenergy gradient for the dissipative branch. Equivalently a coil and a shorted secondary have mutual coenergy $M(g)I_s I_r$, with mean force $M'\langle I_s I_r\rangle$. Dissipation enters through the phase of $I_r$.

**Thin sheet.** For $kd\ll1,\ |q|d\ll1$, integrating Ampère's law yields an induced surface current $-i\omega \sigma d A_y$. Its self-potential in vacuum is $\mu_0 K_y/(2k)$. Consequently

$$
 r=\frac{i\omega\tau_m}{1+i\omega\tau_m},\quad
 \tau_m=\frac{\mu_0\sigma d}{2k},\quad
 \frac{F_{\rm lift}}{F_{\rm drag}}=\omega\tau_m=\frac{v_r}{v_c},\quad
 \frac{P_{\rm drag}}{F_{\rm lift}}=v_c=\frac{2}{\mu_0\sigma d}.
$$

At high $v_r/v_c$ the drag *force* fraction falls, but work lost per unit time per unit lift remains finite. At 293.15 K a 2.4 mm Al sheet gives $v_c=18.70$ m/s. This law applies in the long-period limit for that thickness. A 70 N/m lift would still dissipate 1.31 kW/m at that ratio.

**Thick conductor.** Define $\delta_{\rm skin}=\sqrt{2/(\mu_0\sigma\omega)}$. If $d\gg\delta_{\rm skin}$ and $k\delta_{\rm skin}\ll1$, $q\simeq(1+i)/\delta_{\rm skin}$, $Z_s=(1+i)R_s$, and $R_s=\sqrt{\omega\mu_0/(2\sigma)}$. In the half-space $r=(q-k)/(q+k)$. Since $(\Re q)^2-(\Im q)^2=k^2$, $\Im r/\Re r=k/\Im q$ exactly. Hence

$$
 \frac{P_{\rm drag}}{F_{\rm lift}}
 =\frac{\omega}{\Im q}\simeq\frac{2 R_s}{\mu_0}
 =\sqrt{\frac{2\omega}{\mu_0\sigma}}
 =v_r\frac{2\pi\delta_{\rm skin}}{p}.
$$

The same factor follows from the ratio of Joule flux $R_s|H_t|^2/2$ to average magnetic pressure $\mu_0|H_t|^2/4$ at strong screening. Replacing $d$ by a skin depth in the thin-sheet expression happens to give the same leading result here. It does not describe the crossover, finite backing, or arbitrary $k\delta_{\rm skin}$.

The following values use the **finite slab** at $d=2.4$ mm, $v_r=14$ km/s. “Image lift fraction” is relative to a perfect image at the same gap and incident amplitude. Each power column assumes the source strength is adjusted to deliver the full local load. A uniform scalar loss speed $u_d=P/F$ around a semicircle costs $\pi R_D f_0 u_d=\pi m_rv_r^2u_d$, independent of turn radius.

| Metal | p (m) | Skin depth (mm) | Image lift fraction | P/F (m/s) | 14 km (kW/m) | 6 km (kW/m) | Half-turn (GW) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Al | 0.1 | 0.2259 | 0.9858 | 198.7 | 8346 | 1.947e+04 | 367.1 |
| Al | 1 | 0.7143 | 0.9955 | 63.03 | 2647 | 6177 | 116.4 |
| Al | 10 | 2.259 | 0.999 | 20.73 | 870.6 | 2031 | 38.29 |
| Al | 100 | 7.143 | 0.9999 | 18.72 | 786.4 | 1835 | 34.59 |
| Cu | 0.1 | 0.1764 | 0.9889 | 155.2 | 6518 | 1.521e+04 | 286.7 |
| Cu | 1 | 0.5579 | 0.9965 | 49.07 | 2061 | 4809 | 90.65 |
| Cu | 10 | 1.764 | 0.9991 | 14.49 | 608.4 | 1420 | 26.76 |
| Cu | 100 | 5.579 | 0.9999 | 11.44 | 480.5 | 1121 | 21.14 |

The field inventory can also be evaluated for a single sinusoidal source current sheet of complex peak amplitude $K_s$ per transverse length. Its potential at the source is $\mu_0 K_s(1-r e^{-2kg})/(2k)$. The time-mean field energy per area is one quarter of the real part of the current times the conjugate potential, integrated over all currents. The Ohmic plate's contribution to this real part vanishes since its current is in quadrature with its local potential. The lift per area is $\mu_0 |K_s|^2 e^{-2kg}\Re r/4$. Dividing gives

$$
 U'_{\rm field}=\frac{f_0}{2k}\left(\frac{e^{2kg}}{\Re r}-1\right).
$$

For the 30 mm, 1 m period, 2.4 mm Al case at 42 kN/m this is 1552 J/m. In the perfect-image, small-$kg$ limit it approaches $f_0g$. If this source can produce a perfect-image pressure equivalent to 2 T at the operating gap, the finite conductor gives $R_{\min}=7.42$ km at that period and thickness.

**A sharp bound and what sets it.** For a general harmonic current density $j(z)$ in the plate, $P/A=\int|j|^2 dz/(2\sigma)$. In free space the self-vector-potential kernel is $\mu_0e^{-k|z-z'|}/(2k)$. Since $\Re[j^* A_{\rm total}]=0$ for this transverse Ohmic current, the in-phase incident coupling equals minus the self coupling. Multiplying by $k/2$ to obtain the time-averaged normal force per area gives

$$
 F/A=\frac{\mu_0}{4}\iint j^*(z)e^{-k|z-z'|}j(z')\,dz\,dz'
 \ \le\ \frac{\mu_0}{4}\left(\int|j|\,dz\right)^2
 \ \le\ \frac{\mu_0d}{4}\int|j|^2dz .
$$

It follows that **$P/F\ge2/(\mu_0\sigma d)$** in this one-sided sheet geometry. At fixed $d$, $p\to\infty$ at nonzero $v_r$ approaches uniform through-thickness current and reaches this infimum as a limit. The equality requires a spatial harmonic at every finite $p$; an exactly invariant field supplies no sustained eddy lift. Without a thickness or mass constraint, a sequence with $p\to\infty,\ d/\delta_{\rm skin}\gg1$ can drive the ideal loss speed toward zero. There is no positive lower bound in kW/m or GW **from conductivity alone**. Long wavelengths also weaken the gap gradient, require longer field returns, and eventually violate the local planar approximation on a finite turn.

For a stream containing one full face of conductor, $\rho wd\le m_r$ couples the mass and pressure problems. Combining it with the bound gives $P/F\ge 2\rho w/(\mu_0\sigma m_r)$. Values below dedicate **the entire stream mass** to the active metal and use the conductivity model in §1. They are lower bounds in the stated geometry, not promises of a realizable minimum on the finite device. The backed-plate and differential-loop calculations below resolve how far this bound extends.

| Metal | K | Maximum d (mm) | P/F floor (m/s) | 14 km (kW/m) | 6 km (kW/m) | Half-turn (GW) |
| --- | --- | --- | --- | --- | --- | --- |
| Al | 77 | 22.22 | 0.1978 | 8.309 | 19.39 | 0.3654 |
| Cu | 77 | 6.696 | 0.5468 | 22.96 | 53.58 | 1.01 |
| Al | 293.15 | 22.22 | 2.02 | 84.83 | 197.9 | 3.731 |
| Cu | 293.15 | 6.696 | 4.088 | 171.7 | 400.6 | 7.551 |
| Al | 500 | 22.22 | 3.658 | 153.7 | 358.5 | 6.758 |
| Cu | 500 | 6.696 | 7.236 | 303.9 | 709.1 | 13.37 |

At 500 K a 0.10 m²/m radiator with effective emissivity 0.5 to a 300 K wall rejects 154 W/m. The several-hundred-kW/m warm-metal floors at the high loads reject this continuous, radiatively cooled rotor concept for those dimensions. Cooling increases conductivity while moving the cold heat load to a more expensive heat sink. A short duty cycle or a stationary heat sink can change a system decision. Specifying acceptable drag, cooling geometry, duty cycle and auxiliary mass is necessary to pronounce on **every** normal-conductor EDS design.

**Stiffness and dynamic lag.** At fixed speed, $g=g_{\rm ref}-(2k)^{-1}\ln(f/f_{\rm ref})$, $K_g=-2kf_0$, and $\alpha_{\rm gap}=-2kg_0$. The useful gap is a fraction of the evanescent decay length. Available source field imposes $R_{\min}=m_rv_r^2/[w P_{\rm image}(g)\Re r]$ with $P_{\rm image}$ the perfect-image pressure at that gap. A strictly smooth DC source, a homogeneous isolated normal rotor, and steady translation have zero surviving induced current after transients. Both lift and drag then vanish and their ratio is undefined.

The induction current also responds to the *changing* gap. Set $H(s)=r(k,s)$ by replacing $i\omega$ by $s$ in the diffusion solution, $h_0=\Re H(i\omega)$. A small gap modulation changes the incident amplitude by $-k\,\delta g$ and produces two sidebands. Averaging the force gives the normal-mode equation

$$
 m_rs^2+k f_0\left[1+
 \frac{H(s+i\omega)+H(s-i\omega)}{2h_0}\right]=0 .
$$

The first term inside the bracket is the instantaneous source-to-image distance factor. At $s=0$ the stiffness magnitude equals $2kf_0$. In the thin sheet put $\gamma=kv_c$. The sideband mean is $[s(s+\gamma)+\omega^2]/[(s+\gamma)^2+\omega^2]$. Its slope at zero is $\gamma(\gamma^2-\omega^2)/(\gamma^2+\omega^2)^2$. At high speed this can feed mechanical oscillations. The module solves the thin-sheet quartic and the finite-slab sideband equation near the radial mechanical mode. For 0.1 mm Al at 1 m pitch and 42 kN/m, the thin-sheet quartic has maximum growth $0.0160\ {\rm s^{-1}}$. For 2.4 mm Al the mechanical mode grows at $0.00114\ {\rm s^{-1}}$ in the same turn. Even before temperature changes, the stability and draw on stream power depend on different parts of the response. Lateral guidance, excitation at entry and exit, strong heating and loss of screening at low speed can dominate.

### Back iron, opposed stators and a shorted ladder

A second excitation can change the ratio of **linked flux to its transverse gradient**. This distinction determines which extensions of the one-sided proof preserve its prefactor. In this section fields and currents are peak phasors, $z$ is the opening direction away from a lower source, and lift means net time-averaged force on the specified moving body. All sources are stationary in the guide frame.

**One driven side and a passive magnetic return.** Start with a sheet thin compared with skin depth and $1/k$. Its conductance is $G=\sigma d$ and its free-space harmonic self-inductance is $L_0=\mu_0/(2k)$ in the relation $A_{\rm self}=L_0 K$. Put a lossless linear half-space of relative permeability $\mu_r\ge1$ a distance $h$ behind the sheet. Matching tangential $H$ and normal $B$ gives a current image with weight $\xi=[(\mu_r-1)/(\mu_r+1)]e^{-2kh}$. For primary incident potential $A_i$ evaluated at the sheet, the applied potential is $(1+\xi)A_i$, its derivative is $-k(1-\xi)A_i$, and the sheet sees self-inductance $L_0(1+\xi)$. Faraday and Ohm give

$$
 K=\frac{-i\omega(1+\xi)A_i}{G^{-1}+i\omega L_0(1+\xi)},\qquad
 P/A=\frac{|K|^2}{2G},\qquad \beta=\omega G L_0(1+\xi).
$$

If the **sheet alone moves**, its force also includes attraction to its own current image. The applied-field and self-image terms sum to

$$
 F_{\rm sheet}/A=\tfrac12\Re[K^*(-k)(1-\xi)A_i]
                  +\tfrac12 kL_0\xi |K|^2
                =\tfrac12 kL_0 |K|^2 .
$$

Thus $P/F_{\rm sheet}=2/(\mu_0 G)$ **exactly** in this model, even as $\mu_r\to\infty$ and $h\to0$. Using only the increased inductance would incorrectly predict a gain of up to two.

If the **sheet and backing move together**, the force must include the direct attraction of the yoke to the source. The potential returned to the incident side is $A_{\rm refl}=\xi A_i+L_0(1+\xi)K$. Maxwell stress on the entire assembly gives $F_{\rm pair}/A=-(k^2/\mu_0)\Re(A_i^*A_{\rm refl})$. Consequently

$$
 \frac{F_{\rm pair}}{F_{\rm sheet}}=1-\frac{\xi}{\beta^2},\qquad
 \frac{P}{F_{\rm pair}}=\frac{2}{\mu_0G}\frac{1}{1-\xi/\beta^2}
 \quad(\beta^2>\xi).
$$

This passive backing reduces the available **repulsion** or even reverses it at low speed. Using the attractive force deliberately leads back to the ferromagnetic branch. A massive moving yoke would also use up part of the metal mass allocation. The calculation grants it zero loss, linear permeability and unlimited saturation induction.

For the finite plate with co-moving yoke the vacuum continuation beyond the back face has logarithmic derivative $D_b=k(1-\xi)/(1+\xi)$. Propagating through the slab gives $D_f=q(D_b+q\tanh qd)/(q+D_b\tanh qd)$ and $r=(D_f-k)/(D_f+k)$. The backed column below uses $v_r\Im r/\Re r$ at $\xi=1$, the limiting case of a touching, perfectly permeable backing. It is almost indistinguishable from the unbacked value for the stated one-sided drive. The thin-sheet identities are exact; the finite-thickness numbers are for these parameters.

**Two driven sides.** Let $a_t,a_b$ be the upper and lower incident vector potentials at a zero-thickness sheet. The applied potential and its normal derivative are $S=a_t+a_b$ and $kD=k(a_t-a_b)$. For sources with real amplitude ratio, the sheet equation gives $\Re(K^*S)=-L_0|K|^2$. The net force per area is $\tfrac12\Re(K^* kD)$, hence

$$
 \frac{P}{|F_z|}=\frac{2}{\mu_0G}\left|\frac{S}{D}\right|.
$$

Equal, same-polarity sources give $D=0$ and zero lift despite heating. Equal, opposite sources at the center give $S=0$, hence zero net sheet current and zero lift. If two isolated working faces each obey the one-sided bound, adding their heat and taking their net force also preserves the bound. A common conductor linking **opposed fluxes** behaves differently. For symmetric opposed exciters and displacement $x$, $S\propto\sinh(kx)$ and $D\propto\cosh(kx)$. The magnitude of the loss ratio acquires the factor $|\tanh(kx)|$, which can be arbitrarily small in the sheet approximation. With source amplitudes held fixed the force vanishes linearly at the null and the heat quadratically. Delivering a prescribed nonzero force near the null requires the source field to grow as $|kx|^{-1/2}$.

**What a solid plate does at the null.** To keep skin currents on both faces, take $a_t,a_b$ at their respective faces of a finite slab. Its even and odd internal potentials are proportional to $\cosh(qz)$ and $\sinh(qz)$ about the midplane. Denote their values at the upper face by $E_a,O_a$. Vacuum matching gives

$$
 D_e=q\tanh(qd/2),\quad D_o=q\coth(qd/2),\qquad
 E_a=\frac{kS}{k+D_e},\quad O_a=\frac{kD}{k+D_o}.
$$

The top and bottom surface potentials are $E_a\pm O_a$. Differencing the two Maxwell tractions and integrating the Ohmic loss by parts gives

$$
 \frac{F_z}{A}=\frac{\Re[(k^2-D_e^*D_o)E_a^*O_a]}{\mu_0},\qquad
 \frac{P}{A}=\frac{\omega}{\mu_0}
   \big[\Im D_e\,|E_a|^2+\Im D_o\,|O_a|^2\big].
$$

The odd mode dissipates even at exact flux cancellation. For real opposed excitations set $u=|S/D|\le1$ and normalize $D=1$. Then $P/A=P_e u^2+P_o$, $|F_z|/A=C u$, and $u_{\rm best}=\min(1,\sqrt{P_o/P_e})$. This minimizes heat **at fixed delivered force** by permitting the field amplitude to change. The last column instead fixes the offset $x=50$ mm from the excitation null. An offset from a symmetry plane is independent of mechanical clearance.

| Period (m) | d/δ | Best imbalance | One side (m/s) | One side + yoke (m/s) | Best opposed (m/s) | Best half-turn (GW) | 50 mm off null (m/s) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0.1 | 98.38 | 1 | 198.7 | 198.7 | 198.7 | 367.1 | 198.7 |
| 1 | 31.11 | 1 | 62.83 | 62.83 | 62.83 | 116.1 | 112.8 |
| 10 | 9.838 | 1 | 19.87 | 19.87 | 19.87 | 36.7 | 316.7 |
| 100 | 3.111 | 1 | 6.307 | 6.307 | 6.307 | 11.65 | 1090 |
| 1000 | 0.9838 | 0.2735 | 2.182 | 2.182 | 1.111 | 2.052 | 483.5 |
| 1e+04 | 0.3111 | 0.02793 | 2.021 | 2.021 | 0.1128 | 0.2084 | 50.17 |

These are 293.15 K Al results with $d=m_r/(\rho w)=22.22$ mm. At a 1 m period the plate is 31 skin depths thick. Opposing the second stator offers no advantage over driving one side. At a 10 km period the mathematical optimum breaks the 3.73 GW floor by more than an order of magnitude. It requires $x=\operatorname{atanh}(u_{\rm best})/k\simeq44.5$ m for symmetric exciters. At a 50 mm offset the same solid plate costs **50.2 m/s** of loss per unit lift. In the long-period limit, expanding the two admittances gives $P_o/P_e\simeq(kd)^2[1+(v_r/v_c)^2]/12$. The best ratio can decrease as $k$, even for a finite plate, provided the fields and guide dimensions are free to scale. A 10 km harmonic and an effectively unbounded transverse sheet are severe extrapolations for a 50 mm working face on a 6–14 km turn. These cases distinguish a mathematical counterexample from a viable guide.

**A shorted ladder.** For a passive loop or a periodic ladder eigenmode with modal resistance $R_e$, inductance $L_e$, external peak linkage $\Phi(z)$ and real spatial amplitude profile, Faraday's law gives

$$
 I=\frac{-i\omega\Phi}{R_e+i\omega L_e},\quad
 P_e=\tfrac12 R_e|I|^2,\quad F_z=\tfrac12\Re[I^*\partial_z\Phi],
 \qquad
 \frac{P_e}{|F_z|}=\frac{R_e}{L_e}
       \left|\frac{\Phi}{\partial_z\Phi}\right|.
$$

On a one-sided exponential the flux length is $1/k$. Simply reducing $L_e$ at the same resistance **increases** the heat per delivered force. At fixed wire volume $V_c$, path length $l$ and $N$ series turns, $R_{\rm dc}=(Nl)^2/(\sigma V_c)$ for uniform wire area. Perfect mutual coupling gives $L_e\propto N^2$, so changing turn count alone buys no improvement. Modal inductance, return paths, proximity effects, core saturation and core losses matter. A high-inductance magnetic circuit can alter $R_e/L_e$, but the force at prescribed applied linkage and gradient must be checked with the same circuit equation. The force formula here assumes locally constant $L_e$. A moving core with position-dependent $L_e$ also exerts reluctance force.

A differential loop linking the opposed exciters has flux length $|\tanh(kx)|/k$. At fixed applied gradient, the heat at small $x$ scales as $F_z^2$, breaking the one-sided proportionality between heat and lift. As $x\to0$ the ideal loop has zero force. The following example uses a 0.10 m cell, a 1 m field period, and one 50 mm by 100 mm rectangular loop per cell. Each row assigns the whole 3 kg/m to the named metal at 293.15 K. The resistance is its optimistic uniform-current DC value. The modal inductance is a stated input, held fixed to isolate the metal comparison. At equal conducting mass and geometry the loss speed scales as mass density divided by conductivity, which favors Al over Cu here. The last column is the gradient the stator must supply **per loop** to deliver the same 42 kN/m in every row. Actual solid rungs also incur local eddies at zero *net* loop flux. Insulated strands can suppress them at a cost in packing, joints and AC resistance.

| Metal | Loop excitation | L (µH) | P/F (m/s) | Half-turn (GW) | Peak flux gradient at 42 kN/m (Wb/m) |
| --- | --- | --- | --- | --- | --- |
| Al | One side | 0.1 | 36.35 | 67.16 | 0.07265 |
| Cu | One side | 0.1 | 73.58 | 135.9 | 0.07265 |
| Al | One side | 0.05 | 72.71 | 134.3 | 0.05137 |
| Cu | One side | 0.05 | 147.2 | 271.9 | 0.05137 |
| Al | Opposed, 50 mm | 0.1 | 11.06 | 20.43 | 0.1317 |
| Cu | Opposed, 50 mm | 0.1 | 22.39 | 41.35 | 0.1317 |
| Al | Opposed, 1 mm | 0.1 | 0.2284 | 0.4219 | 0.9165 |
| Cu | Opposed, 1 mm | 0.1 | 0.4623 | 0.854 | 0.9165 |

**A bound that survives the change of topology.** Specify the maximum available transverse field through the moving normal conductor. For a unit length of guide write $F'=\int\langle(\mathbf J\times\mathbf B)_z\rangle\,dA$ and $P'=\int\langle J^2/\sigma\rangle\,dA$. Cauchy–Schwarz in space and time gives

$$
 |F'|^2\le P'\int\sigma\langle|\mathbf B\times\hat{\mathbf z}|^2\rangle\,dA,
 \qquad
 \boxed{P'\ge\frac{\rho\, |F'|^2}{\sigma m_c B_{\perp,\rm rms}^2}} .
$$

Here $m_c$ is conducting line mass and $B_{\perp,\rm rms}$ bounds the space-time RMS of the useful field component over its cross-section. For the net force on complete nonmagnetic loops the bare free-space self-force cancels, so one can use the external field, including reactions from the environment. Only force carried by the normal currents belongs in the numerator. The inequality allows optimal current orientation, phase and distribution. It applies to arbitrary two-sided excitation and interconnected loops. A large stator gradient helps only to the extent that the finite moving current path actually samples a sufficient field.

| 500 K rotor | Turn (km) | At 2 T rms (kW/m) | At 10 T rms (kW/m) | Minimum rms T for radiator |
| --- | --- | --- | --- | --- |
| Al | 14 | 20.27 | 0.8109 | 22.93 |
| Al | 6 | 110.4 | 4.415 | 53.5 |
| Cu | 14 | 40.1 | 1.604 | 32.25 |
| Cu | 6 | 218.3 | 8.733 | 75.25 |

The last table uses the metal conductivity **at 500 K**, all 3 kg/m as metal and the 154 W/m radiator at that same temperature. Its last column inverts the inequality. For example, even with **10 T rms** available throughout the moving Al, the 6 km turn has a lower bound of **4.42 kW/m**, nearly 29 times its heat rejection. The required 53.5 T rms at that load is a necessary condition before AC resistance, wiring mass or cooling margin. Thus passive back iron or a simple second face does not rescue the reference rotor. A genuine null-flux ladder changes the scaling and invalidates a topology-independent 3.73 GW claim. With the reference mass, radiator and a stated 2–10 T rms field budget, the more general inequality still rules out continuous radiatively cooled **500 K** Al or Cu current lift at either high load. At the 6 km turn, even giving the radiator its 800 K capacity of 1.14 kW/m leaves it below the 10 T lower bounds for both metals, provided their conductivity above 500 K stays at or below its 500 K value. Different field budgets, stationary conductors or pulsed heat storage require their own balance.

## 6. Field exclusion with a persistent rotor and smooth DC guide

A closed superconducting rotor loop with linkage $\lambda_r=L_rI_r+\Phi_e(g)$ in a prescribed stator field has $I_r=(\lambda_r-\Phi_e)/L_r$. With $L_r$ constant, eliminating the stator source work leaves the effective potential $U_{\rm eff}=(\lambda_r-\Phi_e)^2/(2L_r)$. The signed force is $Q=(\lambda_r-\Phi_e)\Phi_e'/L_r$. A rotor prepared at zero linkage screens an approaching field. For a local transverse harmonic $\Phi_e=\Phi_b e^{-g/b}$,

$$
 Q=\frac{\Phi_e^2}{L_r b}>0,\quad K_g=-2f_0/b,\quad
 \alpha_{\rm gap}=-2g_0/b,\quad
 g=g_{\rm ref}-\tfrac12 b\ln(f/f_{\rm ref}).
$$

The reduced potential at the operating point is $f_0 b/2$. This example uses a **transverse** field scale $b$. A cross-sectional magnetostatic harmonic can be invariant along the orbit and evanescent across the gap. A perfectly uniform field over all transverse space gives no force on a small closed loop, and infinite opposed uniform sheets can give pressure with zero gradient. Field exclusion by itself fixes neither a gap nor a stiffness. Trapped flux, winding polarity and the transverse field shape determine the sign.

A 30–100 mm working gap is available if a sufficiently large field profile and current sheet can carry the pressure there. A 10 T vacuum field gives 39.79 MPa and a 296 m ideal minimum turn at $w=0.05$ m. A one-gap iron-free ampere-turn scale $Bg/\mu_0$ is already $3.98\,10^5$ A-turn at 10 T across 50 mm; the complete air-core return needs a field solution. A large transverse field can act directly on a closed persistent winding. Homogeneous equilibrium Meissner exclusion at 10 T is not a credible model of a bulk type-II material: above the lower critical field, flux penetrates as vortices. Macroscopic screening instead requires sustainable loop currents or a critical-state current distribution, the right trapped linkage, and an adequate margin to flux motion.

**Critical current, screen mass, and stress.** Ampère's boundary condition gives $K_{\rm sheet}\simeq B/\mu_0$ for one-sided exclusion. For engineering operating density $J_{\rm op}$ the active thickness is at least $K_{\rm sheet}/J_{\rm op}$. At a sample $J_{\rm op}=500\ {\rm A/mm^2}$ averaged over the current-carrying composite and effective density 8500 kg/m³, one active 50 mm face costs the following mass. The assumption of a field-independent $J_{\rm op}$ here is a *requirement on the winding*. Return paths, stabilizer beyond that included in $J_{\rm op}$, support and shielding add mass.

| B (T) | K (MA/m) | Active thickness (mm) | Active kg/m |
| --- | --- | --- | --- |
| 1.453 | 1.156 | 2.312 | 0.9828 |
| 2.219 | 1.766 | 3.532 | 1.501 |
| 10 | 7.958 | 15.92 | 6.764 |

At 10 T this single example face already exceeds the total 3 kg/m stream mass. Even at the reference turns, conductor and return mass must close with the stream mass that set $R_{\min}$. One can invert the test, $J_{\rm op}\ge \rho_{\rm stack}wB/(\mu_0 m_{\rm available})$. Structural supports must transmit the same pressure. A curved thin containment wall of radius $b_s$ has membrane stress of order $P b_s/t_s$. A current loop of radius $b_s$ in perpendicular field needs hoop tension $I B b_s$. Coil strain can remove current margin before either the tape substrate or the surrounding hoop reaches its tabulated strength.

The physical input for REBCO is a **measured critical surface and loss law** at local field, temperature, orientation, strain and electric-field criterion. Engineering $J_e=I_c/A_{\rm tape}$ includes substrate and stabilizer. Winding-pack area further includes voids and insulation. Transport measurements from 4.2 to 75 K and 1 to 15 T illustrate the effect of processing. Tapes purchased to a common pinning specification differed by more than a factor of two in low-temperature, high-field critical current density. Angle and strain also affect the usable current. [Field and temperature dependence measured across tapes](https://doi.org/10.1088/1361-6668/ab73ee) [Transport measurements at 77 K and 4.2 K](https://doi.org/10.1088/0953-2048/28/4/045011) [Angular and strain-dependent critical current measurements](https://doi.org/10.1088/1361-6668/abaebe)

To make that dependence executable, use an illustrative critical surface at fixed unstrained conditions. Set $B_e=B\sqrt{\cos^2\theta+\sin^2\theta/3^2}$, with angle from the tape normal, and use

$$
 J_e^c=J_0(T)\,\frac{[\,\max(0,1-B_e/B_{\rm irr,\perp}(T))\,]^2}{\sqrt{1+B_e/B_s(T)}} .
$$

Linearly interpolate $(J_0,B_s,B_{\rm irr,\perp})$ between $(1400,5,45)$ at 20 K and $(350,0.7,7)$ at 77 K, in A/mm² and tesla. These explicit sensitivity endpoints do not represent a fitted tape or imply a universal irreversibility field. The table reports critical densities in A/mm² at $\theta=0$. In this example 500 A/mm² at 2 T leaves margin at 40 K, exceeds the critical current at 77 K, and even at 20 K exceeds the example's 10 T critical current. Operating at $T<T_c$ alone supplies no current margin. $B_{\rm irr}$ captures loss of useful pinned current at a criterion below the upper critical field.

| K | Jₑ(0 T) | Jₑ(2 T) | Jₑ(10 T) | Bᵢᵣᵣ,⊥ (T) | Net outgoing W/m to 40 K | Wall W per cold W |
| --- | --- | --- | --- | --- | --- | --- |
| 20 | 1400 | 1080 | 489 | 45 | -0.006804 | 70 |
| 40 | 1032 | 721.9 | 245.7 | 31.67 | 0 | 32.5 |
| 65 | 571.1 | 286.2 | 23.6 | 15 | 0.04335 | 18.08 |
| 77 | 350 | 90.92 | 0 | 7 | 0.09241 | 14.48 |

### The turn radius set by the moving conductor's own mass

Let $\zeta_m$ be the fraction of moving line mass available for the superconducting composite, including its current returns. Let $\eta_{\rm ret}$ multiply the mass of one working face to account for those returns. A second length of identical tape carrying return current but providing no additional useful pressure gives $\eta_{\rm ret}=2$. Count a return that *does* supply useful force consistently in the active width and pressure. Use the whole-composite density $\rho_{\rm sc}$ and current density $J_e=I_{\rm op}/A_{\rm composite}$ for the **same** cross-section. Then the simultaneous mass and pressure inequalities are

$$
 \frac{\eta_{\rm ret}\rho_{\rm sc}w B}{\mu_0 J_e}
 \ \le\ \zeta_m m_r,\qquad
 \frac{m_r v_r^2}{R}\ \le\ \frac{w\eta_P B^2}{2\mu_0}.
$$

Eliminating $m_r/w$ cancels both extensive dimensions and $\mu_0$. At fixed temperature, orientation and strain, the sharp envelope of these two constraints is

$$
 f_p(B,T)=\frac{BJ_e(B,T)}{\rho_{\rm sc}},\qquad
 \frac{v_r^2}{R}\le\frac{\zeta_m\eta_P}{2\eta_{\rm ret}} f_p(B,T),\qquad
 \boxed{R_{\min,\rm self}(T)=\frac{2\eta_{\rm ret} v_r^2}
 {\zeta_m\eta_P\,\max_{0<B<B_{\rm irr}} f_p(B,T)}} .
$$

$BJ_e$ is a Lorentz force density in N/m³, and $f_p$ is an engineering specific force in N/kg. At critical current it measures the engineering pinning-force scale. At operating current it measures the utilized fraction. The factor two comes from the mean field $B/2$ acting on a one-sided surface current $B/\mu_0$. Equality requires the mass budget and the pressure limit to bind at the *same* field. This is a geometry-independent floor within this screening architecture. A current pair, a magnetically loaded return, or different fields at the tape and working face require their own force and mass relations. In a free tensile hoop the tension requirement $\rho A v^2$ and allowable tension $\sigma_y A$ give $v^2\le\sigma_y/\rho$ independently of radius. For the magnetic screen the available acceleration is bounded, so doubling stream speed quadruples the minimum radius.

For the perpendicular critical surface above write $B_s$ for the roll-off scale and $B_i=B_{\rm irr,\perp}$. The product $BJ_e^c$ is positive inside the interval and vanishes at both ends. Its log derivative is $1/B-2/(B_i-B)-1/[2(B_s+B)]$. Setting this to zero gives $5B^2-(B_i-6B_s)B-2B_iB_s=0$, with one positive root,

$$
 B_{\rm opt}=\frac{B_i-6B_s+\sqrt{(B_i-6B_s)^2+40B_iB_s}}{10}.
$$

The table uses the §6 critical surface, $\rho_{\rm sc}=8500$ kg/m³, $v_r=14$ km/s and $\eta_P=\zeta_m=1$. The first two radius columns allow $m_r/w$ to vary to attain the optimum. The last two hold **both** $m_r=3$ kg/m and $w=50$ mm fixed with a full moving return. At fixed geometry pressure increases as $B^2$, so the shortest turn uses the largest feasible $B$, found from $m_{\rm sc}(B)=\zeta_m m_r$. The calculation uses the critical current to exhibit the material ceiling.

| K | Optimum B (T) | Critical Jₑ (A/mm²) | Peak fₚ (kN/kg) | One face (km) | With return (km) | Fixed rotor B cap (T) | Fixed rotor + return (km) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 20 | 11.1 | 442.6 | 578.2 | 0.678 | 1.356 | 3.887 | 1.956 |
| 40 | 7.808 | 325.5 | 299 | 1.311 | 2.622 | 2.823 | 3.71 |
| 65 | 3.686 | 178.9 | 77.6 | 5.052 | 10.1 | 1.483 | 13.44 |
| 77 | 1.708 | 107.9 | 21.67 | 18.09 | 36.18 | 0.8207 | 43.88 |

At 20 and 40 K the full-return envelope is **1.356 and 2.622 km**. On the fixed reference rotor this becomes **1.956 and 3.710 km**. At 65 and 77 K even the favorable full-return envelope grows to 10.1 and 36.2 km. The previously quoted 296 m uses a 10 T field at the reference width and mass with no allowance for the mass of its source on the rotor. At 10 T the one-face mass constraint alone requires 1127 A/mm² on that rotor, more than twice the 20 K critical density of the example surface at 10 T. The table's 20 K result also requires a sink colder than the 40 K wall. At 40 K that wall can accept zero net radiative load from a 40 K rotor.

Operating at a fixed fraction $u_J$ of critical current leaves $B_{\rm opt}$ unchanged and multiplies the critical-current one-face radius by $\eta_{\rm ret}/(\zeta_m\eta_P u_J)$. For example, with a full return, $\zeta_m=0.7,\ \eta_P=0.8,\ u_J=0.65$, this multiplier is 5.49. A field-dependent margin, winding-peak to gap-field ratio, or utilization requires optimizing the full product again.

**Smooth and segmented.** A steady axisymmetric circuit has zero material-frame carrier when the rotor follows a symmetry orbit and its transverse axes follow the guide. The electromagnetic force can be radial without longitudinal work. Static joints in the stator winding need not be magnetic gaps. Deliberately smoothing the field around those joints preserves the benefit. A polygonal field, seams, local tilt, trims, support orbits, nonuniform rotor magnetization, or a return through a different field break the symmetry. A spatial component of pitch $a/n$ appears at $n v_r/a$, independent of optical or control sampling rate. The relevant amplitude is the perpendicular field **at the moving tape** including screening and gap attenuation.

For a critical-state thin strip of width $d_t$, $K_c=I_c/d_t$, $H_* =K_c/\pi$, and $m_{\rm sat}=I_c d_t/4$ per metre. For the ideal isolated strip in perpendicular field the increasing-field shielding solution is $m=-m_{\rm sat}\tanh(H/H_*)$. Critical-state reversal changes the sheet current by up to $2K_c$, giving the descending branch $m=-m_{\rm sat}\tanh h+2m_{\rm sat}\tanh[(H_{\rm pk}-H)/(2H_*)]$. Integrating the symmetric loop $\mu_0\oint m\,dH$ gives the loss per tape metre per cycle

$$
 q_\perp=\frac{\mu_0 I_c^2}{\pi}
 [2\ln\cosh h-h\tanh h],\qquad h=\frac{\pi b_\perp d_t}{\mu_0 I_c}.
$$

The bracket starts at $h^4/6$. At large $h$, $q_\perp\simeq I_c d_t b_\perp$. Splitting the strip into $N$ electromagnetically isolated stripes keeps $h$ fixed and reduces the sum of losses by $N$. Coupled filaments, field-dependent $I_c$, transport bias, nearby tapes, flux creep, and eddy currents in normal-metal stabilizer alter this result. For a strip with **only** alternating transport current of bipolar peak $iI_c$, the critical-state edge penetration solution gives

$$
 q_I=\mu_0 I_c^2[(1-i)\ln(1-i)+(1+i)\ln(1+i)-i^2]/\pi .
$$

It also starts as $i^4/6$ times the prefactor. A 20% transport oscillation on 50 tape m per path metre at 140 kHz and $I_c=200$ A dissipates 30.4 W/m even in this idealized limit. Combined transport and field ripple need a biased loop calculation. The two isolated limits should not simply be added when vortices experience both excitations.

**Moving-rotor heat balance.** A cold wall can receive heat from a warmer rotor across vacuum. For view-weighted effective gray emissivity $\varepsilon_{\rm eff}$ and exchanging area $A'$,

$$
 C'(T)\dot T=P'_{\rm AC}+P'_{\rm joint}+P'_{\rm gas}+P'_{\rm external}
 -\varepsilon_{\rm eff}\sigma_{\rm SB} A'(T^4-T_{\rm wall}^4)-P'_{\rm active}.
$$

For constant internal load $P'$, passive equilibrium satisfies $T_{\rm eq}=[T_{\rm wall}^4+P'/(\varepsilon_{\rm eff}\sigma_{\rm SB}A')]^{1/4}$. A stable current-carrying equilibrium needs $I<I_c(B,T,\theta,\epsilon)$ *there* and heat rejection increasing faster with temperature than heat generation. For a 40 K inner wall, $A'=0.10\ {\rm m^2/m}$, $\varepsilon_{\rm eff}=0.5$, the rotor can reject 0.0924 W/m at 77 K, 0.0434 W/m at 65 K, and zero at 40 K. For the two sample screens at 500 A/mm², solving the example critical surface for the current-sharing temperature gives 55.95 K at 1.453 T and 51.32 K at 2.219 T. Relative to the 40 K wall, the total heat budgets at these boundaries are only **20.5 and 12.4 mW/m**. A useful operating margin reduces them further. A 20 K rotor **absorbs** 6.80 mW/m from that wall before its own losses. A colder radiative sink, on-rotor cooling with a separate hot side, or periodic enthalpy withdrawal would be necessary for 20 K. NbTi and Nb₃Sn windings at 4.2 K need a colder sink still. Placing them on the stationary side permits a direct conductive cooling path. Finite heat capacity buys a time of order $\int C'(T)dT/P'_{\rm net}$ per pass. One reference planetary revolution takes about 2900 s.

Multilayer insulation and sunshields isolate the *outside* of the cold sheath. A reflective inner rotor-facing surface also suppresses desirable rotor heat rejection. A warm view fraction $\chi$ at 300 K gives $T_{\rm view}^4=(1-\chi)40^4+\chi300^4$ for equal gray coupling. Even with zero internal heat, $\chi<0.00403$ is required to stay below 77 K. In the cryogenic table the wall-power ratio is $(T_h-T_c)/(\eta_C T_c)$ with $T_h=300$ K, $\eta_C=0.20$. Removing 1 W at 4.2 K costs 352 W electrical in this scenario. Heat radiated into a 40 K refrigerated wall incurs the **40 K** penalty; it must also reject shield and conduction loads. A passive wall at 40 K requires its own external radiation and illumination balance.

For $I_c=200$ A, $d_t=4$ mm, 50 tape m per path metre, and $a=0.10$ m, take $P'_{\rm AC}=50(v_r/a)q_\perp$. The temperature column gives the radiating temperature required **if the calculated loss were held fixed**. Entries above the operating range signal thermal failure. They are not superconducting steady states. The tape loss model at fixed $I_c$ and the critical-surface scenario are separate sensitivity examples. A particular rotor requires one self-consistent current and temperature solution.

| Peak ripple (mT) | Isolated stripes/tape | W/m at pitch 0.1 m | Required radiating K at fixed loss | P/F at 42 kN/m (m/s) |
| --- | --- | --- | --- | --- |
| 0.1 | 1 | 1.167e-05 | 40.02 | 2.778e-10 |
| 0.1 | 10 | 1.167e-06 | 40 | 2.778e-11 |
| 1 | 1 | 0.1165 | 81.28 | 2.774e-06 |
| 1 | 10 | 0.01165 | 50.82 | 2.774e-07 |
| 10 | 1 | 1027 | 775.8 | 0.02445 |
| 10 | 10 | 102.7 | 436.3 | 0.002445 |

The single-stripe 77 K ripple budget is 0.944 mT peak under these assumptions, with all other heat loads set to zero. A net load of 0.10 W/m on an assumed heat capacity of 100 J/(m K) takes 1000 s to warm a rotor by 1 K if both stay constant. That thermal reserve is available only if the winding still has current margin at the higher temperature. A small numerical drag cost can exhaust the entire cryogenic budget. Quench propagation transfers energy from persistent currents into a very small moving mass. Stator detection, current redistribution, and an available extraction path are essential for recovering the stored energy. Distributed thermal capacity, current sharing, and a nonlinear $E(J)$ law are needed to predict quench time.

**Finite aperture.** For a local force profile $Q(g)$ under constant opposing load $f_0$, $V(g)-V(g_0)=\int_{g_0}^g[f_0-Q(u)]\,du$. For the example exponential profile the work to move outward 50 mm from equilibrium at 42 kN/m is 773 J/m, even though $f_0g_0=2100$ J/m. The available barrier in a multidimensional guide is the lowest saddle or physical aperture. Perturbation kinetic energy exceeding that barrier can eject the stream across a separatrix. A locally restoring slope supplies no global capture guarantee.

### Which side should carry the cryogenics?

In the persistent attractive architecture of §4 the **stationary** NbTi, Nb₃Sn or REBCO bias circuit links a **moving warm** FeSi or FeCo magnetic path. The stationary winding can have a conductive thermal connection to its refrigerator. Its pack and current returns load the guide structure and its foundations or sheath. They use none of the 3 kg/m moving mass allocation. The ideal $R_{\rm bias}=0$ freezes the linkage. Joint resistance, current sharing and quench still apply on the stationary side. A warm bore or radiation intercept must separate the hot rotor's heat-rejection path from the cold winding. Sending a kilowatt per metre to a refrigerated cold bore simply transfers the thermal problem to the station.

At 50 mm working width the equal-area FeCo face gives 5.13–5.35 km at 2.40–2.35 T, and FeSi gives 7.39 km at 2.00 T. These radii use the stated induction **at the rotor temperature**. A hot rotor needs $B_{\rm sat}(T)\ge2.219$ T for the 6 km example, allowing only a 5.6–7.5% reduction from the nominal FeCo range. A Curie temperature of 1200 K does not specify the saturation induction, incremental permeability, lamination insulation limit or minor-loop area at 800 K. At 14 km the requirement falls to 1.453 T. With $\ell=0.01$ held fixed, increasing the gap from 1 to 5 mm reduces the divergent rate from 527 to 235 s⁻¹ on the 14 km turn and from 804 to 360 s⁻¹ on the 6 km turn. The corresponding 6 km dead-field times are 0.247 and 0.553 ms. If the larger gap raises leakage, use its actual $\ell(g_0)$ in §4.

The screening alternative carries persistent currents on **both** sides. Its 50 mm reference gap with a 100 mm transverse decay length gives a restoring radial oscillation of 529 or 808 rad/s at the two loads, and a 1.75 ms dead-field time on the tighter turn. Its field and mass must satisfy the preceding specific-force law. At $J_{\rm op}=500$ A/mm², adding an equal moving return to the earlier single-face screen consumes 1.966 kg/m at 14 km and 3.003 kg/m at 6 km, already slightly over the entire reference mass in the second case. The second row below quantifies the thermal requirement independently of that mass failure.

Take the same radiating area and effective emissivity on both rotors, $A'=0.10$ m²/m and $\varepsilon_{\rm eff}=0.5$. A warm rotor radiating to a **300 K** intercept rejects **154 W/m at 500 K, 483 W/m at 650 K and 1138 W/m at 800 K**. The kilowatt scale applies toward the hot end with this area. The 40 K wall facing the cold rotor accepts 10.46 mW/m at exactly 50 K. For the actual two current-sharing temperatures the budgets and warm-to-cold ratios are as follows. The ripple column inverts $50(v_r/a)q_\perp(b_\perp)=P'_{\rm rad}$ for the specified 4 mm, 200 A unstriated strip benchmark at 140 kHz. It uses the whole thermal budget for perpendicular ripple alone.

| Turn (km) | B (T) | Active + return (kg/m) | Sharing T (K) | Cold budget (mW/m) | Ripple ceiling (µT peak) | 500 K / cold heat budget | 800 K / cold heat budget |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 14 | 1.453 | 1.966 | 55.95 | 20.53 | 647.7 | 7514 | 5.546e+04 |
| 6 | 2.219 | 3.003 | 51.32 | 12.41 | 571.2 | 1.243e+04 | 9.172e+04 |

This comparison puts the field tolerance at **571–648 µT peak** for the strip benchmark. A smaller allowance for ripple, stabilizer heating or operation closer to the 40 K wall tightens that tolerance. At small amplitude $q_\perp\propto b_\perp^4$, so the field allowance scales as the fourth root of the available heat. The table combines thermal and loss *requirements* from the specified examples. A winding design must use its actual tape length, biased critical current and ripple spectrum in both calculations. The warm-rotor option is attractive when the hot induction and trim authority suffice. The screening option buys a broad restoring gap and can support a tighter turn at low temperature, at the cost of moving conductor mass and milliwatts per metre of heat rejection.

## 7. Current-carrying stream and stationary superconducting skyhook

In a current-pair architecture the rotor carries an independently established current. The stationary skyhook or sheath carries its own current and return. There is no need to expel field from every cubic metre of rotor. In a locally straight, thin-conductor model with center separation $g$, Ampère's law gives $B_s=\mu_0 I_s/(2\pi g)$. Equivalently the mutual coenergy per length is $M(g)I_s I_r$ with $M'=-\mu_0/(2\pi g)$. Thus

$$
 Q=-\frac{\mu_0 I_r I_s}{2\pi g},\qquad K_g=-Q/g,\qquad
 R_{\min,{\rm pair}}=\frac{2\pi g\,m_r v_r^2}{\mu_0|I_r I_s|}.
$$

Opposed currents repel and have $\alpha_{\rm gap}=-1$ in the separation coordinate. Like currents attract and give $K_g=+f_0/g_0$, $\sigma=\sqrt{f_0/(m_rg_0)}$. The designer must place the repelling or attracting conductor on the side consistent with the required curvature. At fixed current product, $g_0=\mu_0|I_sI_r|/(2\pi f_0)$. Equal current magnitudes at 50 mm center separation require 102 kA and 157 kA for the two turns. At 100 kA per conductor the ideal force gives $R_{\min}=14.70$ km. Finite conductor size, self-field, return currents, peak field on the tape and tensile loads limit this product. The general pressure bound in §2 applies after integrating stress over the actual active boundary; assigning the field at a mathematical line to the entire pole width gives a spurious pressure estimate.

For a prescribed stator current and conserved rotor linkage, $I_r=(\lambda_r-MI_s)/L_r$. The fixed-current stiffness gains $-I_s^2(M')^2/L_r$ for constant self-inductances. More generally, if both linkages are fixed, $U=\tfrac12\boldsymbol\lambda^T{\bf L}^{-1}\boldsymbol\lambda$,

$$
 Q=\tfrac12{\bf I}^T{\bf L}'{\bf I},\quad
 K_g=\tfrac12{\bf I}^T{\bf L}''{\bf I}
 -({\bf L}'{\bf I})^T{\bf L}^{-1}({\bf L}'{\bf I}).
$$

On an extended ring a *local* gap modulation can change the total inductance very little. The fixed-current column in §2 then describes the response well. A full circuit includes remote return geometry, with self energy $\tfrac12 L'I^2$ per length where here $L'$ means **inductance per length**. For example the vacuum energy around a straight current between cylindrical radii $r_i,r_o$ is $\mu_0 I^2\ln(r_o/r_i)/(4\pi)$ J/m. Gap work $f_0g_0$ omits that inventory. Smooth DC gives zero ideal tangential drag. Segmentation introduces the magnetization and transport-current AC losses of §6 and normal-metal eddy currents if there are stabilizers. A local restoring separation can coexist with unstable lateral, tilt or long-wave modes. Local skyhooks also introduce current-closure, longitudinal field gradients and moving loads.

### Drag comparison at 14 km/s

Each entry below divides mechanical drag power by **42 kN/m** of lift or uses the exact slab ratio. For a static source pattern, mechanical work on the stream supplies the moving-frame losses in periodic steady state. Deliberately time-driven PWM can supply energy from a stationary electrical bus, so total AC heating and mechanical drag must then be partitioned by the source power balance. Copper bias power in stationary coils and refrigerator input belong in system power separately. A discrete winding can approximate a continuous field if its spatial Fourier amplitudes are sufficiently small.

| Branch | Ideal smooth P/F (m/s) | Example with pitch 0.1 m (m/s) | Quantity determining the example |
| --- | --- | --- | --- |
| Fe, fixed I | 0 | 1.34e-05 | 1 mT minor loop + eddy currents |
| Fe, linkage | 0 | 1.34e-05 | Same actual iron ripple, bias winding loss additional |
| Al EDS | No steady lift | 198.7 | 2.4 mm plate, 293.15 K, harmonic supplies all lift |
| SC exclusion | 0 | 2.774e-06 | 50 tape m/m, 1 mT perpendicular ripple |
| SC current pair | 0 | 2.774e-06 | Same magnetization-only benchmark; transport loss depends on bias |


## 8. Planetary force balance, payloads and wave stability

Use an inertial frame with spherical gravity $g_P=GM/R_c^2$. Take the sheath stationary in this frame, neglect planetary rotation, and put $v_r$ in this same frame. An anchored rotating sheath requires its own centrifugal term and the stream's inertial speed. Positive $f$ acts inward on the rotor and outward on the sheath. For uniform tensions $T_r,T_s$, a bolus of footprint $l_b$, mass per covered length $m_b=M/l_b$, speed $u$, and an additional distributed outward support $f_{\rm ext}$, local radial balances give

$$
 f=m_r(v_r^2/R_c-g_P)-T_r/R_c,\qquad
 f+f_{\rm ext}=m_sg_P+T_s/R_c+m_b(g_P-u^2/R_c).
$$

The second relation follows by including sheath and payload in one control volume. A slow payload presses inward. Above circular speed it exerts an outward reaction while the guide curves it inward. For a continuous track over only an arc, end constraints, local curvature and elevation-dependent gravity enter these equations. On a sloping track project gravity on the local normal. Tangential weight enters axial tension or propulsion separately.

For the unloaded ring set tensions to zero. The fifth column gives the supported stationary sheath mass at $m_r=3$ kg/m. The next columns invert the rotor balance for specified support loads. The final columns give the time and distance to reach 50 mm radial displacement relative to a **fixed guide curve**, using the initial relative acceleration. Corrections are higher order in time compared with the orbital timescale.

| R (Mm) | v (km/s) | g (m/s²) | Lift (N/m) | Sheath kg/m | Rotor kg/m for 70 N/m | for 50 kN/m | 50 mm (ms) | Travel (m) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 6.46 | 9 | 9.552 | 8.962 | 0.9382 | 23.43 | 1.674e+04 | 183 | 1647 |
| 6.46 | 14 | 9.552 | 62.37 | 6.53 | 3.367 | 2405 | 69.36 | 971 |
| 6.68 | 9 | 8.933 | 9.579 | 1.072 | 21.92 | 1.566e+04 | 177 | 1593 |
| 6.68 | 14 | 8.933 | 61.23 | 6.854 | 3.43 | 2450 | 70 | 980 |

For the 70 N/m and 50 kN/m endpoints, retune $m_r=f_0/(v_r^2/R_c-g_P)$ at $R_c=6.46$ Mm, $v_r=14$ km/s. Holding the transverse geometry of §2 fixed gives the following local comparison. Static rate is the magnitude $\sqrt{|K_g|/m_r}$. Its independence from total load here follows from scaling the rotor mass with the load. These are rigid-guide radial scales. The five branch numbers follow §2.

| Load (N/m) | Branch | Equiv. B (T) | K_g (kN/m²) | Static rate (s⁻¹) | f₀g₀ (J/m) | Clearance time (ms) |
| --- | --- | --- | --- | --- | --- | --- |
| 70 | 1 | 0.05932 | 140 | 203.9 | 0.07 | 9.808 |
| 70 | 2 | 0.05932 | 1.386 | 20.29 | 0.07 | 9.808 |
| 70 | 3 | 0.05932 | -0.8796 | 16.16 | 2.1 | 53.72 |
| 70 | 4 | 0.05932 | -1.4 | 20.39 | 3.5 | 69.36 |
| 70 | 5 | 0.05932 | -1.4 | 20.39 | 3.5 | 69.36 |
| 5e+04 | 1 | 1.585 | 1e+05 | 203.9 | 50 | 9.808 |
| 5e+04 | 2 | 1.585 | 990.1 | 20.29 | 50 | 9.808 |
| 5e+04 | 3 | 1.585 | -628.3 | 16.16 | 1500 | 53.72 |
| 5e+04 | 4 | 1.585 | -1000 | 20.39 | 2500 | 69.36 |
| 5e+04 | 5 | 1.585 | -1000 | 20.39 | 2500 | 69.36 |

Although $T_s\ll m_r v_r^2$ can be a good scaling, near circular speed the excess $m_r(v_r^2-g_P R_c)$ can be much smaller than $m_r v_r^2$. A small tension on the latter scale can consume most of the available stationary load. At exactly circular speed a tensionless unsupported stream follows the reference orbit indefinitely in spherical gravity, but supplies **zero** stationary lift. A one-second, 50 mm fixed-guide clearance corresponds to an excess acceleration of only 0.1 m/s² and thus 0.3 N/m for the reference line mass. If both stream and sheath become freely unsupported locally, sheath motion matters. Relative separation then initially accelerates at $f(1/m_r+1/m_s)$ for the two load-balanced strings with unchanged tension curvatures. Falling together cancels the common gravitational acceleration. The fixed-guide survival time in the table is appropriate only when structural support holds the guide near its curve over the fault.

For 5–10 t moving at 11 km/s the kinetic inventory is 302.5–605 GJ. Tangential tractive force $M\dot u$ and instantaneous mechanical power $Mu\dot u$ give 1.1 GW for 10 t at 11 km/s and $10\ {\rm m/s^2}$. At $R_c=6.46$ Mm the same 10 t payload at speed adds about 91.8 kN *outward* reaction, whereas at rest it needs inward weight support. Divide the force by the **actual footprint** to compare it with N/m of baseline suspension. Transit time $l_b/u$, entry forces, elastic-wave transmission, and distributed momentum replacement determine the time-dependent trim and local buffer. Assigning the bolus energy to a single capacitor at each pole would vastly overstate the local pulse requirement.

**Two moving media.** On wavelengths short compared with $R_c$ but long compared with a suspension cell, let $y_r,y_s$ be small transverse displacements and $K>0$ a relative restoring stiffness per unit length. String tension gives the force $T y_{zz}$. The rotor material derivative is $\partial_t+v_r\partial_z$. A minimal free-span model is

$$
 m_r(\partial_t+v_r\partial_z)^2 y_r=T_r y_{r,zz}-K(y_r-y_s),\qquad
 m_s\partial_t^2 y_s=T_s y_{s,zz}+K(y_r-y_s).
$$

Inserting $e^{i(kz-\omega t)}$ gives the dispersion relation

$$
 [K+T_r k^2-m_r(\omega-kv_r)^2]
 [K+T_s k^2-m_s\omega^2]-K^2=0 .
$$

At $k=0$ the common displacement is free, the relative oscillation has $\omega^2=K(1/m_r+1/m_s)$. For long waves with a stiff relative gap, put $\omega=k c_w+O(k^3)$. Then $m_r(c_w-v_r)^2+m_s c_w^2=T_r+T_s$. Writing $m_t=m_r+m_s$,

$$
 c_w=\frac{m_r v_r}{m_t}\ \pm\
 \sqrt{\frac{T_r+T_s}{m_t}-\frac{m_r m_s}{m_t^2}v_r^2}.
$$

Below $T_r+T_s=(m_rm_s/m_t)v_r^2$ the roots form a conjugate pair. The growing real-time exponent is $|k|\sqrt{m_rm_s v_r^2/m_t^2-(T_r+T_s)/m_t}$ to leading order. The stream can transfer kinetic energy to a common transverse wave even with perfect local suspension. For a 6.46 Mm reference ring, $m_s\simeq6.5$ kg/m, $K=10^5\ {\rm N/m^2}$, $T_r=0,\ T_s=1$ MN and wavelength 10 km, the threshold is about 403 MN and the full quartic gives growth about $4.08\ {\rm s^{-1}}$. The remaining sections of a real ring may supply bending stiffness, anchoring, feedback, damping, Coriolis coupling, or additional streams. Those change the dispersion relation. Extrapolating a long-wave growth proportional to $k$ to arbitrarily high wavenumber would be incorrect. A whole-guide $\sigma_{\max}$ requires the admissible wavenumbers, boundaries, coupled degrees of freedom and actuator dynamics. The local branch comparison cannot determine it.

## 9. Pulse energy, actuation and power flow

Define the pulse demand at the actuator terminals as the time integral of electrical power after subtracting simultaneous grid supply and regeneration. A quasistatic conservative magnetic actuator obeys $VI=I^2R+dU/dt+Q\dot g$ for an element, with all driven ports included. Gap work, field changes and dissipation have different time histories. The static turning force is transverse and does zero work on an ideal stream on its design orbit. A large $f_0$ alone does not specify a continuous power demand.

**Linear dielectric.** Charging a film capacitor integrates $E\,dD$, giving a material energy density $\varepsilon_0\varepsilon_r E_{\rm hi}^2/2$. At fixed plate spacing voltage droop $\delta_V$ takes $E_{\rm lo}=(1-\delta_V)E_{\rm hi}$, so the specific *delivered* energy is

$$
 e_{\rm pulse}=\frac{\varepsilon_0\varepsilon_r E_{\rm hi}^2}{2\rho}\,\delta_V(2-\delta_V).
$$

Cyclic BOPP at the two comparison fields and the nonlinear ceramic example give the following active-material values. Full discharge at BOPP intrinsic breakdown would give 4.57–6.09 kJ/kg. Repeated service must allow for defects, stressed area, electrode edges, thermal history and the desired lifetime. Packaging, electrodes, cooling, switching and bus impedance can dominate mass or pulse power.

| Bus droop | Energy fraction, linear | BOPP 250 MV/m (J/kg) | BOPP 400 MV/m (J/kg) | PLZT example (J/kg) |
| --- | --- | --- | --- | --- |
| 0.1 | 0.19 | 128.5 | 329 | 107.8 |
| 0.3 | 0.51 | 344.9 | 883.1 | 289.5 |
| 0.5 | 0.75 | 507.3 | 1299 | 866.4 |
| 0.7 | 0.91 | 615.5 | 1576 | 1318 |

**Antiferroelectric ceramic.** Use the **descending** displacement curve $D_\downarrow(E)$. The deliverable energy density is $\int_{E_{\rm lo}}^{E_{\rm hi}} E\,dD_\downarrow(E)$. Charging on the other branch dissipates $\oint E\,dD$ per full cycle. For the piecewise example in §1, $dD_\downarrow/dE=\varepsilon_0\varepsilon_b+\Delta P/(E_2-E_1)$ inside $[E_1,E_2]$, with only the background term elsewhere. For $E_{\rm hi}\ge E_2$ this gives

$$
 e_{\rm PLZT}=\frac{1}{2\rho}\left\{\varepsilon_0\varepsilon_b(E_{\rm hi}^2-E_{\rm lo}^2)+
 \frac{\Delta P}{E_2-E_1}[E_2^2-\max(E_{\rm lo},E_1)^2]_+\right\}.
$$

The transition contributes only if the permitted discharge crosses it. The table's PLZT outputs are calculated from this explicit example. A nominal small-signal permittivity inserted into the linear formula cannot predict recoverable pulse energy. Multilayering changes terminal voltage and accessible volume. Layer breakdown, electrode fill, minor discharge loops, temperature, and rate-dependent switching determine usable performance. Experimental PLZT discharge studies measure these distinctions directly. [PLZT polarization-loop and pulse-discharge measurements](https://doi.org/10.1109/ISAF.2012.6297840)

**Persistent inductive storage.** A linear inductor stores $LI^2/2=\int B^2/(2\mu_0)\,dV$ in a vacuum-dominated magnetic circuit. For a 10 T field filling 0.020 m² of cross-section, that is 0.796 MJ/m. A 10% current swing releases 19% of it. Allowed current swing and allowed **bus voltage** droop are independent once a converter intervenes. The port must provide $V=d\lambda/dt$ and route the returning energy. Closing a perfectly persistent loop also closes its energy port unless a transformer or switching path couples to it. Reducing bias current to power a trim can reduce the lift the trim is trying to preserve. Coil and containment mass require field geometry, current density and specific strength. No intrinsic J/kg for an inductive *system* follows from tesla alone.

**Compliant ballast and flywheel.** A preloaded element moved by $h$ can exchange $\int F\,dh$ mechanically. At 42 kN/m, 50 mm of available stroke gives 2.10 kJ/m at constant force or 1.05 kJ/m in loading a linear spring from zero to that force. The stroke must preserve the guiding aperture. A freely moving ballast mass $m_b'$ accelerated by an unbalanced $f$ shifts by $f t^2/(2m_b')$, which limits how long the force can be buffered before recentering. The spring and thin-hoop energy ceilings in §1 put this result on a material-mass basis. A flywheel only delivers the fraction $1-(\omega_{\rm lo}/\omega_{\rm hi})^2$ of its full-speed kinetic energy. Bearings, containment, motor torque and access time enter a flywheel comparison just as electrodes enter the dielectric comparison.

**Drawing from the stream.** For incoming $\dot m=m_rv_r$ a reversible electromagnetic coupler delivering $P$ ideally leaves $v_{\rm out}=v_r\sqrt{1-P/{\cal P}_k}$ at the same mass flow. Tangential reaction is $\dot m(v_r-v_{\rm out})$. A 1 MW draw is a fraction $2.43\,10^{-7}$ of the reference kinetic flux and reduces speed by 1.70 mm/s per loaded pass. At fixed throughput the downstream line mass changes to $\dot m/v_{\rm out}$, so the bending momentum flux becomes $\dot m v_{\rm out}$. Closing the energy balance over successive revolutions requires reacceleration plus loss replacement. For illustration, 2.10 kJ for a one-metre actuator would take 2.1 ms at 1 MW or 2.38 kg of active BOPP at 400 MV/m and 30% bus droop. The local capacitor can deliver through an external supply interruption. The stream coupler needs a present, centered stream, timing, longitudinal force acceptance, and a functioning electrical path. These conditions favor local buffering for the fast disturbance and distributed power for replenishment.

## 10. Gap metrology

### Inductance from switching ripple

At mechanical gap $g$, in the linear magnetic circuit of §4,

$$
 L(g)=L_\ell+L_{g0}g_0/g,\qquad
 \partial_g L=-L_{g0}g_0/g^2.
$$

A driven port satisfies $V=RI+L\,\dot I+I L'\dot g$. After subtracting the resistance drop and motional voltage, a short interval with approximately constant gap gives $\Delta I\simeq V_{\rm net}\Delta t/L(g)$ and

$$
 \partial_g\Delta I=-\Delta I\,L'/L,\qquad
 \left.\partial_g\Delta I\right|_{g_0}=\frac{\Delta I}{g_0(1+\ell)} .
$$

With $L_{g0}=1$ mH, $\ell=0.01,\ g_0=1$ mm, $V_{\rm net}=10$ V and $\Delta t=2$ µs the ripple is 19.80 mA. Its slope is 19.61 A/m. An equivalent ripple-amplitude error of 10 µA gives 0.510 µm gap uncertainty for one estimate. Differencing slopes over neighboring switch states with known voltage difference can reject a common motional or back EMF. Longer averaging trades bandwidth for precision. An actuator that already switches has an excitation source; a purely persistent DC winding has none.

At finite frequency the probe measures **incremental** linkage, including eddies and saturation. For a trim coil coupled by $M$ to a shorted lossless bias winding, its incremental inductance at immobile gap is $L_{\rm in}=L_t-M^2/L_b$, from $\delta\lambda_b=0$. Near-perfect coupling can suppress exactly the main-gap signal one hoped to measure. Measure or compute $\partial_g L_{\rm in}$ over the bias range, account for cross-couplings, and choose a separate probe geometry if observability is lost. Lead inductance, switching dead time, unknown temperature-dependent resistance, core hysteresis and multiple nearby moving surfaces can mimic a gap change.

### Optical phase and the material environment

For an ideal reflected beam the phase shift is $4\pi x/\lambda_{\rm opt}$. A coherent signal of photon flux $\Phi=P/(h\nu)=P\lambda_{\rm opt}/(hc)$, read by strong-local-oscillator balanced homodyne at quadrature, gives phase variance $1/(4\eta\Phi t)$ in integration time $t$. This follows from quadrature variance $1/4$ and signal phase slope $\sqrt{\eta\Phi t}$. For one-sided equivalent noise bandwidth $B=1/(2t)$,

$$
 S_\phi^{1/2}=(2\eta\Phi)^{-1/2},\qquad
 x_{\rm rms}=\frac{\lambda_{\rm opt}}{4\pi}\sqrt{\frac{B}{2\eta\Phi}} .
$$

At 1 mW **return signal** at the detector before quantum efficiency, 1.55 µm, 140 kHz and $\eta=1$, $\Phi=7.803\,10^{15}\ {\rm s^{-1}}$ and $x_{\rm rms}=0.369$ pm. Transmit power only gives this number after return efficiency is supplied. A one-pass displacement, other bandwidth convention, or heterodyne readout changes numerical factors.

A practical optical head measures optical path to a reflecting surface. Mirror motion, vibration of the phase reference and surface tilt enter as real displacement. For independent displacement noise, add one-sided spectra in power and integrate over the measurement band. Tracking a fringe count needs continuity or an absolute/coarse range reference. Speckle, rapid reflectance changes, pointing and coating failure can cause a dropout even with excellent photon statistics.

At impact energy $E_i=60$ eV, $E_i=m_i v^2/2$ corresponds to an incident mass of about 59.1 u at 14 km/s. Impact energy alone determines neither incident flux nor sputter yield. For ion flux $\Gamma_i$, yield $Y(E_i,\theta,\mathrm{ion},\mathrm{target})$ in atoms/ion and effective collection, sticking and area factor $C_d$, the receiving surface accumulates

$$
 \dot h_{\rm dep}=\Gamma_iY C_d\, m_{\rm atom}/\rho_{\rm film}.
$$

For a directed gas flux one may set $\Gamma_i=n_i v_{\rm rel}$; a sputtered target can be eroding while a remote window collects the ejecta. At illustrative $\Gamma_i=10^{16}\ {\rm m^{-2}s^{-1}}, Y=0.05,\ C_d=0.10$, Al atomic mass 26.98154 u and film density 2700 kg/m³, net deposition is **0.0717 nm/day** before receiving-surface erosion. Changing species or incidence near threshold can change the yield to essentially zero. Translating film thickness into phase shift and reflectivity requires its optical constants, morphology and location.

For a cold unmagnetized dilute plasma far above plasma frequency, $n\simeq1-\omega_p^2/(2\omega_{\rm opt}^2)$, $\omega_p^2=n_e e^2/(m_e\varepsilon_0)$. The double-pass phase disturbance is $-2r_e\lambda_{\rm opt}\int n_e\,dl$ for a one-way electron column, $r_e=e^2/(4\pi\varepsilon_0m_ec^2)$. Its equivalent gap error is $-r_e\lambda_{\rm opt}^2\int n_e dl/(2\pi)$, or $-1.08$ pm for a column change of $10^{15}\ {\rm m^{-2}}$. A bias can be calibrated. Rapidly changing column, emission, charging and deposits require independent observation. In a small-gap iron guide, existing current ripple provides a rugged local observable. In a large-gap DC guide, an optical channel can measure geometric clearance independently of critical-current drift. Redundancy between physical observables is valuable specifically because their failure mechanisms differ.

## 11. Architecture boundaries

| Suspension | Radius and operating gap | Local radial behavior and survival | Steady losses and governing failure |
| --- | --- | --- | --- |
| Current-driven Fe | $R_{\min}\propto1/(wB_{\rm sat}^2)$ for equal core/pole areas. $g_0\propto NI/\sqrt{f_0}$. A 1–5 mm choice economizes on ampere-turns. | Diverges at $\sqrt{2 f_0/(m_rg_0)}$. Millimetre clearance gives several metres of tangent travel. | Smooth DC has zero ideal drag. Segmented ripple drives minor loops and eddies. Pull-in, current saturation and thermal loss of permeability govern. |
| Persistent Fe | Same pole pressure. Equilibrium set by linkage and leakage, neutral at zero leakage in the affine circuit. | Divergent rate reduced by $\sqrt{\ell/(1+\ell)}$. Field retention can be long. Complete loss at the same clearance gives the same ballistic time. Convex reluctance can restore one coordinate. | Ripple can heat iron and SC. Leakage, differential flux creep, quench, pole saturation and finite capture aperture govern. |
| Normal EDS | $R_{\min}=m_r v_r^2/[wP_{\rm image}(g)\Re r]$. Gap selected relative to $p/(2\pi)$. | $K_g=-2kf_0$. Induction lag can anti-damp the oscillation. Complete field loss gives the clearance-based time. | Smooth steady field gives no eddy lift. Patterned lift must dissipate at least $2f_0/(\mu_0\sigma d)$ in the one-sided planar sheet. A differential ladder can reduce that ratio. At fixed useful field its normal currents still incur the quadratic heat bound in §5. |
| Closed SC screening loops | Specific force $BJ_e/\rho_{\rm sc}$ sets the self-mass radius floor in §6. A 30–100 mm gap needs a broad cross-sectional field profile. | Exponential-flux example gives $K_g=-2f_0/b$. At 50 mm the tighter turn gives 1.75 ms. | Ideal smooth DC is lossless. Irreversibility, AC heat, surface-to-wall radiation, return-path mass, quench and escape from the finite trap govern. |
| SC current pair | $R_{\min}=2\pi gm_rv_r^2/(\mu_0\lvert I_s I_r\rvert)$ for two lines. Separation, returns, pressure and self-field must agree. | Opposed currents restore separation at $K_g=-f_0/g_0$. Like currents have opposite stiffness. Finite radii consume clearance. | Smooth persistent transport needs no eddy-current carrier. Ripple, joints, tensile loads and common stream–sheath waves govern. |

For the **14 km high-load turn**, attractive silicon steel with a persistent bias is a credible warm-moving-material candidate if leakage and lateral capture close. It removes most of the fast pole divergence without making a cryogenic moving rotor necessary. At the **6 km turn**, a 50 mm FeSi face runs out of low-reluctance field concentration. FeCo can cover the ideal field with limited saturation headroom. A wider face also works. For greater clearance, a smooth DC air-core stator and closed screening loops or opposed-current rotor warrant the pressure, mass and heat-transport tests in §§6–7. For a 3 kg/m, 50 mm rotor with a full moving return, the critical-current screen calculation gives 1.96 km at 20 K and 3.71 km at 40 K. An operating current margin increases both. The 296 m pressure-only value omits this constraint.

For a **lightly loaded planetary guide**, direct current interaction is attractive because the required force can be set by independent currents and the long guide can be spatially smooth. Its most important tests are the mass required by gravity, the thermal route off the moving winding, and the wave spectrum with actual supports and payloads. For null-flux normal-metal alternatives the applicable rejection test is $P'\ge \rho f_0^2/(\sigma m_c B_{\perp,\rm rms}^2)$. At 500 K even the favorable all-Al rotor would require at least 22.9 and 53.5 T rms to fit the two loads within the specified 154 W/m radiator. Locating both heat production and heat rejection on the stationary side would change that balance.

Pressure, conserved linkage, finite conductivity, critical current, radiative balance, kinetic power conservation, and the wave dispersion of a specified support system impose quantitative limits. A particular millimetre gap, a mandatory switching carrier on a moving superconductor, a universal microsecond survival time, fixed catalog energy per kilogram, and a unique sensor technology do not follow from those laws. The architecture changes materially when **field retention**, **ballistic clearance**, **thermal time**, and **coupled wave growth** are assigned their own physical timescales.
