# Linearised Equations for Sheath and Rotor in the Lofting Regime

This document derives from first principles the coupled electromechanical partial differential equations governing Keith Lofstrom's Launch Loop and Paul Birch's Orbital Ring in the lofting regime ($T_s + T_r < \rho_r v_r^2$), establishes the exact relationship between static lofting over planetary curvature and dynamic wave instability, corrects the sign and scaling errors in Lofstrom's 1985/2009 characteristic equation, and derives the full dispersion relations implemented in [`src/dispersion.py`](../src/dispersion.py). *(Independent audit and verification of the reciprocal Faraday motional back-EMF sign in Eq. 10c, Birch Table 8 Note 3 per-ring support load, and perturbation energy identity by **GPT-6.2 Astra**; see [`reviews/01-astra-audit-wave1.md`](../reviews/01-astra-audit-wave1.md).)*

---

## 1. Static Equilibrium and the Lofting–Compression Theorem

Consider a curved reference trajectory $\mathbf{R}_0(s)$ parameterized by arc-length $s$ in a vertical plane over a spherical gravitating body, with downward curvature $\kappa_0 = 1 / R_c > 0$ toward the planetary center:

- **Launch Loop cruise track ($H = 80\,\text{km}$, equatorial):** $R_c = R_E + H = 6{,}458.1\,\text{km}$, local gravitational acceleration $g(H) = g_0 (R_E / R_c)^2 = 9.565\,\text{m/s}^2$, equatorial Earth-surface rotation speed at altitude $V_{\text{eq}} = \Omega_E R_c = 470.9\,\text{m/s}$. For a track stationary relative to Earth's surface, its effective downward acceleration is $\tilde{g}_s = g(H) - V_{\text{eq}}^2 / R_c = 9.531\,\text{m/s}^2$. A prograde rotor moving at ground-relative speed $v_r = 14{,}000\,\text{m/s}$ has inertial speed $v_{r,\text{in}} = v_r + V_{\text{eq}} = 14{,}470.9\,\text{m/s}$ (retrograde: $-v_r + V_{\text{eq}} = -13{,}529.1\,\text{m/s}$).
- **Launch Loop D-deflector / ambit (horizontal plane):** $R_c = R_D = 14{,}000\,\text{m}$ (1985/2009) or $6{,}000\,\text{m}$ (2022 `ShortIntro`), with $g_\perp = 0$ in the plane of magnetic deflection.
- **Orbital Ring ($H = 300\,\text{km}$):** $R_c = R_E + H = 6{,}678.1\,\text{km}$, $g(H) = 8.942\,\text{m/s}^2$, closed periodic domain $s \in [0, 2\pi R_c)$, carrying two counter-rotating rings at inertial speeds $\pm V_0$.

Let $\rho_r$ and $\rho_s$ denote the linear mass densities ($\text{kg/m}$) of the rotor and stationary sheath/track, $T_r$ and $T_s$ their equilibrium axial tensions ($\text{N}$, positive in tension), $f_0 > 0$ the equilibrium inward magnetic coupling force per unit length ($\text{N/m}$, pulling the rotor radially inward and lifting the sheath radially outward), and $f_{\text{load}} \ge 0$ any net downward external load per unit length (suspended elevator/ladder payload or anchor-cable vertical preload).

Radial static force balance per unit length (outward/upward positive) on a single prograde/retrograde rotor and on an Earth-fixed equatorial sheath gives:

$$\text{Rotor:} \qquad \frac{\rho_r v_{r,\text{in}}^2 - T_r}{R_c} - \rho_r g(H) - f_0 = 0, \tag{1}$$

$$\text{Sheath:} \qquad +f_0 - \rho_s \tilde{g}_s - \frac{T_s}{R_c} - f_{\text{load}} = 0. \tag{2}$$

Adding (1) and (2) (or summing over $N$ streams with inertial speeds $v_{r,j,\text{in}}$ and tensions $T_{r,j}$) eliminates the internal magnetic force $f_0$ and yields the **Lofting–Compression Identity**:

$$\frac{\sum_j (\rho_{r,j} v_{r,j,\text{in}}^2 - T_{r,j}) - T_s}{R_c} = \sum_j \rho_{r,j} g(H) + \rho_s \tilde{g}_s + f_{\text{load}}, \tag{3}$$

or equivalently in terms of ground-relative rotor speed $v_r$ ($v_{r,\text{in}} = v_r + \Omega_E R_c$):

$$\frac{\rho_r v_r^2 - T_r - T_s}{R_c} + 2 \rho_r \Omega_E v_r = (\rho_r + \rho_s)\big(g(H) - \Omega_E^2 R_c\big) + f_{\text{load}}. \tag{3b}$$

> **Proposition 1 (Lofting vs. Compression Excess).** *Any self-lofted momentum-supported arc ($\sum_j \rho_{r,j} g(H) + \rho_s \tilde{g}_s + f_{\text{load}} > 0$) with downward curvature $1/R_c > 0$ satisfies $\sum_j \rho_{r,j} v_{r,j,\text{in}}^2 > \sum_j T_{r,j} + T_s$. For symmetric counter-rotating streams ($\pm V_0$ in the inertial frame), total stream thrust $2 \rho_r V_0^2$ directly exceeds $2 T_r + T_s$ by $R_c [(2\rho_r + \rho_s) g(H) + f_{\text{load}}] > 0$, placing the locked ring strictly inside its temporal instability threshold. For a single hypervelocity Launch Loop stream ($v_r \gg \Omega_E R_c$), both the static buckling threshold $\rho_r v_r^2 = 588.0\,\text{MN}$ and the free-span locked Kelvin–Helmholtz threshold $\frac{\rho_r \rho_s}{\rho_r + \rho_s} v_r^2 = 413.4\,\text{MN}$ exceed actual track tension $T_s \approx 0.5\,\text{MN}$ by three orders of magnitude.*

### Numerical check at the primary design points

1. **Lofstrom Launch Loop (80 km prograde track):** $\rho_r = 3.0\,\text{kg/m}$, $T_r = 0$ (sliding joints every $2\,\text{m}$). From Eq. (1),
   $$f_0 = 3.0 \times \left(\frac{14{,}470.9^2}{6.4581 \times 10^6} - 9.565\right) = \mathbf{68.58\,\text{N/m}},$$
   supporting $\rho_s = f_0 / \tilde{g}_s = \mathbf{7.20\,\text{kg/m}}$ at $T_s = 0$ (retrograde: $f_0 = 56.33\,\text{N/m}$, supporting $\mathbf{5.91\,\text{kg/m}}$, matching Lofstrom's `68.5 N/m`, `7.1 kg/m` cable-inclusive budget, and `5.9 kg/m`; local track hardware alone is $4.0\,\text{kg/m}$ with $3.1\,\text{kg/m}$ allocated to periodic anchor cables). Actual track tension during launch cadence (`TrackTension`, 2017) is $T_s \approx 0.3\text{–}1.0\,\text{MN}$, whereas $\rho_r v_r^2 = \mathbf{588.0\,\text{MN}}$ ($T_s / (\rho_r v_r^2) \le 0.0017$). Tensioning the track to $T_s = \rho_r v_r^2$ would both require $\sim 470\text{–}750\,\text{kg/m}$ of Kevlar cable and exert a downward curvature load $T_s / R_c = 91.05\,\text{N/m}$ exceeding the entire $68.58\,\text{N/m}$ lift.
2. **Birch Continuous-Skyhook Orbital Ring (1982 Part I, Table 8, $H = 300\,\text{km}$):** Two counter-rotating rings with $\rho_r = 7{,}900\,\text{kg/m}$ each ($2\rho_r = 15{,}800\,\text{kg/m}$), stationary skyhook sheath $\rho_s = 2{,}500\,\text{kg/m}$, and support force **$f_0 = 2.5 \times 10^4\,\text{N/m}$ per single orbital ring** (Table 8, Note 3; $2 f_0 = 5.0 \times 10^4\,\text{N/m}$ total support, leaving $f_{\text{load}} = 2 f_0 - \rho_s g(H) = 27{,}637\,\text{N/m}$ for suspended ladders/payloads at $T_r = T_s = 0$). From Eq. (3), $2 \rho_r V_0^2 = R_c (2\rho_r g(H) + 2 f_0) = \mathbf{1.278 \times 10^{12}\,\text{N}}$ ($V_0 = 8{,}993\,\text{m/s}$). Birch's capped-tube Eq. (144) assumed $T_s = +2\rho_r V_0^2 = 1.28\,\text{TN}$; substituting $T_s = 2\rho_r V_0^2$ into Eq. (3) yields $2\rho_r g + \rho_s g + f_{\text{load}} = 0$—zero lift to hold up either the rings or the skyhooks.

---

## 2. Origin of the Eight Coupled Fourth-Order PDEs

In three dimensions, a single track–rotor pair has four transverse displacement fields perpendicular to the axial coordinate $x$:

- Rotor vertical (radial) $z_r(x, t)$ and lateral (north–south) $y_r(x, t)$;
- Sheath vertical $z_s(x, t)$ and lateral $y_s(x, t)$.

In Lofstrom's elevated return-track architecture (`ShortIntro`, 2022) and on the dual-rotor inclines (`launchloop.pdf`, §4/§12), the forward ($+v_r$) and return ($-v_r$) tracks share the suspension/guy-wire frame, giving **eight transverse fields** $(z_{r+}, y_{r+}, z_{s+}, y_{s+}, z_{r-}, y_{r-}, z_{s-}, y_{s-})$, each governed by a fourth-order Euler–Bernoulli beam operator in $x$. Nonlinearity enters through three mechanisms:

1. **2D airgap reluctance geometry:** With vertical gap $g_z = g_0 + z_r - z_s$ and lateral offset $g_y = y_r - y_s$ across pole width $W_P$ and total amp-turns $I(x, t) = I_0 + N_c i_c(x, t)$, the magnetic co-energy per unit length is
   $$W_{\text{mag}}^*(g_z, g_y, I) = \frac{\mu_0 I^2}{4 g_z}\, W_{\text{eff}}(g_z, g_y), \qquad W_{\text{eff}}(g_z, g_y) \approx W_P - \frac{g_y^2}{W_{\text{fringe}}(g_z)}, \tag{5}$$
   producing generalized forces $Q_{g_z} = +\partial W_{\text{mag}}^* / \partial g_z = -\mu_0 I^2 W_{\text{eff}} / (4 g_z^2) < 0$ (inward normal attraction of magnitude $F_z = -Q_{g_z} \propto I^2 / g_z^2$, Earnshaw-destabilizing in $z$) and passive fringing centering $Q_{g_y} = +\partial W_{\text{mag}}^* / \partial g_y \approx -\mu_0 I^2 g_y / (2 g_z W_{\text{fringe}})$ (passively restoring in $g_y$, though note that a symmetric single winding has zero first-order lateral current gain $\partial Q_{g_y}/\partial i_c|_{g_y=0} = 0$, so active lateral control requires differential left/right guideway coils, and $EI_y \ne EI_z$ for non-circular cross sections).
2. **Geometric axial-tension stretching:** Large transverse slope $(\partial_x z_s)^2 + (\partial_x y_s)^2$ stretches the sheath, augmenting tension by $\Delta T_s = E_s A_s \big[(\partial_x z_s)^2 + (\partial_x y_s)^2\big] / 2$ (the nonlinear thermalization mechanism observed on `NumericalSimulation`).
3. **Inclined guy-wire coupling:** Anchor cables leaving the sheath at elevation angle $\psi$ and out-of-plane angle $\Theta \approx 45^\circ$ (`launchloop.pdf` Eq. 43) couple $z_{s\pm}$ and $y_{s\pm}$.

Linearising around the symmetric equilibrium $(z_r, y_r, z_s, y_s) = \mathbf{0}$, $i_c = 0$ decouples the vertical ($z$) and lateral ($y$) subspaces up to optional guy-wire cross-stiffness. Both subspaces share the **identical moving-stream Euler–Bernoulli operator**, differing only in the sign of the open-loop magnetic gap stiffness!

---

## 3. Exact Linearised Electromechanical PDEs

### 3.1 Coordinate and sign conventions

Place $+x$ along the direction of rotor motion ($v_r > 0$) and $+z$ radially outward (upward), with the iron rotor suspended at nominal airgap $g_0$ **above** the stationary track magnet (`launchloop.pdf`, Fig. 2). Define:

- Instantaneous gap perturbation:
  $$\eta(x, t) \equiv z_r(x, t) - z_s(x, t), \qquad g(x, t) = g_0 + \eta(x, t). \tag{6}$$
  Collision with the magnet pole face occurs at $\eta = -g_0$; magnetic drop-away occurs for $\eta \gg g_0$.
- Convective (material) derivative following a rotor element:
  $$D_t \equiv \frac{\partial}{\partial t} + v_r \frac{\partial}{\partial x}, \qquad D_t^2 = \frac{\partial^2}{\partial t^2} + 2 v_r \frac{\partial^2}{\partial x \partial t} + v_r^2 \frac{\partial^2}{\partial x^2}. \tag{7}$$
- Linearised downward magnetic pull on the rotor (and equal upward pull on the sheath):
  $$F_{\text{mag}}(g_0 + \eta, I_0 + N_c i_c) = f_0 - \alpha_0 \eta + K_i i_c + O(\eta^2, i_c^2), \tag{8}$$
  where for Lofstrom's attractive ferromagnetic suspension ($f_0 = W_P \mu_0 I_0^2 / (4 g_0^2)$):
  $$\alpha_0 = \frac{2 f_0}{g_0} > 0 \quad (\text{Earnshaw negative stiffness}), \qquad K_i = \frac{2 f_0 N_c}{I_0} = \frac{W_P \mu_0 I_0 N_c}{2 g_0^2}. \tag{9}$$
  For the **lateral ($y$) channel** (passive fringing centering) or **Birch's repulsive superconducting suspension** ($F_{\text{rep}} = \mu_0 I_0^2 / (4\pi g)$, Part I Eq. 80), the open-loop magnetic gap stiffness reverses sign: replace $+\alpha_0 \eta$ in Eq. (10a) by $-\alpha_{\text{pos}} \eta$ with $\alpha_{\text{pos}} > 0$ ($\alpha_{\text{rep}} = f_0 / g_0$ for Birch's dipole sheet).

### 3.2 Coupled rotor–sheath–coil PDE system (Launch Loop vertical channel)

Subtracting the static equilibrium Eqs. (1)–(2), the linearised equations of motion for $z_r(x, t)$, $z_s(x, t)$, and control-winding current $i_c(x, t)$ per unit length are:

$$\rho_r \left(\frac{\partial^2 z_r}{\partial t^2} + 2 v_r \frac{\partial^2 z_r}{\partial x \partial t} + v_r^2 \frac{\partial^2 z_r}{\partial x^2}\right) + B_r \frac{\partial^4 z_r}{\partial x^4} - T_r \frac{\partial^2 z_r}{\partial x^2} = +\alpha_0 (z_r - z_s) - K_i i_c + f_{\text{ext}, r}, \tag{10a}$$

$$\rho_s \frac{\partial^2 z_s}{\partial t^2} + c_{\text{ext}} \frac{\partial z_s}{\partial t} + k_{\text{ext}} z_s + B_s \frac{\partial^4 z_s}{\partial x^4} - T_s \frac{\partial^2 z_s}{\partial x^2} = -\alpha_0 (z_r - z_s) + K_i i_c + f_{\text{ext}, s}, \tag{10b}$$

$$L'_c \frac{\partial i_c}{\partial t} + R'_c i_c - K_i \frac{\partial (z_r - z_s)}{\partial t} = v'_c(x, t). \tag{10c}$$

Here:
- $B_r = E_r I_r$ and $B_s = E_s I_s$ are the Euler–Bernoulli bending rigidities ($\text{N}\cdot\text{m}^2$);
- $k_{\text{ext}}, c_{\text{ext}} \ge 0$ represent distributed guy-wire / aerodynamic stiffness and damping on the sheath ($k_{\text{ext}} = c_{\text{ext}} = 0$ on a free span between discrete anchor cables);
- $L'_c = W_P \mu_0 N_c^2 / (2 g_0)$ and $R'_c$ are the control-coil inductance and resistance per unit track length, and $v'_c(x, t)$ is the applied coil voltage per unit length (for a lumped coil of length $\ell_c$, $L_c = \ell_c L'_c$, $R_c = \ell_c R'_c$, $V_c = \ell_c v'_c$, and force $\ell_c K_i i_c$). Note the minus sign on $-K_i \partial_t (z_r - z_s)$ in Eq. (10c): since $\Lambda' = \partial W_{\text{mag}}^* / \partial i_c = W_P \mu_0 N_c (I_0 + N_c i_c) / (2 g)$, widening the gap ($\eta = z_r - z_s > 0$) reduces flux linkage ($\delta \Lambda' = L'_c i_c - K_i \eta$).

#### Exact perturbation energy balance, reciprocity, and Lenz flux-pinning

Multiplying Eq. (10a) by $\partial_t z_r$, Eq. (10b) by $\partial_t z_s$, and Eq. (10c) by $i_c$ (using $v_r F_x + F_z D_t z_r = -f_0 \partial_t z_r$ for normal Maxwell traction on a tilted surface) yields the exact conserved/dissipated quadratic perturbation energy in the laboratory frame on a periodic or anchored domain:

$$\mathcal{E} = \frac{1}{2} \int \Big[\rho_r (\partial_t z_r)^2 + \rho_s (\partial_t z_s)^2 + (T_r - \rho_r v_r^2)(\partial_x z_r)^2 + T_s (\partial_x z_s)^2 + B_r (\partial_x^2 z_r)^2 + B_s (\partial_x^2 z_s)^2 + k_{\text{ext}} z_s^2 - \alpha_0 \eta^2 + L'_c i_c^2\Big]\, dx, \tag{11a}$$

$$\frac{d\mathcal{E}}{dt} = \int \Big[v'_c i_c - R'_c i_c^2 - c_{\text{ext}} (\partial_t z_s)^2 + f_{\text{ext},r} \partial_t z_r + f_{\text{ext},s} \partial_t z_s\Big]\, dx, \tag{11b}$$

where the mechanical and electrical transducer work terms $\pm K_i i_c \partial_t \eta$ cancel identically. Observe that $\mathcal{E}$ is **indefinite** for two distinct reasons: $-\alpha_0 \eta^2 < 0$ (Earnshaw potential well) and $(T_r - \rho_r v_r^2)(\partial_x z_r)^2 < 0$ (negative-energy supersonic rotor waves).

For an ideal high-permeability gap without leakage inductance, the electromechanical coupling constants satisfy the turn-independent identity:

$$\frac{K_i^2}{L'_c} \equiv \alpha_0 = \frac{2 f_0}{g_0}. \tag{11c}$$

*Flux-pinning check:* If a lossless control winding ($R'_c = 0$) is short-circuited ($v'_c = 0$), Eq. (10c) integrates to $i_c = +(K_i / L'_c)\eta$, so the net magnetic perturbation force on the rotor in Eq. (10a) is $(\alpha_0 - K_i^2 / L'_c)\eta \equiv 0$: Lenz's law holds trapped flux $\Lambda' = N_c B W_P$ constant across gap changes and eliminates Earnshaw's negative stiffness at frequencies $\omega \gg \omega_{RL} \equiv R'_c / L'_c$. At finite resistance ($v'_c = 0, R'_c > 0$), a shorted coil reduces the effective gap coefficient to $\alpha_0 \omega_{RL} / (s + \omega_{RL})$, slowing the $k = 0$ free-track growth rate from $80.65\,\text{s}^{-1}$ (open circuit, $i_c = 0$) to $52.92\,\text{s}^{-1}$ at $\omega_{RL} = 40\,\text{s}^{-1}$.

Notice also that in Eq. (10c), Faraday's law in the stationary track frame generates back-EMF proportional to the **Eulerian** gap rate $\partial_t (z_r - z_s)|_x$, not $D_t z_r - \partial_t z_s$. For a sinusoidal current perturbation producing incremental current-driven force amplitude $|\hat{f}_c| = K_i |\hat{\imath}_c|$ at angular frequency $\omega$, the self-inductive reactive VA per unit length (peak-phasor product; divide by $2$ for RMS sinusoidal VA) is

$$S'_{\text{ind}}(\omega) = |\omega| L'_c |\hat{\imath}_c|^2 = \frac{|\omega|}{\alpha_0} |\hat{f}_c|^2 = \frac{|\omega| g_0}{2 f_0} |\hat{f}_c|^2 \qquad (\text{independent of winding turn count } N_c), \tag{12}$$

while total terminal voltage is $(R'_c + i\omega L'_c)\hat{\imath}_c - i\omega K_i \hat{\eta}$ (so at the flux-pinning current $\hat{\imath}_c = (K_i / L'_c)\hat{\eta}$ the inductive and motional voltages cancel!).

### 3.3 Counter-rotating twin-ring PDE system (Birch Orbital Ring)

For Birch's continuous-skyhook Orbital Ring (two counter-rotating rings $z_{r+}, z_{r-}$ of density $\rho_r$ each at speeds $+V_0, -V_0$ levitated repulsively beneath a stationary superconducting skyhook winding $z_s$ with passive positive stiffness $\alpha_{\text{rep}} = f_0 / g_0 > 0$ per ring, plus optional upward active forces $f_{c\pm}$ on each ring):

$$\rho_r (\partial_t + V_0 \partial_x)^2 z_{r+} + B_r \partial_x^4 z_{r+} - T_r \partial_x^2 z_{r+} = -\alpha_{\text{rep}} (z_{r+} - z_s) + f_{c+}, \tag{13a}$$

$$\rho_r (\partial_t - V_0 \partial_x)^2 z_{r-} + B_r \partial_x^4 z_{r-} - T_r \partial_x^2 z_{r-} = -\alpha_{\text{rep}} (z_{r-} - z_s) + f_{c-}, \tag{13b}$$

$$\rho_s \partial_t^2 z_s + B_s \partial_x^4 z_s - T_s \partial_x^2 z_s = -\alpha_{\text{rep}} (2 z_s - z_{r+} - z_{r-}) - f_{c+} - f_{c-}. \tag{13c}$$

*(Note on planetary curvature $k = m / R_c$: at global ring scales $\lambda \sim 2\pi R_c$, full polar kinematics couple radial displacement $z_j$ and tangential displacement $u_j$ via $\delta a_r = D_j^2 z_j - 2 n_j D_j u_j - n_j^2 z_j$ with gravity gradient $-g'(R_c) z_j = +2 g z_j / R_c$, recovering Birch's uniform breathing frequency $\omega_0 = \sqrt{g / R_c} \approx 1.16 \times 10^{-3}\,\text{rad/s}$ at $m = 0$. The flat-tangent model in Eqs. 13a–c applies to sub-planetary wavelengths $\lambda \ll 2\pi R_c$, where $(V_0 k)^2 \gg g / R_c$.)*

---

## 4. Dispersion Relations and Analytical Regimes

Substituting plane waves $(z_r, z_s, i_c)^\top = (\hat{z}_r, \hat{z}_s, \hat{\imath}_c)^\top e^{i(\omega t - k x)}$ (so temporal stability requires $\operatorname{Im} \omega \ge 0$, while $\operatorname{Im} \omega < 0$ grows as $e^{|\operatorname{Im} \omega|\, t}$), define the structural dynamic stiffnesses:

$$P_r(\omega, k) \equiv -\rho_r (\omega - v_r k)^2 + T_r k^2 + B_r k^4, \tag{14a}$$

$$P_s(\omega, k) \equiv -\rho_s \omega^2 + i \omega c_{\text{ext}} + k_{\text{ext}} + T_s k^2 + B_s k^4. \tag{14b}$$

Suppose the voltage controller drives $v'_c(\omega, k) = G_{rs}(\omega, k) (\hat{z}_r - \hat{z}_s) + G_s(\omega, k) \hat{z}_s$. Eliminating $\hat{\imath}_c$ from Eq. (10c) yields the closed-loop magnetic force $\hat{f}_c = K_i \hat{\imath}_c$:

$$\hat{f}_c(\omega, k) = \frac{K_i\, G_{rs}(\omega, k) + i \omega K_i^2}{R'_c + i \omega L'_c}\, (\hat{z}_r - \hat{z}_s) + \frac{K_i\, G_s(\omega, k)}{R'_c + i \omega L'_c}\, \hat{z}_s \equiv \mathcal{K}_{rs}(\omega, k)(\hat{z}_r - \hat{z}_s) + \mathcal{K}_s(\omega, k) \hat{z}_s. \tag{15}$$

Eqs. (10a)–(10b) become the $2 \times 2$ algebraic system

$$\begin{bmatrix} P_r(\omega, k) + \mathcal{K}_{rs} - \alpha_0 & -(\mathcal{K}_{rs} - \alpha_0) + \mathcal{K}_s \\ -(\mathcal{K}_{rs} - \alpha_0) & P_s(\omega, k) + \mathcal{K}_{rs} - \alpha_0 - \mathcal{K}_s \end{bmatrix} \begin{bmatrix} \hat{z}_r \\ \hat{z}_s \end{bmatrix} = \mathbf{0}, \tag{16}$$

whose exact dispersion relation $\det \mathbf{D}(\omega, k) = 0$ simplifies (because internal forces cancel upon adding rows 1 and 2!) to the remarkably clean form:

$$P_r(\omega, k)\, P_s(\omega, k) + \big(\mathcal{K}_{rs}(\omega, k) - \alpha_0\big)\big(P_r(\omega, k) + P_s(\omega, k)\big) - \mathcal{K}_s(\omega, k)\, P_r(\omega, k) = 0. \tag{17}$$

### 4.1 Correction of Lofstrom's characteristic equation (Eq. 33)

Setting $B_r = B_s = T_r = T_s = k_{\text{ext}} = c_{\text{ext}} = 0$, $\mu = \rho_s / \rho_r$, $\omega_k = v_r k$, $\tilde{\alpha}_0 = \alpha_0 / \rho_r = 2 a_0 / g_0 > 0$, $a_{rs} = \mathcal{K}_{rs} / \rho_r$, and $a_s = \mathcal{K}_s / \rho_r$, we have $P_r = -\rho_r (\omega - \omega_k)^2$ and $P_s = -\rho_s \omega^2 = -\mu \rho_r \omega^2$, so Eq. (17) becomes:

$$\frac{a_{rs}(\omega, k) - \tilde{\alpha}_0}{a_s(\omega, k) + \mu \omega^2} = \frac{(\omega - \omega_k)^2}{\mu \omega^2 + (\omega - \omega_k)^2}, \qquad \frac{\hat{z}_r}{\hat{z}_s} = -\frac{\mu \omega^2}{(\omega - \omega_k)^2}. \tag{18}$$

Comparing Eq. (18) against Lofstrom's Eqs. (32)–(33) (`launchloop.pdf`, 1985 p. 13 / 2009 p. 17) exposes three linked errors in the published text:
1. Lofstrom's Eq. (32) drops the minus sign in $\hat{z}_r / \hat{z}_s = -\mu \omega^2 / (\omega - \omega_k)^2$ (required by center-of-mass momentum conservation $\rho_r D_t^2 z_r + \rho_s \partial_t^2 z_s = 0$).
2. Lofstrom's Eq. (33) writes $a_{rs} + a_0$ instead of $a_{rs} - \tilde{\alpha}_0$ on the left-hand side (stemming from an inverted Earnshaw sign in Eq. 23).
3. Most critically, Lofstrom's proposed track controller in Eq. (36), $a_s(\omega, k) = \tilde{\alpha}_0 (\omega / \omega_k)^2 + i c_4 \omega_k$, divides $\omega^2 \hat{z}_s \leftrightarrow -\ddot{z}_s$ by $\omega_k^2 = v_r^2 k^2$: in physical space $(x, t)$ this is **not** a local accelerometer measurement, as claimed on 2009 p. 18, but requires inverting $\partial_x^2$ (a global double spatial integral of $\ddot{z}_s$ across the entire $2{,}000\,\text{km}$ track at every control step).

### 4.2 Uncontrolled spectrum: open-circuit ($i_c = 0$) vs. shorted-coil ($v'_c = 0$)

1. **Open-circuit coils ($i_c = 0 \implies \mathcal{K}_{rs} = \mathcal{K}_s = 0$):** Eq. (17) becomes
   $$P_r(\omega, k) P_s(\omega, k) - \alpha_0 \big(P_r(\omega, k) + P_s(\omega, k)\big) = 0. \tag{19}$$
   - **Short-to-medium wavelengths / D-deflector ($k = 0$ gap mode):** On a free undamped sheath ($k_{\text{ext}} = 0$), two roots sit at the Earnshaw poles
     $$\omega_{\text{Earnshaw}}(0) = \pm i \sqrt{\frac{\alpha_0}{\rho_r}\left(1 + \frac{1}{\mu}\right)}, \tag{20}$$
     giving $\tau_{\text{gap}} = 12.40\,\text{ms}$ ($80\,\text{km}$ free track at $\rho_s = 7.1\,\text{kg/m}$, or $11.19\,\text{ms}$ for local track mass $4.0\,\text{kg/m}$), while on a rigidly braced deflector ($\mu, k_{\text{ext}} \to \infty$) $\tau_D = \sqrt{\rho_r / \alpha_0} = 188.98\,\mu\text{s}$ ($R_D = 14\,\text{km}$) and $123.72\,\mu\text{s}$ ($R_D = 6\,\text{km}$).
   - **Two distinct bending cutoffs (referring to different physical constraints):**
     * *Rigid-guideway Earnshaw gap cutoff* ($z_s = 0$, $T_r k^2 + B_r k^4 = \alpha_0$): at $T_r = 0$, $k_{c,\text{Earn}} = (\alpha_0 / B_r)^{1/4}$, giving $\lambda_{c,\text{Earn}} = 0.291\,\text{m}$ (1985 flat ribbon in D-magnet), $0.669\,\text{m}$ (2009 5-cm tube in 6 km ambit), and $7.31\,\text{m}$ (2009 tube on 80 km track).
     * *Rigidly locked Paidoussis firehose cutoff* ($\eta \equiv 0$ enforced across all $k$, $(B_r + B_s) k^2 = \frac{\mu}{1+\mu} \rho_r v_r^2 - T_r - T_s$):
       $$k_{c,\text{fire}} = \sqrt{\frac{\frac{\mu}{1+\mu}\rho_r v_r^2 - T_r - T_s}{B_r + B_s}}, \tag{21}$$
       which for $B_r = 2.51 \times 10^4\,\text{N}\cdot\text{m}^2$, $B_s = 2 B_r$, $T_r = 0$ on the 80 km track is $k_{c,\text{fire}} = \mathbf{74.0\,\text{m}^{-1}}$ ($\lambda_{c,\text{fire}} = 8.49\,\text{cm}$). As Eq. (23b) below shows, a compliant finite-bandwidth suspension decouples well before $k_{c,\text{fire}}$, so an active controller does **not** need to lock the gap up to $8.5\,\text{cm}$ wavelengths!

2. **Birch Continuous-Skyhook Orbital Ring ($\alpha_0 \to -\alpha_{\text{rep}} < 0$, $f_{c\pm} = 0$) and Two-Band Instability Spectrum:** Clearing denominators in Eqs. (13a)–(13c) (so zero-crossings of $P_{r\pm} + \alpha_{\text{rep}}$ are preserved) gives the exact 6th-order polynomial in $\omega$ (a real cubic in $\omega^2$ when $c_{\text{ext}} = 0$):
   $$P_s (P_{r+} + \alpha_{\text{rep}})(P_{r-} + \alpha_{\text{rep}}) + \alpha_{\text{rep}} P_{r+}(P_{r-} + \alpha_{\text{rep}}) + \alpha_{\text{rep}} P_{r-}(P_{r+} + \alpha_{\text{rep}}) = 0, \qquad P_{r\pm} = -\rho_r (\omega \mp V_0 k)^2 + T_r k^2 + B_r k^4. \tag{22}$$
   For Birch's Table 8 parameters ($f_0 = 25\,\text{kN/m}$ per ring, $g_0 = 5\,\text{cm} \implies \alpha_{\text{rep}} = 5.0 \times 10^5\,\text{N/m}^2$ per ring, $\rho_r = 7{,}900\,\text{kg/m}$, $\rho_s = 2{,}500\,\text{kg/m}$, $V_0 = 8{,}993\,\text{m/s}$, $\omega_{\text{susp}} = \sqrt{\alpha_{\text{rep}} / \rho_r} = 7.956\,\text{rad/s}$), the cubic in $\omega^2$ exhibits **four distinct wavelength regimes**:
   - **Short-wavelength soft-suspension isolation ($\lambda < 1.584\,\text{km}$):** All six frequencies $\omega(k)$ are real; the heavy rings fly ballistically past sheath ripples faster than the compliant $5\,\text{cm}$ magnetic cushion can deflect them.
   - **Oscillatory resonant-coupling band ($1.584\,\text{km} < \lambda < 3.425\,\text{km}$):** Complex-conjugate quartet $\omega = \pm\omega_R \pm i\sigma$ peaking at $\lambda = 2.131\,\text{km}$ with $\sigma_{\max} = \mathbf{4.368\,\text{s}^{-1}}$ ($e$-folding time **$229\,\text{ms}$**, $|\operatorname{Re} \omega| = 18.98\,\text{rad/s}$).
   - **Intermediate real window ($3.425\,\text{km} < \lambda < 7.102\,\text{km}$):** All six frequencies return to the real axis.
   - **Long-wavelength standing-wave ($\operatorname{Re} \omega = 0$) buckling band ($\lambda > 7.102\,\text{km}$, i.e. $V_0 |k| < \omega_{\text{susp}}$):** Purely imaginary non-oscillatory blowup peaking at $\lambda = 11.36\,\text{km}$ with $\sigma = \mathbf{2.736\,\text{s}^{-1}}$ ($e$-folding time **$365\,\text{ms}$**, $\operatorname{Re} \omega = 0$) and approaching the locked two-stream asymptote as $k \to 0$:
     $$\omega(k) = \pm i \sqrt{\frac{2 \rho_r V_0^2 - 2 T_r - T_s}{2 \rho_r + \rho_s}}\, |k| + O(k^3) \approx \pm i\, (8{,}356\,\text{m/s})\, |k|. \tag{23}$$

   For a single Launch Loop stream with constant net positive gap stiffness $\Delta K = K_p - \alpha_0 > 0$, $K_s = 0$, and $T_r = T_s = B_r = B_s = k_{\text{ext}} = 0$, dividing Eq. (18) by nonzero factors yields the exact **Buneman two-stream dispersion identity**:
   $$\frac{\omega_{s0}^2}{\omega^2} + \frac{\omega_{r0}^2}{(\omega - v_r k)^2} = 1, \qquad \omega_{s0} \equiv \sqrt{\frac{\Delta K}{\rho_s}}, \quad \omega_{r0} \equiv \sqrt{\frac{\Delta K}{\rho_r}}, \tag{23b}$$
   which is unstable **if and only if** $0 < |k| < k_{\text{Buneman}} \equiv v_r^{-1} (\omega_{s0}^{2/3} + \omega_{r0}^{2/3})^{3/2} = v_r^{-1} (1 + \mu^{-1/3})^{3/2} \sqrt{\Delta K / \rho_r}$, and has four real frequencies above $k_{\text{Buneman}}$.

---

## 5. Three Exact Obstructions for Internal Magnetic Control on a Free Span

Adding Eqs. (10a) and (10b) on a free span ($f_{\text{ext},r} = f_{\text{ext},s} = k_{\text{ext}} = c_{\text{ext}} = 0$) eliminates both $\alpha_0$ and the internal control current $i_c$ identically ($\rho_r D_t^2 z_r + B_r \partial_x^4 z_r - T_r \partial_x^2 z_r + \rho_s \partial_t^2 z_s + B_s \partial_x^4 z_s - T_s \partial_x^2 z_s = 0$). For any linear Fourier mode ($k \ne 0$, $P_r(\omega, k) \ne 0$):

$$P_r(\omega, k)\, \hat{z}_r + P_s(\omega, k)\, \hat{z}_s = 0 \implies \frac{\hat{\eta}}{\hat{z}_s} = \frac{\hat{z}_r - \hat{z}_s}{\hat{z}_s} = -\frac{P_r(\omega, k) + P_s(\omega, k)}{P_r(\omega, k)}. \tag{24}$$

1. **Modal Clearance Bound:** At long wavelengths ($B_{r,s} k^4 \ll \rho_r v_r^2 k^2$, $T_r = 0$, $t_s \equiv T_s / (\rho_r v_r^2) < \mu / (1 + \mu)$), any real-frequency mode $\omega = \xi v_r k$ ($\xi \in \mathbb{R} \setminus \{1\}$) satisfies
   $$\left|\frac{\hat{\eta}}{\hat{z}_s}\right| = 1 + \frac{\mu \xi^2 - t_s}{(\xi - 1)^2} \ge 1 - \frac{\mu t_s}{\mu - t_s} \qquad (\text{attained at } \xi = t_s / \mu). \tag{25}$$
   On the canonical 80 km track ($t_s = 8.50 \times 10^{-4}$, $\mu = 2.367$), $\min_{\xi \in \mathbb{R}} |\hat{\eta} / \hat{z}_s| = 0.99915$: any real sinusoidal sheath mode with peak amplitude $|\hat{z}_s| > g_0 / 0.99915 \approx 10.01\,\text{mm}$ exceeds the physical airgap. Stabilizing long-wavelength modes via internal magnetic reaction forces requires gap modulation at least as large as the sheath excursion itself (for Lofstrom's four undamped roots in Eq. 37 with $\mu = 2, \gamma = 0.05$, $|\hat{\eta}/\hat{z}_s|$ equals $1.071$ and $1.214$ on the slow pair and $8.822$ and $34.893$ on the fast pair).
2. **Long-Wave Impossibility of Gap + Inertial/Curvature Feedback ($\mathcal{K}_s = O(\omega^2, k^2, \omega)$):** If the controller on a free span lacks an Earth-frame DC position reference $z_s$ (using only gap $\eta$ and its derivatives, inertial sheath velocity/acceleration $\dot{z}_s, \ddot{z}_s$, and bounded local bending curvature $\partial_x^2 z_s$), while stabilizing $k = 0$ Earnshaw collapse with regular DC excess $\mathcal{K}_{rs}(0, 0) = K_p > \alpha_0$, then taking $k \to 0$ along an acoustic branch $\omega = \xi v_r k$ in Eq. (17) gives
   $$(K_p - \alpha_0)\big[\rho_r (\xi - 1)^2 + \rho_s \xi^2 - (T_r + T_s) / v_r^2\big] v_r^2 k^2 = O(k^3), \tag{26}$$
   whose leading wave speeds are **identical to the uncontrolled Paidoussis–Kelvin–Helmholtz firehose poles**:
   $$\omega(k) = \frac{1 \pm i \sqrt{\mu - (1 + \mu) (T_r + T_s) / (\rho_r v_r^2)}}{1 + \mu}\, v_r k + O(k^2). \tag{27}$$
3. **Low-$k$ vs. High-$k$ Contradiction for Constant Proportional Gains $(K_p, K_s)$:** Even with exact Earth-frame sheath position $z_s(x, t)$ ($\mathcal{K}_s = K_s$, $\mathcal{K}_{rs} - \alpha_0 = \Delta K > 0$), keeping the $k = 0$ optical gap frequency real requires $K_s / \Delta K < 1 + \mu$ (leaving a $k = 0$ centroid drift zero-mode), while real leading $k \to 0$ acoustic speeds at $T_r = 0$ require $K_s / \Delta K \ge 1 - \mu t_s / (\mu - t_s)$ ($K_s \ge \Delta K$ at $T_s = 0$). Conversely, in the membrane/zero-elasticity limit ($T_r = T_s = B_r = B_s = 0$) with $K_s > \Delta K$, rewriting Eq. (18) as $\mu \omega^2 [(\Delta K / \rho_r) / (\omega - \omega_k)^2 - 1] = (\Delta K / \rho_r)(K_s / \Delta K - 1) > 0$ proves that for **every** $v_r |k| \ge \sqrt{\Delta K / \rho_r}$ there is only one real root on each side of $\omega_k$, leaving a growing conjugate pair; with canonical Launch Loop elasticities ($T_s = 0.5\,\text{MN}$, $B_r, B_s \sim 10^4\,\text{N}\cdot\text{m}^2$), this mid-band instability persists across $v_r k \sim \sqrt{\Delta K / \rho_r}$ whenever $K_s - \Delta K$ exceeds $T_s \Delta K / (\rho_r v_r^2) \approx 8.5 \times 10^{-4}\,\Delta K$.

Whether distributed controllers with realistic spatial coupling, coil inductance, and loop delay can close this band—and at what sensor, voltage, and power cost—is analyzed quantitatively in `src/dispersion.py` and the controller synthesis that follows.
