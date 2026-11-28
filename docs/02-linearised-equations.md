# Linearised Equations for Sheath and Rotor in the Lofting Regime

This document derives from first principles the coupled electromechanical partial differential equations governing Keith Lofstrom's Launch Loop and Paul Birch's Orbital Ring in the lofting regime ($T_s + T_r < \rho_r v_r^2$), establishes the exact relationship between static lofting over planetary curvature and dynamic wave instability, corrects the sign and scaling errors in Lofstrom's 1985/2009 characteristic equation, and derives the full dispersion relations implemented in [`src/dispersion.py`](../src/dispersion.py).

---

## 1. Static Equilibrium and the Lofting–Compression Theorem

Consider a curved reference trajectory $\mathbf{R}_0(s)$ parameterized by arc-length $s$ in a vertical plane over a spherical gravitating body, with downward curvature $\kappa_0 = 1 / R_c > 0$ toward the planetary center:

- **Launch Loop cruise track ($H = 80\,\text{km}$, equatorial):** $R_c = R_E + H = 6{,}458.1\,\text{km}$, local gravitational acceleration $g(H) = g_0 (R_E / R_c)^2 = 9.565\,\text{m/s}^2$, equatorial Earth-surface rotation speed at altitude $V_{\text{eq}} = \Omega_E R_c = 470.9\,\text{m/s}$. For a track stationary relative to Earth's surface, its effective downward acceleration is $\tilde{g}_s = g(H) - V_{\text{eq}}^2 / R_c = 9.531\,\text{m/s}^2$. A prograde rotor moving at ground-relative speed $v_r = 14{,}000\,\text{m/s}$ has inertial speed $v_{r,\text{in}} = v_r + V_{\text{eq}} = 14{,}470.9\,\text{m/s}$ (retrograde: $-v_r + V_{\text{eq}} = -13{,}529.1\,\text{m/s}$).
- **Launch Loop D-deflector / ambit (horizontal plane):** $R_c = R_D = 14{,}000\,\text{m}$ (1985/2009) or $6{,}000\,\text{m}$ (2022 `ShortIntro`), with $g_\perp = 0$ in the plane of magnetic deflection.
- **Orbital Ring ($H = 300\,\text{km}$):** $R_c = R_E + H = 6{,}678.1\,\text{km}$, $g(H) = 8.942\,\text{m/s}^2$, closed periodic domain $s \in [0, 2\pi R_c)$, carrying two counter-rotating rings at inertial speeds $\pm V_0$.

Let $\rho_r$ and $\rho_s$ denote the linear mass densities ($\text{kg/m}$) of the rotor and stationary sheath/track, $T_r$ and $T_s$ their equilibrium axial tensions ($\text{N}$, positive in tension), $f_0 > 0$ the equilibrium inward magnetic coupling force per unit length ($\text{N/m}$, pulling the rotor radially inward and lifting the sheath radially outward), and $f_{\text{load}} \ge 0$ any net downward external load per unit length (suspended elevator/ladder payload or anchor-cable vertical preload).

Radial static force balance per unit length (outward/upward positive) on the rotor and on the sheath gives:

$$\text{Rotor:} \qquad \frac{\rho_r v_{r,\text{in}}^2 - T_r}{R_c} - \rho_r g(H) - f_0 = 0, \tag{1}$$

$$\text{Sheath:} \qquad +f_0 - \rho_s \tilde{g}_s - \frac{T_s}{R_c} - f_{\text{load}} = 0. \tag{2}$$

Adding (1) and (2) eliminates the internal magnetic force $f_0$ and yields the **Lofting–Compression Identity**:

$$\frac{\rho_r v_{r,\text{in}}^2 - (T_r + T_s)}{R_c} = \rho_r g(H) + \rho_s \tilde{g}_s + f_{\text{load}}. \tag{3}$$

> **Theorem 1 (Lofting vs. Passive Wave Stability).** *Any self-lofted momentum-supported arc ($\rho_r g(H) + \rho_s \tilde{g}_s + f_{\text{load}} > 0$) with downward curvature $1/R_c > 0$ satisfies*
> $$\Delta F_{\text{comp}} \equiv \rho_r v_{r,\text{in}}^2 - (T_r + T_s) = R_c \big(\rho_r g(H) + \rho_s \tilde{g}_s + f_{\text{load}}\big) > 0, \tag{4}$$
> *so total axial tension is strictly below stream thrust: $T_r + T_s < \rho_r v_{r,\text{in}}^2$.*

### Numerical check at the primary design points

1. **Lofstrom Launch Loop (80 km prograde track):** $\rho_r = 3.0\,\text{kg/m}$, $T_r = 0$ (sliding joints every $2\,\text{m}$). From Eq. (1),
   $$f_0 = 3.0 \times \left(\frac{14{,}470.9^2}{6.4581 \times 10^6} - 9.565\right) = \mathbf{68.58\,\text{N/m}},$$
   supporting $\rho_s = f_0 / \tilde{g}_s = \mathbf{7.20\,\text{kg/m}}$ at $T_s = 0$ (retrograde: $f_0 = 56.33\,\text{N/m}$, supporting $\mathbf{5.91\,\text{kg/m}}$, matching Lofstrom's `68.5 N/m`, `7.1 kg/m`, and `5.9 kg/m`). Actual track tension during launch cadence (`TrackTension`, 2017) is $T_s \approx 0.3\text{–}1.0\,\text{MN}$, whereas $\rho_r v_r^2 = \mathbf{588.0\,\text{MN}}$ ($T_s / (\rho_r v_r^2) \le 0.0017$). Tensioning the track to $T_s = \rho_r v_r^2$ would both require $\sim 470\,\text{kg/m}$ of Kevlar and exert a downward curvature load $T_s / R_c = 91.0\,\text{N/m}$ that cancels all upward lift.
2. **Birch Continuous-Skyhook Orbital Ring (1982 Part I, Table 8, $H = 300\,\text{km}$):** Two counter-rotating rings with $\rho_r = 7{,}900\,\text{kg/m}$ each ($2\rho_r = 15{,}800\,\text{kg/m}$), stationary skyhook sheath $\rho_s = 2{,}500\,\text{kg/m}$, support force $f_0 = 2.5 \times 10^4\,\text{N/m}$ ($f_{\text{load}} = f_0 - \rho_s g(H) = 2{,}645\,\text{N/m}$), $T_r = T_s = 0$. From Eq. (1), $2 \rho_r V_0^2 = R_c (2\rho_r g(H) + f_0) = \mathbf{1.110 \times 10^{12}\,\text{N}}$ ($V_0 = 8{,}383\,\text{m/s}$). Birch's capped-tube Eq. (144) assumed $T_s = +2\rho_r V_0^2 = 1.11\,\text{TN}$; substituting $T_s = 2\rho_r V_0^2$ into Eq. (3) yields $\rho_r g + \rho_s g + f_{\text{load}} = 0$—zero lift to hold up either the rings or the skyhooks.

---

## 2. Origin of the Eight Coupled Fourth-Order PDEs

In three dimensions, a single track–rotor pair has four transverse displacement fields perpendicular to the axial coordinate $x$:

- Rotor vertical (radial) $z_r(x, t)$ and lateral (north–south) $y_r(x, t)$;
- Sheath vertical $z_s(x, t)$ and lateral $y_s(x, t)$.

In Lofstrom's elevated return-track architecture (`ShortIntro`, 2022) and on the dual-rotor inclines (`launchloop.pdf`, §4/§12), the forward ($+v_r$) and return ($-v_r$) tracks share the suspension/guy-wire frame, giving **eight transverse fields** $(z_{r+}, y_{r+}, z_{s+}, y_{s+}, z_{r-}, y_{r-}, z_{s-}, y_{s-})$, each governed by a fourth-order Euler–Bernoulli beam operator in $x$. Nonlinearity enters through three mechanisms:

1. **2D airgap reluctance geometry:** With vertical gap $g_z = g_0 + z_r - z_s$ and lateral offset $g_y = y_r - y_s$ across pole width $W_P$ and total amp-turns $I(x, t) = I_0 + N_c i_c(x, t)$, the magnetic co-energy per unit length is
   $$W_{\text{mag}}^*(g_z, g_y, I) = \frac{\mu_0 I^2}{4 g_z}\, W_{\text{eff}}(g_z, g_y), \qquad W_{\text{eff}}(g_z, g_y) \approx W_P - \frac{g_y^2}{W_{\text{fringe}}(g_z)}, \tag{5}$$
   producing nonlinear normal attraction $F_z = -\partial W_{\text{mag}}^* / \partial g_z \propto I^2 / g_z^2$ (Earnshaw-destabilizing in $z$) and passive fringing centering $F_y = -\partial W_{\text{mag}}^* / \partial g_y$ (stabilizing in $g_y$, coupled quadratically to $g_z$ and $I$).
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

$$L'_c \frac{\partial i_c}{\partial t} + R'_c i_c + K_i \frac{\partial (z_r - z_s)}{\partial t} = v'_c(x, t). \tag{10c}$$

Here:
- $B_r = E_r I_r$ and $B_s = E_s I_s$ are the Euler–Bernoulli bending rigidities ($\text{N}\cdot\text{m}^2$);
- $k_{\text{ext}}, c_{\text{ext}} \ge 0$ represent distributed guy-wire / aerodynamic stiffness and damping on the sheath ($k_{\text{ext}} = c_{\text{ext}} = 0$ on the unguyed $2{,}000\,\text{km}$ cruise track at $80\,\text{km}$);
- $L'_c = W_P \mu_0 N_c^2 / (2 g_0)$ and $R'_c$ are the control-coil inductance and resistance per unit track length, and $v'_c(x, t)$ is the applied coil voltage per unit length.

#### Exact electromagnetic reciprocity and flux-pinning check

From Eq. (9) and $L'_c = W_P \mu_0 N_c^2 / (2 g_0)$, the electromechanical coupling constants satisfy the turn-independent identity:

$$\frac{K_i^2}{L'_c} \equiv \alpha_0 = \frac{2 f_0}{g_0}. \tag{11}$$

*Sanity check:* If a lossless control winding ($R'_c = 0$) is short-circuited ($v'_c = 0$), Eq. (10c) integrates to $i_c = -(K_i / L'_c)(z_r - z_s)$, so the net magnetic perturbation force on the rotor in Eq. (10a) is $(\alpha_0 - K_i^2 / L'_c)(z_r - z_s) \equiv 0$: constant trapped flux $\Lambda = B W_P$ holds $B$ constant across gap changes and eliminates Earnshaw's negative stiffness at frequencies $\omega \gg \omega_{RL} \equiv R'_c / L'_c$, while resistive flux decay re-exposes the Earnshaw pole at rate $\omega_{RL}$.

Notice also that in Eq. (10c), Faraday's law in the stationary track frame generates back-EMF proportional to the **Eulerian** gap rate $\partial_t (z_r - z_s)|_x$, not $D_t z_r - \partial_t z_s$: a static ripple frozen into the rotor ($z_r = z_0 \cos k(x - v_r t)$, $D_t z_r = 0$) sweeps past a fixed coil at frequency $\omega = v_r k$ and induces peak reactive VA per unit length

$$S'_{\text{coil}}(\omega) = \frac{\omega}{\alpha_0} f_c^2 = \frac{\omega g_0}{2 f_0} f_c^2 \qquad (\text{independent of winding turn count } N_c). \tag{12}$$

### 3.3 Counter-rotating twin-ring PDE system (Birch Orbital Ring)

For Birch's continuous-skyhook Orbital Ring (two counter-rotating rings $z_{r+}, z_{r-}$ of density $\rho_r$ each at speeds $+V_0, -V_0$ levitated repulsively inside a stationary sheath $z_s$ with passive positive stiffness $\alpha_{\text{rep}} = f_0 / g_0 > 0$ per ring, plus optional active coil forces $f_{c\pm}$):

$$\rho_r (\partial_t + V_0 \partial_x)^2 z_{r+} + B_r \partial_x^4 z_{r+} - T_r \partial_x^2 z_{r+} = -\alpha_{\text{rep}} (z_{r+} - z_s) + f_{c+}, \tag{13a}$$

$$\rho_r (\partial_t - V_0 \partial_x)^2 z_{r-} + B_r \partial_x^4 z_{r-} - T_r \partial_x^2 z_{r-} = -\alpha_{\text{rep}} (z_{r-} - z_s) + f_{c-}, \tag{13b}$$

$$\rho_s \partial_t^2 z_s + B_s \partial_x^4 z_s - T_s \partial_x^2 z_s = -\alpha_{\text{rep}} (2 z_s - z_{r+} - z_{r-}) - f_{c+} - f_{c-}. \tag{13c}$$

*(Note: on a full planetary circle $s \in [0, 2\pi R_c)$, orbital mechanics adds the $m = 0, 1$ Keplerian gravity-gradient term $+\omega_{\text{orb}}^2 z$ at $k \sim 1/R_c$, which shifts $\omega^2$ by $\sim 10^{-6}\,\text{s}^{-2}$—negligible for all wavelengths $\lambda \ll 2\pi R_c$, where $\gamma^2 \sim V_0^2 k^2$ dominates by $6$ to $14$ orders of magnitude.)*

---

## 4. Dispersion Relations and Analytical Regimes

Substituting plane waves $(z_r, z_s, i_c)^\top = (\hat{z}_r, \hat{z}_s, \hat{\imath}_c)^\top e^{i(\omega t - k x)}$ (so temporal stability requires $\operatorname{Im} \omega \ge 0$, while $\operatorname{Im} \omega < 0$ grows as $e^{|\operatorname{Im} \omega|\, t}$), define the structural dynamic stiffnesses:

$$P_r(\omega, k) \equiv -\rho_r (\omega - v_r k)^2 + T_r k^2 + B_r k^4, \tag{14a}$$

$$P_s(\omega, k) \equiv -\rho_s \omega^2 + i \omega c_{\text{ext}} + k_{\text{ext}} + T_s k^2 + B_s k^4. \tag{14b}$$

Suppose the voltage controller drives $v'_c(\omega, k) = G_{rs}(\omega, k) (\hat{z}_r - \hat{z}_s) + G_s(\omega, k) \hat{z}_s$. Eliminating $\hat{\imath}_c$ from Eq. (10c) yields the closed-loop magnetic force $\hat{f}_c = K_i \hat{\imath}_c$:

$$\hat{f}_c(\omega, k) = \frac{K_i\, G_{rs}(\omega, k) - i \omega K_i^2}{R'_c + i \omega L'_c}\, (\hat{z}_r - \hat{z}_s) + \frac{K_i\, G_s(\omega, k)}{R'_c + i \omega L'_c}\, \hat{z}_s \equiv \mathcal{K}_{rs}(\omega, k)(\hat{z}_r - \hat{z}_s) + \mathcal{K}_s(\omega, k) \hat{z}_s. \tag{15}$$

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

### 4.2 Uncontrolled open-loop spectrum ($v'_c = 0$)

1. **Open-circuit coils ($i_c = 0$, $\mathcal{K}_{rs} = \mathcal{K}_s = 0$):** Eq. (17) becomes
   $$P_r(\omega, k) P_s(\omega, k) - \alpha_0 \big(P_r(\omega, k) + P_s(\omega, k)\big) = 0. \tag{19}$$
   - **Short-to-medium wavelengths / D-deflector ($k \to 0$ gap mode):** Two roots sit near the Earnshaw poles
     $$\omega_{\text{Earnshaw}}(0) = \pm i \sqrt{\frac{\alpha_0}{\rho_r}\left(1 + \frac{1}{\mu}\right)}, \tag{20}$$
     giving $\tau_D = 189.0\,\mu\text{s}$ ($\mu \to \infty$ anchored D-magnet, $R_D = 14\,\text{km}$) and $\tau_{\text{gap}} = 12.40\,\text{ms}$ ($80\,\text{km}$ free track, $\mu = 2.37$).
   - **Two distinct bending cutoffs:**
     * *Earnshaw gap cutoff* (rigid track, $B_r k^4 = \alpha_0$): $k_{c,\text{Earn}} = (\alpha_0 / B_r)^{1/4}$, giving $\lambda_{c,\text{Earn}} = 0.291\,\text{m}$ (1985 flat ribbon in D-magnet), $0.669\,\text{m}$ (2009 5-cm tube in 6 km ambit), and $7.31\,\text{m}$ (2009 tube on 80 km track).
     * *Paidoussis firehose cutoff* (tightly coupled gap, $(B_r + B_s) k^2 = \frac{\mu}{1+\mu} \rho_r v_r^2 - T_s$):
       $$k_{c,\text{fire}} = \sqrt{\frac{\frac{\mu}{1+\mu}\rho_r v_r^2 - T_s}{B_r + B_s}}, \tag{21}$$
       which for $B_r = 2.51 \times 10^4\,\text{N}\cdot\text{m}^2$, $B_s = 2 B_r$ on the 80 km track is $k_{c,\text{fire}} = \mathbf{74.0\,\text{m}^{-1}}$ (**$\lambda_{c,\text{fire}} = 8.49\,\text{cm}$**, washboard frequency $v_r k_{c,\text{fire}} / (2\pi) = \mathbf{165\,\text{kHz}}$)—**two orders of magnitude shorter in wavelength** than the Earnshaw cutoff!

2. **Birch Continuous-Skyhook Orbital Ring ($\alpha_0 \to -\alpha_{\text{rep}} < 0$, $f_{c\pm} = 0$) and Soft-Suspension Isolation:** Eliminating $\hat{z}_{r\pm}$ from Eqs. (13a)–(13c) gives the 6th-order dispersion equation
   $$P_s + \frac{\alpha_{\text{rep}} P_{r+}}{P_{r+} + \alpha_{\text{rep}}} + \frac{\alpha_{\text{rep}} P_{r-}}{P_{r-} + \alpha_{\text{rep}}} = 0, \qquad P_{r\pm} = -\rho_r (\omega \mp V_0 k)^2 + B_r k^4. \tag{22}$$
   Because the $5\,\text{cm}$ repulsive superconducting gap is compliant ($\alpha_{\text{rep}} = f_0 / g_0 = 2.5 \times 10^5\,\text{N/m}^2$ per ring) while the $1\,\text{m}$-radius slag ring is heavy ($\rho_r = 7{,}900\,\text{kg/m}$), the natural suspension bounce frequency is $\omega_{\text{susp}} = \sqrt{\alpha_{\text{rep}} / \rho_r} = 5.63\,\text{rad/s}$ ($0.90\,\text{Hz}$). This creates a **soft-suspension isolation cutoff** at $\lambda_{\text{iso}} \approx 2.10\,\text{km}$ ($V_0 |k| \sim \omega_{\text{susp}}$):
   - For short wavelengths $\lambda < \lambda_{\text{iso}}$ (e.g. $\lambda = 1\,\text{km}$, where $V_0 k = 52.7\,\text{rad/s} \gg \omega_{\text{susp}}$), the fast rings fly ballistically past sheath ripples faster than the soft magnetic cushion can deflect them, so **all six roots $\omega(k)$ are real** even at zero bending stiffness!
   - For all long wavelengths $\lambda > \lambda_{\text{iso}}$ ($V_0 |k| \ll \omega_{\text{susp}}$, from $2.1\,\text{km}$ up to planetary scale), the rings track the sheath and Eq. (22) yields a **purely imaginary (standing-wave, absolute) instability**:
     $$\omega(k) = \pm i \sqrt{\frac{2 \rho_r V_0^2 - T_s}{2 \rho_r + \rho_s}}\, |k| + O(k^3). \tag{23}$$
     For Birch's Table 8 ring ($T_s = 0$), $\operatorname{Im} \omega = -7{,}789\,|k|\,\text{s}^{-1}$ at long wavelengths, peaking near $\lambda \approx 2.81\,\text{km}$ at $\sigma_{\max} = 3.09\,\text{s}^{-1}$ ($e$-folding time **$324\,\text{ms}$**, $\operatorname{Re} \omega = 0$, zero group velocity)—confirming why Birch had to withdraw Eq. (146) in 1989.

   The exact same Buneman two-stream plasma identity governs a single Launch Loop stream whenever active gap feedback creates net positive gap stiffness $\Delta K = K_p - \alpha_0 > 0$ with $K_s = 0$: setting $B = T = 0$ in Eq. (18) yields
   $$\frac{\omega_{s0}^2}{\omega^2} + \frac{\omega_{r0}^2}{(\omega - v_r k)^2} = 1, \qquad \omega_{s0} \equiv \sqrt{\frac{\Delta K}{\rho_s}}, \quad \omega_{r0} \equiv \sqrt{\frac{\Delta K}{\rho_r}}, \tag{23b}$$
   which is unstable **if and only if** $0 < |k| < k_{\text{Buneman}} \equiv v_r^{-1} (\omega_{s0}^{2/3} + \omega_{r0}^{2/3})^{3/2} = v_r^{-1} (1 + \mu^{-1/3})^{3/2} \sqrt{\Delta K / \rho_r}$, and passively decoupled above $k_{\text{Buneman}}$.

---

## 5. Three Exact Obstructions for Internal Magnetic Control

Adding Eqs. (10a) and (10b) with $f_{\text{ext},r} = f_{\text{ext},s} = k_{\text{ext}} = c_{\text{ext}} = 0$ eliminates both $\alpha_0$ and the control current $i_c$ identically:

$$P_r(\omega, k)\, \hat{z}_r + P_s(\omega, k)\, \hat{z}_s = 0 \implies \frac{\hat{\eta}}{\hat{z}_s} = \frac{\hat{z}_r - \hat{z}_s}{\hat{z}_s} = -\frac{P_r(\omega, k) + P_s(\omega, k)}{P_r(\omega, k)}. \tag{24}$$

Because Eq. (24) is a statement of transverse momentum conservation, **it holds for every internal magnetic control law**—linear or nonlinear, local or global, continuous or discrete:

1. **Modal Clearance Bound:** At long wavelengths ($B_{r,s} k^4 \ll \rho_r v_r^2 k^2$, $T_r = 0$), any neutral/real mode $\omega = \xi v_r k$ ($\xi \in \mathbb{R}$) satisfies
   $$\left|\frac{\hat{\eta}}{\hat{z}_s}\right| = \frac{\mu \xi^2 + (\xi - 1)^2 - T_s / (\rho_r v_r^2)}{(\xi - 1)^2} \ge 1 - \frac{T_s}{\rho_r v_r^2} \approx 0.999. \tag{25}$$
   Any sheath wave of amplitude $|\hat{z}_s| > g_0$ ($10\,\text{mm}$ on track, $1\,\text{mm}$ in D-deflector) **cannot** exist as a stable non-colliding mode under internal magnetic forces alone; stabilizing the firehose mode by pushing off the rotor requires gap modulation at least equal to the sheath excursion itself (for Lofstrom's $\mu = 2, \gamma = 0.05$ root placement in Eq. 35, $|\hat{\eta}/\hat{z}_s|$ reaches $1.17$ on the slow pair and $8.5\text{–}36$ on the fast pair!).
2. **Impossibility of Gap-Only + Local-Accelerometer Stabilization ($\mathcal{K}_s(0, 0) = 0$):** If the controller has no Earth-frame DC position reference $z_s$ (using only gap $\eta$, its derivatives, local sheath acceleration $\ddot{z}_s \leftrightarrow -\omega^2 \hat{z}_s$, and local bending strain $\partial_x^2 z_s \leftrightarrow -k^2 \hat{z}_s$, so $\mathcal{K}_s(\omega, k) = O(\omega^2, k^2)$), while stabilizing $k = 0$ Earnshaw collapse ($\mathcal{K}_{rs}(0, 0) = K_p > \alpha_0$), then taking $k \to 0$ with $\omega = \xi v_r k$ in Eq. (17) gives
   $$(K_p - \alpha_0)\big[\rho_r (\xi - 1)^2 + \rho_s \xi^2 - T_s / v_r^2\big] v_r^2 k^2 = O(k^4), \tag{26}$$
   whose roots are **identical to the uncontrolled Paidoussis–Kelvin–Helmholtz firehose poles**:
   $$\omega(k) = \frac{1 \pm i \sqrt{\mu - (1 + \mu) T_s / (\rho_r v_r^2)}}{1 + \mu}\, v_r k + O(k^2). \tag{27}$$
   Clamping the gap locally without an external position/curvature reference turns rotor + sheath into a single composite firehose cable.
3. **Incompatible Low-$k$ vs. High-$k$ Stiffness Inequalities for Local Constant-Gain Feedback:** Even if exact Earth-frame sheath position $z_s(x, t)$ **is** available locally ($\mathcal{K}_s(0, 0) = K_s > 0$, $\mathcal{K}_{rs}(0, 0) = K_p > \alpha_0$, $\Delta K \equiv K_p - \alpha_0 > 0$), stabilizing the $k \to 0$ two-stream wave requires $K_s > \Delta K$ (with $K_s < (1 + \mu)\Delta K$ to keep the $k = 0$ optical gap mode stable). Conversely, at shorter wavelengths $v_r k \ge \sqrt{\Delta K / \rho_r}$ where the fast rotor flies ballistically straight ($\hat{z}_r \to 0$), the sheath sees net static spring $\Delta K - K_s < 0$—an inverted pendulum! Formally, rewriting Eq. (18) as $\mu \omega^2 [1 - (\Delta K/\rho_r) / (\omega - \omega_k)^2] = (\Delta K - K_s)/\rho_r < 0$ shows by strict monotonicity on $(\omega_k - \sqrt{\Delta K/\rho_r}, \omega_k)$ and $(\omega_k, \omega_k + \sqrt{\Delta K/\rho_r})$ that whenever $v_r k \ge \sqrt{\Delta K / \rho_r}$ and $T_s k^2 + B_s k^4 < K_s - \Delta K$, **only two of the four roots are real**, leaving an unstable complex-conjugate band across mid-wavenumbers unless $(K_s - \Delta K)/\Delta K \lesssim T_s / (\rho_r v_r^2) \sim 10^{-3}$ (razor-thin gain margin!) or wavenumber-dependent / non-collocated damping is synthesized.

Whether distributed controllers with realistic spatial coupling, coil inductance, and loop delay can close this band—and at what sensor, voltage, and power cost—is analyzed quantitatively in `src/dispersion.py` and the controller synthesis that follows.
