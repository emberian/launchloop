/-
# LaunchLoop — Machine-Checked Electromechanical, Frame-Dissipation & Design-Space Theorems

Zero-dependency Lean 4.36.0 formalization of the core analytical results in `docs/02`–`docs/06`:
1. **Flux-Pinning & Earnshaw Cancellation (`docs/02` Eq. 11c, `docs/05` §4):**
   Exact conserved-linkage force law `f_pinned(g) = f_0 * ((1 + ell) / (1 + ell * (g / g_0)))^2`,
   exact gap-independent Earnshaw cancellation at zero leakage (`ell = 0`), strict negative-reluctance
   instability at fixed current, and exact rational secant/derivative stiffness attenuation `-2 * ell / (1 + ell)`.
2. **Two-Frame Passive Dissipation Threshold (`docs/06` §1):**
   Exact complex-root stability equivalence `u^2 < D^2 <-> b^2 * q^2 < (b + h)^2 * Omega^2` for
   `m * (d^2 + Omega^2) + (b + h) * d - i * b * q = 0`, plus the immediate corollary that pure
   lab-frame Eulerian damping (`h = 0, b > 0`) destabilizes every supersonic wave (`q^2 > Omega^2`).
3. **Rotor-Carried Quadrupole Loop Passivity (`docs/06` §1):**
   Zero steady axial drag (`F_x = 0`) and exact electromechanical energy dissipation
   `F_x * v_r + F_z * w_r + L * i * di = -R * i^2 <= 0` for a moving shorted loop in an `x`-uniform gradient.
4. **Movable Lofted-Span Long-Wave Buckling (`docs/02` §3, `docs/06` §1):**
   Exact discriminant instability `disc < 0 <-> T < Q - P^2 / M` on any unanchored span, certified on
   concrete Launch Loop Cruise (`80 km`) and Birch Twin-Ring Orbital Ring (`300 km`) parameters.
5. **Cauchy–Schwarz Lorentz–Joule EDS Heat Floor & SC Self-Mass Turn Radius (`docs/05` §§5–6):**
   Weighted cross-sectional Cauchy–Schwarz proof of `P' >= rho * F'^2 / (sigma * m_c * B_rms^2)` over
   arbitrary discrete current profiles (plus the `500 K` Al `6 km` turn refutation against `155 W/m`
   radiation), and exact cancellation of `w, m_r, mu_0` in `R >= 2 * eta_ret * rho_sc * v_r^2 / (zeta_m * eta_P * B * J_e)`.
6. **Nonlinear `1/g^2` Contiguous OPEN Dropout Separatrix (`docs/04` Theorem 1):**
   Exact saddle turn-around equivalence `eta_1 / g_0 <= (r - 1)^2 / (2 * r - 1)` for
   `r^2 = chi > 1` and exact continuity with `(chi - 2) / (chi + 2)` at `chi = 4`.
-/

namespace LaunchLoop

set_option autoImplicit false

/-! ## 0. Elementary Integral-Domain, Order & Division Lemmas over `Rat` -/

/-- `Rat` has no zero divisors (`a ≠ 0 → b ≠ 0 → a * b ≠ 0`). -/
theorem rat_mul_ne_zero {a b : Rat} (ha : a ≠ 0) (hb : b ≠ 0) : a * b ≠ 0 := by
  intro hz
  rcases Rat.mul_eq_zero.mp hz with h1 | h2
  · exact ha h1
  · exact hb h2

/-- Every rational square is nonnegative. -/
theorem rat_sq_nonneg (x : Rat) : 0 ≤ x * x := by
  by_cases h : 0 ≤ x
  · exact Rat.mul_nonneg h h
  · have hneg : 0 ≤ -x := by grind
    have heq : (-x) * (-x) = x * x := by grind
    rw [← heq]
    exact Rat.mul_nonneg hneg hneg

/-- Strict positivity of a nonzero rational square. -/
theorem rat_sq_pos {x : Rat} (hx : x ≠ 0) : 0 < x * x := by
  have hnn : 0 ≤ x * x := rat_sq_nonneg x
  have hne : x * x ≠ 0 := rat_mul_ne_zero hx hx
  grind

/-- Left cancellation of a positive factor in `≤`. -/
theorem rat_le_of_mul_le_mul_left {c x y : Rat} (hc : 0 < c) (h : c * x ≤ c * y) : x ≤ y :=
  Classical.byContradiction fun hnot => by
    have hlt : y < x := by grind
    have hdiff : 0 < x - y := by grind
    have hp : 0 < c * (x - y) := Rat.mul_pos hc hdiff
    grind

/-- Left cancellation of a positive factor in `<`. -/
theorem rat_lt_of_mul_lt_mul_left {c x y : Rat} (hc : 0 < c) (h : c * x < c * y) : x < y :=
  Classical.byContradiction fun hnot => by
    have hle : y ≤ x := by grind
    have hdiff : 0 ≤ x - y := by grind
    have hp : 0 ≤ c * (x - y) := Rat.mul_nonneg (by grind) hdiff
    grind

/-- Left multiplication by a nonnegative factor preserves `≤`. -/
theorem rat_mul_le_mul_left {c x y : Rat} (hc : 0 ≤ c) (h : x ≤ y) : c * x ≤ c * y := by
  have hdiff : 0 ≤ y - x := by grind
  have hp : 0 ≤ c * (y - x) := Rat.mul_nonneg hc hdiff
  grind

/-- Left multiplication by a positive factor preserves `<`. -/
theorem rat_mul_lt_mul_left {c x y : Rat} (hc : 0 < c) (h : x < y) : c * x < c * y := by
  have hdiff : 0 < y - x := by grind
  have hp : 0 < c * (y - x) := Rat.mul_pos hc hdiff
  grind

/-- Exact division-inequality equivalence `a / c ≤ b ↔ a ≤ b * c` for `0 < c`. -/
theorem rat_div_le_iff {a b c : Rat} (hc : 0 < c) : a / c ≤ b ↔ a ≤ b * c := by
  have hc_ne : c ≠ 0 := by grind
  have hcancel : c * (a / c) = a := by grind
  constructor
  · intro h
    have hm : c * (a / c) ≤ c * b := rat_mul_le_mul_left (by grind) h
    grind
  · intro h
    apply rat_le_of_mul_le_mul_left hc
    grind

/-- Exact division-inequality equivalence `a ≤ b / c ↔ a * c ≤ b` for `0 < c`. -/
theorem rat_le_div_iff {a b c : Rat} (hc : 0 < c) : a ≤ b / c ↔ a * c ≤ b := by
  have hc_ne : c ≠ 0 := by grind
  have hcancel : c * (b / c) = b := by grind
  constructor
  · intro h
    have hm : c * a ≤ c * (b / c) := rat_mul_le_mul_left (by grind) h
    grind
  · intro h
    apply rat_le_of_mul_le_mul_left hc
    grind

/-- Exact strict division-inequality equivalence `a < b / c ↔ a * c < b` for `0 < c`. -/
theorem rat_lt_div_iff {a b c : Rat} (hc : 0 < c) : a < b / c ↔ a * c < b := by
  have hc_ne : c ≠ 0 := by grind
  have hcancel : c * (b / c) = b := by grind
  constructor
  · intro h
    have hm : c * a < c * (b / c) := rat_mul_lt_mul_left hc h
    grind
  · intro h
    apply rat_lt_of_mul_lt_mul_left hc
    grind

/-- Exact strict division-inequality equivalence `a / c < b ↔ a < b * c` for `0 < c`. -/
theorem rat_div_lt_iff {a b c : Rat} (hc : 0 < c) : a / c < b ↔ a < b * c := by
  have hc_ne : c ≠ 0 := by grind
  have hcancel : c * (a / c) = a := by grind
  constructor
  · intro h
    have hm : c * (a / c) < c * b := rat_mul_lt_mul_left hc h
    grind
  · intro h
    apply rat_lt_of_mul_lt_mul_left hc
    grind

/-- For positive rationals `a, b > 0`, `a < b ↔ a * a < b * b`. -/
theorem rat_lt_iff_sq_lt {a b : Rat} (ha : 0 < a) (hb : 0 < b) :
    a < b ↔ a * a < b * b := by
  constructor
  · intro hab
    have hsum : 0 < b + a := by grind
    have hdiff : 0 < b - a := by grind
    have hprod : 0 < (b - a) * (b + a) := Rat.mul_pos hdiff hsum
    grind
  · intro hsq
    exact Classical.byContradiction fun hge => by
      have hle : b ≤ a := by grind
      have hsum : 0 ≤ a + b := by grind
      have hdiff : 0 ≤ a - b := by grind
      have hprod : 0 ≤ (a - b) * (a + b) := Rat.mul_nonneg hdiff hsum
      grind

/-! ## 1. Coenergy Reluctance, Persistent Flux Pinning & Earnshaw Cancellation -/

/-- Total cell inductance `L(g) = L_leak + L_g0 * g_0 / g` at mechanical gap `g`. -/
def cellInductance (L_leak L_g0 g_0 g : Rat) : Rat :=
  L_leak + L_g0 * g_0 / g

/-- Coenergy attractive magnetic force `F(g, I) = (L_g0 * g_0 / (2 * g^2)) * I^2`. -/
def coenergyForce (L_g0 g_0 g I : Rat) : Rat :=
  (L_g0 * g_0 * (I * I)) / (2 * (g * g))

/-- Under constant current `I_0 ≠ 0`, closing the gap (`0 < g_1 < g_2`) strictly increases
    attractive pull (`F(g_2, I_0) < F(g_1, I_0)`): the classical Earnshaw negative stiffness. -/
theorem fixed_current_earnshaw_destabilizing
    {L_g0 g_0 g_1 g_2 I_0 : Rat}
    (hL : 0 < L_g0) (hg0 : 0 < g_0) (hg1 : 0 < g_1) (hg12 : g_1 < g_2) (hI : I_0 ≠ 0) :
    coenergyForce L_g0 g_0 g_2 I_0 < coenergyForce L_g0 g_0 g_1 I_0 := by
  unfold coenergyForce
  have hg2 : 0 < g_2 := by grind
  have hg1_sq : 0 < g_1 * g_1 := Rat.mul_pos hg1 hg1
  have hg2_sq : 0 < g_2 * g_2 := Rat.mul_pos hg2 hg2
  have hsq : g_1 * g_1 < g_2 * g_2 := (rat_lt_iff_sq_lt hg1 hg2).mp hg12
  have hI2 : 0 < I_0 * I_0 := rat_sq_pos hI
  have hnum : 0 < L_g0 * g_0 * (I_0 * I_0) :=
    Rat.mul_pos (Rat.mul_pos hL hg0) hI2
  have hd1 : 0 < 2 * (g_1 * g_1) := Rat.mul_pos (by decide) hg1_sq
  have hd2 : 0 < 2 * (g_2 * g_2) := Rat.mul_pos (by decide) hg2_sq
  rw [rat_div_lt_iff hd2]
  have hcancel : (L_g0 * g_0 * (I_0 * I_0) / (2 * (g_1 * g_1))) * (2 * (g_2 * g_2)) =
      (L_g0 * g_0 * (I_0 * I_0) * (2 * (g_2 * g_2))) / (2 * (g_1 * g_1)) := by
    grind
  rw [hcancel, rat_lt_div_iff hd1]
  exact rat_mul_lt_mul_left hnum (by grind)

/-- Exact conserved-linkage force law for a lossless (`R = 0`) persistent winding (`docs/05` §4):
    if `L(g) * I = L(g_0) * I_0`, `L_leak = ell * L_g0`, and `g = x * g_0`, then
    `F(g, I) = f_0 * ((1 + ell) / (1 + ell * x))^2` where `f_0 = coenergyForce L_g0 g_0 g_0 I_0`. -/
theorem flux_pinned_force_law
    {L_g0 g_0 x ell I_0 I : Rat}
    (hL : L_g0 ≠ 0) (hg0 : g_0 ≠ 0) (hx : x ≠ 0) (hden : 1 + ell * x ≠ 0)
    (hlink : cellInductance (ell * L_g0) L_g0 g_0 (x * g_0) * I =
             cellInductance (ell * L_g0) L_g0 g_0 g_0 * I_0) :
    coenergyForce L_g0 g_0 (x * g_0) I =
      coenergyForce L_g0 g_0 g_0 I_0 * (((1 + ell) / (1 + ell * x)) * ((1 + ell) / (1 + ell * x))) := by
  unfold cellInductance at hlink
  unfold coenergyForce
  have hxg0 : x * g_0 ≠ 0 := rat_mul_ne_zero hx hg0
  have hg02 : g_0 * g_0 ≠ 0 := rat_mul_ne_zero hg0 hg0
  have hxg02 : (x * g_0) * (x * g_0) ≠ 0 := rat_mul_ne_zero hxg0 hxg0
  have h2g02 : 2 * (g_0 * g_0) ≠ 0 := rat_mul_ne_zero (by decide) hg02
  have h2xg02 : 2 * ((x * g_0) * (x * g_0)) ≠ 0 := rat_mul_ne_zero (by decide) hxg02
  -- Simplify `L(x * g_0) * I = L_g0 * ((ell * x + 1) / x) * I`:
  have hI : (1 + ell * x) * I = x * (1 + ell) * I_0 := by
    have hmul : x * ((ell * L_g0 + L_g0 * g_0 / (x * g_0)) * I) =
                x * ((ell * L_g0 + L_g0 * g_0 / g_0) * I_0) := congrArg (fun z => x * z) hlink
    have hstep : L_g0 * ((1 + ell * x) * I - x * (1 + ell) * I_0) = 0 := by grind
    rcases Rat.mul_eq_zero.mp hstep with hL0 | hdiff
    · exact False.elim (hL hL0)
    · grind
  grind

/-- Exact zero-leakage (`ell = 0`) Earnshaw cancellation (`docs/02` Eq. 11c):
    a lossless shorted winding with zero leakage produces identically constant force `f_0`
    at EVERY nonzero gap `g = x * g_0`, cancelling `1/g^2` negative stiffness completely. -/
theorem zero_leakage_cancels_earnshaw_identically
    {L_g0 g_0 x I_0 I : Rat}
    (hL : L_g0 ≠ 0) (hg0 : g_0 ≠ 0) (hx : x ≠ 0)
    (hlink : cellInductance 0 L_g0 g_0 (x * g_0) * I = cellInductance 0 L_g0 g_0 g_0 * I_0) :
    coenergyForce L_g0 g_0 (x * g_0) I = coenergyForce L_g0 g_0 g_0 I_0 := by
  have hlink0 : cellInductance (0 * L_g0) L_g0 g_0 (x * g_0) * I =
                cellInductance (0 * L_g0) L_g0 g_0 g_0 * I_0 := by
    unfold cellInductance at *
    grind
  have hpin := flux_pinned_force_law (ell := 0) hL hg0 hx (by grind) hlink0
  grind

/-- Exact algebraic stiffness-attenuation identity around `x = 1`:
    for normalized pinned force `phi(1 + h) = ((1 + ell) / (1 + ell * (1 + h)))^2`,
    the difference quotient `(phi(1 + h) - 1) / h` equals `-2 * ell / (1 + ell)` plus an `O(h)` remainder,
    proving exact linearized slope `-2 * f_0 * ell / (1 + ell)` (`101x` reduction at `ell = 1/100`). -/
theorem flux_pinned_slope_attenuation
    (ell h : Rat) (h1 : 1 + ell ≠ 0) (h2 : 1 + ell * (1 + h) ≠ 0) (hh : h ≠ 0) :
    ((((1 + ell) / (1 + ell * (1 + h))) * ((1 + ell) / (1 + ell * (1 + h))) - 1) / h)
      + (2 * ell) / (1 + ell)
    = (ell * ell * h * (3 + 3 * ell + 2 * ell * h)) /
        ((1 + ell) * ((1 + ell * (1 + h)) * (1 + ell * (1 + h)))) := by
  let u : Rat := 1 + ell * (1 + h)
  have hu : u ≠ 0 := h2
  have hu2 : u * u ≠ 0 := rat_mul_ne_zero hu hu
  have h1u2 : (1 + ell) * (u * u) ≠ 0 := rat_mul_ne_zero h1 hu2
  have hstep1 :
      (((1 + ell) / u) * ((1 + ell) / u) - 1) =
        ((1 + ell) * (1 + ell) - u * u) / (u * u) := by
    grind
  have hnum : (1 + ell) * (1 + ell) - u * u = -h * ell * (2 + 2 * ell + ell * h) := by
    dsimp [u]
    grind
  have hstep2 :
      (((1 + ell) / u) * ((1 + ell) / u) - 1) / h =
        (-ell * (2 + 2 * ell + ell * h)) / (u * u) := by
    rw [hstep1, hnum]
    grind
  change (((((1 + ell) / u) * ((1 + ell) / u) - 1) / h) + (2 * ell) / (1 + ell) =
          (ell * ell * h * (3 + 3 * ell + 2 * ell * h)) / ((1 + ell) * (u * u)))
  rw [hstep2]
  have hstep3 :
      (-ell * (2 + 2 * ell + ell * h)) / (u * u) + (2 * ell) / (1 + ell) =
        ((1 + ell) * (-ell * (2 + 2 * ell + ell * h)) + (2 * ell) * (u * u)) /
          ((1 + ell) * (u * u)) := by
    grind
  rw [hstep3]
  have htop :
      (1 + ell) * (-ell * (2 + 2 * ell + ell * h)) + (2 * ell) * (u * u) =
        ell * ell * h * (3 + 3 * ell + 2 * ell * h) := by
    dsimp [u]
    clear hstep1 hnum hstep2 hstep3 h1u2 hu2 hu h1 h2 hh
    grind
  rw [htop]

/-! ## 2. Two-Frame Passive Dissipation Theorem (`docs/06` §1) -/

/-- Exact finite-loss two-frame stability theorem (`docs/06` §1):
    For `s_± = -i q - D ± (u + i v)` solving `m * (d^2 + Omega^2) + (b + h) * d - i * b * q = 0`
    with `D = (b + h) / (2 * m) > 0`, `m > 0`, and `Omega > 0`, the complex square-root equations are
    `u^2 - v^2 = D^2 - Omega^2` and `2 * u * v = b * q / m`.
    Then strict modal decay `u^2 < D^2` (`max Re s < 0`) holds IF AND ONLY IF
    `b^2 * q^2 < (b + h)^2 * Omega^2` (`b |v_r k| < (b + h) Omega(k)`). -/
theorem two_frame_passive_stability_exact
    {m Omega b h q D u v : Rat}
    (hm : 0 < m) (hOmega : 0 < Omega) (hD_def : D = (b + h) / (2 * m))
    (hre : u * u - v * v = D * D - Omega * Omega)
    (him : 2 * u * v = (b * q) / m) :
    u * u < D * D ↔ (b * b) * (q * q) < ((b + h) * (b + h)) * (Omega * Omega) := by
  have hm_ne : m ≠ 0 := by grind
  have h2m_ne : 2 * m ≠ 0 := by grind
  have hm2_pos : 0 < m * m := Rat.mul_pos hm hm
  have hm2_ne : m * m ≠ 0 := by grind
  have him_clear : 2 * m * u * v = b * q := by
    have hm1 : m * (2 * u * v) = m * ((b * q) / m) := congrArg (fun z => m * z) him
    grind
  have hD_clear : 2 * m * D = b + h := by
    have hm1 : (2 * m) * D = (2 * m) * ((b + h) / (2 * m)) := congrArg (fun z => (2 * m) * z) hD_def
    grind
  have h4uv : 4 * (m * m) * (u * u) * (v * v) = (b * b) * (q * q) := by
    have hsq : (2 * m * u * v) * (2 * m * u * v) = (b * q) * (b * q) :=
      congrArg (fun z => z * z) him_clear
    grind
  have hD2 : 4 * (m * m) * (D * D) = (b + h) * (b + h) := by
    have hsq : (2 * m * D) * (2 * m * D) = (b + h) * (b + h) :=
      congrArg (fun z => z * z) hD_clear
    grind
  have hfactor :
      (b * b) * (q * q) - ((b + h) * (b + h)) * (Omega * Omega) =
        4 * (m * m) * (u * u + Omega * Omega) * (u * u - D * D) := by
    grind
  have hm4 : 0 < 4 * (m * m) := Rat.mul_pos (by decide) hm2_pos
  have huO : 0 < u * u + Omega * Omega := by
    have hu2 : 0 ≤ u * u := rat_sq_nonneg u
    have hO2 : 0 < Omega * Omega := Rat.mul_pos hOmega hOmega
    grind
  have hpos_coeff : 0 < 4 * (m * m) * (u * u + Omega * Omega) := Rat.mul_pos hm4 huO
  constructor
  · intro hlt
    have hp : 0 < 4 * (m * m) * (u * u + Omega * Omega) * (D * D - u * u) :=
      Rat.mul_pos hpos_coeff (by grind)
    grind
  · intro hlt
    exact Classical.byContradiction fun hge => by
      have hnn : 0 ≤ u * u - D * D := by grind
      have hprod : 0 ≤ 4 * (m * m) * (u * u + Omega * Omega) * (u * u - D * D) :=
        Rat.mul_nonneg (by grind) hnn
      grind

/-- Corollary (`docs/03` §2.1): Pure stationary Eulerian damping (`h = 0, b > 0`) strictly
    destabilizes (`D^2 < u^2`) EVERY supersonic negative-energy mode (`Omega^2 < q^2`). -/
theorem eulerian_damping_destabilizes_supersonic
    {m Omega b q D u v : Rat}
    (hm : 0 < m) (hOmega : 0 < Omega) (hb : 0 < b)
    (hD_def : D = b / (2 * m))
    (hre : u * u - v * v = D * D - Omega * Omega)
    (him : 2 * u * v = (b * q) / m)
    (hsup : Omega * Omega < q * q) :
    D * D < u * u := by
  have hD0 : D = (b + 0) / (2 * m) := by grind
  have hiff := two_frame_passive_stability_exact (h := 0) hm hOmega hD0 hre him
  have hb2 : 0 < b * b := Rat.mul_pos hb hb
  have hviol : ((b + 0) * (b + 0)) * (Omega * Omega) < (b * b) * (q * q) := by
    have hm1 : (b * b) * (Omega * Omega) < (b * b) * (q * q) := rat_mul_lt_mul_left hb2 hsup
    grind
  exact Classical.byContradiction fun hnot => by
    by_cases heq : u * u = D * D
    · -- If `u^2 = D^2`, the factorization forces `(b*b)*(q*q) = (b*b)*(Omega*Omega)`, contradiction!
      have hm_ne : m ≠ 0 := by grind
      have him_clear : 2 * m * u * v = b * q := by
        have hm1 : m * (2 * u * v) = m * ((b * q) / m) := congrArg (fun z => m * z) him
        grind
      have hD_clear : 2 * m * D = b := by
        have hm1 : (2 * m) * D = (2 * m) * (b / (2 * m)) := congrArg (fun z => (2 * m) * z) hD_def
        grind
      have h4uv : 4 * (m * m) * (u * u) * (v * v) = (b * b) * (q * q) := by
        have hsq := congrArg (fun z => z * z) him_clear
        grind
      have hD2 : 4 * (m * m) * (D * D) = b * b := by
        have hsq := congrArg (fun z => z * z) hD_clear
        grind
      grind
    · have hlt : u * u < D * D := by grind
      have hok := hiff.mp hlt
      grind

/-! ## 3. Rotor-Carried Shorted Damper Loop in an `x`-Uniform Quadrupole (`docs/06` §1) -/

/-- A rotor-carried shorted loop (`L * di + R * i = -H * w_r`) in an `x`-uniform external
    flux linkage (`dPhi_dx = 0, dPhi_dz = H`) experiences zero axial drag (`F_x = 0`) and
    strictly dissipates transverse + magnetic energy at `-R * i^2 <= 0`. -/
theorem moving_quadrupole_loop_zero_drag_and_passive
    {R L H v_r w_r i di : Rat}
    (hR : 0 ≤ R)
    (hfaraday : L * di + R * i = -H * w_r) :
    (i * (0 : Rat) = 0) ∧
    ((i * (0 : Rat)) * v_r + (i * H) * w_r + L * i * di = -(R * (i * i))) ∧
    ((i * (0 : Rat)) * v_r + (i * H) * w_r + L * i * di ≤ 0) := by
  have heq : (i * (0 : Rat)) * v_r + (i * H) * w_r + L * i * di = -(R * (i * i)) := by grind
  refine ⟨by grind, heq, ?_⟩
  have hi2 : 0 ≤ i * i := rat_sq_nonneg i
  have hRi2 : 0 ≤ R * (i * i) := Rat.mul_nonneg hR hi2
  grind

/-! ## 4. Movable Lofted-Span Long-Wave Buckling (`docs/06` §1) -/

/-- Reduced discriminant `P^2 - M * (Q - T)` of the summed long-wave characteristic quadratic
    `M * c^2 - 2 * P * c + (Q - T) = 0`. Negative discriminant means complex-conjugate wave speeds
    `c`, hence linear-in-`|k|` buckling instability regardless of internal rotor–sheath damping. -/
def longWaveDiscriminant (M P Q T : Rat) : Rat :=
  P * P - M * (Q - T)

theorem lofted_sheath_buckles_iff
    {M P Q T : Rat} (hM : 0 < M) :
    longWaveDiscriminant M P Q T < 0 ↔ T < Q - (P * P) / M := by
  unfold longWaveDiscriminant
  have hrewrite : Q - (P * P) / M = (M * Q - P * P) / M := by grind
  rw [hrewrite, rat_lt_div_iff hM]
  grind

/-- Concrete verification on Lofstrom's `80 km` Launch Loop cruise track (`m_r = 3`, `m_s = 7.1`,
    `v_r = 14000`, `T_s = 500 kN`): `T_crit = Q - P^2 / M > 413.34 MN > 0.50 MN`, so long waves buckle. -/
theorem launch_loop_cruise_longwave_unstable :
    ((3 : Rat) * 14000 * 14000) - (((3 : Rat) * 14000) * ((3 : Rat) * 14000)) / (71 / 10 + 3) > 413340000 ∧
    longWaveDiscriminant (71 / 10 + 3) (3 * 14000) (3 * 14000 * 14000) 500000 < 0 := by
  unfold longWaveDiscriminant
  grind

/-- Concrete verification on Birch's Twin-Ring Orbital Ring (`m_1 = m_2 = 7900`,
    `v_1 = +8992.8`, `v_2 = -8992.8`, `m_s = 2500`, `T = 0`): net momentum `P = 0` and
    `Q > 1.277 TN`, so `longWaveDiscriminant < 0`. -/
theorem birch_ors_longwave_unstable :
    ((7900 : Rat) * (89928 / 10) + 7900 * (-(89928 / 10)) = 0) ∧
    ((7900 : Rat) * (89928 / 10) * (89928 / 10) + 7900 * (-(89928 / 10)) * (-(89928 / 10)) > 1277000000000) ∧
    longWaveDiscriminant (2500 + 2 * 7900) 0
      (7900 * (89928 / 10) * (89928 / 10) + 7900 * (-(89928 / 10)) * (-(89928 / 10))) 0 < 0 := by
  unfold longWaveDiscriminant
  grind

/-! ## 5. Cauchy–Schwarz Lorentz–Joule Normal-Conductor Heat Floor & SC Self-Mass Radius (`docs/05` §§5–6) -/

/-- Weighted cross-sectional inner product `∑ w_k * a_k * b_k` for finite current/field filaments. -/
def weightedInner : List (Rat × Rat × Rat) → Rat
  | [] => 0
  | (w, a, b) :: rest => w * a * b + weightedInner rest

/-- Weighted cross-sectional norm squared `∑ w_k * x_k^2`. -/
def weightedSqA : List (Rat × Rat × Rat) → Rat
  | [] => 0
  | (w, a, _) :: rest => w * (a * a) + weightedSqA rest

def weightedSqB : List (Rat × Rat × Rat) → Rat
  | [] => 0
  | (w, _, b) :: rest => w * (b * b) + weightedSqB rest

/-- Nonnegative area-weight predicate `∀ (w, _, _) ∈ xs, 0 ≤ w`. -/
def NonnegWeights : List (Rat × Rat × Rat) → Prop
  | [] => True
  | (w, _, _) :: rest => 0 ≤ w ∧ NonnegWeights rest

theorem weightedSqA_nonneg : ∀ (xs : List (Rat × Rat × Rat)), NonnegWeights xs → 0 ≤ weightedSqA xs
  | [], _ => by simp [weightedSqA]
  | (w, a, _) :: rest, ⟨hw, hrest⟩ => by
    simp only [weightedSqA]
    have ha2 : 0 ≤ a * a := rat_sq_nonneg a
    have hterm : 0 ≤ w * (a * a) := Rat.mul_nonneg hw ha2
    have hind : 0 ≤ weightedSqA rest := weightedSqA_nonneg rest hrest
    grind

theorem weightedSqB_nonneg : ∀ (xs : List (Rat × Rat × Rat)), NonnegWeights xs → 0 ≤ weightedSqB xs
  | [], _ => by simp [weightedSqB]
  | (w, _, b) :: rest, ⟨hw, hrest⟩ => by
    simp only [weightedSqB]
    have hb2 : 0 ≤ b * b := rat_sq_nonneg b
    have hterm : 0 ≤ w * (b * b) := Rat.mul_nonneg hw hb2
    have hind : 0 ≤ weightedSqB rest := weightedSqB_nonneg rest hrest
    grind

/-- Exact weighted Cauchy–Schwarz inequality `(∑ w_k J_k B_k)^2 ≤ (∑ w_k J_k^2) * (∑ w_k B_k^2)`
    for arbitrary multi-filament / finite-element cross-sections. -/
theorem weighted_cauchy_schwarz :
    ∀ (xs : List (Rat × Rat × Rat)), NonnegWeights xs →
      weightedInner xs * weightedInner xs ≤ weightedSqA xs * weightedSqB xs
  | [], _ => by simp [weightedInner, weightedSqA, weightedSqB]
  | (w, a, b) :: rest, ⟨hw, hrest⟩ => by
    simp only [weightedInner, weightedSqA, weightedSqB]
    have hind := weighted_cauchy_schwarz rest hrest
    have hA_nn := weightedSqA_nonneg rest hrest
    have hB_nn := weightedSqB_nonneg rest hrest
    by_cases hB0 : weightedSqB rest = 0
    · have hI2 : weightedInner rest * weightedInner rest ≤ 0 := by grind
      have hI0 : weightedInner rest = 0 :=
        Classical.byContradiction fun hne => by
          have hp := rat_sq_pos hne
          grind
      have hb2 : 0 ≤ b * b := rat_sq_nonneg b
      have hwbA : 0 ≤ weightedSqA rest * (w * (b * b)) :=
        Rat.mul_nonneg hA_nn (Rat.mul_nonneg hw hb2)
      rw [hB0, hI0]
      have hwa2b2 : (w * a * b + 0) * (w * a * b + 0) = (w * (a * a)) * (w * (b * b)) := by grind
      grind
    · have hB_pos : 0 < weightedSqB rest := by grind
      have hdiff_AB : 0 ≤ weightedSqA rest * weightedSqB rest - weightedInner rest * weightedInner rest := by grind
      have hsq1 : 0 ≤ (a * weightedSqB rest - b * weightedInner rest) *
                      (a * weightedSqB rest - b * weightedInner rest) := rat_sq_nonneg _
      have hb2 : 0 ≤ b * b := rat_sq_nonneg b
      have hsq2 : 0 ≤ (b * b) * (weightedSqA rest * weightedSqB rest - weightedInner rest * weightedInner rest) :=
        Rat.mul_nonneg hb2 hdiff_AB
      have hquad_B : 0 ≤ weightedSqB rest * (a * a * weightedSqB rest -
                          2 * a * b * weightedInner rest +
                          b * b * weightedSqA rest) := by
        grind
      have hquad : 0 ≤ a * a * weightedSqB rest - 2 * a * b * weightedInner rest + b * b * weightedSqA rest := by
        apply rat_le_of_mul_le_mul_left hB_pos
        grind
      have hw_quad : 0 ≤ w * (a * a * weightedSqB rest - 2 * a * b * weightedInner rest + b * b * weightedSqA rest) :=
        Rat.mul_nonneg hw hquad
      grind

/-- Topology-independent Lorentz–Joule normal-conductor heat floor (`docs/05` §5):
    For any cross-sectional current distribution `(w_k, J_k, B_k)` with `P_ohm = (∑ w_k J_k^2) / sigma`,
    `F_lift = ∑ w_k J_k B_k`, and field integral `∑ w_k B_k^2 ≤ (m_c / rho) * B_rms^2`,
    `P_ohm ≥ rho * F_lift^2 / (sigma * m_c * B_rms^2)`. -/
theorem lorentz_joule_heat_floor
    (xs : List (Rat × Rat × Rat))
    {sigma rho m_c B_rms : Rat}
    (hw : NonnegWeights xs) (hsigma : 0 < sigma) (hrho : 0 < rho)
    (hmc : 0 < m_c) (hB : 0 < B_rms)
    (hfield : weightedSqB xs ≤ (m_c / rho) * (B_rms * B_rms)) :
    (rho * (weightedInner xs * weightedInner xs)) / (sigma * m_c * (B_rms * B_rms)) ≤
      weightedSqA xs / sigma := by
  have hcs := weighted_cauchy_schwarz xs hw
  have hA_nn := weightedSqA_nonneg xs hw
  have hbound : weightedSqA xs * weightedSqB xs ≤ weightedSqA xs * ((m_c / rho) * (B_rms * B_rms)) :=
    rat_mul_le_mul_left hA_nn hfield
  have hF2 : weightedInner xs * weightedInner xs ≤ weightedSqA xs * ((m_c / rho) * (B_rms * B_rms)) := by
    grind
  have hB2 : 0 < B_rms * B_rms := Rat.mul_pos hB hB
  have hden : 0 < sigma * m_c * (B_rms * B_rms) :=
    Rat.mul_pos (Rat.mul_pos hsigma hmc) hB2
  rw [rat_div_le_iff hden]
  have hrhs : (weightedSqA xs / sigma) * (sigma * m_c * (B_rms * B_rms)) =
              weightedSqA xs * m_c * (B_rms * B_rms) := by
    grind
  rw [hrhs]
  have hmul_rho : rho * (weightedInner xs * weightedInner xs) ≤
                  rho * (weightedSqA xs * ((m_c / rho) * (B_rms * B_rms))) :=
    rat_mul_le_mul_left (by grind) hF2
  have hsimp : rho * (weightedSqA xs * ((m_c / rho) * (B_rms * B_rms))) =
               weightedSqA xs * m_c * (B_rms * B_rms) := by
    grind
  grind

/-- Concrete `500 K` Aluminium `6 km` turn refutation (`docs/05` §5):
    Even dedicating `100%` of `m_c = 3 kg/m` to Al (`rho = 2700 kg/m^3`, `sigma_500K = 19.58 MS/m`)
    at `B_rms = 10 T` and `F_lift = 98,000 N/m`, the minimum Ohmic power (`4,414.505 W/m`) exceeds
    `4,414 W/m` — more than `28x` the `155 W/m` `500 K` radiative heat-rejection limit. -/
theorem warm_al_6km_turn_exceeds_radiator :
    (4414 : Rat) < ((2700 : Rat) * (98000 * 98000)) / (19580000 * 3 * (10 * 10)) ∧
    (28 * 155 : Rat) < ((2700 : Rat) * (98000 * 98000)) / (19580000 * 3 * (10 * 10)) := by
  have hd : (0 : Rat) < 19580000 * 3 * (10 * 10) := by grind
  rw [rat_lt_div_iff hd, rat_lt_div_iff hd]
  grind

/-- Dimension-free superconductor self-mass turn-radius floor (`docs/05` §6):
    Eliminating active width `w`, stream line mass `m_r`, and vacuum permeability `mu_0` from
    the Ampère screen mass bound `(eta_ret * rho_sc * w * B) / (mu_0 * J_e) ≤ zeta_m * m_r`
    and Maxwell traction bound `(m_r * v_r^2) / R ≤ (w * eta_P * B^2) / (2 * mu_0)`
    forces `R ≥ (2 * eta_ret * rho_sc * v_r^2) / (zeta_m * eta_P * B * J_e)`. -/
theorem sc_self_mass_turn_radius_floor
    {eta_ret rho_sc w B mu_0 J_e zeta_m m_r v_r R eta_P : Rat}
    (hw : 0 < w) (hB : 0 < B) (hmu : 0 < mu_0) (hJe : 0 < J_e)
    (hzeta : 0 < zeta_m) (hR : 0 < R) (hetaP : 0 < eta_P)
    (hmass : (eta_ret * rho_sc * w * B) / (mu_0 * J_e) ≤ zeta_m * m_r)
    (hpress : (m_r * (v_r * v_r)) / R ≤ (w * eta_P * (B * B)) / (2 * mu_0)) :
    (2 * eta_ret * rho_sc * (v_r * v_r)) / (zeta_m * eta_P * B * J_e) ≤ R := by
  have hmuJe : 0 < mu_0 * J_e := Rat.mul_pos hmu hJe
  have h1 : eta_ret * rho_sc * w * B ≤ (zeta_m * m_r) * (mu_0 * J_e) :=
    (rat_div_le_iff hmuJe).mp hmass
  have h2mu : 0 < 2 * mu_0 := Rat.mul_pos (by decide) hmu
  have hpress_r : m_r * (v_r * v_r) ≤ ((w * eta_P * (B * B)) / (2 * mu_0)) * R :=
    (rat_div_le_iff hR).mp hpress
  have hpress_rw : ((w * eta_P * (B * B)) / (2 * mu_0)) * R = (R * w * eta_P * (B * B)) / (2 * mu_0) := by
    grind
  rw [hpress_rw] at hpress_r
  have h2 : (m_r * (v_r * v_r)) * (2 * mu_0) ≤ R * w * eta_P * (B * B) :=
    (rat_le_div_iff h2mu).mp hpress_r
  have hvr2 : 0 ≤ 2 * (v_r * v_r) := Rat.mul_nonneg (by decide) (rat_sq_nonneg v_r)
  have h1_scaled :
      (2 * (v_r * v_r)) * (eta_ret * rho_sc * w * B) ≤
        (2 * (v_r * v_r)) * ((zeta_m * m_r) * (mu_0 * J_e)) :=
    rat_mul_le_mul_left hvr2 h1
  have hzJ : 0 ≤ zeta_m * J_e := by
    have hp := Rat.mul_pos hzeta hJe
    grind
  have h2_scaled :
      (zeta_m * J_e) * ((m_r * (v_r * v_r)) * (2 * mu_0)) ≤
        (zeta_m * J_e) * (R * w * eta_P * (B * B)) :=
    rat_mul_le_mul_left hzJ h2
  have hcomb :
      (w * B) * (2 * eta_ret * rho_sc * (v_r * v_r)) ≤
        (w * B) * (R * (zeta_m * eta_P * B * J_e)) := by
    grind
  have hwB : 0 < w * B := Rat.mul_pos hw hB
  have hcancel : 2 * eta_ret * rho_sc * (v_r * v_r) ≤ R * (zeta_m * eta_P * B * J_e) :=
    rat_le_of_mul_le_mul_left hwB hcomb
  have hden : 0 < zeta_m * eta_P * B * J_e :=
    Rat.mul_pos (Rat.mul_pos (Rat.mul_pos hzeta hetaP) hB) hJe
  exact (rat_div_le_iff hden).mpr hcancel

/-! ## 6. Nonlinear `1/g^2` Contiguous OPEN Dropout Separatrix (`docs/04` Theorem 1) -/

/-- Turn-around quadratic `q(s) = s^2 - (1 + r^2 / (1 + e1)) * s + r^2` after ballistic exit
    `s_1 = 1 + e1` under force ceiling `chi = r^2`. -/
def dropoutTurnQuadratic (r e1 s : Rat) : Rat :=
  s * s - (1 + (r * r) / (1 + e1)) * s + r * r

/-- At the Earnshaw saddle `s = r` (`r > 1, e1 ≥ 0`), `q(r) ≤ 0` holds IF AND ONLY IF
    `e1 ≤ (r - 1)^2 / (2 * r - 1)` (`docs/04` Eq. 5a), and both formulas meet at `1 / 3` when `r = 2` (`chi = 4`). -/
theorem open_dropout_saddle_bound_and_join
    {r e1 : Rat} (hr : 1 < r) (he1 : 0 ≤ e1) :
    (dropoutTurnQuadratic r e1 r ≤ 0 ↔ e1 ≤ ((r - 1) * (r - 1)) / (2 * r - 1)) ∧
    (((2 : Rat) - 1) * (2 - 1)) / (2 * 2 - 1) = (4 - 2) / (4 + 2) := by
  refine ⟨?_, by grind⟩
  unfold dropoutTurnQuadratic
  have h1e : 0 < 1 + e1 := by grind
  have h2r : 0 < 2 * r - 1 := by grind
  have hr_pos : 0 < r := by grind
  have hid :
      (1 + e1) * (r * r - (1 + (r * r) / (1 + e1)) * r + r * r) =
        r * ((2 * r - 1) * e1 - (r - 1) * (r - 1)) := by
    grind
  rw [rat_le_div_iff h2r]
  constructor
  · intro hle
    have hprod_le : (1 + e1) * (r * r - (1 + (r * r) / (1 + e1)) * r + r * r) ≤ (1 + e1) * 0 :=
      rat_mul_le_mul_left (by grind) hle
    have hr_le : r * ((2 * r - 1) * e1 - (r - 1) * (r - 1)) ≤ r * 0 := by grind
    have hlin : (2 * r - 1) * e1 - (r - 1) * (r - 1) ≤ 0 :=
      rat_le_of_mul_le_mul_left hr_pos hr_le
    grind
  · intro hbound
    have hr_le : r * ((2 * r - 1) * e1 - (r - 1) * (r - 1)) ≤ 0 := by
      have hm := rat_mul_le_mul_left (c := r) (x := (2 * r - 1) * e1 - (r - 1) * (r - 1)) (y := 0) (by grind) (by grind)
      grind
    have h1e_le : (1 + e1) * (r * r - (1 + (r * r) / (1 + e1)) * r + r * r) ≤ (1 + e1) * 0 := by
      grind
    exact rat_le_of_mul_le_mul_left h1e h1e_le

end LaunchLoop

-- Compile-time axiom hygiene checks (only standard kernel axioms allowed, zero `sorryAx`):
#print axioms LaunchLoop.fixed_current_earnshaw_destabilizing
#print axioms LaunchLoop.flux_pinned_force_law
#print axioms LaunchLoop.zero_leakage_cancels_earnshaw_identically
#print axioms LaunchLoop.flux_pinned_slope_attenuation
#print axioms LaunchLoop.two_frame_passive_stability_exact
#print axioms LaunchLoop.eulerian_damping_destabilizes_supersonic
#print axioms LaunchLoop.moving_quadrupole_loop_zero_drag_and_passive
#print axioms LaunchLoop.lofted_sheath_buckles_iff
#print axioms LaunchLoop.launch_loop_cruise_longwave_unstable
#print axioms LaunchLoop.birch_ors_longwave_unstable
#print axioms LaunchLoop.weighted_cauchy_schwarz
#print axioms LaunchLoop.lorentz_joule_heat_floor
#print axioms LaunchLoop.warm_al_6km_turn_exceeds_radiator
#print axioms LaunchLoop.sc_self_mass_turn_radius_floor
#print axioms LaunchLoop.open_dropout_saddle_bound_and_join
