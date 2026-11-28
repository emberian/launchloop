/-
# Closed-form formulas over `Rat`

Identities and inequalities about the closed-form expressions used in `docs/02`-`docs/06`,
stated over `Rat` and proved in core Lean with no imports.

Scope. Each lemma is algebra about a formula. The physical modelling step (which force law,
which circuit equation, which dispersion relation) enters as a definition or as a hypothesis,
and is not derived here. Nothing in this file is about the partial differential equations:
for example `two_frame_passive_stability` takes rational numbers `u v` that satisfy the
square-root equations as hypotheses and does not quantify over roots. Statements about
plane-wave solutions of the PDEs, over `Complex` and quantified over actual roots, are in
`LaunchLoop/PlaneWave.lean`.

Contents:
1. Flux-pinned force law `f_0 * ((1 + ell) / (1 + ell * (g / g_0)))^2` from conserved linkage,
   its `ell = 0` special case, monotonicity of the fixed-current force in the gap, and the
   difference quotient of the pinned force at `g = g_0` (`docs/02` Eq. 11c, `docs/05` §4).
2. `u^2 < D^2 <-> b^2 * q^2 < (b + h)^2 * Omega^2` given the square-root equations
   (`docs/06` §1).
3. Power balance of a shorted RL loop (`docs/06` §1).
4. `P^2 - M * (Q - T) < 0 <-> T < Q - P^2 / M`, with two numerical instances
   (`docs/02` §3, `docs/06` §1).
5. Weighted Cauchy-Schwarz over finite lists and the resulting lower bound on Ohmic power per
   lift force; elimination of `w, m_r, mu_0` from two inequalities (`docs/05` §§5-6).
6. Sign of the turn-around quadratic at `s = r` (`docs/04` Theorem 1).
-/

namespace LaunchLoop

set_option autoImplicit false

/-! ## 0. Order and division lemmas over `Rat` -/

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

/-- A nonzero rational has a positive square. -/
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

/-- `a / c ≤ b ↔ a ≤ b * c` for `0 < c`. -/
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

/-- `a ≤ b / c ↔ a * c ≤ b` for `0 < c`. -/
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

/-- `a < b / c ↔ a * c < b` for `0 < c`. -/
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

/-- `a / c < b ↔ a < b * c` for `0 < c`. -/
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

/-! ## 1. Coenergy force, conserved linkage -/

/-- Total cell inductance `L(g) = L_leak + L_g0 * g_0 / g` at mechanical gap `g`. -/
def cellInductance (L_leak L_g0 g_0 g : Rat) : Rat :=
  L_leak + L_g0 * g_0 / g

/-- Coenergy attractive magnetic force `F(g, I) = (L_g0 * g_0 / (2 * g^2)) * I^2`. -/
def coenergyForce (L_g0 g_0 g I : Rat) : Rat :=
  (L_g0 * g_0 * (I * I)) / (2 * (g * g))

/-- At fixed current `I_0 ≠ 0` the formula `coenergyForce` is strictly decreasing in the gap:
    `F(g_2, I_0) < F(g_1, I_0)` for `0 < g_1 < g_2` (negative stiffness of an attractive
    fixed-current magnet). -/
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

/-- Force law under conserved flux linkage (`docs/05` §4). Conservation of linkage is the
    hypothesis `hlink`; it is what a lossless (`R = 0`) winding would give and is not derived.
    If `L(g) * I = L(g_0) * I_0`, `L_leak = ell * L_g0`, and `g = x * g_0`, then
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

/-- The `ell = 0` case of `flux_pinned_force_law` (`docs/02` Eq. 11c): with zero leakage
    inductance and conserved linkage (hypothesis `hlink`), the formula `coenergyForce` takes the
    same value `f_0` at each nonzero gap `g = x * g_0`. -/
theorem zero_leakage_force_constant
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

/-- Difference quotient of the normalized pinned force
    `phi(1 + h) = ((1 + ell) / (1 + ell * (1 + h)))^2` at `x = 1`:
    `(phi(1 + h) - 1) / h + 2 * ell / (1 + ell)` equals an explicit rational function with a
    factor `h` in the numerator. (The limit `h → 0`, giving slope `-2 * ell / (1 + ell)`, is
    not taken here.) -/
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

/-! ## 2. Two-frame damping: algebra of the square-root equations (`docs/06` §1) -/

/-- Algebra behind the two-frame threshold (`docs/06` §1). The roots of
    `m * (d^2 + Omega^2) + (b + h) * d - i * b * q = 0` are `d = -D ± (u + i v)` with
    `D = (b + h) / (2 * m)`, where `u^2 - v^2 = D^2 - Omega^2` and `2 * u * v = b * q / m`.
    Here those two equations are hypotheses on rational `u v`; given them,
    `u^2 < D^2 ↔ b^2 * q^2 < (b + h)^2 * Omega^2`.
    The statement over actual complex roots is `LaunchLoop.twoFrame_stable_iff` in
    `LaunchLoop/PlaneWave.lean`. -/
theorem two_frame_passive_stability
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

/-- The case `h = 0`, `b > 0` (`docs/03` §2.1): under the same hypotheses on `u v`,
    `Omega^2 < q^2` gives `D^2 < u^2`. -/
theorem eulerian_damping_destabilizes_supersonic
    {m Omega b q D u v : Rat}
    (hm : 0 < m) (hOmega : 0 < Omega) (hb : 0 < b)
    (hD_def : D = b / (2 * m))
    (hre : u * u - v * v = D * D - Omega * Omega)
    (him : 2 * u * v = (b * q) / m)
    (hsup : Omega * Omega < q * q) :
    D * D < u * u := by
  have hD0 : D = (b + 0) / (2 * m) := by grind
  have hiff := two_frame_passive_stability (h := 0) hm hOmega hD0 hre him
  have hb2 : 0 < b * b := Rat.mul_pos hb hb
  have hviol : ((b + 0) * (b + 0)) * (Omega * Omega) < (b * b) * (q * q) := by
    have hm1 : (b * b) * (Omega * Omega) < (b * b) * (q * q) := rat_mul_lt_mul_left hb2 hsup
    grind
  exact Classical.byContradiction fun hnot => by
    by_cases heq : u * u = D * D
    · -- if `u^2 = D^2`, the factorization forces `(b*b)*(q*q) = (b*b)*(Omega*Omega)`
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

/-! ## 3. Power balance of a shorted RL loop (`docs/06` §1) -/

/-- One-line power balance. If the loop current obeys `L * di + R * i = -H * w_r` (`di` the
    current rate, `w_r` the transverse velocity, `H` the transverse linkage gradient) and
    `0 ≤ R`, then the mechanical power `(i * H) * w_r` delivered by the transverse force `i * H`
    plus the rate of change `L * i * di` of stored magnetic energy equals `-(R * i^2)`, which
    is `≤ 0`.
    The model has no axial force term: zero axial drag is a modelling assumption (linkage
    uniform in `x`), not something proved here. -/
theorem shorted_loop_power_balance
    {R L H w_r i di : Rat}
    (hR : 0 ≤ R)
    (hfaraday : L * di + R * i = -H * w_r) :
    ((i * H) * w_r + L * i * di = -(R * (i * i))) ∧
    ((i * H) * w_r + L * i * di ≤ 0) := by
  have heq : (i * H) * w_r + L * i * di = -(R * (i * i)) := by grind
  refine ⟨heq, ?_⟩
  have hi2 : 0 ≤ i * i := rat_sq_nonneg i
  have hRi2 : 0 ≤ R * (i * i) := Rat.mul_nonneg hR hi2
  grind

/-! ## 4. Long-wave discriminant of a lofted span (`docs/06` §1) -/

/-- Reduced discriminant `P^2 - M * (Q - T)` of the summed long-wave characteristic quadratic
    `M * c^2 - 2 * P * c + (Q - T) = 0`. A negative value means complex-conjugate wave speeds `c`.
    The corresponding statement about growing plane-wave solutions is
    `LaunchLoop.span_growing_planeWave_iff` in `LaunchLoop/PlaneWave.lean`. -/
def longWaveDiscriminant (M P Q T : Rat) : Rat :=
  P * P - M * (Q - T)

/-- `P^2 - M * (Q - T) < 0 ↔ T < Q - P^2 / M` for `0 < M`. -/
theorem longWaveDiscriminant_neg_iff
    {M P Q T : Rat} (hM : 0 < M) :
    longWaveDiscriminant M P Q T < 0 ↔ T < Q - (P * P) / M := by
  unfold longWaveDiscriminant
  have hrewrite : Q - (P * P) / M = (M * Q - P * P) / M := by grind
  rw [hrewrite, rat_lt_div_iff hM]
  grind

/-- Arithmetic for the Launch Loop cruise parameters (`m_r = 3`, `m_s = 7.1`, `v_r = 14000`,
    `T_s = 500 kN`): `Q - P^2 / M > 413.34 MN`, and the discriminant is negative. -/
theorem launch_loop_cruise_longwave_unstable :
    ((3 : Rat) * 14000 * 14000) - (((3 : Rat) * 14000) * ((3 : Rat) * 14000)) / (71 / 10 + 3) > 413340000 ∧
    longWaveDiscriminant (71 / 10 + 3) (3 * 14000) (3 * 14000 * 14000) 500000 < 0 := by
  unfold longWaveDiscriminant
  grind

/-- Arithmetic for Birch's twin-ring parameters (`m_1 = m_2 = 7900`, `v_1 = +8992.8`,
    `v_2 = -8992.8`, `m_s = 2500`, `T = 0`): `P = 0`, `Q > 1.277e12`, and the discriminant is
    negative. -/
theorem birch_ors_longwave_unstable :
    ((7900 : Rat) * (89928 / 10) + 7900 * (-(89928 / 10)) = 0) ∧
    ((7900 : Rat) * (89928 / 10) * (89928 / 10) + 7900 * (-(89928 / 10)) * (-(89928 / 10)) > 1277000000000) ∧
    longWaveDiscriminant (2500 + 2 * 7900) 0
      (7900 * (89928 / 10) * (89928 / 10) + 7900 * (-(89928 / 10)) * (-(89928 / 10))) 0 < 0 := by
  unfold longWaveDiscriminant
  grind

/-! ## 5. Weighted Cauchy–Schwarz and two inequality eliminations (`docs/05` §§5–6) -/

/-- Weighted inner product `∑ w_k * a_k * b_k` over a finite list of triples `(w, a, b)`. -/
def weightedInner : List (Rat × Rat × Rat) → Rat
  | [] => 0
  | (w, a, b) :: rest => w * a * b + weightedInner rest

/-- `∑ w_k * a_k^2`. -/
def weightedSqA : List (Rat × Rat × Rat) → Rat
  | [] => 0
  | (w, a, _) :: rest => w * (a * a) + weightedSqA rest

/-- `∑ w_k * b_k^2`. -/
def weightedSqB : List (Rat × Rat × Rat) → Rat
  | [] => 0
  | (w, _, b) :: rest => w * (b * b) + weightedSqB rest

/-- All weights are nonnegative. -/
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

/-- Weighted Cauchy–Schwarz for finite lists with nonnegative weights:
    `(∑ w_k a_k b_k)^2 ≤ (∑ w_k a_k^2) * (∑ w_k b_k^2)`. -/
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

/-- Lower bound on Ohmic power for a given lift force (`docs/05` §5), a consequence of
    `weighted_cauchy_schwarz`. For a finite list of filaments `(w_k, J_k, B_k)` read as
    `P_ohm = (∑ w_k J_k^2) / sigma` and `F_lift = ∑ w_k J_k B_k`, and with the hypothesis
    `∑ w_k B_k^2 ≤ (m_c / rho) * B_rms^2`:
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

/-- Arithmetic for the `docs/05` §5 aluminium example: with `rho = 2700`, `sigma = 19.58e6`,
    `m_c = 3`, `B_rms = 10`, `F_lift = 98000`, the bound `rho * F^2 / (sigma * m_c * B_rms^2)`
    exceeds `4414` and exceeds `28 * 155`. -/
theorem warm_al_6km_turn_exceeds_radiator :
    (4414 : Rat) < ((2700 : Rat) * (98000 * 98000)) / (19580000 * 3 * (10 * 10)) ∧
    (28 * 155 : Rat) < ((2700 : Rat) * (98000 * 98000)) / (19580000 * 3 * (10 * 10)) := by
  have hd : (0 : Rat) < 19580000 * 3 * (10 * 10) := by grind
  rw [rat_lt_div_iff hd, rat_lt_div_iff hd]
  grind

/-- Turn-radius bound of `docs/05` §6. The two hypotheses are the modelling inequalities
    `(eta_ret * rho_sc * w * B) / (mu_0 * J_e) ≤ zeta_m * m_r` (screen mass) and
    `(m_r * v_r^2) / R ≤ (w * eta_P * B^2) / (2 * mu_0)` (traction). Eliminating `w`, `m_r`,
    `mu_0` between them gives `R ≥ (2 * eta_ret * rho_sc * v_r^2) / (zeta_m * eta_P * B * J_e)`. -/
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

/-! ## 6. Turn-around quadratic of `docs/04` Theorem 1 -/

/-- Turn-around quadratic `q(s) = s^2 - (1 + r^2 / (1 + e1)) * s + r^2` after ballistic exit
    `s_1 = 1 + e1` under force ceiling `chi = r^2`. -/
def dropoutTurnQuadratic (r e1 s : Rat) : Rat :=
  s * s - (1 + (r * r) / (1 + e1)) * s + r * r

/-- At `s = r` with `r > 1` and `e1 ≥ 0`: `q(r) ≤ 0 ↔ e1 ≤ (r - 1)^2 / (2 * r - 1)`
    (`docs/04` Eq. 5a). The second conjunct is the arithmetic fact that this bound and
    `(chi - 2) / (chi + 2)` both equal `1 / 3` at `r = 2`, `chi = 4`. -/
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

#print axioms LaunchLoop.fixed_current_earnshaw_destabilizing
#print axioms LaunchLoop.flux_pinned_force_law
#print axioms LaunchLoop.zero_leakage_force_constant
#print axioms LaunchLoop.flux_pinned_slope_attenuation
#print axioms LaunchLoop.two_frame_passive_stability
#print axioms LaunchLoop.eulerian_damping_destabilizes_supersonic
#print axioms LaunchLoop.shorted_loop_power_balance
#print axioms LaunchLoop.longWaveDiscriminant_neg_iff
#print axioms LaunchLoop.launch_loop_cruise_longwave_unstable
#print axioms LaunchLoop.birch_ors_longwave_unstable
#print axioms LaunchLoop.weighted_cauchy_schwarz
#print axioms LaunchLoop.lorentz_joule_heat_floor
#print axioms LaunchLoop.warm_al_6km_turn_exceeds_radiator
#print axioms LaunchLoop.sc_self_mass_turn_radius_floor
#print axioms LaunchLoop.open_dropout_saddle_bound_and_join
