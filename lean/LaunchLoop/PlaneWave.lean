import Mathlib

/-!
# Plane-wave solutions of the rotor and span equations

Statements about the linear partial differential equations of `docs/06`, restricted to
plane waves `exp (s t + i k x)` with complex growth rate `s` and real wavenumber `k`.
Fields are functions `ℝ → ℝ → ℂ` (time, then position), derivatives are Mathlib's `deriv`,
and roots of dispersion relations are quantified over `ℂ`.

* **A.** `rotorResidual_planeWave`, `planeWave_solves_rotor_iff`: the rotor equation on a
  rigid guide, with lab-frame and rotor-frame damping, acts on a plane wave by multiplication
  with its dispersion polynomial.
* **B.** `twoFrame_stable_iff`, `rotor_planeWaves_decay_iff`,
  `lab_damping_growing_planeWave`: every root of the two-frame dispersion relation has
  negative real part iff `b |q| < (b + h) Ω`; above the threshold there is a root with
  positive real part, hence an exponentially growing solution of the PDE.
* **C.** `total_momentum_affine`, `total_momentum_unbounded`: two bodies coupled by an
  arbitrary internal force have affine total momentum moment.
  `span_growing_planeWave_iff`: the rigidly coupled lofted span has a growing plane wave
  iff `T < Q - P² / M`, with two numerical instances.
* **D.** `rotor_loop_planeWave_decays`: with a shorted RL loop carried by the rotor and no
  lab-frame loss, every plane-wave solution of the coupled rotor/loop system decays.

What is not here: nothing is proved about solutions that are not plane waves (no energy
estimate, no well-posedness), and the span result is the rigid-coupling limit only (see the
note above `span_growing_planeWave_iff`).
-/

namespace LaunchLoop

open Complex

noncomputable section

/-! ## Fields, derivatives, plane waves -/

/-- The plane wave `exp (s t + i k x)`. -/
def planeWave (s : ℂ) (k : ℝ) (t x : ℝ) : ℂ := Complex.exp (s * t + Complex.I * k * x)

/-- Time derivative of a field at fixed position. -/
def dt (z : ℝ → ℝ → ℂ) : ℝ → ℝ → ℂ := fun t x => deriv (fun τ => z τ x) t

/-- Position derivative of a field at fixed time. -/
def dx (z : ℝ → ℝ → ℂ) : ℝ → ℝ → ℂ := fun t x => deriv (fun ξ => z t ξ) x

/-- Material derivative `∂t + v ∂x` following a stream of speed `v`. -/
def Dt (v : ℝ) (z : ℝ → ℝ → ℂ) : ℝ → ℝ → ℂ := fun t x => dt z t x + v * dx z t x

theorem planeWave_ne_zero (s : ℂ) (k t x : ℝ) : planeWave s k t x ≠ 0 :=
  Complex.exp_ne_zero _

theorem planeWave_eq_one_mul (s : ℂ) (k : ℝ) :
    planeWave s k = fun t x => (1 : ℂ) * planeWave s k t x := by
  funext t x
  rw [one_mul]

theorem dt_const_mul_planeWave (c s : ℂ) (k : ℝ) :
    dt (fun t x => c * planeWave s k t x) = fun t x => c * s * planeWave s k t x := by
  funext t x
  have h1 : HasDerivAt (fun τ : ℝ => s * (τ : ℂ) + I * k * x) s t := by
    have h := (((hasDerivAt_id t).ofReal_comp).const_mul s).add_const (I * k * x)
    simpa using h
  have h2 := h1.cexp.const_mul c
  show deriv (fun τ : ℝ => c * Complex.exp (s * (τ : ℂ) + I * k * x)) t
      = c * s * Complex.exp (s * (t : ℂ) + I * k * x)
  rw [h2.deriv]
  ring

theorem dx_const_mul_planeWave (c s : ℂ) (k : ℝ) :
    dx (fun t x => c * planeWave s k t x) = fun t x => c * (I * k) * planeWave s k t x := by
  funext t x
  have h1 : HasDerivAt (fun ξ : ℝ => s * (t : ℂ) + I * k * (ξ : ℂ)) (I * k) x := by
    have h := (((hasDerivAt_id x).ofReal_comp).const_mul (I * k)).const_add (s * (t : ℂ))
    simpa using h
  have h2 := h1.cexp.const_mul c
  show deriv (fun ξ : ℝ => c * Complex.exp (s * (t : ℂ) + I * k * (ξ : ℂ))) x
      = c * (I * k) * Complex.exp (s * (t : ℂ) + I * k * x)
  rw [h2.deriv]
  ring

theorem Dt_const_mul_planeWave (v : ℝ) (c s : ℂ) (k : ℝ) :
    Dt v (fun t x => c * planeWave s k t x)
      = fun t x => c * (s + I * k * v) * planeWave s k t x := by
  funext t x
  simp only [Dt, dt_const_mul_planeWave, dx_const_mul_planeWave]
  ring

/-! ## A. The rotor equation on a rigid guide -/

/-- Residual of the two-frame rotor equation of `docs/06`,
`m (∂t + v ∂x)² z + cl ∂t z + cr (∂t + v ∂x) z + K z + B ∂x⁴ z`:
line mass `m`, stream speed `v`, damping `cl` fixed in the lab frame, damping `cr` in the
rotor's frame, guide stiffness `K`, bending stiffness `B`. A field solves the equation when
this vanishes. -/
def rotorResidual (m v cl cr K B : ℝ) (z : ℝ → ℝ → ℂ) : ℝ → ℝ → ℂ := fun t x =>
  m * Dt v (Dt v z) t x + cl * dt z t x + cr * Dt v z t x + K * z t x
    + B * dx (dx (dx (dx z))) t x

/-- Dispersion polynomial of `rotorResidual` at growth rate `s` and wavenumber `k`. -/
def rotorDispersion (m v cl cr K B k : ℝ) (s : ℂ) : ℂ :=
  m * (s + I * k * v) ^ 2 + cl * s + cr * (s + I * k * v) + K + B * k ^ 4

/-- The rotor operator multiplies a plane wave by its dispersion polynomial. -/
theorem rotorResidual_planeWave (m v cl cr K B : ℝ) (s : ℂ) (k t x : ℝ) :
    rotorResidual m v cl cr K B (planeWave s k) t x
      = (m * (s + I * k * v) ^ 2 + cl * s + cr * (s + I * k * v) + K + B * k ^ 4)
          * planeWave s k t x := by
  rw [planeWave_eq_one_mul s k]
  simp only [rotorResidual, Dt_const_mul_planeWave, dt_const_mul_planeWave,
    dx_const_mul_planeWave]
  linear_combination ((B : ℂ) * k ^ 4 * planeWave s k t x) * Complex.I_pow_four

/-- A plane wave solves the rotor equation everywhere iff its dispersion polynomial
vanishes. -/
theorem planeWave_solves_rotor_iff (m v cl cr K B : ℝ) (s : ℂ) (k : ℝ) :
    (∀ t x, rotorResidual m v cl cr K B (planeWave s k) t x = 0)
      ↔ rotorDispersion m v cl cr K B k s = 0 := by
  unfold rotorDispersion
  constructor
  · intro h
    have h0 := h 0 0
    rw [rotorResidual_planeWave] at h0
    exact (mul_eq_zero.mp h0).resolve_right (planeWave_ne_zero _ _ _ _)
  · intro h t x
    rw [rotorResidual_planeWave, h, zero_mul]

/-! ## B. Two-frame damping threshold -/

/-- Two-frame dispersion polynomial `m (s + i q)² + b s + h (s + i q) + m Ω²`:
`b` is damping fixed in the lab frame, `h` damping in the rotor frame, `q = k v` the
Doppler shift, `Ω` the undamped frequency of the mode in the rotor frame. -/
def twoFrameDisp (m Ω b h q : ℝ) (s : ℂ) : ℂ :=
  m * (s + I * q) ^ 2 + b * s + h * (s + I * q) + m * Ω ^ 2

theorem twoFrameDisp_re (m Ω b h q : ℝ) (s : ℂ) :
    (twoFrameDisp m Ω b h q s).re
      = m * (s.re ^ 2 - (s.im + q) ^ 2) + (b + h) * s.re + m * Ω ^ 2 := by
  simp [twoFrameDisp, sq]
  ring

theorem twoFrameDisp_im (m Ω b h q : ℝ) (s : ℂ) :
    (twoFrameDisp m Ω b h q s).im
      = 2 * m * s.re * (s.im + q) + (b + h) * (s.im + q) - b * q := by
  simp [twoFrameDisp, sq]
  ring

/-- For every root `s`, the sign of `b² q² - (b + h)² Ω²` is the sign of
`s.re * (m * s.re + b + h)`. -/
theorem twoFrameDisp_root_identity {m Ω b h q : ℝ} {s : ℂ}
    (hs : twoFrameDisp m Ω b h q s = 0) :
    m * (b ^ 2 * q ^ 2 - (b + h) ^ 2 * Ω ^ 2)
      = s.re * (m * s.re + b + h)
          * (4 * m ^ 2 * Ω ^ 2 + (2 * m * s.re + b + h) ^ 2) := by
  have hre : m * (s.re ^ 2 - (s.im + q) ^ 2) + (b + h) * s.re + m * Ω ^ 2 = 0 := by
    rw [← twoFrameDisp_re, hs, Complex.zero_re]
  have him : 2 * m * s.re * (s.im + q) + (b + h) * (s.im + q) - b * q = 0 := by
    rw [← twoFrameDisp_im, hs, Complex.zero_im]
  linear_combination (-(2 * m * s.re + b + h) ^ 2) * hre
    + (-m * ((2 * m * s.re + b + h) * (s.im + q) + b * q)) * him

/-- The dispersion polynomial has a root on the branch `-(b + h) / m < s.re`. -/
theorem twoFrameDisp_exists_root {m b h : ℝ} (Ω q : ℝ) (hm : 0 < m) (hbh : 0 < b + h) :
    ∃ s : ℂ, twoFrameDisp m Ω b h q s = 0 ∧ 0 < m * s.re + b + h := by
  obtain ⟨D, hD, hDpos⟩ : ∃ D : ℝ, 2 * m * D = b + h ∧ 0 < D :=
    ⟨(b + h) / (2 * m), by field_simp, div_pos hbh (by linarith)⟩
  obtain ⟨E, hE⟩ : ∃ E : ℝ, m * E = b * q := ⟨b * q / m, by field_simp⟩
  obtain ⟨w₀, hw₀⟩ :=
    IsAlgClosed.exists_pow_nat_eq ((D : ℂ) ^ 2 - (Ω : ℂ) ^ 2 + I * (E : ℂ)) (n := 2) two_pos
  obtain ⟨w, hw, hwre⟩ :
      ∃ w : ℂ, w ^ 2 = (D : ℂ) ^ 2 - (Ω : ℂ) ^ 2 + I * (E : ℂ) ∧ 0 ≤ w.re := by
    rcases le_total 0 w₀.re with h0 | h0
    · exact ⟨w₀, hw₀, h0⟩
    · exact ⟨-w₀, by rw [neg_sq]; exact hw₀, by simpa using h0⟩
  have hDc : (2 : ℂ) * m * D = b + h := by exact_mod_cast hD
  have hEc : (m : ℂ) * E = b * q := by exact_mod_cast hE
  refine ⟨w - D - I * q, ?_, ?_⟩
  · unfold twoFrameDisp
    linear_combination (m : ℂ) * hw + ((D : ℂ) - w) * hDc + I * hEc
  · have hre : (w - (D : ℂ) - I * (q : ℂ)).re = w.re - D := by simp
    rw [hre]
    have := mul_nonneg hm.le hwre
    nlinarith

/-- **Stable side.** Below the threshold every root of the dispersion polynomial has
negative real part. -/
theorem twoFrame_stable {m Ω b h q : ℝ} (hm : 0 < m) (hΩ : 0 < Ω) (hb : 0 ≤ b)
    (hbh : 0 < b + h) (hthr : b * |q| < (b + h) * Ω) :
    ∀ s : ℂ, twoFrameDisp m Ω b h q s = 0 → s.re < 0 := by
  intro s hs
  have hid := twoFrameDisp_root_identity hs
  have hsq : b ^ 2 * q ^ 2 < (b + h) ^ 2 * Ω ^ 2 := by
    have h2 := (sq_lt_sq₀ (mul_nonneg hb (abs_nonneg q)) (mul_pos hbh hΩ).le).mpr hthr
    rwa [mul_pow, mul_pow, sq_abs] at h2
  by_contra hx
  push Not at hx
  have h3 : 0 < 4 * m ^ 2 * Ω ^ 2 + (2 * m * s.re + b + h) ^ 2 := by
    have := mul_pos (pow_pos hm 2) (pow_pos hΩ 2)
    nlinarith [sq_nonneg (2 * m * s.re + b + h)]
  have h1 : 0 ≤ m * s.re + b + h := by
    have := mul_nonneg hm.le hx
    linarith
  have h4 : 0 ≤ s.re * (m * s.re + b + h)
      * (4 * m ^ 2 * Ω ^ 2 + (2 * m * s.re + b + h) ^ 2) :=
    mul_nonneg (mul_nonneg hx h1) h3.le
  have h5 : m * (b ^ 2 * q ^ 2 - (b + h) ^ 2 * Ω ^ 2) < 0 :=
    mul_neg_of_pos_of_neg hm (sub_neg.mpr hsq)
  linarith

/-- **Unstable side.** Above the threshold some root has positive real part. -/
theorem twoFrame_unstable {m Ω b h q : ℝ} (hm : 0 < m) (hΩ : 0 < Ω)
    (hbh : 0 < b + h) (hthr : (b + h) * Ω < b * |q|) :
    ∃ s : ℂ, twoFrameDisp m Ω b h q s = 0 ∧ 0 < s.re := by
  obtain ⟨s, hs, hpos⟩ := twoFrameDisp_exists_root Ω q hm hbh
  refine ⟨s, hs, ?_⟩
  have hid := twoFrameDisp_root_identity hs
  have hsq : (b + h) ^ 2 * Ω ^ 2 < b ^ 2 * q ^ 2 := by
    have hb0 : 0 ≤ b * |q| := (mul_pos hbh hΩ).le.trans hthr.le
    have h2 := (sq_lt_sq₀ (mul_pos hbh hΩ).le hb0).mpr hthr
    rwa [mul_pow, mul_pow, sq_abs] at h2
  have h3 : 0 < 4 * m ^ 2 * Ω ^ 2 + (2 * m * s.re + b + h) ^ 2 := by
    have := mul_pos (pow_pos hm 2) (pow_pos hΩ 2)
    nlinarith [sq_nonneg (2 * m * s.re + b + h)]
  have h5 : 0 < m * (b ^ 2 * q ^ 2 - (b + h) ^ 2 * Ω ^ 2) :=
    mul_pos hm (sub_pos.mpr hsq)
  by_contra hx
  push Not at hx
  have h4 : s.re * (m * s.re + b + h)
      * (4 * m ^ 2 * Ω ^ 2 + (2 * m * s.re + b + h) ^ 2) ≤ 0 :=
    mul_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonpos_of_nonneg hx hpos.le) h3.le
  linarith

/-- **Boundary.** Exactly at the threshold some root is purely imaginary. -/
theorem twoFrame_marginal {m Ω b h q : ℝ} (hm : 0 < m) (hΩ : 0 < Ω)
    (hbh : 0 < b + h) (hthr : (b + h) * Ω = b * |q|) :
    ∃ s : ℂ, twoFrameDisp m Ω b h q s = 0 ∧ s.re = 0 := by
  obtain ⟨s, hs, hpos⟩ := twoFrameDisp_exists_root Ω q hm hbh
  refine ⟨s, hs, ?_⟩
  have hid := twoFrameDisp_root_identity hs
  have hsq : (b + h) ^ 2 * Ω ^ 2 = b ^ 2 * q ^ 2 := by
    have h2 := congrArg (fun r : ℝ => r ^ 2) hthr
    simp only [mul_pow, sq_abs] at h2
    exact h2
  have h3 : 0 < 4 * m ^ 2 * Ω ^ 2 + (2 * m * s.re + b + h) ^ 2 := by
    have := mul_pos (pow_pos hm 2) (pow_pos hΩ 2)
    nlinarith [sq_nonneg (2 * m * s.re + b + h)]
  have h0 : s.re * (m * s.re + b + h)
      * (4 * m ^ 2 * Ω ^ 2 + (2 * m * s.re + b + h) ^ 2) = 0 := by
    rw [← hid, hsq, sub_self, mul_zero]
  rcases mul_eq_zero.mp h0 with h6 | h6
  · rcases mul_eq_zero.mp h6 with h7 | h7
    · exact h7
    · exact absurd h7 hpos.ne'
  · exact absurd h6 h3.ne'

/-- **Two-frame damping threshold.** For line mass `m > 0`, mode frequency `Ω > 0`,
lab-frame damping `b ≥ 0` and rotor-frame damping `h` with `b + h > 0`: every complex root of
the dispersion polynomial decays iff `b |q| < (b + h) Ω`. -/
theorem twoFrame_stable_iff {m Ω b h q : ℝ} (hm : 0 < m) (hΩ : 0 < Ω) (hb : 0 ≤ b)
    (hbh : 0 < b + h) :
    (∀ s : ℂ, twoFrameDisp m Ω b h q s = 0 → s.re < 0) ↔ b * |q| < (b + h) * Ω := by
  constructor
  · intro hall
    by_contra hnot
    push Not at hnot
    rcases eq_or_lt_of_le hnot with heq | hlt
    · obtain ⟨s, hs, hre⟩ := twoFrame_marginal hm hΩ hbh heq
      have := hall s hs
      linarith
    · obtain ⟨s, hs, hre⟩ := twoFrame_unstable hm hΩ hbh hlt
      have := hall s hs
      linarith
  · exact twoFrame_stable hm hΩ hb hbh

/-- The rotor dispersion polynomial is the two-frame polynomial with `q = k v` and
`m Ω² = K + B k⁴`. -/
theorem rotorDispersion_eq_twoFrameDisp {m v cl cr K B k Ω : ℝ}
    (hK : m * Ω ^ 2 = K + B * k ^ 4) (s : ℂ) :
    rotorDispersion m v cl cr K B k s = twoFrameDisp m Ω cl cr (k * v) s := by
  have hKc : (m : ℂ) * Ω ^ 2 = K + B * k ^ 4 := by exact_mod_cast hK
  unfold rotorDispersion twoFrameDisp
  push_cast
  linear_combination -hKc

/-- **Threshold for the rotor PDE.** At wavenumber `k`, with `m Ω² = K + B k⁴`: every
plane-wave solution `exp (s t + i k x)` of the rotor equation decays iff
`cl |k v| < (cl + cr) Ω`. -/
theorem rotor_planeWaves_decay_iff {m v cl cr K B k Ω : ℝ} (hm : 0 < m) (hΩ : 0 < Ω)
    (hcl : 0 ≤ cl) (hc : 0 < cl + cr) (hK : m * Ω ^ 2 = K + B * k ^ 4) :
    (∀ s : ℂ, (∀ t x, rotorResidual m v cl cr K B (planeWave s k) t x = 0) → s.re < 0)
      ↔ cl * |k * v| < (cl + cr) * Ω := by
  rw [← twoFrame_stable_iff hm hΩ hcl hc]
  constructor
  · intro hall s hs
    apply hall s
    rw [planeWave_solves_rotor_iff, rotorDispersion_eq_twoFrameDisp hK]
    exact hs
  · intro hall s hs
    apply hall s
    rw [planeWave_solves_rotor_iff, rotorDispersion_eq_twoFrameDisp hK] at hs
    exact hs

/-- **Lab-frame damping destabilises fast modes.** With damping only in the lab frame
(`cl = b > 0`, `cr = 0`) and `Ω < |k v|`, where `m Ω² = K + B k⁴`, the rotor equation has an
exponentially growing plane-wave solution. -/
theorem lab_damping_growing_planeWave {m v b K B k Ω : ℝ} (hm : 0 < m) (hΩ : 0 < Ω)
    (hb : 0 < b) (hK : m * Ω ^ 2 = K + B * k ^ 4) (hfast : Ω < |k * v|) :
    ∃ s : ℂ, 0 < s.re ∧ ∀ t x, rotorResidual m v b 0 K B (planeWave s k) t x = 0 := by
  have hb0 : 0 < b + 0 := by linarith
  have hthr : (b + 0) * Ω < b * |k * v| := by
    rw [add_zero]
    exact mul_lt_mul_of_pos_left hfast hb
  obtain ⟨s, hs, hre⟩ := twoFrame_unstable hm hΩ hb0 hthr
  refine ⟨s, hre, ?_⟩
  rw [planeWave_solves_rotor_iff, rotorDispersion_eq_twoFrameDisp hK]
  exact hs

/-! ## C. Momentum -/

/-- A real function with vanishing second derivative is affine. -/
theorem affine_of_deriv_deriv_eq_zero {g : ℝ → ℝ} (hg : Differentiable ℝ g)
    (hg' : Differentiable ℝ (deriv g)) (h0 : ∀ t, deriv (deriv g) t = 0) :
    ∀ t, g t = g 0 + deriv g 0 * t := by
  have hc : ∀ t, deriv g t = deriv g 0 := fun t => is_const_of_deriv_eq_zero hg' h0 t 0
  have hG : ∀ t, HasDerivAt (fun τ => g τ - deriv g 0 * τ) (deriv g t - deriv g 0 * 1) t :=
    fun t => (hg t).hasDerivAt.sub ((hasDerivAt_id' t).const_mul (deriv g 0))
  have hconst := is_const_of_deriv_eq_zero (f := fun τ => g τ - deriv g 0 * τ)
    (fun t => (hG t).differentiableAt) (fun t => by rw [(hG t).deriv, hc t]; ring)
  intro t
  have h := hconst t 0
  simp only [mul_zero, sub_zero] at h
  linarith

/-- **Newton's third law for the uniform (`k = 0`) mode.** Two bodies of masses `m_r`, `m_s`
at positions `a t`, `b t` act on each other with a force `F t` and nothing else acts on them.
No assumption is made on `F`: it may be any controller or damper, with any dependence on the
motion. Then `m_r a + m_s b` is affine in time, with slope the initial total momentum.
No internal force can stop a pair that starts with nonzero total momentum. -/
theorem total_momentum_affine {m_r m_s : ℝ} {a b F : ℝ → ℝ}
    (ha : Differentiable ℝ a) (ha' : Differentiable ℝ (deriv a))
    (hb : Differentiable ℝ b) (hb' : Differentiable ℝ (deriv b))
    (hFa : ∀ t, m_r * deriv (deriv a) t = F t)
    (hFb : ∀ t, m_s * deriv (deriv b) t = -F t) :
    ∀ t, m_r * a t + m_s * b t
      = (m_r * a 0 + m_s * b 0) + (m_r * deriv a 0 + m_s * deriv b 0) * t := by
  have hg : ∀ t, HasDerivAt (fun τ => m_r * a τ + m_s * b τ)
      (m_r * deriv a t + m_s * deriv b t) t :=
    fun t => ((ha t).hasDerivAt.const_mul m_r).add ((hb t).hasDerivAt.const_mul m_s)
  have hg' : deriv (fun τ => m_r * a τ + m_s * b τ)
      = fun t => m_r * deriv a t + m_s * deriv b t := funext fun t => (hg t).deriv
  have hgg : ∀ t, HasDerivAt (fun τ => m_r * deriv a τ + m_s * deriv b τ)
      (m_r * deriv (deriv a) t + m_s * deriv (deriv b) t) t :=
    fun t => ((ha' t).hasDerivAt.const_mul m_r).add ((hb' t).hasDerivAt.const_mul m_s)
  have key := affine_of_deriv_deriv_eq_zero (g := fun τ => m_r * a τ + m_s * b τ)
    (fun t => (hg t).differentiableAt)
    (by rw [hg']; exact fun t => (hgg t).differentiableAt)
    (fun t => by rw [hg', (hgg t).deriv]; linarith [hFa t, hFb t])
  intro t
  have h := key t
  simp only [hg'] at h
  exact h

/-- With nonzero initial total momentum the mass-weighted position `m_r a + m_s b` (the
total mass times the centre of mass) is unbounded, whatever the internal force. -/
theorem total_momentum_unbounded {m_r m_s : ℝ} {a b F : ℝ → ℝ}
    (ha : Differentiable ℝ a) (ha' : Differentiable ℝ (deriv a))
    (hb : Differentiable ℝ b) (hb' : Differentiable ℝ (deriv b))
    (hFa : ∀ t, m_r * deriv (deriv a) t = F t)
    (hFb : ∀ t, m_s * deriv (deriv b) t = -F t)
    (hp : m_r * deriv a 0 + m_s * deriv b 0 ≠ 0) :
    ¬ ∃ C : ℝ, ∀ t, |m_r * a t + m_s * b t| ≤ C := by
  rintro ⟨C, hC⟩
  have haff := total_momentum_affine ha ha' hb hb' hFa hFb
  have h := hC ((C + 1 - (m_r * a 0 + m_s * b 0)) / (m_r * deriv a 0 + m_s * deriv b 0))
  rw [haff, mul_div_cancel₀ _ hp] at h
  have h2 := (abs_le.mp h).2
  linarith

/-- Residual of the rigidly coupled span equation
`M ∂t² y + 2 P ∂t ∂x y + (Q - T) ∂x² y`. -/
def spanResidual (M P Q T : ℝ) (y : ℝ → ℝ → ℂ) : ℝ → ℝ → ℂ := fun t x =>
  M * dt (dt y) t x + 2 * P * dt (dx y) t x + ((Q : ℂ) - T) * dx (dx y) t x

/-- Dispersion polynomial of `spanResidual`. -/
def spanDispersion (M P Q T k : ℝ) (s : ℂ) : ℂ :=
  M * s ^ 2 + 2 * I * P * k * s - ((Q : ℂ) - T) * k ^ 2

theorem spanResidual_planeWave (M P Q T : ℝ) (s : ℂ) (k t x : ℝ) :
    spanResidual M P Q T (planeWave s k) t x
      = spanDispersion M P Q T k s * planeWave s k t x := by
  rw [planeWave_eq_one_mul s k]
  simp only [spanResidual, spanDispersion, dt_const_mul_planeWave, dx_const_mul_planeWave]
  linear_combination (((Q : ℂ) - T) * k ^ 2 * planeWave s k t x) * Complex.I_sq

theorem planeWave_solves_span_iff (M P Q T : ℝ) (s : ℂ) (k : ℝ) :
    (∀ t x, spanResidual M P Q T (planeWave s k) t x = 0)
      ↔ spanDispersion M P Q T k s = 0 := by
  constructor
  · intro h
    have h0 := h 0 0
    rw [spanResidual_planeWave] at h0
    exact (mul_eq_zero.mp h0).resolve_right (planeWave_ne_zero _ _ _ _)
  · intro h t x
    rw [spanResidual_planeWave, h, zero_mul]

/-- Several streams of line mass `μ i` and speed `w i` and a sheath of line mass `m_s` under
tension `T`, all sharing one transverse displacement `y` (rigid coupling):
`∑ μ i (∂t + w i ∂x)² y + m_s ∂t² y - T ∂x² y`. -/
def streamsResidual {ι : Type*} [Fintype ι] (μ w : ι → ℝ) (m_s T : ℝ)
    (y : ℝ → ℝ → ℂ) : ℝ → ℝ → ℂ := fun t x =>
  (∑ i, (μ i : ℂ) * Dt (w i) (Dt (w i) y) t x) + m_s * dt (dt y) t x - T * dx (dx y) t x

/-- On plane waves the multi-stream equation is the span equation with total line mass
`M = ∑ μ i + m_s`, momentum flux `P = ∑ μ i w i` and `Q = ∑ μ i (w i)²`. -/
theorem streamsResidual_planeWave {ι : Type*} [Fintype ι] (μ w : ι → ℝ) (m_s T : ℝ)
    (s : ℂ) (k t x : ℝ) :
    streamsResidual μ w m_s T (planeWave s k) t x
      = spanResidual (∑ i, μ i + m_s) (∑ i, μ i * w i) (∑ i, μ i * w i ^ 2) T
          (planeWave s k) t x := by
  rw [spanResidual_planeWave]
  rw [planeWave_eq_one_mul s k]
  simp only [streamsResidual, spanDispersion, Dt_const_mul_planeWave,
    dt_const_mul_planeWave, dx_const_mul_planeWave]
  have hsum : ∑ i, (μ i : ℂ) * (1 * (s + I * k * (w i : ℂ)) * (s + I * k * (w i : ℂ))
        * planeWave s k t x)
      = (∑ i, (μ i : ℂ)) * (s ^ 2 * planeWave s k t x)
        + (∑ i, (μ i : ℂ) * (w i : ℂ)) * (2 * I * k * s * planeWave s k t x)
        - (∑ i, (μ i : ℂ) * (w i : ℂ) ^ 2) * (k ^ 2 * planeWave s k t x) := by
    rw [Finset.sum_mul, Finset.sum_mul, Finset.sum_mul, ← Finset.sum_add_distrib,
      ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    linear_combination ((μ i : ℂ) * k ^ 2 * (w i : ℂ) ^ 2 * planeWave s k t x) * Complex.I_sq
  push_cast
  linear_combination hsum
    - ((T : ℂ) * k ^ 2 * planeWave s k t x) * Complex.I_sq

theorem spanDispersion_re (M P Q T k : ℝ) (s : ℂ) :
    (spanDispersion M P Q T k s).re
      = M * (s.re ^ 2 - s.im ^ 2) - 2 * P * k * s.im - (Q - T) * k ^ 2 := by
  simp [spanDispersion, sq]
  ring

theorem spanDispersion_im (M P Q T k : ℝ) (s : ℂ) :
    (spanDispersion M P Q T k s).im = s.re * (2 * M * s.im + 2 * P * k) := by
  simp [spanDispersion, sq]
  ring

theorem spanDispersion_witness {M P Q T k r g y₀ : ℝ} (e1 : r ^ 2 = k ^ 2 * g)
    (e2 : M * y₀ = P) (e3 : M * g = Q - T - P * y₀) :
    spanDispersion M P Q T k ((r : ℂ) - I * k * y₀) = 0 := by
  have e1c : (r : ℂ) ^ 2 = (k : ℂ) ^ 2 * g := by exact_mod_cast e1
  have e2c : (M : ℂ) * y₀ = P := by exact_mod_cast e2
  have e3c : (M : ℂ) * g = Q - T - P * y₀ := by exact_mod_cast e3
  unfold spanDispersion
  linear_combination (M : ℂ) * e1c + (-2 * I * r * k - (k : ℂ) ^ 2 * y₀) * e2c
    + ((k : ℂ) ^ 2) * e3c
    + ((M : ℂ) * k ^ 2 * y₀ ^ 2 - 2 * P * k ^ 2 * y₀) * Complex.I_sq

/-- **Growth rate.** If `T < Q - P² / M` the span dispersion polynomial has a root with real
part `|k| √((Q - P² / M - T) / M)`. -/
theorem span_growth_rate {M P Q T : ℝ} (k : ℝ) (hM : 0 < M) (hT : T < Q - P ^ 2 / M) :
    ∃ s : ℂ, spanDispersion M P Q T k s = 0
      ∧ s.re = |k| * Real.sqrt ((Q - P ^ 2 / M - T) / M) := by
  have hM' : M ≠ 0 := hM.ne'
  have hg : 0 ≤ (Q - P ^ 2 / M - T) / M := (div_pos (by linarith) hM).le
  refine ⟨((|k| * Real.sqrt ((Q - P ^ 2 / M - T) / M) : ℝ) : ℂ) - I * k * ((P / M : ℝ) : ℂ),
    spanDispersion_witness (g := (Q - P ^ 2 / M - T) / M) ?_ ?_ ?_, ?_⟩
  · rw [mul_pow, sq_abs, Real.sq_sqrt hg]
  · field_simp
  · field_simp
    ring
  · simp

/-- A root of the span dispersion polynomial with positive real part forces
`T < Q - P² / M`. -/
theorem span_root_re_pos_imp {M P Q T k : ℝ} (hM : 0 < M) {s : ℂ}
    (hs : spanDispersion M P Q T k s = 0) (hre : 0 < s.re) : T < Q - P ^ 2 / M := by
  have h1 : M * (s.re ^ 2 - s.im ^ 2) - 2 * P * k * s.im - (Q - T) * k ^ 2 = 0 := by
    rw [← spanDispersion_re, hs, Complex.zero_re]
  have h2 : s.re * (2 * M * s.im + 2 * P * k) = 0 := by
    rw [← spanDispersion_im, hs, Complex.zero_im]
  have h3 : M * s.im + P * k = 0 := by
    have := (mul_eq_zero.mp h2).resolve_left hre.ne'
    linarith
  have key : M ^ 2 * s.re ^ 2 = k ^ 2 * (M * (Q - T) - P ^ 2) := by
    linear_combination M * h1 + (M * s.im + P * k) * h3
  have hpos : 0 < M ^ 2 * s.re ^ 2 := mul_pos (pow_pos hM 2) (pow_pos hre 2)
  have hd : 0 < M * (Q - T) - P ^ 2 := by
    by_contra hneg
    push Not at hneg
    have := mul_nonpos_of_nonneg_of_nonpos (sq_nonneg k) hneg
    linarith
  have h4 : P ^ 2 / M < Q - T := by
    rw [div_lt_iff₀ hM]
    linarith
  linarith

/-- The span dispersion polynomial has a root with positive real part iff
`T < Q - P² / M`. -/
theorem span_unstable_iff {M P Q T k : ℝ} (hM : 0 < M) (hk : k ≠ 0) :
    (∃ s : ℂ, spanDispersion M P Q T k s = 0 ∧ 0 < s.re) ↔ T < Q - P ^ 2 / M := by
  constructor
  · rintro ⟨s, hs, hre⟩
    exact span_root_re_pos_imp hM hs hre
  · intro hT
    obtain ⟨s, hs, hre⟩ := span_growth_rate k hM hT
    refine ⟨s, hs, ?_⟩
    rw [hre]
    exact mul_pos (abs_pos.mpr hk)
      (Real.sqrt_pos.mpr (div_pos (by linarith) hM))

/-- **Lofted span, rigid coupling.** Streams and sheath share one transverse displacement,
with total line mass `M`, momentum flux `P = ∑ m_i v_i`, `Q = ∑ m_i v_i²` and sheath tension
`T`. At every wavenumber `k ≠ 0` the span equation has an exponentially growing plane-wave
solution iff `T < Q - P² / M`.

Not proved here: the stronger claim in `docs/06` that no bounded passive internal damper
removes the long-wave instability of the flexible two-field system, in which rotor and sheath
have separate displacements. This theorem covers only the limit in which they move
together. -/
theorem span_growing_planeWave_iff {M P Q T k : ℝ} (hM : 0 < M) (hk : k ≠ 0) :
    (∃ s : ℂ, 0 < s.re ∧ ∀ t x, spanResidual M P Q T (planeWave s k) t x = 0)
      ↔ T < Q - P ^ 2 / M := by
  rw [← span_unstable_iff hM hk]
  constructor
  · rintro ⟨s, hre, hs⟩
    exact ⟨s, (planeWave_solves_span_iff M P Q T s k).mp hs, hre⟩
  · rintro ⟨s, hs, hre⟩
    exact ⟨s, hre, (planeWave_solves_span_iff M P Q T s k).mpr hs⟩

/-- Launch Loop cruise section (`m_r = 3`, `v = 14000`, `m_s = 7.1`, `T = 5e5`, SI units):
a growing plane-wave solution at every nonzero wavenumber. -/
theorem launch_loop_cruise_growing_planeWave {k : ℝ} (hk : k ≠ 0) :
    ∃ s : ℂ, 0 < s.re ∧ ∀ t x,
      spanResidual (3 + 7.1) (3 * 14000) (3 * 14000 ^ 2) 500000 (planeWave s k) t x = 0 :=
  (span_growing_planeWave_iff (by norm_num) hk).mpr (by norm_num)

/-- Birch's twin-ring orbital ring (two streams of `7900` at `±8992.8`, `m_s = 2500`,
`T = 0`, SI units): a growing plane-wave solution at every nonzero wavenumber. -/
theorem birch_twin_ring_growing_planeWave {k : ℝ} (hk : k ≠ 0) :
    ∃ s : ℂ, 0 < s.re ∧ ∀ t x,
      spanResidual (7900 + 7900 + 2500) (7900 * 8992.8 + 7900 * (-8992.8))
        (7900 * 8992.8 ^ 2 + 7900 * (-8992.8) ^ 2) 0 (planeWave s k) t x = 0 :=
  (span_growing_planeWave_iff (by norm_num) hk).mpr (by norm_num)

/-! ## D. Shorted RL loop carried by the rotor -/

theorem realCubic_re (a₃ a₂ a₁ a₀ : ℝ) (σ : ℂ) :
    ((a₃ : ℂ) * σ ^ 3 + a₂ * σ ^ 2 + a₁ * σ + a₀).re
      = a₃ * (σ.re ^ 3 - 3 * σ.re * σ.im ^ 2) + a₂ * (σ.re ^ 2 - σ.im ^ 2)
          + a₁ * σ.re + a₀ := by
  simp only [pow_three, sq, Complex.add_re, Complex.mul_im, Complex.mul_re,
    Complex.ofReal_re, Complex.ofReal_im]
  ring

theorem realCubic_im (a₃ a₂ a₁ a₀ : ℝ) (σ : ℂ) :
    ((a₃ : ℂ) * σ ^ 3 + a₂ * σ ^ 2 + a₁ * σ + a₀).im
      = σ.im * (a₃ * (3 * σ.re ^ 2 - σ.im ^ 2) + 2 * a₂ * σ.re + a₁) := by
  simp only [pow_three, sq, Complex.add_im, Complex.mul_im, Complex.mul_re,
    Complex.ofReal_re, Complex.ofReal_im]
  ring

/-- Routh–Hurwitz for a real cubic: positive coefficients and `a₀ a₃ < a₁ a₂` put every
complex root in the open left half-plane. -/
theorem realCubic_root_re_neg {a₃ a₂ a₁ a₀ : ℝ} (h₃ : 0 < a₃) (h₂ : 0 < a₂) (h₁ : 0 < a₁)
    (h₀ : 0 < a₀) (hRH : a₀ * a₃ < a₁ * a₂) {σ : ℂ}
    (hσ : (a₃ : ℂ) * σ ^ 3 + a₂ * σ ^ 2 + a₁ * σ + a₀ = 0) : σ.re < 0 := by
  have hre : a₃ * (σ.re ^ 3 - 3 * σ.re * σ.im ^ 2) + a₂ * (σ.re ^ 2 - σ.im ^ 2)
      + a₁ * σ.re + a₀ = 0 := by
    rw [← realCubic_re, hσ, Complex.zero_re]
  have him : σ.im * (a₃ * (3 * σ.re ^ 2 - σ.im ^ 2) + 2 * a₂ * σ.re + a₁) = 0 := by
    rw [← realCubic_im, hσ, Complex.zero_im]
  by_contra hx
  push Not at hx
  have t3 : 0 ≤ σ.re ^ 3 := pow_nonneg hx 3
  have t2 : 0 ≤ σ.re ^ 2 := pow_nonneg hx 2
  rcases eq_or_ne σ.im 0 with hy | hy
  · rw [hy] at hre
    have := mul_nonneg h₃.le t3
    have := mul_nonneg h₂.le t2
    have := mul_nonneg h₁.le hx
    nlinarith
  · have hI : a₃ * (3 * σ.re ^ 2 - σ.im ^ 2) + 2 * a₂ * σ.re + a₁ = 0 :=
      (mul_eq_zero.mp him).resolve_left hy
    have hpoly : 8 * a₃ ^ 2 * σ.re ^ 3 + 8 * (a₂ * a₃) * σ.re ^ 2
        + (2 * a₂ ^ 2 + 2 * (a₁ * a₃)) * σ.re + (a₁ * a₂ - a₀ * a₃) = 0 := by
      linear_combination (-a₃) * hre + (3 * a₃ * σ.re + a₂) * hI
    have := mul_nonneg (mul_nonneg (by norm_num : (0 : ℝ) ≤ 8) (pow_pos h₃ 2).le) t3
    have := mul_nonneg (mul_nonneg (by norm_num : (0 : ℝ) ≤ 8) (mul_pos h₂ h₃).le) t2
    have := mul_nonneg (by nlinarith [mul_pos h₁ h₃, sq_nonneg a₂] :
      (0 : ℝ) ≤ 2 * a₂ ^ 2 + 2 * (a₁ * a₃)) hx
    linarith

/-- Transverse force balance on a rotor that carries a current loop:
`m (∂t + v ∂x)² z + K z + B ∂x⁴ z - H i`, where `H i` is the force of the loop current `i`
on the rotor. -/
def loopForceResidual (m v K B H : ℝ) (z i : ℝ → ℝ → ℂ) : ℝ → ℝ → ℂ := fun t x =>
  m * Dt v (Dt v z) t x + K * z t x + B * dx (dx (dx (dx z))) t x - H * i t x

/-- Circuit equation of a shorted loop of inductance `L` and resistance `R` riding on the
rotor: `L (∂t + v ∂x) i + R i + H (∂t + v ∂x) z`. Both rates are material derivatives, so
the only loss is in the rotor's frame. -/
def loopCircuitResidual (v L R H : ℝ) (z i : ℝ → ℝ → ℂ) : ℝ → ℝ → ℂ := fun t x =>
  L * Dt v i t x + R * i t x + H * Dt v z t x

theorem loopForceResidual_planeWave (m v K B H : ℝ) (s c : ℂ) (k t x : ℝ) :
    loopForceResidual m v K B H (planeWave s k) (fun t x => c * planeWave s k t x) t x
      = (m * (s + I * k * v) ^ 2 + K + B * k ^ 4 - H * c) * planeWave s k t x := by
  rw [planeWave_eq_one_mul s k]
  simp only [loopForceResidual, Dt_const_mul_planeWave, dx_const_mul_planeWave]
  linear_combination ((B : ℂ) * k ^ 4 * planeWave s k t x) * Complex.I_pow_four

theorem loopCircuitResidual_planeWave (v L R H : ℝ) (s c : ℂ) (k t x : ℝ) :
    loopCircuitResidual v L R H (planeWave s k) (fun t x => c * planeWave s k t x) t x
      = (L * c * (s + I * k * v) + R * c + H * (s + I * k * v)) * planeWave s k t x := by
  simp only [loopCircuitResidual, Dt_const_mul_planeWave]
  rw [planeWave_eq_one_mul s k]
  simp only [Dt_const_mul_planeWave]
  ring

/-- Every complex root of the rotor/loop cubic
`m L σ³ + m R σ² + (H² + κ L) σ + κ R` (with `σ = s + i k v`, `κ = K + B k⁴`) has negative
real part. -/
theorem loop_cubic_root_re_neg {m L R H κ : ℝ} (hm : 0 < m) (hL : 0 < L) (hR : 0 < R)
    (hH : H ≠ 0) (hκ : 0 < κ) {σ : ℂ}
    (hσ : ((m * L : ℝ) : ℂ) * σ ^ 3 + ((m * R : ℝ) : ℂ) * σ ^ 2
      + ((H ^ 2 + κ * L : ℝ) : ℂ) * σ + ((κ * R : ℝ) : ℂ) = 0) : σ.re < 0 := by
  have hH2 : 0 < H ^ 2 := by positivity
  refine realCubic_root_re_neg (mul_pos hm hL) (mul_pos hm hR)
    (add_pos hH2 (mul_pos hκ hL)) (mul_pos hκ hR) ?_ hσ
  nlinarith [mul_pos (mul_pos hm hR) hH2]

/-- **Rotor-frame loop damping is stabilising at every wavenumber.** A rotor on a rigid
guide carries a shorted loop (`L, R > 0`, coupling `H ≠ 0`); there is no lab-frame loss.
If the displacement `exp (s t + i k x)` and current `c exp (s t + i k x)`, for any complex
amplitude `c`, solve the force balance and the circuit equation, then `s.re < 0`: for every
stream speed `v`, every wavenumber `k` with `K + B k⁴ > 0`, and every `L / R`. -/
theorem rotor_loop_planeWave_decays {m v K B H L R k : ℝ} (hm : 0 < m) (hL : 0 < L)
    (hR : 0 < R) (hH : H ≠ 0) (hκ : 0 < K + B * k ^ 4) {s c : ℂ}
    (hforce : ∀ t x, loopForceResidual m v K B H (planeWave s k)
      (fun t x => c * planeWave s k t x) t x = 0)
    (hcirc : ∀ t x, loopCircuitResidual v L R H (planeWave s k)
      (fun t x => c * planeWave s k t x) t x = 0) : s.re < 0 := by
  have e1 := hforce 0 0
  rw [loopForceResidual_planeWave] at e1
  replace e1 := (mul_eq_zero.mp e1).resolve_right (planeWave_ne_zero _ _ _ _)
  have e2 := hcirc 0 0
  rw [loopCircuitResidual_planeWave] at e2
  replace e2 := (mul_eq_zero.mp e2).resolve_right (planeWave_ne_zero _ _ _ _)
  have hcubic : ((m * L : ℝ) : ℂ) * (s + I * k * v) ^ 3 + ((m * R : ℝ) : ℂ) * (s + I * k * v) ^ 2
      + ((H ^ 2 + (K + B * k ^ 4) * L : ℝ) : ℂ) * (s + I * k * v)
      + (((K + B * k ^ 4) * R : ℝ) : ℂ) = 0 := by
    push_cast
    linear_combination ((L : ℂ) * (s + I * k * v) + R) * e1 + (H : ℂ) * e2
  have h := loop_cubic_root_re_neg hm hL hR hH hκ hcubic
  have hre : (s + I * (k : ℂ) * (v : ℂ)).re = s.re := by simp
  rwa [hre] at h

end

end LaunchLoop

#print axioms LaunchLoop.rotorResidual_planeWave
#print axioms LaunchLoop.planeWave_solves_rotor_iff
#print axioms LaunchLoop.twoFrame_stable
#print axioms LaunchLoop.twoFrame_unstable
#print axioms LaunchLoop.twoFrame_marginal
#print axioms LaunchLoop.twoFrame_stable_iff
#print axioms LaunchLoop.rotor_planeWaves_decay_iff
#print axioms LaunchLoop.lab_damping_growing_planeWave
#print axioms LaunchLoop.total_momentum_affine
#print axioms LaunchLoop.total_momentum_unbounded
#print axioms LaunchLoop.streamsResidual_planeWave
#print axioms LaunchLoop.span_growth_rate
#print axioms LaunchLoop.span_unstable_iff
#print axioms LaunchLoop.span_growing_planeWave_iff
#print axioms LaunchLoop.launch_loop_cruise_growing_planeWave
#print axioms LaunchLoop.birch_twin_ring_growing_planeWave
#print axioms LaunchLoop.loop_cubic_root_re_neg
#print axioms LaunchLoop.rotor_loop_planeWave_decays
