import LeanGeom.Polytope
import Mathlib.Analysis.Convex.Deriv
import Mathlib.Analysis.Convex.SpecificFunctions.Pow
import Mathlib.Analysis.Convex.SpecificFunctions.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.InverseDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Deriv

/-!
# Section 6 coupling, interpolation, arm-combination, and weak-chain algebra

Transferable real-analytic and combinatorial core of the two-sided section test (§6 of the
reference analysis) and the weak-blocker chain cap (`Lemma W`):

1. `secF`, `secG`, `secG3`, and `score5` with monotonicity, homogeneity, and joint convexity.
2. Direct elementary proof of `Lemma 6.4` (`secG_antitoneOn`, `secG_convexOn`, `secG3_antitoneOn`,
   `secG3_convexOn`) via the exact rational reduction
   `secG a = (3/16) * (max 0 (secH a))^2` and sum-of-squares certificates for `secH'` and
   `secH3''` — avoiding any overstated multivariable product-convexity claim and requiring no Sturm
   sequences.
3. `score5_r11_jensen` and `score5_r11_neg`: arm-combination Jensen inequality with cancelling
   transfers `(tn, tl)`.
4. `r11_all_16_assignments` (plus negative controls and literal-rule equivalence): exhaustive
   verification of the 16 global assignments of the two-arm swap/plan/transfer bookkeeping.
5. `weak_blocker_cos_step`, `prod_cos_le_cos_sum_div_pow`, `chain_cap_cos_pow`,
   `r3Angle_triangle`, and `lemma_W_wall_bound`.
-/

namespace LeanGeom

open Set Real

/-! ## Definitions of `secF`, `secG`, `secG3`, and `score5` -/

/-- Two-sided section term `F(u, v) = 3 + 2 u^{-1/3} - v^{2/3}`. -/
noncomputable def secF (u v : ℝ) : ℝ :=
  3 + 2 * u ^ (-(1 : ℝ) / 3) - v ^ ((2 : ℝ) / 3)

/-- Height-mismatch penalty `G(a) = (3/16) (max 0 (2 - a))² (1 + 3/a² + 2/a³)²`. -/
noncomputable def secG (a : ℝ) : ℝ :=
  (3 / 16 : ℝ) * (max 0 (2 - a)) ^ 2 * (1 + 3 / a ^ 2 + 2 / a ^ 3) ^ 2

/-- Cube-root-composed penalty `β ↦ G(β^{1/3})`. -/
noncomputable def secG3 (β : ℝ) : ℝ :=
  secG (β ^ ((1 : ℝ) / 3))

/-- Five-ratio coupling score `Φ(m, n₊, l₊, n₋, l₋, b)`. -/
noncomputable def score5 (m np lp nm lm b : ℝ) : ℝ :=
  secF (np / m) (lp / m) + secF (nm / m) (lm / m) + secG3 (b / m)

/-! ## Generic 1-D convexity and monotonicity helpers -/

private theorem convexOn_max_zero {s : Set ℝ} {f : ℝ → ℝ} (hconv : ConvexOn ℝ s f) :
    ConvexOn ℝ s (fun x => max 0 (f x)) := by
  refine ⟨hconv.1, fun x hx y hy a b ha hb hab => ?_⟩
  refine max_le ?_ ?_
  · exact add_nonneg (mul_nonneg ha (le_max_left 0 _)) (mul_nonneg hb (le_max_left 0 _))
  · calc f (a • x + b • y)
        ≤ a * f x + b * f y := hconv.2 hx hy ha hb hab
      _ ≤ a * max 0 (f x) + b * max 0 (f y) :=
          add_le_add (mul_le_mul_of_nonneg_left (le_max_right 0 _) ha)
            (mul_le_mul_of_nonneg_left (le_max_right 0 _) hb)

private theorem convexOn_sq_nonneg {s : Set ℝ} {f : ℝ → ℝ}
    (hnn : ∀ x ∈ s, 0 ≤ f x) (hconv : ConvexOn ℝ s f) :
    ConvexOn ℝ s (fun x => (f x) ^ 2) := by
  refine ⟨hconv.1, fun x hx y hy a b ha hb hab => ?_⟩
  have h1 : f (a • x + b • y) ≤ a * f x + b * f y := hconv.2 hx hy ha hb hab
  have h2 : 0 ≤ f (a • x + b • y) := hnn _ (hconv.1 hx hy ha hb hab)
  have hsq : (f (a • x + b • y)) ^ 2 ≤ (a * f x + b * f y) ^ 2 :=
    pow_le_pow_left₀ h2 h1 2
  have hquad : (a * f x + b * f y) ^ 2 ≤ a * (f x) ^ 2 + b * (f y) ^ 2 := by
    have hb' : b = 1 - a := by linarith
    have hid : a * (f x) ^ 2 + b * (f y) ^ 2 - (a * f x + b * f y) ^ 2 =
        a * b * (f x - f y) ^ 2 := by
      rw [hb']; ring
    nlinarith [mul_nonneg (mul_nonneg ha hb) (sq_nonneg (f x - f y))]
  exact hsq.trans hquad

private theorem antitoneOn_max_zero {s : Set ℝ} {f : ℝ → ℝ} (hanti : AntitoneOn f s) :
    AntitoneOn (fun x => max 0 (f x)) s :=
  fun _ hx _ hy hxy => max_le_max_left 0 (hanti hx hy hxy)

private theorem antitoneOn_sq_nonneg {s : Set ℝ} {f : ℝ → ℝ}
    (hnn : ∀ x ∈ s, 0 ≤ f x) (hanti : AntitoneOn f s) :
    AntitoneOn (fun x => (f x) ^ 2) s :=
  fun _ hx _ hy hxy => pow_le_pow_left₀ (hnn _ hy) (hanti hx hy hxy) 2

private theorem convexOn_of_hasDerivAt_mono_Ioi {f f' : ℝ → ℝ}
    (hd : ∀ x ∈ Ioi (0 : ℝ), HasDerivAt f (f' x) x)
    (hmono : MonotoneOn f' (Ioi (0 : ℝ))) :
    ConvexOn ℝ (Ioi (0 : ℝ)) f := by
  have hmono' : MonotoneOn (deriv f) (interior (Ioi (0 : ℝ))) := by
    intro x hx y hy hxy
    have hx' : x ∈ Ioi (0 : ℝ) := by simpa [interior_Ioi] using hx
    have hy' : y ∈ Ioi (0 : ℝ) := by simpa [interior_Ioi] using hy
    rw [(hd x hx').deriv, (hd y hy').deriv]
    exact hmono hx' hy' hxy
  exact hmono'.convexOn_of_deriv (convex_Ioi 0)
    (fun x hx => (hd x hx).continuousAt.continuousWithinAt)
    (fun x hx => (hd x (by simpa [interior_Ioi] using hx)).differentiableAt.differentiableWithinAt)

private theorem antitoneOn_of_hasDerivAt_nonpos_Ioi {f f' : ℝ → ℝ}
    (hd : ∀ x ∈ Ioi (0 : ℝ), HasDerivAt f (f' x) x)
    (hnp : ∀ x ∈ Ioi (0 : ℝ), f' x ≤ 0) :
    AntitoneOn f (Ioi (0 : ℝ)) :=
  antitoneOn_of_hasDerivWithinAt_nonpos (convex_Ioi 0)
    (fun x hx => (hd x hx).continuousAt.continuousWithinAt)
    (fun x hx => (hd x (by simpa [interior_Ioi] using hx)).hasDerivWithinAt)
    (fun x hx => hnp x (by simpa [interior_Ioi] using hx))

private theorem monotoneOn_of_hasDerivAt_nonneg_Ioi {f f' : ℝ → ℝ}
    (hd : ∀ x ∈ Ioi (0 : ℝ), HasDerivAt f (f' x) x)
    (hnn : ∀ x ∈ Ioi (0 : ℝ), 0 ≤ f' x) :
    MonotoneOn f (Ioi (0 : ℝ)) :=
  monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ioi 0)
    (fun x hx => (hd x hx).continuousAt.continuousWithinAt)
    (fun x hx => (hd x (by simpa [interior_Ioi] using hx)).hasDerivWithinAt)
    (fun x hx => hnn x (by simpa [interior_Ioi] using hx))

/-! ## Properties of `secF` -/

theorem secF_antitone_left {u₁ u₂ v : ℝ} (hu₁ : 0 < u₁) (hle : u₁ ≤ u₂) :
    secF u₂ v ≤ secF u₁ v := by
  have hpow : u₂ ^ (-(1 : ℝ) / 3) ≤ u₁ ^ (-(1 : ℝ) / 3) :=
    rpow_le_rpow_of_nonpos hu₁ hle (by norm_num)
  unfold secF; linarith

theorem secF_antitone_right {u v₁ v₂ : ℝ} (hv₁ : 0 ≤ v₁) (hle : v₁ ≤ v₂) :
    secF u v₂ ≤ secF u v₁ := by
  have hpow : v₁ ^ ((2 : ℝ) / 3) ≤ v₂ ^ ((2 : ℝ) / 3) :=
    rpow_le_rpow hv₁ hle (by norm_num)
  unfold secF; linarith

theorem secF_mono {u₁ u₂ v₁ v₂ : ℝ} (hu₁ : 0 < u₁) (hu : u₁ ≤ u₂)
    (hv₁ : 0 ≤ v₁) (hv : v₁ ≤ v₂) :
    secF u₂ v₂ ≤ secF u₁ v₁ :=
  (secF_antitone_right hv₁ hv).trans (secF_antitone_left hu₁ hu)

private theorem convexOn_rpow_neg_third :
    ConvexOn ℝ (Ioi (0 : ℝ)) (fun u : ℝ => u ^ (-(1 : ℝ) / 3)) := by
  have hd : ∀ u ∈ Ioi (0 : ℝ),
      HasDerivAt (fun x : ℝ => x ^ (-(1 : ℝ) / 3)) ((-(1 : ℝ) / 3) * u ^ (-(4 : ℝ) / 3)) u := by
    intro u hu
    have h := hasDerivAt_rpow_const (p := -(1 : ℝ) / 3) (Or.inl (ne_of_gt hu))
    convert h using 2; norm_num
  refine convexOn_of_hasDerivAt_mono_Ioi hd ?_
  intro x hx y hy hxy
  have hpow : y ^ (-(4 : ℝ) / 3) ≤ x ^ (-(4 : ℝ) / 3) :=
    rpow_le_rpow_of_nonpos hx hxy (by norm_num)
  linarith

private theorem convexOn_neg_rpow_two_thirds :
    ConvexOn ℝ (Ici (0 : ℝ)) (fun v : ℝ => -(v ^ ((2 : ℝ) / 3))) :=
  (concaveOn_rpow (by norm_num : (0 : ℝ) ≤ 2 / 3) (by norm_num : (2 : ℝ) / 3 ≤ 1)).neg

/-- `secF` is jointly convex on `(0, ∞) × [0, ∞)`. -/
theorem secF_convexOn :
    ConvexOn ℝ (Ioi (0 : ℝ) ×ˢ Ici (0 : ℝ)) (fun p : ℝ × ℝ => secF p.1 p.2) := by
  refine ⟨(convex_Ioi (0 : ℝ)).prod (convex_Ici (0 : ℝ)), fun p hp q hq a b ha hb hab => ?_⟩
  have hu : (a • p + b • q).1 ^ (-(1 : ℝ) / 3) ≤
      a * p.1 ^ (-(1 : ℝ) / 3) + b * q.1 ^ (-(1 : ℝ) / 3) := by
    simpa [Prod.fst_add, Prod.smul_fst, smul_eq_mul] using
      convexOn_rpow_neg_third.2 hp.1 hq.1 ha hb hab
  have hv : -((a • p + b • q).2 ^ ((2 : ℝ) / 3)) ≤
      a * (-(p.2 ^ ((2 : ℝ) / 3))) + b * (-(q.2 ^ ((2 : ℝ) / 3))) := by
    simpa [Prod.snd_add, Prod.smul_snd, smul_eq_mul] using
      convexOn_neg_rpow_two_thirds.2 hp.2 hq.2 ha hb hab
  show secF (a • p + b • q).1 (a • p + b • q).2 ≤
    a • secF p.1 p.2 + b • secF q.1 q.2
  simp only [secF, smul_eq_mul]
  linarith

/-! ## Properties of `secG` and `secG3` (Lemma 6.4) -/

/-- Exact factor inside `secG` for `a > 0`:
`(2 - a) * (1 + 3/a² + 2/a³) = 2 - a - 3/a + 4/a² + 4/a³`. -/
private noncomputable def secH (a : ℝ) : ℝ :=
  2 - a - 3 / a + 4 / a ^ 2 + 4 / a ^ 3

private noncomputable def secH' (a : ℝ) : ℝ :=
  -1 + 3 / a ^ 2 - 8 / a ^ 3 - 12 / a ^ 4

private noncomputable def secH'' (a : ℝ) : ℝ :=
  -6 / a ^ 3 + 24 / a ^ 4 + 48 / a ^ 5

private theorem secH_eq_factor {a : ℝ} (ha : a ≠ 0) :
    (2 - a) * (1 + 3 / a ^ 2 + 2 / a ^ 3) = secH a := by
  unfold secH; field_simp [ha]; ring

theorem secG_eq_secH {a : ℝ} (ha : 0 < a) :
    secG a = (3 / 16 : ℝ) * (max 0 (secH a)) ^ 2 := by
  have hfac_pos : 0 < 1 + 3 / a ^ 2 + 2 / a ^ 3 := by positivity
  have hmax : max 0 (2 - a) * (1 + 3 / a ^ 2 + 2 / a ^ 3) = max 0 (secH a) := by
    rw [← secH_eq_factor ha.ne']
    by_cases h : 0 ≤ 2 - a
    · rw [max_eq_right h, max_eq_right (mul_nonneg h hfac_pos.le)]
    · push Not at h
      rw [max_eq_left h.le, zero_mul, max_eq_left (mul_nonpos_of_nonpos_of_nonneg h.le hfac_pos.le)]
  calc secG a
      = (3 / 16 : ℝ) * (max 0 (2 - a) * (1 + 3 / a ^ 2 + 2 / a ^ 3)) ^ 2 := by
          unfold secG; ring
    _ = (3 / 16 : ℝ) * (max 0 (secH a)) ^ 2 := by rw [hmax]

private theorem hasDerivAt_const_div_pow (c : ℝ) (n : Nat) {a : ℝ} (ha : a ≠ 0) :
    HasDerivAt (fun x : ℝ => c / x ^ n) (-(c * (n : ℝ) / a ^ (n + 1))) a := by
  have hpow : HasDerivAt (fun x : ℝ => x ^ n) ((n : ℝ) * a ^ (n - 1)) a := hasDerivAt_pow n a
  have h := (hasDerivAt_const a c).div hpow (pow_ne_zero n ha)
  refine h.congr_deriv ?_
  cases n with
  | zero => simp
  | succ k =>
    simp only [Nat.add_sub_cancel]
    field_simp [ha]; ring

private theorem hasDerivAt_secH {a : ℝ} (ha : a ≠ 0) :
    HasDerivAt secH (secH' a) a := by
  have h1 : HasDerivAt (fun x : ℝ => (2 : ℝ) - x) (-1) a := by
    have := (hasDerivAt_const a (2 : ℝ)).sub (hasDerivAt_id a)
    exact this.congr_deriv (by ring)
  have h2 : HasDerivAt (fun x : ℝ => (3 : ℝ) / x) (-(3 / a ^ 2)) a := by
    have h := hasDerivAt_const_div_pow 3 1 ha
    simpa [pow_one] using h
  have h3 : HasDerivAt (fun x : ℝ => (4 : ℝ) / x ^ 2) (-(8 / a ^ 3)) a := by
    have h := hasDerivAt_const_div_pow 4 2 ha
    exact h.congr_deriv (by ring)
  have h4 : HasDerivAt (fun x : ℝ => (4 : ℝ) / x ^ 3) (-(12 / a ^ 4)) a := by
    have h := hasDerivAt_const_div_pow 4 3 ha
    exact h.congr_deriv (by ring)
  have hall := ((h1.sub h2).add h3).add h4
  refine hall.congr_deriv ?_
  unfold secH'; ring

private theorem hasDerivAt_secH' {a : ℝ} (ha : a ≠ 0) :
    HasDerivAt secH' (secH'' a) a := by
  have h1 : HasDerivAt (fun _ : ℝ => (-1 : ℝ)) 0 a := hasDerivAt_const a (-1)
  have h2 : HasDerivAt (fun x : ℝ => (3 : ℝ) / x ^ 2) (-(6 / a ^ 3)) a := by
    have h := hasDerivAt_const_div_pow 3 2 ha
    exact h.congr_deriv (by ring)
  have h3 : HasDerivAt (fun x : ℝ => (8 : ℝ) / x ^ 3) (-(24 / a ^ 4)) a := by
    have h := hasDerivAt_const_div_pow 8 3 ha
    exact h.congr_deriv (by ring)
  have h4 : HasDerivAt (fun x : ℝ => (12 : ℝ) / x ^ 4) (-(48 / a ^ 5)) a := by
    have h := hasDerivAt_const_div_pow 12 4 ha
    exact h.congr_deriv (by ring)
  have hall := ((h1.add h2).sub h3).sub h4
  refine hall.congr_deriv ?_
  unfold secH''; ring

private theorem secH'_neg {a : ℝ} (ha : 0 < a) : secH' a < 0 := by
  have hid : secH' a = -((a ^ 2 - 3 / 2) ^ 2 + 8 * a + 39 / 4) / a ^ 4 := by
    unfold secH'; field_simp [ha.ne']; ring
  rw [hid]
  have hnum : 0 < (a ^ 2 - 3 / 2) ^ 2 + 8 * a + 39 / 4 := by
    nlinarith [sq_nonneg (a ^ 2 - 3 / 2)]
  have hden : 0 < a ^ 4 := pow_pos ha 4
  exact div_neg_of_neg_of_pos (neg_neg_of_pos hnum) hden

private theorem secH_antitoneOn : AntitoneOn secH (Ioi (0 : ℝ)) :=
  antitoneOn_of_hasDerivAt_nonpos_Ioi (fun _ ha => hasDerivAt_secH ha.ne')
    (fun _ ha => (secH'_neg ha).le)

private theorem secH_two : secH 2 = 0 := by
  unfold secH; norm_num

private theorem secH_nonpos_of_ge_two {a : ℝ} (ha : 2 ≤ a) : secH a ≤ 0 := by
  rw [← secH_two]
  have ha_mem : a ∈ Ioi (0 : ℝ) := show (0 : ℝ) < a by linarith
  exact secH_antitoneOn (by norm_num : (2 : ℝ) ∈ Ioi 0) ha_mem ha

theorem secG_nonneg (a : ℝ) : 0 ≤ secG a := by
  unfold secG; positivity

theorem secG_eq_zero_of_ge_two {a : ℝ} (ha : 2 ≤ a) : secG a = 0 := by
  unfold secG
  have h0 : max 0 (2 - a) = 0 := max_eq_left (by linarith)
  simp [h0]

/-- `secG` is nonincreasing on `(0, ∞)`. -/
theorem secG_antitoneOn : AntitoneOn secG (Ioi (0 : ℝ)) := by
  intro a ha b hb hab
  rw [secG_eq_secH ha, secG_eq_secH hb]
  have h := antitoneOn_sq_nonneg (fun _ _ => le_max_left 0 _) (antitoneOn_max_zero secH_antitoneOn)
    ha hb hab
  linarith

/-- `secG` is convex on `(0, ∞)` (proved directly via `secH'' > 0` on `(0, 2]`). -/
theorem secG_convexOn : ConvexOn ℝ (Ioi (0 : ℝ)) secG := by
  have hH_Ioc : ConvexOn ℝ (Ioc (0 : ℝ) 2) secH := by
    have hmono' : MonotoneOn (deriv secH) (interior (Ioc (0 : ℝ) 2)) := by
      have hderiv_mono : MonotoneOn secH' (Ioo (0 : ℝ) 2) :=
        monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ioo 0 2)
          (fun x hx => (hasDerivAt_secH' hx.1.ne').continuousAt.continuousWithinAt)
          (fun x hx => (hasDerivAt_secH' (by
            have : x ∈ Ioo (0 : ℝ) 2 := by simpa [interior_Ioo] using hx
            exact this.1.ne')).hasDerivWithinAt)
          (fun x hx => by
            have hmem : x ∈ Ioo (0 : ℝ) 2 := by simpa [interior_Ioo] using hx
            have hxpos : 0 < x := hmem.1
            have hxlt : x < 2 := hmem.2
            have hid : secH'' x = 6 * (8 + 4 * x - x ^ 2) / x ^ 5 := by
              unfold secH''; field_simp [hxpos.ne']; ring
            rw [hid]
            apply div_nonneg _ (pow_nonneg hxpos.le 5)
            nlinarith)
      intro x hx y hy hxy
      have hx' : x ∈ Ioo (0 : ℝ) 2 := by simpa [interior_Ioc] using hx
      have hy' : y ∈ Ioo (0 : ℝ) 2 := by simpa [interior_Ioc] using hy
      rw [(hasDerivAt_secH hx'.1.ne').deriv, (hasDerivAt_secH hy'.1.ne').deriv]
      exact hderiv_mono hx' hy' hxy
    exact hmono'.convexOn_of_deriv (convex_Ioc 0 2)
      (fun x hx => (hasDerivAt_secH hx.1.ne').continuousAt.continuousWithinAt)
      (fun x hx => (hasDerivAt_secH (by
        have : x ∈ Ioo (0 : ℝ) 2 := by simpa [interior_Ioc] using hx
        exact this.1.ne')).differentiableAt.differentiableWithinAt)
  have hmax_clamp : ∀ x y s t : ℝ, 0 < x → x ≤ 2 → 2 < y → 0 ≤ s → 0 ≤ t → s + t = 1 →
      s * x + t * y ≤ 2 →
      max 0 (secH (s * x + t * y)) ≤ s * max 0 (secH x) + t * max 0 (secH y) := by
    intro x y s t hx hx2 hy2 hs ht hst hcomb
    by_cases ht0 : t = 0
    · have hs1 : s = 1 := by linarith
      simp [hs1, ht0]
    have ht_pos : 0 < t := lt_of_le_of_ne ht (Ne.symm ht0)
    have hx_lt2 : x < 2 := by
      by_contra hge; push Not at hge
      have hxeq : x = 2 := le_antisymm hx2 hge
      nlinarith
    have hden : 0 < 2 - x := by linarith
    let w : ℝ := (s * x + t * y - x) / (2 - x)
    have hnum_nn : 0 ≤ s * x + t * y - x := by
      have : s * x + t * y - x = t * (y - x) := by
        have hs' : s = 1 - t := by linarith
        rw [hs']; ring
      rw [this]; exact mul_nonneg ht (by linarith)
    have hw0 : 0 ≤ w := div_nonneg hnum_nn hden.le
    have hw1 : w ≤ 1 := (div_le_one hden).mpr (by linarith)
    have h1w_le_s : 1 - w ≤ s := by
      have h1w : s - (1 - w) = t * (y - 2) / (2 - x) := by
        dsimp [w]; field_simp [hden.ne']
        have hs' : s = 1 - t := by linarith
        rw [hs']; ring
      have : 0 ≤ t * (y - 2) / (2 - x) :=
        div_nonneg (mul_nonneg ht (by linarith)) hden.le
      linarith
    have hpt : (1 - w) * x + w * (2 : ℝ) = s * x + t * y := by
      dsimp [w]; field_simp [hden.ne']; ring
    have hstep := (convexOn_max_zero hH_Ioc).2 ⟨hx, hx2⟩ ⟨by norm_num, le_rfl⟩
      (by linarith : 0 ≤ 1 - w) hw0 (by ring)
    dsimp only at hstep
    simp only [secH_two, max_self, smul_eq_mul, mul_zero, add_zero] at hstep
    rw [hpt] at hstep
    rw [max_eq_left (secH_nonpos_of_ge_two hy2.le), mul_zero, add_zero]
    exact hstep.trans (mul_le_mul_of_nonneg_right h1w_le_s (le_max_left 0 _))
  have hmax_conv : ConvexOn ℝ (Ioi (0 : ℝ)) (fun a => max 0 (secH a)) := by
    refine ⟨convex_Ioi 0, fun x hx y hy s t hs ht hst => ?_⟩
    show max 0 (secH (s * x + t * y)) ≤ s * max 0 (secH x) + t * max 0 (secH y)
    by_cases hcomb : s * x + t * y ≤ 2
    · by_cases hx2 : x ≤ 2
      · by_cases hy2 : y ≤ 2
        · have h := (convexOn_max_zero hH_Ioc).2 ⟨hx, hx2⟩ ⟨hy, hy2⟩ hs ht hst
          simpa only [smul_eq_mul] using h
        · push Not at hy2
          exact hmax_clamp x y s t hx hx2 hy2 hs ht hst hcomb
      · push Not at hx2
        by_cases hy2 : y ≤ 2
        · have h := hmax_clamp y x t s hy hy2 hx2 ht hs (by linarith) (by linarith)
          rw [add_comm (s * x), add_comm (s * max 0 (secH x))]
          exact h
        · push Not at hy2
          have hgt : 2 < s * x + t * y := by
            have h1 : 0 ≤ s * (x - 2) := mul_nonneg hs (by linarith)
            have h2 : 0 ≤ t * (y - 2) := mul_nonneg ht (by linarith)
            by_cases hs0 : s = 0
            · have ht1 : t = 1 := by linarith
              simp [hs0, ht1]; linarith
            · have hs_pos : 0 < s := lt_of_le_of_ne hs (Ne.symm hs0)
              nlinarith
          linarith
    · push Not at hcomb
      rw [max_eq_left (secH_nonpos_of_ge_two hcomb.le)]
      exact add_nonneg (mul_nonneg hs (le_max_left 0 _)) (mul_nonneg ht (le_max_left 0 _))
  have hsq : ConvexOn ℝ (Ioi (0 : ℝ)) (fun a => (max 0 (secH a)) ^ 2) :=
    convexOn_sq_nonneg (fun _ _ => le_max_left 0 _) hmax_conv
  refine ⟨convex_Ioi 0, fun x hx y hy s t hs ht hst => ?_⟩
  have hx' : 0 < x := hx
  have hy' : 0 < y := hy
  have hcomb : 0 < s * x + t * y := (convex_Ioi 0) hx hy hs ht hst
  show secG (s * x + t * y) ≤ s * secG x + t * secG y
  rw [secG_eq_secH hcomb, secG_eq_secH hx', secG_eq_secH hy']
  have h := hsq.2 hx hy hs ht hst
  simp only [smul_eq_mul] at h
  linarith

/-- `secH3 β = secH (β^{1/3})`, smooth, strictly decreasing, and strictly convex on `(0, ∞)`. -/
private noncomputable def secH3 (β : ℝ) : ℝ := secH (β ^ ((1 : ℝ) / 3))

private noncomputable def secH3' (β : ℝ) : ℝ :=
  secH' (β ^ ((1 : ℝ) / 3)) / (3 * (β ^ ((1 : ℝ) / 3)) ^ 2)

private noncomputable def secH3'' (β : ℝ) : ℝ :=
  let a := β ^ ((1 : ℝ) / 3)
  (2 * (a ^ 2 - 3) ^ 2 + 40 * a + 54) / (9 * a ^ 9)

private theorem hasDerivAt_cbrt {β : ℝ} (hβ : 0 < β) :
    HasDerivAt (fun x : ℝ => x ^ ((1 : ℝ) / 3)) (1 / (3 * (β ^ ((1 : ℝ) / 3)) ^ 2)) β := by
  have h := hasDerivAt_rpow_const (p := (1 : ℝ) / 3) (Or.inl hβ.ne')
  refine h.congr_deriv ?_
  have hpow : β ^ ((1 : ℝ) / 3 - 1) = ((β ^ ((1 : ℝ) / 3)) ^ 2)⁻¹ := by
    rw [show (1 : ℝ) / 3 - 1 = -((2 : ℝ) / 3) by norm_num, rpow_neg hβ.le,
      show (2 : ℝ) / 3 = ((1 : ℝ) / 3) * (2 : ℕ) by norm_num, rpow_mul hβ.le, rpow_natCast]
  rw [hpow]; ring

private theorem hasDerivAt_secH3 {β : ℝ} (hβ : 0 < β) :
    HasDerivAt secH3 (secH3' β) β := by
  have ha_pos : 0 < β ^ ((1 : ℝ) / 3) := rpow_pos_of_pos hβ _
  have h : HasDerivAt (fun x : ℝ => secH (x ^ ((1 : ℝ) / 3)))
      (secH' (β ^ ((1 : ℝ) / 3)) * (1 / (3 * (β ^ ((1 : ℝ) / 3)) ^ 2))) β :=
    HasDerivAt.comp β (hasDerivAt_secH ha_pos.ne') (hasDerivAt_cbrt hβ)
  refine h.congr_deriv ?_
  unfold secH3'; ring

private theorem hasDerivAt_secH3' {β : ℝ} (hβ : 0 < β) :
    HasDerivAt secH3' (secH3'' β) β := by
  set a := β ^ ((1 : ℝ) / 3) with ha_def
  have ha_pos : 0 < a := rpow_pos_of_pos hβ _
  have hd_cbrt : HasDerivAt (fun x : ℝ => x ^ ((1 : ℝ) / 3)) (1 / (3 * a ^ 2)) β :=
    hasDerivAt_cbrt hβ
  have hd_num : HasDerivAt (fun x : ℝ => secH' (x ^ ((1 : ℝ) / 3)))
      (secH'' a * (1 / (3 * a ^ 2))) β :=
    HasDerivAt.comp β (hasDerivAt_secH' ha_pos.ne') hd_cbrt
  have hd_den : HasDerivAt (fun x : ℝ => 3 * (x ^ ((1 : ℝ) / 3)) ^ 2)
      (3 * (2 * a * (1 / (3 * a ^ 2)))) β := by
    have hp : HasDerivAt (fun x : ℝ => (x ^ ((1 : ℝ) / 3)) ^ 2)
        (2 * a ^ 1 * (1 / (3 * a ^ 2))) β := hd_cbrt.pow 2
    exact (hp.const_mul 3).congr_deriv (by ring)
  have h : HasDerivAt (fun x : ℝ => secH' (x ^ ((1 : ℝ) / 3)) / (3 * (x ^ ((1 : ℝ) / 3)) ^ 2))
      ((secH'' a * (1 / (3 * a ^ 2)) * (3 * a ^ 2) -
        secH' a * (3 * (2 * a * (1 / (3 * a ^ 2))))) / (3 * a ^ 2) ^ 2) β :=
    hd_num.div hd_den (by positivity)
  refine h.congr_deriv ?_
  unfold secH3'' secH'' secH'
  rw [← ha_def]
  field_simp [ha_pos.ne']
  ring

private theorem secH3'_neg {β : ℝ} (hβ : 0 < β) : secH3' β < 0 := by
  have ha_pos : 0 < β ^ ((1 : ℝ) / 3) := rpow_pos_of_pos hβ _
  exact div_neg_of_neg_of_pos (secH'_neg ha_pos) (by positivity)

private theorem secH3''_pos {β : ℝ} (hβ : 0 < β) : 0 < secH3'' β := by
  unfold secH3''
  have ha_pos : 0 < β ^ ((1 : ℝ) / 3) := rpow_pos_of_pos hβ _
  apply div_pos _ (by positivity)
  nlinarith [sq_nonneg ((β ^ ((1 : ℝ) / 3)) ^ 2 - 3)]

private theorem secH3_antitoneOn : AntitoneOn secH3 (Ioi (0 : ℝ)) :=
  antitoneOn_of_hasDerivAt_nonpos_Ioi (fun _ hβ => hasDerivAt_secH3 hβ)
    (fun _ hβ => (secH3'_neg hβ).le)

private theorem secH3_convexOn : ConvexOn ℝ (Ioi (0 : ℝ)) secH3 :=
  convexOn_of_hasDerivAt_mono_Ioi (fun _ hβ => hasDerivAt_secH3 hβ)
    (monotoneOn_of_hasDerivAt_nonneg_Ioi (fun _ hβ => hasDerivAt_secH3' hβ)
      (fun _ hβ => (secH3''_pos hβ).le))

theorem secG3_eq_secH3 {β : ℝ} (hβ : 0 < β) :
    secG3 β = (3 / 16 : ℝ) * (max 0 (secH3 β)) ^ 2 :=
  secG_eq_secH (rpow_pos_of_pos hβ _)

theorem secG3_nonneg (β : ℝ) : 0 ≤ secG3 β :=
  secG_nonneg _

theorem secG3_eq_zero_of_ge_eight {β : ℝ} (hβ : 8 ≤ β) : secG3 β = 0 := by
  apply secG_eq_zero_of_ge_two
  have h8 : (8 : ℝ) ^ ((1 : ℝ) / 3) = 2 := by
    rw [show (8 : ℝ) = (2 : ℝ) ^ (3 : ℕ) by norm_num, ← rpow_natCast, ← rpow_mul (by norm_num)]
    norm_num
  rw [← h8]
  exact rpow_le_rpow (by norm_num) hβ (by norm_num)

/-- **Lemma 6.4 (monotonicity):** `β ↦ G(β^{1/3})` is nonincreasing on `(0, ∞)`. -/
theorem secG3_antitoneOn : AntitoneOn secG3 (Ioi (0 : ℝ)) := by
  intro x hx y hy hxy
  rw [secG3_eq_secH3 hx, secG3_eq_secH3 hy]
  have h := antitoneOn_sq_nonneg (fun _ _ => le_max_left 0 _)
    (antitoneOn_max_zero secH3_antitoneOn) hx hy hxy
  linarith

/-- **Lemma 6.4 (convexity):** `β ↦ G(β^{1/3})` is convex on `(0, ∞)`. -/
theorem secG3_convexOn : ConvexOn ℝ (Ioi (0 : ℝ)) secG3 := by
  have hsq : ConvexOn ℝ (Ioi (0 : ℝ)) (fun β => (max 0 (secH3 β)) ^ 2) :=
    convexOn_sq_nonneg (fun _ _ => le_max_left 0 _) (convexOn_max_zero secH3_convexOn)
  refine ⟨convex_Ioi 0, fun x hx y hy s t hs ht hst => ?_⟩
  have hx' : 0 < x := hx
  have hy' : 0 < y := hy
  have hcomb : 0 < s * x + t * y := (convex_Ioi 0) hx hy hs ht hst
  show secG3 (s * x + t * y) ≤ s * secG3 x + t * secG3 y
  rw [secG3_eq_secH3 hcomb, secG3_eq_secH3 hx', secG3_eq_secH3 hy']
  have h := hsq.2 hx hy hs ht hst
  simp only [smul_eq_mul] at h
  linarith

/-! ## Properties of `score5` and `R11` arm-combination Jensen inequality -/

theorem score5_homog {c m np lp nm lm b : ℝ} (hc : c ≠ 0) :
    score5 (c * m) (c * np) (c * lp) (c * nm) (c * lm) (c * b) =
      score5 m np lp nm lm b := by
  simp only [score5, mul_div_mul_left _ _ hc]

theorem score5_mono {m₁ m₂ np₁ np₂ lp₁ lp₂ nm₁ nm₂ lm₁ lm₂ b₁ b₂ : ℝ}
    (hm₁ : 0 < m₁) (hm : m₁ ≤ m₂)
    (hnp₁ : 0 < np₁) (hnp : np₁ ≤ np₂)
    (hlp₁ : 0 ≤ lp₁) (hlp : lp₁ ≤ lp₂)
    (hnm₁ : 0 < nm₁) (hnm : nm₁ ≤ nm₂)
    (hlm₁ : 0 ≤ lm₁) (hlm : lm₁ ≤ lm₂)
    (hb₁ : 0 < b₁) (hb : b₁ ≤ b₂) :
    score5 m₁ np₂ lp₂ nm₂ lm₂ b₂ ≤ score5 m₂ np₁ lp₁ nm₁ lm₁ b₁ := by
  have hm₂ : 0 < m₂ := lt_of_lt_of_le hm₁ hm
  have hr_np : np₁ / m₂ ≤ np₂ / m₁ :=
    calc np₁ / m₂ ≤ np₁ / m₁ := div_le_div_of_nonneg_left hnp₁.le hm₁ hm
      _ ≤ np₂ / m₁ := div_le_div_of_nonneg_right hnp hm₁.le
  have hr_lp : lp₁ / m₂ ≤ lp₂ / m₁ :=
    calc lp₁ / m₂ ≤ lp₁ / m₁ := div_le_div_of_nonneg_left hlp₁ hm₁ hm
      _ ≤ lp₂ / m₁ := div_le_div_of_nonneg_right hlp hm₁.le
  have hr_nm : nm₁ / m₂ ≤ nm₂ / m₁ :=
    calc nm₁ / m₂ ≤ nm₁ / m₁ := div_le_div_of_nonneg_left hnm₁.le hm₁ hm
      _ ≤ nm₂ / m₁ := div_le_div_of_nonneg_right hnm hm₁.le
  have hr_lm : lm₁ / m₂ ≤ lm₂ / m₁ :=
    calc lm₁ / m₂ ≤ lm₁ / m₁ := div_le_div_of_nonneg_left hlm₁ hm₁ hm
      _ ≤ lm₂ / m₁ := div_le_div_of_nonneg_right hlm hm₁.le
  have hr_b : b₁ / m₂ ≤ b₂ / m₁ :=
    calc b₁ / m₂ ≤ b₁ / m₁ := div_le_div_of_nonneg_left hb₁.le hm₁ hm
      _ ≤ b₂ / m₁ := div_le_div_of_nonneg_right hb hm₁.le
  unfold score5
  exact add_le_add
    (add_le_add
      (secF_mono (div_pos hnp₁ hm₂) hr_np (div_nonneg hlp₁ hm₂.le) hr_lp)
      (secF_mono (div_pos hnm₁ hm₂) hr_nm (div_nonneg hlm₁ hm₂.le) hr_lm))
    (secG3_antitoneOn (div_pos hb₁ hm₂) (div_pos (lt_of_lt_of_le hb₁ hb) hm₁) hr_b)

/-- **R11 arm-combination Jensen inequality** with cancelling transfers `(tn, tl)`. -/
theorem score5_r11_jensen {m₁ m₂ np₁ lp₁ nm₁ lm₁ b₁ np₂ lp₂ nm₂ lm₂ b₂ tn tl : ℝ}
    (hm₁ : 0 < m₁) (hm₂ : 0 < m₂)
    (hnp₁ : 0 < np₁ + tn) (hlp₁ : 0 ≤ lp₁ + tl)
    (hnm₁ : 0 < nm₁ - tn) (hlm₁ : 0 ≤ lm₁ - tl) (hb₁ : 0 < b₁)
    (hnp₂ : 0 < np₂ - tn) (hlp₂ : 0 ≤ lp₂ - tl)
    (hnm₂ : 0 < nm₂ + tn) (hlm₂ : 0 ≤ lm₂ + tl) (hb₂ : 0 < b₂) :
    (m₁ + m₂) * score5 (m₁ + m₂) (np₁ + tn + (np₂ - tn)) (lp₁ + tl + (lp₂ - tl))
        (nm₁ - tn + (nm₂ + tn)) (lm₁ - tl + (lm₂ + tl)) (b₁ + b₂) ≤
      m₁ * score5 m₁ (np₁ + tn) (lp₁ + tl) (nm₁ - tn) (lm₁ - tl) b₁ +
      m₂ * score5 m₂ (np₂ - tn) (lp₂ - tl) (nm₂ + tn) (lm₂ + tl) b₂ := by
  have hm : 0 < m₁ + m₂ := add_pos hm₁ hm₂
  set w₁ : ℝ := m₁ / (m₁ + m₂) with hw₁_def
  set w₂ : ℝ := m₂ / (m₁ + m₂) with hw₂_def
  have hw₁ : 0 ≤ w₁ := div_nonneg hm₁.le hm.le
  have hw₂ : 0 ≤ w₂ := div_nonneg hm₂.le hm.le
  have hwsum : w₁ + w₂ = 1 := by
    rw [hw₁_def, hw₂_def, ← add_div, div_self hm.ne']
  have hrat : ∀ x₁ x₂ : ℝ, (x₁ + x₂) / (m₁ + m₂) = w₁ • (x₁ / m₁) + w₂ • (x₂ / m₂) := by
    intro x₁ x₂
    simp only [smul_eq_mul, hw₁_def, hw₂_def]
    field_simp [hm₁.ne', hm₂.ne', hm.ne']
  have hFp := secF_convexOn.2
    (⟨div_pos hnp₁ hm₁, div_nonneg hlp₁ hm₁.le⟩ : ((np₁ + tn) / m₁, (lp₁ + tl) / m₁) ∈ Ioi 0 ×ˢ Ici 0)
    (⟨div_pos hnp₂ hm₂, div_nonneg hlp₂ hm₂.le⟩ : ((np₂ - tn) / m₂, (lp₂ - tl) / m₂) ∈ Ioi 0 ×ˢ Ici 0)
    hw₁ hw₂ hwsum
  have hFm := secF_convexOn.2
    (⟨div_pos hnm₁ hm₁, div_nonneg hlm₁ hm₁.le⟩ : ((nm₁ - tn) / m₁, (lm₁ - tl) / m₁) ∈ Ioi 0 ×ˢ Ici 0)
    (⟨div_pos hnm₂ hm₂, div_nonneg hlm₂ hm₂.le⟩ : ((nm₂ + tn) / m₂, (lm₂ + tl) / m₂) ∈ Ioi 0 ×ˢ Ici 0)
    hw₁ hw₂ hwsum
  have hG : secG3 (w₁ * (b₁ / m₁) + w₂ * (b₂ / m₂)) ≤
      w₁ * secG3 (b₁ / m₁) + w₂ * secG3 (b₂ / m₂) := by
    have h := secG3_convexOn.2 (x := b₁ / m₁) (y := b₂ / m₂)
      (div_pos hb₁ hm₁) (div_pos hb₂ hm₂) hw₁ hw₂ hwsum
    simp only [smul_eq_mul] at h
    convert h using 1
  have hcomb :
      score5 (m₁ + m₂) (np₁ + tn + (np₂ - tn)) (lp₁ + tl + (lp₂ - tl))
          (nm₁ - tn + (nm₂ + tn)) (lm₁ - tl + (lm₂ + tl)) (b₁ + b₂) ≤
        w₁ * score5 m₁ (np₁ + tn) (lp₁ + tl) (nm₁ - tn) (lm₁ - tl) b₁ +
        w₂ * score5 m₂ (np₂ - tn) (lp₂ - tl) (nm₂ + tn) (lm₂ + tl) b₂ := by
    unfold score5
    rw [hrat (np₁ + tn) (np₂ - tn), hrat (lp₁ + tl) (lp₂ - tl),
      hrat (nm₁ - tn) (nm₂ + tn), hrat (lm₁ - tl) (lm₂ + tl), hrat b₁ b₂]
    simp only [smul_eq_mul, Prod.smul_mk, Prod.mk_add_mk] at hFp hFm ⊢
    linarith
  have hmul := mul_le_mul_of_nonneg_left hcomb hm.le
  calc (m₁ + m₂) * score5 (m₁ + m₂) (np₁ + tn + (np₂ - tn)) (lp₁ + tl + (lp₂ - tl))
          (nm₁ - tn + (nm₂ + tn)) (lm₁ - tl + (lm₂ + tl)) (b₁ + b₂)
      ≤ (m₁ + m₂) * (w₁ * score5 m₁ (np₁ + tn) (lp₁ + tl) (nm₁ - tn) (lm₁ - tl) b₁ +
          w₂ * score5 m₂ (np₂ - tn) (lp₂ - tl) (nm₂ + tn) (lm₂ + tl) b₂) := hmul
    _ = m₁ * score5 m₁ (np₁ + tn) (lp₁ + tl) (nm₁ - tn) (lm₁ - tl) b₁ +
          m₂ * score5 m₂ (np₂ - tn) (lp₂ - tl) (nm₂ + tn) (lm₂ + tl) b₂ := by
        rw [hw₁_def, hw₂_def]; field_simp [hm.ne']

/-- If both transfer-adjusted arm scores are strictly negative, then the combined score is
strictly negative. -/
theorem score5_r11_neg {m₁ m₂ np₁ lp₁ nm₁ lm₁ b₁ np₂ lp₂ nm₂ lm₂ b₂ tn tl : ℝ}
    (hm₁ : 0 < m₁) (hm₂ : 0 < m₂)
    (hnp₁ : 0 < np₁ + tn) (hlp₁ : 0 ≤ lp₁ + tl)
    (hnm₁ : 0 < nm₁ - tn) (hlm₁ : 0 ≤ lm₁ - tl) (hb₁ : 0 < b₁)
    (hnp₂ : 0 < np₂ - tn) (hlp₂ : 0 ≤ lp₂ - tl)
    (hnm₂ : 0 < nm₂ + tn) (hlm₂ : 0 ≤ lm₂ + tl) (hb₂ : 0 < b₂)
    (hs₁ : score5 m₁ (np₁ + tn) (lp₁ + tl) (nm₁ - tn) (lm₁ - tl) b₁ < 0)
    (hs₂ : score5 m₂ (np₂ - tn) (lp₂ - tl) (nm₂ + tn) (lm₂ + tl) b₂ < 0) :
    score5 (m₁ + m₂) (np₁ + np₂) (lp₁ + lp₂) (nm₁ + nm₂) (lm₁ + lm₂) (b₁ + b₂) < 0 := by
  have hj := score5_r11_jensen hm₁ hm₂ hnp₁ hlp₁ hnm₁ hlm₁ hb₁ hnp₂ hlp₂ hnm₂ hlm₂ hb₂
  have h1 : np₁ + tn + (np₂ - tn) = np₁ + np₂ := by ring
  have h2 : lp₁ + tl + (lp₂ - tl) = lp₁ + lp₂ := by ring
  have h3 : nm₁ - tn + (nm₂ + tn) = nm₁ + nm₂ := by ring
  have h4 : lm₁ - tl + (lm₂ + tl) = lm₁ + lm₂ := by ring
  rw [h1, h2, h3, h4] at hj
  have hneg : (m₁ + m₂) * score5 (m₁ + m₂) (np₁ + np₂) (lp₁ + lp₂) (nm₁ + nm₂) (lm₁ + lm₂)
      (b₁ + b₂) < 0 := by nlinarith
  exact (mul_neg_iff.mp hneg).resolve_right (fun h => by linarith [h.1]) |>.2

/-! ## Exhaustive 16-assignment check for `R11` -/

/-- A stored record block `(mask, j)` with `mask ∈ {0, 1}` (bit 0 = own pole 5 on local `+`,
own pole 6 always on local `-`) and `j ∈ {0, 1}` (other arm's pole 6 on local `+`). -/
def r11LocP5 (mask locSign : Bool) : Bool :=
  if locSign then mask else !mask

def r11LocP6 (locSign : Bool) : Bool :=
  !locSign

def r11LocPlan (j locSign : Bool) : Nat :=
  let jn := if j then 1 else 0
  if locSign then jn else 2 - jn

def r11LocTransfer (j locSign : Bool) : Int × Int :=
  let jz : Int := if j then 1 else 0
  if locSign then (-7 * jz, -4 * jz) else (7 * jz, 4 * jz)

def r11LocOfGlob (swap globSign : Bool) : Bool :=
  if swap then !globSign else globSign

def r11GlobPlanCount (a6 b6 globSign : Bool) : Nat :=
  (if a6 == globSign then 1 else 0) + (if b6 == globSign then 1 else 0)

def r11BlockMatches (own5 own6 oth6 mask j swap : Bool) : Bool :=
  let gPos := r11LocOfGlob swap true
  let gNeg := r11LocOfGlob swap false
  (r11LocP5 mask true == (own5 == gPos)) &&
  (r11LocP5 mask false == (own5 == gNeg)) &&
  (r11LocP6 true == (own6 == gPos)) &&
  (r11LocP6 false == (own6 == gNeg)) &&
  (j == (oth6 == gPos))

def r11PairValid (a5 a6 b5 b6 maskA jA swapA maskB jB swapB : Bool) : Bool :=
  r11BlockMatches a5 a6 b6 maskA jA swapA &&
  r11BlockMatches b5 b6 a6 maskB jB swapB &&
  ([true, false].all fun g =>
    let lA := r11LocOfGlob swapA g
    let lB := r11LocOfGlob swapB g
    let npl := r11GlobPlanCount a6 b6 g
    let tA := r11LocTransfer jA lA
    let tB := r11LocTransfer jB lB
    (r11LocPlan jA lA == npl) &&
    (r11LocPlan jB lB == npl) &&
    (tA.1 + tB.1 == 0) &&
    (tA.2 + tB.2 == 0))

/-- **R11 exhaustive 16-assignment theorem:** for every global assignment
`(a5, a6, b5, b6) : Bool × Bool × Bool × Bool`, there exist stored blocks `(maskA, jA)`,
`(maskB, jB)` and local-to-global swap flags `swapA, swapB` matching both arms' own `p5`/`p6`
placements and `j`, giving the identical plan count on both global signs, and cancelling the
`(7, 4)` transfers to `(0, 0)` on both global signs. -/
theorem r11_all_16_assignments :
    ∀ a5 a6 b5 b6 : Bool,
      ∃ maskA jA swapA maskB jB swapB : Bool,
        r11PairValid a5 a6 b5 b6 maskA jA swapA maskB jB swapB = true := by
  decide

/-- Under the swapped rule, the global transfer received by each arm equals
`(own₆(g) - other₆(g)) * (7, 4)`. -/
theorem r11_transfer_eq_own_minus_other :
    ∀ a5 a6 b5 b6 maskA jA swapA maskB jB swapB : Bool,
      r11PairValid a5 a6 b5 b6 maskA jA swapA maskB jB swapB = true →
      ∀ g : Bool,
        let d : Int := (if a6 == g then 1 else 0) - (if b6 == g then 1 else 0)
        r11LocTransfer jA (r11LocOfGlob swapA g) = (7 * d, 4 * d) ∧
        r11LocTransfer jB (r11LocOfGlob swapB g) = (-7 * d, -4 * d) := by
  decide

/-! ## Weak-blocker chain cap and `Lemma W` wall-time bound -/

/-- Euclidean angle `arccos ((x · y) / (‖x‖ ‖y‖))` in `[0, π]`. -/
noncomputable def r3Angle (x y : R3) : ℝ :=
  Real.arccos (r3Dot x y / (Real.sqrt (r3Norm2 x) * Real.sqrt (r3Norm2 y)))

theorem r3Dot_div_norms_mem_Icc (x y : R3) :
    r3Dot x y / (Real.sqrt (r3Norm2 x) * Real.sqrt (r3Norm2 y)) ∈ Icc (-1 : ℝ) 1 := by
  by_cases hden : Real.sqrt (r3Norm2 x) * Real.sqrt (r3Norm2 y) = 0
  · simp [hden]
  · have hpos : 0 < Real.sqrt (r3Norm2 x) * Real.sqrt (r3Norm2 y) :=
      lt_of_le_of_ne (mul_nonneg (Real.sqrt_nonneg _) (Real.sqrt_nonneg _)) (Ne.symm hden)
    have hsq : r3Dot x y ^ 2 ≤ (Real.sqrt (r3Norm2 x) * Real.sqrt (r3Norm2 y)) ^ 2 := by
      rw [mul_pow, Real.sq_sqrt (r3Norm2_nonneg x), Real.sq_sqrt (r3Norm2_nonneg y)]
      exact r3Dot_sq_le x y
    have habs : |r3Dot x y| ≤ Real.sqrt (r3Norm2 x) * Real.sqrt (r3Norm2 y) := by
      have := sq_le_sq.mp hsq
      rwa [abs_of_pos hpos] at this
    exact ⟨(le_div_iff₀ hpos).mpr (by linarith [neg_abs_le (r3Dot x y)]),
      (div_le_iff₀ hpos).mpr (by linarith [le_abs_self (r3Dot x y)])⟩

theorem r3Dot_eq_norms_mul_cos_angle {x y : R3} (hx : x ≠ 0) (hy : y ≠ 0) :
    r3Dot x y = Real.sqrt (r3Norm2 x) * Real.sqrt (r3Norm2 y) * Real.cos (r3Angle x y) := by
  have hden : Real.sqrt (r3Norm2 x) * Real.sqrt (r3Norm2 y) ≠ 0 :=
    mul_ne_zero (Real.sqrt_ne_zero'.mpr (r3Norm2_pos hx))
      (Real.sqrt_ne_zero'.mpr (r3Norm2_pos hy))
  have hmem := r3Dot_div_norms_mem_Icc x y
  unfold r3Angle
  rw [Real.cos_arccos hmem.1 hmem.2, mul_div_cancel₀ _ hden]

theorem r3Angle_nonneg (x y : R3) : 0 ≤ r3Angle x y :=
  Real.arccos_nonneg _

theorem r3Angle_le_pi (x y : R3) : r3Angle x y ≤ Real.pi :=
  Real.arccos_le_pi _

theorem r3Angle_lt_pi_div_two_of_dot_pos {x y : R3} (hx : x ≠ 0) (hy : y ≠ 0)
    (hdot : 0 < r3Dot x y) :
    r3Angle x y < Real.pi / 2 := by
  have hden : 0 < Real.sqrt (r3Norm2 x) * Real.sqrt (r3Norm2 y) :=
    mul_pos (Real.sqrt_pos.mpr (r3Norm2_pos hx)) (Real.sqrt_pos.mpr (r3Norm2_pos hy))
  exact Real.arccos_lt_pi_div_two.mpr (div_pos hdot hden)

/-- **One weak-blocker step:** `|q₁|² ≤ q₁ · q₀` implies `angle(q₁, q₀) ∈ [0, π/2)` and
`‖q₁‖ ≤ ‖q₀‖ cos(angle(q₁, q₀))`. -/
theorem weak_blocker_cos_step {q₀ q₁ : R3} (hq₀ : q₀ ≠ 0) (hq₁ : q₁ ≠ 0)
    (hstep : r3Norm2 q₁ ≤ r3Dot q₁ q₀) :
    0 ≤ r3Angle q₁ q₀ ∧ r3Angle q₁ q₀ < Real.pi / 2 ∧
      Real.sqrt (r3Norm2 q₁) ≤ Real.sqrt (r3Norm2 q₀) * Real.cos (r3Angle q₁ q₀) := by
  have hn1 : 0 < Real.sqrt (r3Norm2 q₁) := Real.sqrt_pos.mpr (r3Norm2_pos hq₁)
  have hdot_pos : 0 < r3Dot q₁ q₀ := lt_of_lt_of_le (r3Norm2_pos hq₁) hstep
  refine ⟨r3Angle_nonneg q₁ q₀, r3Angle_lt_pi_div_two_of_dot_pos hq₁ hq₀ hdot_pos, ?_⟩
  have hdot := r3Dot_eq_norms_mul_cos_angle hq₁ hq₀
  have hsq : Real.sqrt (r3Norm2 q₁) * Real.sqrt (r3Norm2 q₁) = r3Norm2 q₁ :=
    Real.mul_self_sqrt (r3Norm2_nonneg q₁)
  nlinarith

/-- Spherical triangle inequality in `ℝ³`: `angle(x, z) ≤ angle(x, y) + angle(y, z)`. -/
theorem r3Angle_triangle {x y z : R3} (hx : x ≠ 0) (hy : y ≠ 0) (hz : z ≠ 0) :
    r3Angle x z ≤ r3Angle x y + r3Angle y z := by
  by_cases hsum : Real.pi ≤ r3Angle x y + r3Angle y z
  · exact (r3Angle_le_pi x z).trans hsum
  push Not at hsum
  set nx := Real.sqrt (r3Norm2 x)
  set ny := Real.sqrt (r3Norm2 y)
  set nz := Real.sqrt (r3Norm2 z)
  have hnx : 0 < nx := Real.sqrt_pos.mpr (r3Norm2_pos hx)
  have hny : 0 < ny := Real.sqrt_pos.mpr (r3Norm2_pos hy)
  have hnz : 0 < nz := Real.sqrt_pos.mpr (r3Norm2_pos hz)
  let u : R3 := nx⁻¹ • x
  let v : R3 := ny⁻¹ • y
  let w : R3 := nz⁻¹ • z
  have hnu : r3Norm2 u = 1 := by
    rw [show u = nx⁻¹ • x from rfl, r3Norm2_smul, inv_pow,
      show nx ^ 2 = r3Norm2 x from Real.sq_sqrt (r3Norm2_nonneg x),
      inv_mul_cancel₀ (r3Norm2_pos hx).ne']
  have hnv : r3Norm2 v = 1 := by
    rw [show v = ny⁻¹ • y from rfl, r3Norm2_smul, inv_pow,
      show ny ^ 2 = r3Norm2 y from Real.sq_sqrt (r3Norm2_nonneg y),
      inv_mul_cancel₀ (r3Norm2_pos hy).ne']
  have hnw : r3Norm2 w = 1 := by
    rw [show w = nz⁻¹ • z from rfl, r3Norm2_smul, inv_pow,
      show nz ^ 2 = r3Norm2 z from Real.sq_sqrt (r3Norm2_nonneg z),
      inv_mul_cancel₀ (r3Norm2_pos hz).ne']
  have hα : r3Dot u v = Real.cos (r3Angle x y) := by
    have hmem := r3Dot_div_norms_mem_Icc x y
    unfold r3Angle; rw [Real.cos_arccos hmem.1 hmem.2]
    change r3Dot (nx⁻¹ • x) (ny⁻¹ • y) = r3Dot x y / (nx * ny)
    rw [r3Dot_smul_left, r3Dot_smul_right]; field_simp [hnx.ne', hny.ne']
  have hγ : r3Dot v w = Real.cos (r3Angle y z) := by
    have hmem := r3Dot_div_norms_mem_Icc y z
    unfold r3Angle; rw [Real.cos_arccos hmem.1 hmem.2]
    change r3Dot (ny⁻¹ • y) (nz⁻¹ • z) = r3Dot y z / (ny * nz)
    rw [r3Dot_smul_left, r3Dot_smul_right]; field_simp [hny.ne', hnz.ne']
  have huw_eq : r3Dot u w = r3Dot x z / (nx * nz) := by
    simp only [u, w, r3Dot_smul_left, r3Dot_smul_right]; field_simp [hnx.ne', hnz.ne']
  let uperp : R3 := u - r3Dot u v • v
  let wperp : R3 := w - r3Dot v w • v
  have hup_n : r3Norm2 uperp = Real.sin (r3Angle x y) ^ 2 := by
    have hexp : r3Norm2 uperp = r3Norm2 u - 2 * r3Dot u v * r3Dot u v + r3Dot u v ^ 2 * r3Norm2 v := by
      simp [uperp, r3Norm2, r3Dot]; ring
    rw [hexp, hnu, hnv, hα]
    linarith [Real.sin_sq_add_cos_sq (r3Angle x y)]
  have hwp_n : r3Norm2 wperp = Real.sin (r3Angle y z) ^ 2 := by
    have hexp : r3Norm2 wperp = r3Norm2 w - 2 * r3Dot v w * r3Dot v w + r3Dot v w ^ 2 * r3Norm2 v := by
      simp [wperp, r3Norm2, r3Dot]; ring
    rw [hexp, hnw, hnv, hγ]
    linarith [Real.sin_sq_add_cos_sq (r3Angle y z)]
  have hsin1 : 0 ≤ Real.sin (r3Angle x y) :=
    Real.sin_nonneg_of_nonneg_of_le_pi (r3Angle_nonneg x y) (r3Angle_le_pi x y)
  have hsin2 : 0 ≤ Real.sin (r3Angle y z) :=
    Real.sin_nonneg_of_nonneg_of_le_pi (r3Angle_nonneg y z) (r3Angle_le_pi y z)
  have hcs_perp : -r3Dot uperp wperp ≤ Real.sin (r3Angle x y) * Real.sin (r3Angle y z) := by
    have hsq := r3Dot_sq_le uperp wperp
    rw [hup_n, hwp_n, ← mul_pow] at hsq
    have habs : |r3Dot uperp wperp| ≤ Real.sin (r3Angle x y) * Real.sin (r3Angle y z) := by
      have := sq_le_sq.mp hsq
      rwa [abs_of_nonneg (mul_nonneg hsin1 hsin2)] at this
    linarith [neg_abs_le (r3Dot uperp wperp)]
  have hdot_expand : r3Dot u w = r3Dot u v * r3Dot v w + r3Dot uperp wperp := by
    have : r3Dot uperp wperp = r3Dot u w - 2 * r3Dot u v * r3Dot v w + r3Dot u v * r3Dot v w * r3Norm2 v := by
      simp [uperp, wperp, r3Dot, r3Norm2]; ring
    rw [this, hnv]; ring
  have hcos_le : Real.cos (r3Angle x y + r3Angle y z) ≤ r3Dot x z / (nx * nz) := by
    rw [Real.cos_add, ← huw_eq, hdot_expand, hα, hγ]; linarith
  have harg_le : r3Angle x z ≤ r3Angle x y + r3Angle y z := by
    unfold r3Angle
    calc Real.arccos (r3Dot x z / (nx * nz))
        ≤ Real.arccos (Real.cos (r3Angle x y + r3Angle y z)) :=
          Real.arccos_le_arccos hcos_le
      _ = r3Angle x y + r3Angle y z :=
          Real.arccos_cos (add_nonneg (r3Angle_nonneg x y) (r3Angle_nonneg y z)) hsum.le
  exact harg_le

/-- `x ↦ log (cos x)` is concave on `(-π/2, π/2)`. -/
theorem log_cos_concaveOn :
    ConcaveOn ℝ (Ioo (-(Real.pi / 2)) (Real.pi / 2)) (fun x => Real.log (Real.cos x)) := by
  have hhd : ∀ x ∈ Ioo (-(Real.pi / 2)) (Real.pi / 2),
      HasDerivAt (fun t => Real.log (Real.cos t)) (-(Real.sin x / Real.cos x)) x := by
    intro x hx
    have hcos_ne : Real.cos x ≠ 0 := (Real.cos_pos_of_mem_Ioo hx).ne'
    convert (Real.hasDerivAt_cos x).log hcos_ne using 1; ring
  have hhd' : ∀ x ∈ Ioo (-(Real.pi / 2)) (Real.pi / 2),
      HasDerivAt (fun t => -(Real.sin t / Real.cos t)) (-(1 / Real.cos x ^ 2)) x := by
    intro x hx
    have hcos_ne : Real.cos x ≠ 0 := (Real.cos_pos_of_mem_Ioo hx).ne'
    have hdiv := (Real.hasDerivAt_sin x).div (Real.hasDerivAt_cos x) hcos_ne
    convert hdiv.neg using 1
    field_simp [hcos_ne]
    linarith [Real.sin_sq_add_cos_sq x]
  have hanti' : AntitoneOn (deriv fun t => Real.log (Real.cos t))
      (interior (Ioo (-(Real.pi / 2)) (Real.pi / 2))) := by
    have hderiv_anti : AntitoneOn (fun t => -(Real.sin t / Real.cos t))
        (Ioo (-(Real.pi / 2)) (Real.pi / 2)) :=
      antitoneOn_of_hasDerivWithinAt_nonpos (convex_Ioo _ _)
        (fun x hx => (hhd' x hx).continuousAt.continuousWithinAt)
        (fun x hx => (hhd' x (by simpa [interior_Ioo] using hx)).hasDerivWithinAt)
        (fun x hx => by
          have hmem : x ∈ Ioo (-(Real.pi / 2)) (Real.pi / 2) := by simpa [interior_Ioo] using hx
          have : 0 < 1 / Real.cos x ^ 2 := by
            have := Real.cos_pos_of_mem_Ioo hmem; positivity
          linarith)
    intro x hx y hy hxy
    have hx' : x ∈ Ioo (-(Real.pi / 2)) (Real.pi / 2) := by simpa [interior_Ioo] using hx
    have hy' : y ∈ Ioo (-(Real.pi / 2)) (Real.pi / 2) := by simpa [interior_Ioo] using hy
    rw [(hhd x hx').deriv, (hhd y hy').deriv]
    exact hderiv_anti hx' hy' hxy
  exact hanti'.concaveOn_of_deriv (convex_Ioo _ _)
    (fun x hx => (hhd x hx).continuousAt.continuousWithinAt)
    (fun x hx => (hhd x (by simpa [interior_Ioo] using hx)).differentiableAt.differentiableWithinAt)

/-- Jensen inequality for products of cosines on `(-π/2, π/2)`. -/
theorem prod_cos_le_cos_sum_div_pow {k : Nat} (hk : 1 ≤ k) (θ : Fin k → ℝ)
    (hθ : ∀ i, θ i ∈ Ioo (-(Real.pi / 2)) (Real.pi / 2)) :
    ∏ i : Fin k, Real.cos (θ i) ≤ (Real.cos ((∑ i : Fin k, θ i) / k)) ^ k := by
  have hk_pos : (0 : ℝ) < k := Nat.cast_pos.mpr (by omega)
  have hw_nn : ∀ i ∈ (Finset.univ : Finset (Fin k)), (0 : ℝ) ≤ (k : ℝ)⁻¹ :=
    fun _ _ => inv_nonneg.mpr hk_pos.le
  have hw_sum : ∑ _i ∈ (Finset.univ : Finset (Fin k)), (k : ℝ)⁻¹ = 1 := by
    simp [hk_pos.ne']
  have hj := log_cos_concaveOn.le_map_sum hw_nn hw_sum (fun i _ => hθ i)
  have havg_eq : ∑ i : Fin k, (k : ℝ)⁻¹ • θ i = (∑ i : Fin k, θ i) / k := by
    simp only [smul_eq_mul, ← Finset.mul_sum, div_eq_inv_mul]
  rw [havg_eq] at hj
  have havg_mem : (∑ i : Fin k, θ i) / k ∈ Ioo (-(Real.pi / 2)) (Real.pi / 2) := by
    have hlow : (k : ℝ) * (-(Real.pi / 2)) < ∑ i : Fin k, θ i := by
      have := Finset.sum_lt_sum_of_nonempty
        (Finset.univ_nonempty_iff.mpr ⟨⟨0, by omega⟩⟩) (fun i _ => (hθ i).1)
      simpa [Finset.card_fin] using this
    have hhigh : ∑ i : Fin k, θ i < (k : ℝ) * (Real.pi / 2) := by
      have := Finset.sum_lt_sum_of_nonempty
        (Finset.univ_nonempty_iff.mpr ⟨⟨0, by omega⟩⟩) (fun i _ => (hθ i).2)
      simpa [Finset.card_fin] using this
    exact ⟨(lt_div_iff₀ hk_pos).mpr (by linarith), (div_lt_iff₀ hk_pos).mpr (by linarith)⟩
  have hmul : ∑ i : Fin k, Real.log (Real.cos (θ i)) ≤
      (k : ℝ) * Real.log (Real.cos ((∑ i : Fin k, θ i) / k)) := by
    simp only [smul_eq_mul, ← Finset.mul_sum] at hj
    have := mul_le_mul_of_nonneg_left hj hk_pos.le
    rwa [← mul_assoc, mul_inv_cancel₀ hk_pos.ne', one_mul] at this
  have hexp := Real.exp_le_exp.mpr hmul
  have hlhs : Real.exp (∑ i : Fin k, Real.log (Real.cos (θ i))) =
      ∏ i : Fin k, Real.cos (θ i) := by
    rw [Real.exp_sum]
    refine Finset.prod_congr rfl fun i _ => Real.exp_log (Real.cos_pos_of_mem_Ioo (hθ i))
  have hrhs : Real.exp ((k : ℝ) * Real.log (Real.cos ((∑ i : Fin k, θ i) / k))) =
      (Real.cos ((∑ i : Fin k, θ i) / k)) ^ k := by
    rw [Real.exp_nat_mul, Real.exp_log (Real.cos_pos_of_mem_Ioo havg_mem)]
  rwa [hlhs, hrhs] at hexp

/-- **Weak chain cap:** along `k ≥ 1` weak-blocker steps `q 0, …, q k`,
`‖q k‖ ≤ ‖q 0‖ * (cos (Θ / k)) ^ k` where `Θ = ∑ angle(q_{i+1}, q_i)`. -/
theorem chain_cap_cos_pow {k : Nat} (hk : 1 ≤ k) (q : Fin (k + 1) → R3)
    (hne : ∀ i, q i ≠ 0)
    (hstep : ∀ i : Fin k, r3Norm2 (q i.succ) ≤ r3Dot (q i.succ) (q i.castSucc)) :
    let Θ := ∑ i : Fin k, r3Angle (q i.succ) (q i.castSucc)
    Real.sqrt (r3Norm2 (q (Fin.last k))) ≤
      Real.sqrt (r3Norm2 (q 0)) * (Real.cos (Θ / k)) ^ k := by
  intro Θ
  have hprod_step : ∀ n : Nat, (hn : n ≤ k) →
      Real.sqrt (r3Norm2 (q ⟨n, by omega⟩)) ≤
        Real.sqrt (r3Norm2 (q 0)) *
          ∏ i : Fin n, Real.cos (r3Angle (q ⟨i.val + 1, by omega⟩) (q ⟨i.val, by omega⟩)) := by
    intro n
    induction n with
    | zero => intro _; simp
    | succ n ih =>
      intro hn
      have h1 := (weak_blocker_cos_step (hne ⟨n, by omega⟩) (hne ⟨n + 1, by omega⟩)
        (hstep ⟨n, by omega⟩)).2.2
      have h2 := ih (by omega)
      have hcos_nn : 0 ≤ Real.cos (r3Angle (q ⟨n + 1, by omega⟩) (q ⟨n, by omega⟩)) := by
        have hb := weak_blocker_cos_step (hne ⟨n, by omega⟩) (hne ⟨n + 1, by omega⟩)
          (hstep ⟨n, by omega⟩)
        exact (Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos, hb.1], hb.2.1⟩).le
      rw [Fin.prod_univ_castSucc]
      have hprod_eq :
          (∏ x : Fin n, Real.cos (r3Angle (q ⟨x.castSucc.val + 1, by omega⟩)
            (q ⟨x.castSucc.val, by omega⟩))) *
            Real.cos (r3Angle (q ⟨(Fin.last n).val + 1, by omega⟩)
              (q ⟨(Fin.last n).val, by omega⟩)) =
          (∏ i : Fin n, Real.cos (r3Angle (q ⟨i.val + 1, by omega⟩) (q ⟨i.val, by omega⟩))) *
            Real.cos (r3Angle (q ⟨n + 1, by omega⟩) (q ⟨n, by omega⟩)) := rfl
      rw [hprod_eq, ← mul_assoc]
      exact h1.trans (mul_le_mul_of_nonneg_right h2 hcos_nn)
  have hprod : Real.sqrt (r3Norm2 (q (Fin.last k))) ≤
      Real.sqrt (r3Norm2 (q 0)) * ∏ i : Fin k, Real.cos (r3Angle (q i.succ) (q i.castSucc)) := by
    have h := hprod_step k le_rfl
    refine h.trans_eq ?_
    congr 1
  have hθ_mem : ∀ i : Fin k, r3Angle (q i.succ) (q i.castSucc) ∈
      Ioo (-(Real.pi / 2)) (Real.pi / 2) := by
    intro i
    have hb := weak_blocker_cos_step (hne i.castSucc) (hne i.succ) (hstep i)
    exact ⟨by linarith [Real.pi_pos, hb.1], hb.2.1⟩
  exact hprod.trans (mul_le_mul_of_nonneg_left
    (prod_cos_le_cos_sum_div_pow hk _ hθ_mem) (Real.sqrt_nonneg _))

/-- **`Lemma W` wall-time bound:** if `q` lies `m - 1 ≥ 1` weak-blocker steps after `q 0` and
`q · K = 0`, then for every `h : ℝ`, letting `X = -J + h • K`,
`-q · J ≤ ‖q 0‖ * ‖X‖ * (cos (angle(q 0, X) / m)) ^ m`. -/
theorem lemma_W_wall_bound {m : Nat} (hm : 2 ≤ m) (q : Fin m → R3) (J K : R3) (h : ℝ)
    (hne : ∀ i, q i ≠ 0)
    (hstep : ∀ i : Fin (m - 1),
      r3Norm2 (q ⟨i.val + 1, by omega⟩) ≤ r3Dot (q ⟨i.val + 1, by omega⟩) (q ⟨i.val, by omega⟩))
    (horth : r3Dot (q ⟨m - 1, by omega⟩) K = 0) :
    let X : R3 := -J + h • K;
    -r3Dot (q ⟨m - 1, by omega⟩) J ≤
      Real.sqrt (r3Norm2 (q ⟨0, by omega⟩)) * Real.sqrt (r3Norm2 X) *
        (Real.cos (r3Angle (q ⟨0, by omega⟩) X / m)) ^ m := by
  cases m with
  | zero => omega
  | succ k =>
  have hk : 1 ≤ k := by omega
  change let X : R3 := -J + h • K;
    -r3Dot (q ⟨k, by omega⟩) J ≤
      Real.sqrt (r3Norm2 (q ⟨0, by omega⟩)) * Real.sqrt (r3Norm2 X) *
        (Real.cos (r3Angle (q ⟨0, by omega⟩) X / ((k + 1 : Nat) : ℝ))) ^ (k + 1)
  intro X
  have hX_dot : r3Dot (q ⟨k, by omega⟩) X = -r3Dot (q ⟨k, by omega⟩) J := by
    simp only [X, r3Dot_add_right, r3Dot_neg_right, r3Dot_smul_right,
      show r3Dot (q ⟨k, by omega⟩) K = 0 from horth, mul_zero, add_zero]
  have hm_pos : (0 : ℝ) < ((k + 1 : Nat) : ℝ) := Nat.cast_pos.mpr (by omega)
  have hcos_nn_rhs : 0 ≤ Real.cos (r3Angle (q ⟨0, by omega⟩) X / ((k + 1 : Nat) : ℝ)) := by
    apply Real.cos_nonneg_of_mem_Icc
    refine ⟨by
      have h0 := r3Angle_nonneg (q ⟨0, by omega⟩) X
      have : 0 ≤ r3Angle (q ⟨0, by omega⟩) X / ((k + 1 : Nat) : ℝ) := div_nonneg h0 hm_pos.le
      linarith [Real.pi_pos], ?_⟩
    apply (div_le_iff₀ hm_pos).mpr
    have hpi := r3Angle_le_pi (q ⟨0, by omega⟩) X
    have hm2 : (2 : ℝ) ≤ ((k + 1 : Nat) : ℝ) := by exact_mod_cast hm
    nlinarith [Real.pi_pos]
  by_cases hneg : -r3Dot (q ⟨k, by omega⟩) J ≤ 0
  · exact hneg.trans (mul_nonneg (mul_nonneg (Real.sqrt_nonneg _) (Real.sqrt_nonneg _))
      (pow_nonneg hcos_nn_rhs (k + 1)))
  push Not at hneg
  have hdot_pos : 0 < r3Dot (q ⟨k, by omega⟩) X := by linarith
  have hXne : X ≠ 0 := by
    intro h0; rw [h0, r3Dot_zero_right] at hdot_pos; exact lt_irrefl 0 hdot_pos
  have hangle_symm : ∀ a b : R3, r3Angle a b = r3Angle b a := fun a b => by
    unfold r3Angle; rw [r3Dot_comm, mul_comm]
  let θ : Fin (k + 1) → ℝ := Fin.snoc
    (fun i : Fin k => r3Angle (q ⟨i.val, by omega⟩) (q ⟨i.val + 1, by omega⟩))
    (r3Angle (q ⟨k, by omega⟩) X)
  have hθ_mem : ∀ i : Fin (k + 1), θ i ∈ Ioo (-(Real.pi / 2)) (Real.pi / 2) := by
    refine Fin.lastCases ?_ ?_
    · dsimp only [θ]; rw [Fin.snoc_last]
      exact ⟨by linarith [Real.pi_pos, r3Angle_nonneg (q ⟨k, by omega⟩) X],
        r3Angle_lt_pi_div_two_of_dot_pos (hne ⟨k, by omega⟩) hXne hdot_pos⟩
    · intro i
      dsimp only [θ]; rw [Fin.snoc_castSucc, hangle_symm]
      have hb := weak_blocker_cos_step (hne ⟨i.val, by omega⟩) (hne ⟨i.val + 1, by omega⟩)
        (hstep ⟨i.val, i.isLt⟩)
      exact ⟨by linarith [Real.pi_pos, hb.1], hb.2.1⟩
  have hprod_chain : ∀ n : Nat, (hn : n ≤ k) →
      Real.sqrt (r3Norm2 (q ⟨n, by omega⟩)) ≤
        Real.sqrt (r3Norm2 (q ⟨0, by omega⟩)) *
          ∏ i : Fin n, Real.cos (r3Angle (q ⟨i.val, by omega⟩) (q ⟨i.val + 1, by omega⟩)) := by
    intro n
    induction n with
    | zero => intro _; simp
    | succ n ih =>
      intro hn
      have hb := weak_blocker_cos_step (hne ⟨n, by omega⟩) (hne ⟨n + 1, by omega⟩)
        (hstep ⟨n, by omega⟩)
      have h1 := hb.2.2
      rw [hangle_symm] at h1
      have hcos_nn : 0 ≤ Real.cos (r3Angle (q ⟨n, by omega⟩) (q ⟨n + 1, by omega⟩)) := by
        rw [hangle_symm]
        exact (Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos, hb.1], hb.2.1⟩).le
      rw [Fin.prod_univ_castSucc]
      have hprod_eq :
          (∏ x : Fin n, Real.cos (r3Angle (q ⟨x.castSucc.val, by omega⟩)
            (q ⟨x.castSucc.val + 1, by omega⟩))) *
            Real.cos (r3Angle (q ⟨(Fin.last n).val, by omega⟩)
              (q ⟨(Fin.last n).val + 1, by omega⟩)) =
          (∏ i : Fin n, Real.cos (r3Angle (q ⟨i.val, by omega⟩) (q ⟨i.val + 1, by omega⟩))) *
            Real.cos (r3Angle (q ⟨n, by omega⟩) (q ⟨n + 1, by omega⟩)) := rfl
      rw [hprod_eq, ← mul_assoc]
      exact h1.trans (mul_le_mul_of_nonneg_right (ih (by omega)) hcos_nn)
  have htri_chain : ∀ n : Nat, (hn : n ≤ k) →
      r3Angle (q ⟨0, by omega⟩) (q ⟨n, by omega⟩) ≤
        ∑ i : Fin n, r3Angle (q ⟨i.val, by omega⟩) (q ⟨i.val + 1, by omega⟩) := by
    intro n
    induction n with
    | zero =>
      intro _
      simp only [Finset.univ_eq_empty, Finset.sum_empty]
      have hself : r3Angle (q ⟨0, by omega⟩) (q ⟨0, by omega⟩) = 0 := by
        unfold r3Angle
        have hp : 0 < r3Norm2 (q ⟨0, by omega⟩) := r3Norm2_pos (hne ⟨0, by omega⟩)
        rw [r3Dot_self, Real.mul_self_sqrt hp.le, div_self hp.ne', Real.arccos_one]
      exact hself.le
    | succ n ih =>
      intro hn
      rw [Fin.sum_univ_castSucc]
      have hsum_eq :
          (∑ x : Fin n, r3Angle (q ⟨x.castSucc.val, by omega⟩)
            (q ⟨x.castSucc.val + 1, by omega⟩)) +
            r3Angle (q ⟨(Fin.last n).val, by omega⟩)
              (q ⟨(Fin.last n).val + 1, by omega⟩) =
          (∑ i : Fin n, r3Angle (q ⟨i.val, by omega⟩) (q ⟨i.val + 1, by omega⟩)) +
            r3Angle (q ⟨n, by omega⟩) (q ⟨n + 1, by omega⟩) := rfl
      rw [hsum_eq]
      have ht := r3Angle_triangle (hne ⟨0, by omega⟩) (hne ⟨n, by omega⟩) (hne ⟨n + 1, by omega⟩)
      have hih := ih (by omega)
      linarith
  have hprod_eq : ∏ i : Fin (k + 1), Real.cos (θ i) =
      (∏ i : Fin k, Real.cos (r3Angle (q ⟨i.val, by omega⟩) (q ⟨i.val + 1, by omega⟩))) *
        Real.cos (r3Angle (q ⟨k, by omega⟩) X) := by
    rw [Fin.prod_univ_castSucc]
    simp only [θ, Fin.snoc_castSucc, Fin.snoc_last]
  have hsum_eq : ∑ i : Fin (k + 1), θ i =
      (∑ i : Fin k, r3Angle (q ⟨i.val, by omega⟩) (q ⟨i.val + 1, by omega⟩)) +
        r3Angle (q ⟨k, by omega⟩) X := by
    rw [Fin.sum_univ_castSucc]
    simp only [θ, Fin.snoc_castSucc, Fin.snoc_last]
  have hsum_ge : r3Angle (q ⟨0, by omega⟩) X ≤ ∑ i : Fin (k + 1), θ i := by
    rw [hsum_eq]
    have ht := r3Angle_triangle (hne ⟨0, by omega⟩) (hne ⟨k, by omega⟩) hXne
    have htc := htri_chain k le_rfl
    linarith
  have hsum_lt : ∑ i : Fin (k + 1), θ i < ((k + 1 : Nat) : ℝ) * (Real.pi / 2) := by
    have := Finset.sum_lt_sum_of_nonempty
      (Finset.univ_nonempty_iff.mpr ⟨⟨0, by omega⟩⟩) (fun i _ => (hθ_mem i).2)
    simpa [Finset.card_fin] using this
  have hcos_mono : Real.cos ((∑ i : Fin (k + 1), θ i) / ((k + 1 : Nat) : ℝ)) ≤
      Real.cos (r3Angle (q ⟨0, by omega⟩) X / ((k + 1 : Nat) : ℝ)) := by
    apply Real.strictAntiOn_cos.antitoneOn
    · exact ⟨div_nonneg (r3Angle_nonneg _ _) hm_pos.le,
        (div_le_iff₀ hm_pos).mpr (by
          have h1 := r3Angle_le_pi (q ⟨0, by omega⟩) X
          have hm2 : (2 : ℝ) ≤ ((k + 1 : Nat) : ℝ) := by exact_mod_cast hm
          nlinarith [Real.pi_pos])⟩
    · exact ⟨div_nonneg ((r3Angle_nonneg _ _).trans hsum_ge) hm_pos.le,
        (div_le_iff₀ hm_pos).mpr (by nlinarith [Real.pi_pos, hsum_lt])⟩
    · exact div_le_div_of_nonneg_right hsum_ge hm_pos.le
  have hcos_sum_nn : 0 ≤ Real.cos ((∑ i : Fin (k + 1), θ i) / ((k + 1 : Nat) : ℝ)) :=
    (Real.cos_pos_of_mem_Ioo ⟨by
      have := div_nonneg ((r3Angle_nonneg _ _).trans hsum_ge) hm_pos.le
      linarith [Real.pi_pos],
      (div_lt_iff₀ hm_pos).mpr (by linarith [hsum_lt])⟩).le
  have hpow_le : ∏ i : Fin (k + 1), Real.cos (θ i) ≤
      (Real.cos (r3Angle (q ⟨0, by omega⟩) X / ((k + 1 : Nat) : ℝ))) ^ (k + 1) :=
    (prod_cos_le_cos_sum_div_pow (by omega) θ hθ_mem).trans
      (pow_le_pow_left₀ hcos_sum_nn hcos_mono (k + 1))
  have hlast_cos_nn : 0 ≤ Real.cos (r3Angle (q ⟨k, by omega⟩) X) := by
    have hlt := r3Angle_lt_pi_div_two_of_dot_pos (hne ⟨k, by omega⟩) hXne hdot_pos
    exact (Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos, r3Angle_nonneg (q ⟨k, by omega⟩) X], hlt⟩).le
  calc -r3Dot (q ⟨k, by omega⟩) J
      = r3Dot (q ⟨k, by omega⟩) X := hX_dot.symm
    _ = Real.sqrt (r3Norm2 (q ⟨k, by omega⟩)) * Real.sqrt (r3Norm2 X) *
          Real.cos (r3Angle (q ⟨k, by omega⟩) X) :=
        r3Dot_eq_norms_mul_cos_angle (hne ⟨k, by omega⟩) hXne
    _ ≤ (Real.sqrt (r3Norm2 (q ⟨0, by omega⟩)) *
          ∏ i : Fin k, Real.cos (r3Angle (q ⟨i.val, by omega⟩) (q ⟨i.val + 1, by omega⟩))) *
          Real.sqrt (r3Norm2 X) * Real.cos (r3Angle (q ⟨k, by omega⟩) X) := by
        gcongr
        exact hprod_chain k le_rfl
    _ = Real.sqrt (r3Norm2 (q ⟨0, by omega⟩)) * Real.sqrt (r3Norm2 X) *
          ∏ i : Fin (k + 1), Real.cos (θ i) := by rw [hprod_eq]; ring
    _ ≤ Real.sqrt (r3Norm2 (q ⟨0, by omega⟩)) * Real.sqrt (r3Norm2 X) *
          (Real.cos (r3Angle (q ⟨0, by omega⟩) X / ((k + 1 : Nat) : ℝ))) ^ (k + 1) := by
        gcongr

end LeanGeom
