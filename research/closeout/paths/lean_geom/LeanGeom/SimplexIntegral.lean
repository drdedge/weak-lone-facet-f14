import LeanGeom.Polytope
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.MeasureTheory.Function.Jacobian
import Mathlib.MeasureTheory.Group.Measure
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic

/-!
# Tetrahedron volume and first moment by linear change of variables

For any `v₁, v₂, v₃ : R3` with `r3Det v₁ v₂ v₃ > 0`, the tetrahedron
`tet v₁ v₂ v₃ = {c₀ • v₁ + c₁ • v₂ + c₂ • v₃ | 0 ≤ c₀, c₁, c₂ ∧ c₀ + c₁ + c₂ ≤ 1}` satisfies:
* `polyVol (tet v₁ v₂ v₃) = r3Det v₁ v₂ v₃ / 6`,
* `∫ x in tet v₁ v₂ v₃, x = (r3Det v₁ v₂ v₃ / 24) • (v₁ + v₂ + v₃)`.

We also prove finite almost-disjoint union additivity for `polyVol` and set Bochner integrals.
-/

namespace LeanGeom

open MeasureTheory Set Matrix

/-- The standard 3-simplex `{(u, v, w) | 0 ≤ u, 0 ≤ v, 0 ≤ w, u + v + w ≤ 1}`. -/
def stdSimplex : Set R3 :=
  {c : R3 | 0 ≤ c 0 ∧ 0 ≤ c 1 ∧ 0 ≤ c 2 ∧ c 0 + c 1 + c 2 ≤ 1}

theorem isClosed_stdSimplex : IsClosed stdSimplex := by
  have hc0 : Continuous (fun c : R3 => c 0) := continuous_apply 0
  have hc1 : Continuous (fun c : R3 => c 1) := continuous_apply 1
  have hc2 : Continuous (fun c : R3 => c 2) := continuous_apply 2
  have h1 : IsClosed {c : R3 | 0 ≤ c 0} := isClosed_le continuous_const hc0
  have h2 : IsClosed {c : R3 | 0 ≤ c 1} := isClosed_le continuous_const hc1
  have h3 : IsClosed {c : R3 | 0 ≤ c 2} := isClosed_le continuous_const hc2
  have h4 : IsClosed {c : R3 | c 0 + c 1 + c 2 ≤ 1} :=
    isClosed_le ((hc0.add hc1).add hc2) continuous_const
  have heq : stdSimplex =
      {c : R3 | 0 ≤ c 0} ∩ {c : R3 | 0 ≤ c 1} ∩ {c : R3 | 0 ≤ c 2} ∩
      {c : R3 | c 0 + c 1 + c 2 ≤ 1} := by
    ext c; simp [stdSimplex, and_assoc]
  rw [heq]
  exact ((h1.inter h2).inter h3).inter h4

theorem isCompact_stdSimplex : IsCompact stdSimplex := by
  have hsub : stdSimplex ⊆ Set.pi Set.univ (fun _ : Fin 3 => Set.Icc (0 : ℝ) 1) := by
    intro c ⟨h0, h1, h2, hs⟩ i _
    fin_cases i
    · exact ⟨h0, by change c 0 ≤ 1; linarith⟩
    · exact ⟨h1, by change c 1 ≤ 1; linarith⟩
    · exact ⟨h2, by change c 2 ≤ 1; linarith⟩
  exact (isCompact_univ_pi fun _ => isCompact_Icc).of_isClosed_subset isClosed_stdSimplex hsub

theorem measurableSet_stdSimplex : MeasurableSet stdSimplex :=
  isClosed_stdSimplex.measurableSet

/-- Linear map taking standard basis vectors to `v₁, v₂, v₃`. -/
def tetMap (v₁ v₂ v₃ : R3) : R3 →ₗ[ℝ] R3 where
  toFun c := c 0 • v₁ + c 1 • v₂ + c 2 • v₃
  map_add' c d := by ext i; simp; ring
  map_smul' r c := by ext i; simp; ring

/-- The linear map `tetMap` as a continuous linear map. -/
noncomputable def tetCLM (v₁ v₂ v₃ : R3) : R3 →L[ℝ] R3 :=
  (tetMap v₁ v₂ v₃).toContinuousLinearMap

/-- The tetrahedron `conv(0, v₁, v₂, v₃)`. -/
def tet (v₁ v₂ v₃ : R3) : Set R3 := tetMap v₁ v₂ v₃ '' stdSimplex

theorem isCompact_tet (v₁ v₂ v₃ : R3) : IsCompact (tet v₁ v₂ v₃) :=
  isCompact_stdSimplex.image (tetCLM v₁ v₂ v₃).continuous

theorem measurableSet_tet (v₁ v₂ v₃ : R3) : MeasurableSet (tet v₁ v₂ v₃) :=
  (isCompact_tet v₁ v₂ v₃).isClosed.measurableSet

theorem det_tetMap (v₁ v₂ v₃ : R3) :
    LinearMap.det (tetMap v₁ v₂ v₃) = r3Det v₁ v₂ v₃ := by
  rw [← LinearMap.det_toMatrix', r3Det_eq_matrix_det]
  congr 1
  ext i j
  simp only [LinearMap.toMatrix'_apply, tetMap, LinearMap.coe_mk, AddHom.coe_mk, Matrix.of_apply]
  fin_cases j <;> simp

theorem tetMap_injective {v₁ v₂ v₃ : R3} (hdet : r3Det v₁ v₂ v₃ ≠ 0) :
    Function.Injective (tetMap v₁ v₂ v₃) := by
  have hd : LinearMap.det (tetMap v₁ v₂ v₃) ≠ 0 := by rwa [det_tetMap]
  have hker : LinearMap.ker (tetMap v₁ v₂ v₃) = ⊥ := by
    rw [Submodule.eq_bot_iff]
    intro c hc
    have hmul : (tetMap v₁ v₂ v₃).toMatrix' *ᵥ c = 0 := by
      have heq : (tetMap v₁ v₂ v₃).toMatrix' *ᵥ c = tetMap v₁ v₂ v₃ c := by
        ext i
        simp [Matrix.mulVec, dotProduct, Fin.sum_univ_three, LinearMap.toMatrix'_apply, tetMap]
        ring
      rw [heq]; exact hc
    have hu : (tetMap v₁ v₂ v₃).toMatrix'.det ≠ 0 := by
      rwa [LinearMap.det_toMatrix']
    exact Matrix.eq_zero_of_mulVec_eq_zero hu hmul
  exact LinearMap.ker_eq_bot.mp hker

/-- Measure-preserving bijection `Fin 3 → ℝ ≃ᵐ ℝ × ℝ × ℝ`. -/
def equivR3Prod : R3 ≃ᵐ ℝ × (ℝ × ℝ) :=
  (MeasurableEquiv.piFinSuccAbove (fun _ : Fin 3 => ℝ) 0).trans
    ((MeasurableEquiv.refl ℝ).prodCongr (MeasurableEquiv.finTwoArrow))

theorem volumePreserving_equivR3Prod :
    MeasurePreserving equivR3Prod volume (volume.prod (volume.prod volume)) := by
  have h1 := volume_preserving_piFinSuccAbove (fun _ : Fin 3 => ℝ) 0
  have h2 := volume_preserving_finTwoArrow ℝ
  exact (MeasurePreserving.id volume |>.prod h2).comp h1

/-- Image of `stdSimplex` in `ℝ × ℝ × ℝ`. -/
def stdSimplexProd : Set (ℝ × (ℝ × ℝ)) :=
  {p | p.1 ∈ Icc (0 : ℝ) 1 ∧ p.2.1 ∈ Icc (0 : ℝ) (1 - p.1) ∧ p.2.2 ∈ Icc (0 : ℝ) (1 - p.1 - p.2.1)}

theorem equivR3Prod_image_stdSimplex : equivR3Prod '' stdSimplex = stdSimplexProd := by
  ext ⟨u, v, w⟩
  constructor
  · rintro ⟨c, ⟨h0, h1, h2, hs⟩, heq⟩
    have hu : c 0 = u := congrArg Prod.fst heq
    have hv : c 1 = v := congrArg (fun p => p.2.1) heq
    have hw : c 2 = w := congrArg (fun p => p.2.2) heq
    subst hu hv hw
    exact ⟨⟨h0, by linarith⟩, ⟨h1, by linarith⟩, ⟨h2, by linarith⟩⟩
  · rintro ⟨⟨hu0, hu1⟩, ⟨hv0, hv1⟩, ⟨hw0, hw1⟩⟩
    dsimp only at hu0 hu1 hv0 hv1 hw0 hw1
    refine ⟨vec3 u v w, ⟨hu0, hv0, hw0, by simp only [vec3_0, vec3_1, vec3_2]; linarith⟩, rfl⟩

private theorem measurableSet_stdSimplexProd : MeasurableSet stdSimplexProd := by
  have h1 : MeasurableSet {p : ℝ × (ℝ × ℝ) | 0 ≤ p.1 ∧ p.1 ≤ 1} :=
    (measurableSet_le measurable_const measurable_fst).inter
      (measurableSet_le measurable_fst measurable_const)
  have h2 : MeasurableSet {p : ℝ × (ℝ × ℝ) | 0 ≤ p.2.1 ∧ p.2.1 ≤ 1 - p.1} :=
    (measurableSet_le measurable_const (measurable_fst.comp measurable_snd)).inter
      (measurableSet_le (measurable_fst.comp measurable_snd)
        (measurable_const.sub measurable_fst))
  have h3 : MeasurableSet {p : ℝ × (ℝ × ℝ) | 0 ≤ p.2.2 ∧ p.2.2 ≤ 1 - p.1 - p.2.1} :=
    (measurableSet_le measurable_const (measurable_snd.comp measurable_snd)).inter
      (measurableSet_le (measurable_snd.comp measurable_snd)
        ((measurable_const.sub measurable_fst).sub (measurable_fst.comp measurable_snd)))
  have heq : stdSimplexProd =
      {p : ℝ × (ℝ × ℝ) | 0 ≤ p.1 ∧ p.1 ≤ 1} ∩
      {p : ℝ × (ℝ × ℝ) | 0 ≤ p.2.1 ∧ p.2.1 ≤ 1 - p.1} ∩
      {p : ℝ × (ℝ × ℝ) | 0 ≤ p.2.2 ∧ p.2.2 ≤ 1 - p.1 - p.2.1} := by
    ext p; simp [stdSimplexProd, Icc, and_assoc]
  rw [heq]
  exact (h1.inter h2).inter h3

private theorem isCompact_stdSimplexProd : IsCompact stdSimplexProd := by
  rw [← equivR3Prod_image_stdSimplex]
  have hcont : Continuous equivR3Prod := by
    change Continuous (fun c : R3 => (c 0, (c 1, c 2)))
    fun_prop
  exact isCompact_stdSimplex.image hcont

/-- Key Fubini computation: for any continuous `f : ℝ → ℝ`, the integral of `f(c 0)` over
`stdSimplex` equals `∫ u in 0..1, f u * (1 - u)^2 / 2`. -/
theorem setIntegral_stdSimplex_fst (f : ℝ → ℝ) (hf : Continuous f) :
    ∫ c in stdSimplex, f (c 0) = ∫ u in (0 : ℝ)..1, f u * ((1 - u) ^ 2 / 2) := by
  have hmp := volumePreserving_equivR3Prod
  have hpull : ∫ c in stdSimplex, f (equivR3Prod c).1 =
      ∫ p in stdSimplexProd, f p.1 ∂(volume.prod (volume.prod volume)) := by
    rw [← equivR3Prod_image_stdSimplex]
    exact (hmp.setIntegral_image_emb equivR3Prod.measurableEmbedding
      (fun p : ℝ × (ℝ × ℝ) => f p.1) stdSimplex).symm
  change ∫ c in stdSimplex, f (equivR3Prod c).1 = _
  rw [hpull]
  have hint : Integrable (stdSimplexProd.indicator (fun p : ℝ × (ℝ × ℝ) => f p.1))
      (volume.prod (volume.prod volume)) := by
    rw [integrable_indicator_iff measurableSet_stdSimplexProd]
    exact (hf.comp continuous_fst).continuousOn.integrableOn_compact isCompact_stdSimplexProd
  rw [← integral_indicator measurableSet_stdSimplexProd, integral_prod _ hint]
  have hslice : ∀ u : ℝ,
      ∫ vw : ℝ × ℝ, stdSimplexProd.indicator (fun p => f p.1) (u, vw) ∂(volume.prod volume) =
      (Icc (0 : ℝ) 1).indicator (fun u => f u * ((1 - u) ^ 2 / 2)) u := by
    intro u
    by_cases hu : u ∈ Icc (0 : ℝ) 1
    · rw [indicator_of_mem hu]
      let T : Set (ℝ × ℝ) := {vw | vw.1 ∈ Icc (0 : ℝ) (1 - u) ∧ vw.2 ∈ Icc (0 : ℝ) (1 - u - vw.1)}
      have hTeq : ∀ vw : ℝ × ℝ,
          stdSimplexProd.indicator (fun p => f p.1) (u, vw) = T.indicator (fun _ => f u) vw := by
        intro vw
        by_cases hvw : vw ∈ T
        · have : (u, vw) ∈ stdSimplexProd := ⟨hu, hvw.1, hvw.2⟩
          simp [indicator_of_mem hvw, indicator_of_mem this]
        · have : (u, vw) ∉ stdSimplexProd := fun h => hvw ⟨h.2.1, h.2.2⟩
          simp [indicator_of_notMem hvw, indicator_of_notMem this]
      simp_rw [hTeq]
      have hTm : MeasurableSet T := by
        have h1 : MeasurableSet {vw : ℝ × ℝ | 0 ≤ vw.1 ∧ vw.1 ≤ 1 - u} :=
          (measurableSet_le measurable_const measurable_fst).inter
            (measurableSet_le measurable_fst measurable_const)
        have h2 : MeasurableSet {vw : ℝ × ℝ | 0 ≤ vw.2 ∧ vw.2 ≤ 1 - u - vw.1} :=
          (measurableSet_le measurable_const measurable_snd).inter
            (measurableSet_le measurable_snd (measurable_const.sub measurable_fst))
        have heq : T = {vw : ℝ × ℝ | 0 ≤ vw.1 ∧ vw.1 ≤ 1 - u} ∩
            {vw : ℝ × ℝ | 0 ≤ vw.2 ∧ vw.2 ≤ 1 - u - vw.1} := by
          ext vw; simp [T, Icc]
        rw [heq]; exact h1.inter h2
      have hTcomp : IsCompact T := by
        refine (isCompact_Icc (a := (0 : ℝ)) (b := 1 - u) |>.prod
          (isCompact_Icc (a := (0 : ℝ)) (b := 1 - u))).of_isClosed_subset ?_ ?_
        · have heq : T = {vw : ℝ × ℝ | 0 ≤ vw.1 ∧ vw.1 ≤ 1 - u} ∩
              {vw : ℝ × ℝ | 0 ≤ vw.2 ∧ vw.2 ≤ 1 - u - vw.1} := by
            ext vw; simp [T, Icc]
          rw [heq]
          exact ((isClosed_le continuous_const continuous_fst).inter
            (isClosed_le continuous_fst continuous_const)).inter
            ((isClosed_le continuous_const continuous_snd).inter
              (isClosed_le continuous_snd (continuous_const.sub continuous_fst)))
        · intro ⟨v, w⟩ ⟨⟨hv0, hv1⟩, ⟨hw0, hw1⟩⟩
          exact ⟨⟨hv0, hv1⟩, ⟨hw0, by linarith⟩⟩
      have hTint : Integrable (T.indicator (fun _ : ℝ × ℝ => f u)) (volume.prod volume) := by
        rw [integrable_indicator_iff hTm]
        exact continuousOn_const.integrableOn_compact hTcomp
      rw [integral_prod _ hTint]
      have hinner : ∀ v : ℝ,
          ∫ w : ℝ, T.indicator (fun _ : ℝ × ℝ => f u) (v, w) =
          (Icc (0 : ℝ) (1 - u)).indicator (fun v => f u * (1 - u - v)) v := by
        intro v
        by_cases hv : v ∈ Icc (0 : ℝ) (1 - u)
        · rw [indicator_of_mem hv]
          have hweq : ∀ w : ℝ,
              T.indicator (fun _ : ℝ × ℝ => f u) (v, w) =
              (Icc (0 : ℝ) (1 - u - v)).indicator (fun _ => f u) w := by
            intro w
            by_cases hw : w ∈ Icc (0 : ℝ) (1 - u - v)
            · have : (v, w) ∈ T := ⟨hv, hw⟩
              simp [indicator_of_mem hw, indicator_of_mem this]
            · have : (v, w) ∉ T := fun h => hw h.2
              simp [indicator_of_notMem hw, indicator_of_notMem this]
          simp_rw [hweq]
          rw [integral_indicator measurableSet_Icc, setIntegral_const, Real.volume_real_Icc,
            max_eq_left (by linarith [hv.2] : 0 ≤ 1 - u - v - 0), sub_zero, smul_eq_mul, mul_comm]
        · rw [indicator_of_notMem hv]
          have hweq : ∀ w : ℝ, T.indicator (fun _ : ℝ × ℝ => f u) (v, w) = 0 := by
            intro w
            exact indicator_of_notMem (fun (h : (v, w) ∈ T) => hv h.1) _
          simp [hweq]
      simp_rw [hinner]
      rw [integral_indicator measurableSet_Icc, integral_Icc_eq_integral_Ioc,
        ← intervalIntegral.integral_of_le (by linarith [hu.2] : (0 : ℝ) ≤ 1 - u)]
      rw [intervalIntegral.integral_eq_sub_of_hasDerivAt
        (f := fun v => -(f u * ((1 - u - v) ^ 2 / 2)))
        (fun v _ => by
          have h1 : HasDerivAt (fun v => 1 - u - v) (-1) v := (hasDerivAt_id v).const_sub (1 - u)
          have h2 : HasDerivAt (fun v => (1 - u - v) ^ 2 / 2) (-(1 - u - v)) v := by
            convert (h1.pow 2).div_const 2 using 1; ring
          convert (h2.const_mul (f u)).neg using 1; ring)
        ((by fun_prop : Continuous fun v => f u * (1 - u - v)).intervalIntegrable 0 (1 - u))]
      ring
    · rw [indicator_of_notMem hu]
      have : ∀ vw : ℝ × ℝ, stdSimplexProd.indicator (fun p => f p.1) (u, vw) = 0 := by
        intro vw
        exact indicator_of_notMem (fun (h : (u, vw) ∈ stdSimplexProd) => hu h.1) _
      simp [this]
  simp_rw [hslice]
  rw [integral_indicator measurableSet_Icc, integral_Icc_eq_integral_Ioc, ← intervalIntegral.integral_of_le (by norm_num : (0 : ℝ) ≤ 1)]

/-- Same Fubini computation for `c 1` directly: `∫ c in stdSimplex, c 1 = 1 / 24`. -/
theorem setIntegral_stdSimplex_snd : ∫ c in stdSimplex, c 1 = 1 / 24 := by
  have hmp := volumePreserving_equivR3Prod
  have hpull : ∫ c in stdSimplex, (equivR3Prod c).2.1 =
      ∫ p in stdSimplexProd, p.2.1 ∂(volume.prod (volume.prod volume)) := by
    rw [← equivR3Prod_image_stdSimplex]
    exact (hmp.setIntegral_image_emb equivR3Prod.measurableEmbedding
      (fun p : ℝ × (ℝ × ℝ) => p.2.1) stdSimplex).symm
  change ∫ c in stdSimplex, (equivR3Prod c).2.1 = _
  rw [hpull]
  have hint : Integrable (stdSimplexProd.indicator (fun p : ℝ × (ℝ × ℝ) => p.2.1))
      (volume.prod (volume.prod volume)) := by
    rw [integrable_indicator_iff measurableSet_stdSimplexProd]
    exact (continuous_fst.comp continuous_snd).continuousOn.integrableOn_compact
      isCompact_stdSimplexProd
  rw [← integral_indicator measurableSet_stdSimplexProd, integral_prod _ hint]
  have hslice : ∀ u : ℝ,
      ∫ vw : ℝ × ℝ, stdSimplexProd.indicator (fun p => p.2.1) (u, vw) ∂(volume.prod volume) =
      (Icc (0 : ℝ) 1).indicator (fun u => (1 - u) ^ 3 / 6) u := by
    intro u
    by_cases hu : u ∈ Icc (0 : ℝ) 1
    · rw [indicator_of_mem hu]
      let T : Set (ℝ × ℝ) := {vw | vw.1 ∈ Icc (0 : ℝ) (1 - u) ∧ vw.2 ∈ Icc (0 : ℝ) (1 - u - vw.1)}
      have hTeq : ∀ vw : ℝ × ℝ,
          stdSimplexProd.indicator (fun p => p.2.1) (u, vw) = T.indicator (fun vw => vw.1) vw := by
        intro vw
        by_cases hvw : vw ∈ T
        · simp [indicator_of_mem hvw, indicator_of_mem (show (u, vw) ∈ stdSimplexProd from ⟨hu, hvw.1, hvw.2⟩)]
        · simp [indicator_of_notMem hvw, indicator_of_notMem (show (u, vw) ∉ stdSimplexProd from fun h => hvw ⟨h.2.1, h.2.2⟩)]
      simp_rw [hTeq]
      have hTm : MeasurableSet T := by
        have heq : T = {vw : ℝ × ℝ | 0 ≤ vw.1 ∧ vw.1 ≤ 1 - u} ∩
            {vw : ℝ × ℝ | 0 ≤ vw.2 ∧ vw.2 ≤ 1 - u - vw.1} := by ext vw; simp [T, Icc]
        rw [heq]
        exact ((measurableSet_le measurable_const measurable_fst).inter
          (measurableSet_le measurable_fst measurable_const)).inter
          ((measurableSet_le measurable_const measurable_snd).inter
            (measurableSet_le measurable_snd (measurable_const.sub measurable_fst)))
      have hTcomp : IsCompact T := by
        refine (isCompact_Icc (a := (0 : ℝ)) (b := 1 - u) |>.prod
          (isCompact_Icc (a := (0 : ℝ)) (b := 1 - u))).of_isClosed_subset ?_ ?_
        · have heq : T = {vw : ℝ × ℝ | 0 ≤ vw.1 ∧ vw.1 ≤ 1 - u} ∩
              {vw : ℝ × ℝ | 0 ≤ vw.2 ∧ vw.2 ≤ 1 - u - vw.1} := by ext vw; simp [T, Icc]
          rw [heq]
          exact ((isClosed_le continuous_const continuous_fst).inter
            (isClosed_le continuous_fst continuous_const)).inter
            ((isClosed_le continuous_const continuous_snd).inter
              (isClosed_le continuous_snd (continuous_const.sub continuous_fst)))
        · intro ⟨v, w⟩ ⟨⟨hv0, hv1⟩, ⟨hw0, hw1⟩⟩; exact ⟨⟨hv0, hv1⟩, ⟨hw0, by linarith⟩⟩
      have hTint : Integrable (T.indicator (fun vw : ℝ × ℝ => vw.1)) (volume.prod volume) := by
        rw [integrable_indicator_iff hTm]
        exact continuous_fst.continuousOn.integrableOn_compact hTcomp
      rw [integral_prod _ hTint]
      have hinner : ∀ v : ℝ,
          ∫ w : ℝ, T.indicator (fun vw : ℝ × ℝ => vw.1) (v, w) =
          (Icc (0 : ℝ) (1 - u)).indicator (fun v => v * (1 - u - v)) v := by
        intro v
        by_cases hv : v ∈ Icc (0 : ℝ) (1 - u)
        · rw [indicator_of_mem hv]
          have hweq : ∀ w : ℝ, T.indicator (fun vw : ℝ × ℝ => vw.1) (v, w) =
              (Icc (0 : ℝ) (1 - u - v)).indicator (fun _ => v) w := by
            intro w
            by_cases hw : w ∈ Icc (0 : ℝ) (1 - u - v)
            · simp [indicator_of_mem hw, indicator_of_mem (show (v, w) ∈ T from ⟨hv, hw⟩)]
            · simp [indicator_of_notMem hw, indicator_of_notMem (show (v, w) ∉ T from fun h => hw h.2)]
          simp_rw [hweq]
          rw [integral_indicator measurableSet_Icc, setIntegral_const, Real.volume_real_Icc,
            max_eq_left (by linarith [hv.2] : 0 ≤ 1 - u - v - 0), sub_zero, smul_eq_mul, mul_comm]
        · rw [indicator_of_notMem hv]
          have : ∀ w : ℝ, T.indicator (fun vw : ℝ × ℝ => vw.1) (v, w) = 0 :=
            fun w => indicator_of_notMem (fun (h : (v, w) ∈ T) => hv h.1) _
          simp [this]
      simp_rw [hinner]
      rw [integral_indicator measurableSet_Icc, integral_Icc_eq_integral_Ioc,
        ← intervalIntegral.integral_of_le (by linarith [hu.2] : (0 : ℝ) ≤ 1 - u)]
      rw [intervalIntegral.integral_eq_sub_of_hasDerivAt
        (f := fun v => (1 - u) * (v ^ 2 / 2) - v ^ 3 / 3)
        (fun v _ => by
          have h := (((hasDerivAt_pow 2 v).div_const 2).const_mul (1 - u)).sub
            ((hasDerivAt_pow 3 v).div_const 3)
          convert h using 1; ring)
        ((by fun_prop : Continuous fun v => v * (1 - u - v)).intervalIntegrable 0 (1 - u))]
      ring
    · rw [indicator_of_notMem hu]
      have : ∀ vw : ℝ × ℝ, stdSimplexProd.indicator (fun p => p.2.1) (u, vw) = 0 :=
        fun vw => indicator_of_notMem (fun (h : (u, vw) ∈ stdSimplexProd) => hu h.1) _
      simp [this]
  simp_rw [hslice]
  rw [integral_indicator measurableSet_Icc, integral_Icc_eq_integral_Ioc,
    ← intervalIntegral.integral_of_le (by norm_num : (0 : ℝ) ≤ 1)]
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt
    (f := fun u => -((1 - u) ^ 4 / 24))
    (fun u _ => by
      have h1 : HasDerivAt (fun u => 1 - u) (-1) u := (hasDerivAt_id u).const_sub 1
      convert ((h1.pow 4).div_const 24).neg using 1; ring)
    ((by fun_prop : Continuous fun u : ℝ => (1 - u) ^ 3 / 6).intervalIntegrable 0 1)]
  norm_num

/-- Direct Fubini computation for `c 2`: `∫ c in stdSimplex, c 2 = 1 / 24`. -/
theorem setIntegral_stdSimplex_trd : ∫ c in stdSimplex, c 2 = 1 / 24 := by
  have hmp := volumePreserving_equivR3Prod
  have hpull : ∫ c in stdSimplex, (equivR3Prod c).2.2 =
      ∫ p in stdSimplexProd, p.2.2 ∂(volume.prod (volume.prod volume)) := by
    rw [← equivR3Prod_image_stdSimplex]
    exact (hmp.setIntegral_image_emb equivR3Prod.measurableEmbedding
      (fun p : ℝ × (ℝ × ℝ) => p.2.2) stdSimplex).symm
  change ∫ c in stdSimplex, (equivR3Prod c).2.2 = _
  rw [hpull]
  have hint : Integrable (stdSimplexProd.indicator (fun p : ℝ × (ℝ × ℝ) => p.2.2))
      (volume.prod (volume.prod volume)) := by
    rw [integrable_indicator_iff measurableSet_stdSimplexProd]
    exact (continuous_snd.comp continuous_snd).continuousOn.integrableOn_compact
      isCompact_stdSimplexProd
  rw [← integral_indicator measurableSet_stdSimplexProd, integral_prod _ hint]
  have hslice : ∀ u : ℝ,
      ∫ vw : ℝ × ℝ, stdSimplexProd.indicator (fun p => p.2.2) (u, vw) ∂(volume.prod volume) =
      (Icc (0 : ℝ) 1).indicator (fun u => (1 - u) ^ 3 / 6) u := by
    intro u
    by_cases hu : u ∈ Icc (0 : ℝ) 1
    · rw [indicator_of_mem hu]
      let T : Set (ℝ × ℝ) := {vw | vw.1 ∈ Icc (0 : ℝ) (1 - u) ∧ vw.2 ∈ Icc (0 : ℝ) (1 - u - vw.1)}
      have hTeq : ∀ vw : ℝ × ℝ,
          stdSimplexProd.indicator (fun p => p.2.2) (u, vw) = T.indicator (fun vw => vw.2) vw := by
        intro vw
        by_cases hvw : vw ∈ T
        · simp [indicator_of_mem hvw, indicator_of_mem (show (u, vw) ∈ stdSimplexProd from ⟨hu, hvw.1, hvw.2⟩)]
        · simp [indicator_of_notMem hvw, indicator_of_notMem (show (u, vw) ∉ stdSimplexProd from fun h => hvw ⟨h.2.1, h.2.2⟩)]
      simp_rw [hTeq]
      have hTm : MeasurableSet T := by
        have heq : T = {vw : ℝ × ℝ | 0 ≤ vw.1 ∧ vw.1 ≤ 1 - u} ∩
            {vw : ℝ × ℝ | 0 ≤ vw.2 ∧ vw.2 ≤ 1 - u - vw.1} := by ext vw; simp [T, Icc]
        rw [heq]
        exact ((measurableSet_le measurable_const measurable_fst).inter
          (measurableSet_le measurable_fst measurable_const)).inter
          ((measurableSet_le measurable_const measurable_snd).inter
            (measurableSet_le measurable_snd (measurable_const.sub measurable_fst)))
      have hTcomp : IsCompact T := by
        refine (isCompact_Icc (a := (0 : ℝ)) (b := 1 - u) |>.prod
          (isCompact_Icc (a := (0 : ℝ)) (b := 1 - u))).of_isClosed_subset ?_ ?_
        · have heq : T = {vw : ℝ × ℝ | 0 ≤ vw.1 ∧ vw.1 ≤ 1 - u} ∩
              {vw : ℝ × ℝ | 0 ≤ vw.2 ∧ vw.2 ≤ 1 - u - vw.1} := by ext vw; simp [T, Icc]
          rw [heq]
          exact ((isClosed_le continuous_const continuous_fst).inter
            (isClosed_le continuous_fst continuous_const)).inter
            ((isClosed_le continuous_const continuous_snd).inter
              (isClosed_le continuous_snd (continuous_const.sub continuous_fst)))
        · intro ⟨v, w⟩ ⟨⟨hv0, hv1⟩, ⟨hw0, hw1⟩⟩; exact ⟨⟨hv0, hv1⟩, ⟨hw0, by linarith⟩⟩
      have hTint : Integrable (T.indicator (fun vw : ℝ × ℝ => vw.2)) (volume.prod volume) := by
        rw [integrable_indicator_iff hTm]
        exact continuous_snd.continuousOn.integrableOn_compact hTcomp
      rw [integral_prod _ hTint]
      have hinner : ∀ v : ℝ,
          ∫ w : ℝ, T.indicator (fun vw : ℝ × ℝ => vw.2) (v, w) =
          (Icc (0 : ℝ) (1 - u)).indicator (fun v => (1 - u - v) ^ 2 / 2) v := by
        intro v
        by_cases hv : v ∈ Icc (0 : ℝ) (1 - u)
        · rw [indicator_of_mem hv]
          have hweq : ∀ w : ℝ, T.indicator (fun vw : ℝ × ℝ => vw.2) (v, w) =
              (Icc (0 : ℝ) (1 - u - v)).indicator (fun w => w) w := by
            intro w
            by_cases hw : w ∈ Icc (0 : ℝ) (1 - u - v)
            · simp [indicator_of_mem hw, indicator_of_mem (show (v, w) ∈ T from ⟨hv, hw⟩)]
            · simp [indicator_of_notMem hw, indicator_of_notMem (show (v, w) ∉ T from fun h => hw h.2)]
          simp_rw [hweq]
          rw [integral_indicator measurableSet_Icc, integral_Icc_eq_integral_Ioc,
            ← intervalIntegral.integral_of_le (by linarith [hv.2] : (0 : ℝ) ≤ 1 - u - v)]
          rw [intervalIntegral.integral_eq_sub_of_hasDerivAt
            (f := fun w => w ^ 2 / 2)
            (fun w _ => by convert (hasDerivAt_pow 2 w).div_const 2 using 1; ring)
            ((by fun_prop : Continuous fun w : ℝ => w).intervalIntegrable 0 (1 - u - v))]
          ring
        · rw [indicator_of_notMem hv]
          have : ∀ w : ℝ, T.indicator (fun vw : ℝ × ℝ => vw.2) (v, w) = 0 :=
            fun w => indicator_of_notMem (fun (h : (v, w) ∈ T) => hv h.1) _
          simp [this]
      simp_rw [hinner]
      rw [integral_indicator measurableSet_Icc, integral_Icc_eq_integral_Ioc,
        ← intervalIntegral.integral_of_le (by linarith [hu.2] : (0 : ℝ) ≤ 1 - u)]
      rw [intervalIntegral.integral_eq_sub_of_hasDerivAt
        (f := fun v => -((1 - u - v) ^ 3 / 6))
        (fun v _ => by
          have h1 : HasDerivAt (fun v => 1 - u - v) (-1) v := (hasDerivAt_id v).const_sub (1 - u)
          convert ((h1.pow 3).div_const 6).neg using 1; ring)
        ((by fun_prop : Continuous fun v : ℝ => (1 - u - v) ^ 2 / 2).intervalIntegrable 0 (1 - u))]
      ring
    · rw [indicator_of_notMem hu]
      have : ∀ vw : ℝ × ℝ, stdSimplexProd.indicator (fun p => p.2.2) (u, vw) = 0 :=
        fun vw => indicator_of_notMem (fun (h : (u, vw) ∈ stdSimplexProd) => hu h.1) _
      simp [this]
  simp_rw [hslice]
  rw [integral_indicator measurableSet_Icc, integral_Icc_eq_integral_Ioc,
    ← intervalIntegral.integral_of_le (by norm_num : (0 : ℝ) ≤ 1)]
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt
    (f := fun u => -((1 - u) ^ 4 / 24))
    (fun u _ => by
      have h1 : HasDerivAt (fun u => 1 - u) (-1) u := (hasDerivAt_id u).const_sub 1
      convert ((h1.pow 4).div_const 24).neg using 1; ring)
    ((by fun_prop : Continuous fun u : ℝ => (1 - u) ^ 3 / 6).intervalIntegrable 0 1)]
  norm_num

theorem polyVol_stdSimplex : polyVol stdSimplex = 1 / 6 := by
  have h1 : polyVol stdSimplex = ∫ c in stdSimplex, (1 : ℝ) := by simp [polyVol]
  rw [h1, setIntegral_stdSimplex_fst (fun _ => 1) continuous_const]
  simp only [one_mul]
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt
    (f := fun u => -((1 - u) ^ 3 / 6))
    (fun u _ => by
      have h1 : HasDerivAt (fun u => 1 - u) (-1) u := (hasDerivAt_id u).const_sub 1
      convert ((h1.pow 3).div_const 6).neg using 1; ring)
    ((by fun_prop : Continuous fun u : ℝ => (1 - u) ^ 2 / 2).intervalIntegrable 0 1)]
  norm_num

theorem setIntegral_stdSimplex_zero : ∫ c in stdSimplex, c 0 = 1 / 24 := by
  rw [setIntegral_stdSimplex_fst (fun u => u) continuous_id]
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt
    (f := fun u => (u ^ 2 / 2 - 2 * u ^ 3 / 3 + u ^ 4 / 4) / 2)
    (fun u _ => by
      have h := (((((hasDerivAt_pow 2 u).div_const 2).sub
        (((hasDerivAt_pow 3 u).const_mul 2).div_const 3)).add
        ((hasDerivAt_pow 4 u).div_const 4)).div_const 2)
      convert h using 1; ring)
    ((by fun_prop : Continuous fun u : ℝ => u * ((1 - u) ^ 2 / 2)).intervalIntegrable 0 1)]
  norm_num

theorem setIntegral_stdSimplex_coord (i : Fin 3) : ∫ c in stdSimplex, c i = 1 / 24 := by
  fin_cases i
  · exact setIntegral_stdSimplex_zero
  · exact setIntegral_stdSimplex_snd
  · exact setIntegral_stdSimplex_trd

theorem setIntegral_stdSimplex_id :
    ∫ c in stdSimplex, c = vec3 (1 / 24) (1 / 24) (1 / 24) := by
  have hint : IntegrableOn (fun c : R3 => c) stdSimplex volume :=
    continuous_id.continuousOn.integrableOn_compact isCompact_stdSimplex
  ext i
  have hclm := ContinuousLinearMap.integral_comp_comm (ContinuousLinearMap.proj i : R3 →L[ℝ] ℝ) hint
  change (ContinuousLinearMap.proj i : R3 →L[ℝ] ℝ) (∫ c in stdSimplex, c) = _
  rw [← hclm]
  simp only [ContinuousLinearMap.proj_apply, setIntegral_stdSimplex_coord i]
  fin_cases i <;> rfl

/-- Exact volume of a positively oriented tetrahedron `(0, v₁, v₂, v₃)`. -/
theorem polyVol_tet {v₁ v₂ v₃ : R3} (hdet : 0 < r3Det v₁ v₂ v₃) :
    polyVol (tet v₁ v₂ v₃) = r3Det v₁ v₂ v₃ / 6 := by
  unfold polyVol tet
  rw [Measure.real, Measure.addHaar_image_linearMap volume (tetMap v₁ v₂ v₃) stdSimplex,
    det_tetMap, abs_of_pos hdet, ENNReal.toReal_mul, ENNReal.toReal_ofReal hdet.le]
  change r3Det v₁ v₂ v₃ * polyVol stdSimplex = r3Det v₁ v₂ v₃ / 6
  rw [polyVol_stdSimplex]; ring

/-- Exact first moment of a positively oriented tetrahedron `(0, v₁, v₂, v₃)`. -/
theorem setIntegral_tet {v₁ v₂ v₃ : R3} (hdet : 0 < r3Det v₁ v₂ v₃) :
    ∫ x in tet v₁ v₂ v₃, x = (r3Det v₁ v₂ v₃ / 24) • (v₁ + v₂ + v₃) := by
  let L := tetCLM v₁ v₂ v₃
  have hinj : Set.InjOn L stdSimplex := (tetMap_injective hdet.ne').injOn
  have hfd : ∀ c ∈ stdSimplex, HasFDerivWithinAt L L stdSimplex c :=
    fun c _ => L.hasFDerivAt.hasFDerivWithinAt
  have hcov := integral_image_eq_integral_abs_det_fderiv_smul volume measurableSet_stdSimplex
    hfd hinj (fun x : R3 => x)
  change ∫ x in L '' stdSimplex, x = _
  rw [hcov]
  have hdetL : |(L : R3 →ₗ[ℝ] R3).det| = r3Det v₁ v₂ v₃ := by
    change |LinearMap.det (tetMap v₁ v₂ v₃)| = _
    rw [det_tetMap, abs_of_pos hdet]
  simp_rw [hdetL]
  rw [integral_smul]
  have hint : IntegrableOn (fun c : R3 => c) stdSimplex volume :=
    continuous_id.continuousOn.integrableOn_compact isCompact_stdSimplex
  have hcomm := L.integral_comp_comm hint
  change r3Det v₁ v₂ v₃ • ∫ c in stdSimplex, L c = _
  rw [hcomm, setIntegral_stdSimplex_id]
  change r3Det v₁ v₂ v₃ • ((1 / 24 : ℝ) • v₁ + (1 / 24 : ℝ) • v₂ + (1 / 24 : ℝ) • v₃) = _
  ext i; simp; ring

/-- Additivity of `polyVol` over a finite family of measurable sets with measure-zero pairwise
intersections. -/
theorem polyVol_biUnion_ae_disjoint {ι : Type*} [DecidableEq ι] (s : Finset ι)
    (T : ι → Set R3) (hmeas : ∀ i ∈ s, MeasurableSet (T i))
    (hfin : ∀ i ∈ s, volume (T i) ≠ ⊤)
    (hdisj : ∀ i ∈ s, ∀ j ∈ s, i ≠ j → volume (T i ∩ T j) = 0) :
    polyVol (⋃ i ∈ s, T i) = ∑ i ∈ s, polyVol (T i) := by
  induction s using Finset.induction_on with
  | empty => simp [polyVol]
  | @insert a s ha ih =>
    have hms : ∀ i ∈ s, MeasurableSet (T i) := fun i hi => hmeas i (Finset.mem_insert_of_mem hi)
    have hfs : ∀ i ∈ s, volume (T i) ≠ ⊤ := fun i hi => hfin i (Finset.mem_insert_of_mem hi)
    have hds : ∀ i ∈ s, ∀ j ∈ s, i ≠ j → volume (T i ∩ T j) = 0 :=
      fun i hi j hj hij => hdisj i (Finset.mem_insert_of_mem hi) j (Finset.mem_insert_of_mem hj) hij
    have hma : MeasurableSet (T a) := hmeas a (Finset.mem_insert_self a s)
    have hmb : MeasurableSet (⋃ i ∈ s, T i) := s.measurableSet_biUnion hms
    have hfa : volume (T a) ≠ ⊤ := hfin a (Finset.mem_insert_self a s)
    have hfb : volume (⋃ i ∈ s, T i) ≠ ⊤ :=
      ne_top_of_le_ne_top (ENNReal.sum_ne_top.mpr hfs) (measure_biUnion_finset_le s T)
    have hzero : volume (T a ∩ ⋃ i ∈ s, T i) = 0 := by
      rw [Set.inter_iUnion₂]
      exact measure_biUnion_null_iff s.countable_toSet |>.mpr fun i hi =>
        hdisj a (Finset.mem_insert_self a s) i (Finset.mem_insert_of_mem hi) (fun h => ha (h ▸ hi))
    have hadd : volume (T a ∪ ⋃ i ∈ s, T i) = volume (T a) + volume (⋃ i ∈ s, T i) := by
      have heq : T a ∪ ⋃ i ∈ s, T i = T a ∪ ((⋃ i ∈ s, T i) \ T a) := by
        ext x; by_cases hx : x ∈ T a <;> simp [hx]
      have hba : volume ((⋃ i ∈ s, T i) \ T a) = volume (⋃ i ∈ s, T i) := by
        have h1 : volume ((⋃ i ∈ s, T i) ∩ T a) = 0 := by rwa [Set.inter_comm]
        exact measure_congr (sdiff_ae_eq_self.mpr h1)
      rw [heq, measure_union disjoint_sdiff_self_right (hmb.diff hma), hba]
    rw [Finset.set_biUnion_insert, Finset.sum_insert ha]
    unfold polyVol
    rw [Measure.real, hadd, ENNReal.toReal_add hfa hfb]
    exact congrArg (volume.real (T a) + ·) (ih hms hfs hds)

/-- Additivity of Bochner set integrals over a finite family of measurable sets with measure-zero
pairwise intersections. -/
theorem setIntegral_biUnion_ae_disjoint {ι : Type*} [DecidableEq ι] (s : Finset ι)
    (T : ι → Set R3) (f : R3 → R3)
    (hmeas : ∀ i ∈ s, MeasurableSet (T i))
    (hint : ∀ i ∈ s, IntegrableOn f (T i) volume)
    (hdisj : ∀ i ∈ s, ∀ j ∈ s, i ≠ j → volume (T i ∩ T j) = 0) :
    ∫ x in ⋃ i ∈ s, T i, f x = ∑ i ∈ s, ∫ x in T i, f x := by
  induction s using Finset.induction_on with
  | empty => simp
  | @insert a s ha ih =>
    have hms : ∀ i ∈ s, MeasurableSet (T i) := fun i hi => hmeas i (Finset.mem_insert_of_mem hi)
    have his : ∀ i ∈ s, IntegrableOn f (T i) volume :=
      fun i hi => hint i (Finset.mem_insert_of_mem hi)
    have hds : ∀ i ∈ s, ∀ j ∈ s, i ≠ j → volume (T i ∩ T j) = 0 :=
      fun i hi j hj hij => hdisj i (Finset.mem_insert_of_mem hi) j (Finset.mem_insert_of_mem hj) hij
    have hma : MeasurableSet (T a) := hmeas a (Finset.mem_insert_self a s)
    have hmb : MeasurableSet (⋃ i ∈ s, T i) := s.measurableSet_biUnion hms
    have hia : IntegrableOn f (T a) volume := hint a (Finset.mem_insert_self a s)
    have hib : IntegrableOn f (⋃ i ∈ s, T i) volume :=
      (integrableOn_finset_iUnion).mpr his
    have hzero : volume (T a ∩ ⋃ i ∈ s, T i) = 0 := by
      rw [Set.inter_iUnion₂]
      exact measure_biUnion_null_iff s.countable_toSet |>.mpr fun i hi =>
        hdisj a (Finset.mem_insert_self a s) i (Finset.mem_insert_of_mem hi) (fun h => ha (h ▸ hi))
    have heq_u : T a ∪ ⋃ i ∈ s, T i = T a ∪ ((⋃ i ∈ s, T i) \ T a) := by
      ext x; by_cases hx : x ∈ T a <;> simp [hx]
    have hae_s : (((⋃ i ∈ s, T i) \ T a) : Set R3) =ᵐ[volume] (⋃ i ∈ s, T i) := by
      have h1 : volume ((⋃ i ∈ s, T i) ∩ T a) = 0 := by rwa [Set.inter_comm]
      exact sdiff_ae_eq_self.mpr h1
    rw [Finset.set_biUnion_insert, Finset.sum_insert ha, heq_u,
      setIntegral_union disjoint_sdiff_self_right (hmb.diff hma) hia (hib.mono_set sdiff_subset),
      setIntegral_congr_set hae_s, ih hms his hds]

end LeanGeom
