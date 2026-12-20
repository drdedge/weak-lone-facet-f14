import LeanGeom.Spec
import LeanGeom.TopConcrete
import LeanGeom.Sec6Algebra
import LeanGeom.MonoUnstableTransfer

/-!
# Frozen Specification Bridge (`LeanGeom.SpecBridge`)

Establishes definitional/logical equivalences between `LeanGeom`'s internal polytope layer
(`Polytope`, `Polytope.numFacets`, `Polytope.Mono`, `F14.FMin`) and the frozen Mathlib-only
specification surface in `LeanGeom.Spec` (`Spec.Polytope3`, `Spec.numFacets3`, `Spec.Mono3`,
`Spec.SpecFMin`).

Exports:
* `exists_monostable_14_frozen : Spec.SpecExistsMono14` (unconditional from `UP.Witness14.cert`),
* `fmin_eq_14_of_no13_frozen : Spec.SpecFMin14OfNo13`,
* `fmin_eq_14_of_x13_frozen` and `fmin_eq_14_body_frozen` (with `hLow`, `hCEN`, `hX13` / `hBodyNT`,
  `hRES` cleanly parameterized — zero smuggled assumptions),
* frozen-spec anchors for key transferable results (`br_of_mono_frozen`,
  `nonthin_of_body_nonthin_frozen`, `secG_convexOn_frozen`, `lemma_W_wall_bound_frozen`,
  `h6_weak_tie_hazard_frozen`, `regTet_all_facets_stable_and_all_vertices_unstable_frozen`).
-/

namespace LeanGeom

/-! ## Equivalence bridges between `LeanGeom` and `LeanGeom.Spec` -/

/-- Map an internal `HPoly` to the frozen `Spec.HPoly3`. -/
def toSpecHPoly (P : HPoly) : Spec.HPoly3 := ⟨P.m, P.N, P.h⟩

/-- Map a frozen `Spec.HPoly3` to an internal `HPoly`. -/
def ofSpecHPoly (P : Spec.HPoly3) : HPoly := ⟨P.m, P.N, P.h⟩

@[simp] theorem toSpecHPoly_toSet (P : HPoly) : (toSpecHPoly P).toSet = P.toSet := rfl
@[simp] theorem ofSpecHPoly_toSet (P : Spec.HPoly3) : (ofSpecHPoly P).toSet = P.toSet := rfl

/-- Map an internal `Polytope` to the frozen `Spec.Polytope3`. -/
def toSpecPolytope (K : Polytope) : Spec.Polytope3 where
  toSet := K.toSet
  isPolytope := let ⟨P, hP⟩ := K.isPolytope; ⟨toSpecHPoly P, hP⟩
  bounded := K.bounded
  vol_pos := K.vol_pos

/-- Map a frozen `Spec.Polytope3` to an internal `Polytope`. -/
def ofSpecPolytope (K : Spec.Polytope3) : Polytope where
  toSet := K.toSet
  isPolytope := let ⟨P, hP⟩ := K.isPolytope; ⟨ofSpecHPoly P, hP⟩
  bounded := K.bounded
  vol_pos := K.vol_pos

@[simp] theorem toSpecPolytope_ofSpec (K : Spec.Polytope3) :
    toSpecPolytope (ofSpecPolytope K) = K := by
  cases K; rfl

@[simp] theorem ofSpecPolytope_toSpec (K : Polytope) :
    ofSpecPolytope (toSpecPolytope K) = K := by
  cases K; rfl

theorem spec_dot_eq (x y : R3) : Spec.dot3 x y = r3Dot x y := rfl
theorem spec_normSq_eq (x : R3) : Spec.normSq3 x = r3Norm2 x := rfl
theorem spec_vol_eq (K : Set R3) : Spec.vol3 K = polyVol K := rfl
theorem spec_centroid_eq (K : Set R3) : Spec.centroid3 K = centroid K := rfl
theorem spec_foot_eq (n : R3) (c : ℝ) (g : R3) : Spec.foot3 n c g = foot n c g := rfl

theorem spec_isRelInt_iff (n : R3) (c : ℝ) (F : Set R3) (x₀ : R3) :
    Spec.IsRelInt3 n c F x₀ ↔ IsRelInt n c F x₀ := Iff.rfl

theorem spec_isFacet_iff (K F : Set R3) : Spec.IsFacet3 K F ↔ IsFacet K F := Iff.rfl
theorem spec_stableFacet_iff (K F : Set R3) : Spec.StableFacet3 K F ↔ StableFacet K F := Iff.rfl

theorem spec_numFacets_eq (K : Polytope) :
    Spec.numFacets3 (toSpecPolytope K) = K.numFacets := rfl

theorem spec_numFacets_ofSpec (K : Spec.Polytope3) :
    (ofSpecPolytope K).numFacets = Spec.numFacets3 K := rfl

theorem spec_mono_iff (K : Polytope) :
    Spec.Mono3 (toSpecPolytope K) ↔ K.Mono := Iff.rfl

theorem spec_mono_ofSpec (K : Spec.Polytope3) :
    (ofSpecPolytope K).Mono ↔ Spec.Mono3 K := Iff.rfl

theorem specFMin_iff_f14 (m : Nat) :
    Spec.SpecFMin m ↔ F14.FMin Polytope.numFacets Polytope.Mono m := by
  constructor
  · rintro ⟨⟨K, hM, hF⟩, hmin⟩
    refine ⟨⟨ofSpecPolytope K, hM, hF⟩, fun K' hM' => hmin (toSpecPolytope K') hM'⟩
  · rintro ⟨⟨K, hM, hF⟩, hmin⟩
    refine ⟨⟨toSpecPolytope K, hM, hF⟩, fun K' hM' => hmin (ofSpecPolytope K') hM'⟩

/-! ## Frozen specification exports -/

/-- **Unconditional frozen UP:** existence of a concrete 14-facet monostable 3-polytope in
`LeanGeom.Spec`, discharged directly from `UP.Witness14.cert`. -/
theorem exists_monostable_14_frozen : Spec.SpecExistsMono14 :=
  let ⟨K, hM, hF⟩ := exists_monostable_14
  ⟨toSpecPolytope K, hM, hF⟩

/-- **Frozen `F_min = 14` (body form):** conditional on lower bound `≥ 13` and `≠ 13`. -/
theorem fmin_eq_14_of_no13_frozen : Spec.SpecFMin14OfNo13 :=
  fun hLow hNo13 =>
    ⟨exists_monostable_14_frozen, fun K hM => by
      have h1 := hLow K hM
      have h2 := hNo13 K hM
      omega⟩

/-- **Frozen `F_min = 14` (route nonstrict13):** `hLow`, `hCEN`, `hX13` cleanly parameterized. -/
theorem fmin_eq_14_of_x13_frozen
    (Adm : (Fin 13 → F14.V3 ℝ) → (Fin 13 → Fin 13) → Prop)
    (hLow : ∀ K : Spec.Polytope3, Spec.Mono3 K → 13 ≤ Spec.numFacets3 K)
    (hCEN : ∀ b p, IsCentredRows b → p 0 = 0 →
      (∀ i, F14.Nonzero (b i)) →
      (∀ j, j ≠ 0 → F14.dot (b j) (b 0) < F14.norm2 (b 0)) →
      (∀ i, i ≠ 0 → p i ≠ i ∧ F14.norm2 (b i) ≤ F14.dot (b i) (b (p i)) ∧
        F14.norm2 (b i) < F14.norm2 (b (p i))) →
      Adm b p)
    (hX13 : ∀ b p, Adm b p → F14.LinksGeOne b p → ¬ F14.HasWitness b p) :
    Spec.SpecFMin 14 :=
  (specFMin_iff_f14 14).mpr
    (fmin_eq_14_of_x13_concrete Adm (fun K hM => hLow (toSpecPolytope K) hM) hCEN hX13)

/-- **Frozen `F_min = 14` (route RES, body-level `hBodyNT`):** `hLow`, `hCEN`, `hBodyNT`, `hRES`
cleanly parameterized. -/
theorem fmin_eq_14_body_frozen
    (Adm : (Fin 13 → F14.V3 ℝ) → (Fin 13 → Fin 13) → Prop)
    (hAdmRows : ∀ b p, Adm b p → IsCentredRows b)
    (hLow : ∀ K : Spec.Polytope3, Spec.Mono3 K → 13 ≤ Spec.numFacets3 K)
    (hCEN : ∀ b p, IsCentredRows b → p 0 = 0 →
      (∀ i, F14.Nonzero (b i)) →
      (∀ j, j ≠ 0 → F14.dot (b j) (b 0) < F14.norm2 (b 0)) →
      (∀ i, i ≠ 0 → p i ≠ i ∧ F14.norm2 (b i) ≤ F14.dot (b i) (b (p i)) ∧
        F14.norm2 (b i) < F14.norm2 (b (p i))) →
      Adm b p)
    (hBodyNT : ∀ K : Spec.Polytope3, Spec.Mono3 K → Spec.numFacets3 K = 13 →
      BodyNonthin 123 (ofSpecPolytope K))
    (hRES : ∀ b p, Adm b p → F14.LinksGeOne b p → F14.Flattenable b p) :
    Spec.SpecFMin 14 :=
  (specFMin_iff_f14 14).mpr
    (fmin_eq_14_body_concrete Adm hAdmRows (fun K hM => hLow (toSpecPolytope K) hM) hCEN
      (fun K hM hF => hBodyNT (toSpecPolytope K) hM hF) hRES)

/-! ## Frozen-spec anchors for transferable results -/

/-- Frozen-spec anchor for `br_of_mono`. -/
theorem br_of_mono_frozen {n : Nat} (K : Spec.Polytope3) (hM : Spec.Mono3 K)
    (hF : Spec.numFacets3 K = n + 1) :
    ∃ (b : Fin (n + 1) → F14.V3 ℝ) (p : Fin (n + 1) → Fin (n + 1)),
      IsCentredRows b ∧
      p 0 = 0 ∧
      (∀ i, F14.Nonzero (b i)) ∧
      (∀ j, j ≠ 0 → F14.dot (b j) (b 0) < F14.norm2 (b 0)) ∧
      (∀ i, i ≠ 0 → p i ≠ i ∧ F14.norm2 (b i) ≤ F14.dot (b i) (b (p i)) ∧
        F14.norm2 (b i) < F14.norm2 (b (p i))) ∧
      F14.LinksGeOne b p :=
  br_of_mono (ofSpecPolytope K) hM hF

/-- Frozen-spec anchor for `nonthin_of_body_nonthin`. -/
theorem nonthin_of_body_nonthin_frozen
    (hBodyNT : ∀ K : Spec.Polytope3, Spec.Mono3 K → Spec.numFacets3 K = 13 →
      BodyNonthin 123 (ofSpecPolytope K))
    {b : Fin 13 → F14.V3 ℝ} {p : Fin 13 → Fin 13}
    (hb : IsCentredRows b) :
    F14.Nonthin (15129 : ℝ) b (F14.ch b) (F14.pa b p) :=
  nonthin_of_body_nonthin (fun K hM hF => hBodyNT (toSpecPolytope K) hM hF) hb

/-- Frozen-spec anchor for `secG_convexOn`. -/
theorem secG_convexOn_frozen : ConvexOn ℝ (Set.Ioi (0 : ℝ)) secG :=
  secG_convexOn

/-- Frozen-spec anchor for `lemma_W_wall_bound`. -/
theorem lemma_W_wall_bound_frozen {m : Nat} (hm : 2 ≤ m) (q : Fin m → Spec.V3)
    (J K : Spec.V3) (h : ℝ) (hne : ∀ i, q i ≠ 0)
    (hstep : ∀ i : Fin (m - 1),
      Spec.normSq3 (q ⟨i.val + 1, by omega⟩) ≤
        Spec.dot3 (q ⟨i.val + 1, by omega⟩) (q ⟨i.val, by omega⟩))
    (horth : Spec.dot3 (q ⟨m - 1, by omega⟩) K = 0) :
    let X : Spec.V3 := -J + h • K;
    -Spec.dot3 (q ⟨m - 1, by omega⟩) J ≤
      Real.sqrt (Spec.normSq3 (q ⟨0, by omega⟩)) * Real.sqrt (Spec.normSq3 X) *
        (Real.cos (r3Angle (q ⟨0, by omega⟩) X / m)) ^ m :=
  lemma_W_wall_bound hm q J K h hne hstep horth

/-- Frozen-spec anchor for `h6_weak_tie_hazard`. -/
theorem h6_weak_tie_hazard_frozen :
    ∃ a b : Spec.V3, a ≠ 0 ∧ a ≠ b ∧
      Spec.normSq3 a ≤ Spec.dot3 a b ∧
      Spec.dot3 a b / Spec.normSq3 a = 1 ∧
      ¬ (Spec.dot3 a b / Spec.normSq3 a < 1) ∧
      Spec.normSq3 a < Spec.normSq3 b :=
  h6_weak_tie_hazard

/-- Frozen-spec anchor for `regTet_all_facets_stable_and_all_vertices_unstable`. -/
theorem regTet_all_facets_stable_and_all_vertices_unstable_frozen :
    let K := toSpecPolytope regTet
    Spec.numFacets3 K = 4 ∧
    Spec.centroid3 K.toSet = 0 ∧
    (∀ k : Fin 4, Spec.IsFacet3 K.toSet (regTetHPoly.facet k) ∧
      Spec.StableFacet3 K.toSet (regTetHPoly.facet k)) ∧
    (∀ k : Fin 4, UnstableVertex regTet (regTetV k)) ∧
    ¬ Spec.Mono3 K ∧ ¬ MonoUnstable regTet :=
  regTet_all_facets_stable_and_all_vertices_unstable

end LeanGeom
