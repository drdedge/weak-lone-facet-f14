import LeanGeom.SimplexIntegral
import Mathlib.Analysis.Convex.Hull
import Mathlib.Analysis.Convex.Combination

/-!
# Transferable vertex-equilibrium, weak-tie hazard, and regular-tetrahedron control

Extends `LeanGeom.Polytope` with zero third-party data:

1. `UnstableVertex` and `MonoUnstable` defined intrinsically on the exact same `LeanGeom.Polytope`
   type.
2. `unstableVertex_iff_finset`: finite vertex-equilibrium certificate test on
   `convexHull ℝ (Set.range V)`.
3. `blocker_strict_lt_one_iff` and `h6_weak_tie_hazard`: explicit rational boundary-tie pair
   `(a, b)` with `a ≠ b`, `|a|² ≤ a · b`, and exact ratio `a · b / |a|² = 1`, demonstrating why a
   `ratio ≤ 1` pruner falsely rejects a valid weak blocker while `ratio < 1` is sound.
4. `regTet_all_facets_stable_and_all_vertices_unstable`: concrete regular tetrahedron
   `{(1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1)}` as a `LeanGeom.Polytope` with exact centroid `0`
   via `SimplexIntegral`, proving all 4 facets are `StableFacet` and all 4 vertices are
   `UnstableVertex`.
-/

namespace LeanGeom

open MeasureTheory Set

/-! ## Vertex instability and mono-unstable polytopes -/

/-- A vertex `v` of `K` is strictly unstable (strict local maximum of distance to the centroid
over `K`) when `(x - v) · (v - centroid K) < 0` for all `x ∈ K \ {v}`. -/
def UnstableVertex (K : Polytope) (v : R3) : Prop :=
  v ∈ K.toSet ∧ ∀ x ∈ K.toSet, x ≠ v → r3Dot (x - v) (v - centroid K.toSet) < 0

/-- A homogeneous convex polytope is mono-unstable when it has a unique unstable vertex. -/
def MonoUnstable (K : Polytope) : Prop :=
  ∃! v : R3, UnstableVertex K v

/-- Finite rational certificate criterion: for `K = conv(range V)`, `V k` is an unstable vertex
if and only if every distinct vertex `V j` satisfies `(V j - V k) · (V k - centroid K) < 0`. -/
theorem unstableVertex_iff_finset {m : Nat} (K : Polytope) (V : Fin m → R3)
    (hK : K.toSet = convexHull ℝ (Set.range V)) (k : Fin m) :
    UnstableVertex K (V k) ↔
      ∀ j : Fin m, V j ≠ V k → r3Dot (V j - V k) (V k - centroid K.toSet) < 0 := by
  set g := centroid K.toSet
  constructor
  · intro ⟨_, hunst⟩ j hne
    have hmem : V j ∈ K.toSet := by
      rw [hK]; exact subset_convexHull ℝ (Set.range V) (Set.mem_range_self j)
    exact hunst (V j) hmem hne
  · intro hfin
    have hVk : V k ∈ K.toSet := by
      rw [hK]; exact subset_convexHull ℝ (Set.range V) (Set.mem_range_self k)
    refine ⟨hVk, fun x hx hne => ?_⟩
    rw [hK, convexHull_range_eq_exists_affineCombination] at hx
    obtain ⟨s, w, hw0, hwsum, rfl⟩ := hx
    have hdot_sum : ∀ t : Finset (Fin m),
        r3Dot (∑ i ∈ t, w i • V i - (∑ i ∈ t, w i) • V k) (V k - g) =
          ∑ i ∈ t, w i * r3Dot (V i - V k) (V k - g) := by
      intro t
      induction t using Finset.induction_on with
      | empty => simp [r3Dot_zero_left]
      | @insert a t ha ih =>
        rw [Finset.sum_insert ha, Finset.sum_insert ha, Finset.sum_insert ha, add_smul]
        have hrew : w a • V a + ∑ i ∈ t, w i • V i - (w a • V k + (∑ i ∈ t, w i) • V k) =
            w a • (V a - V k) + (∑ i ∈ t, w i • V i - (∑ i ∈ t, w i) • V k) := by
          ext c; simp; ring
        rw [hrew, r3Dot_add_left, r3Dot_smul_left, ih]
    have hlin : r3Dot (s.affineCombination ℝ V w - V k) (V k - g) =
        ∑ i ∈ s, w i * r3Dot (V i - V k) (V k - g) := by
      have heq : s.affineCombination ℝ V w = ∑ i ∈ s, w i • V i := by
        rw [Finset.affineCombination_eq_weightedVSubOfPoint_vadd_of_sum_eq_one _ _ _ hwsum 0]
        simp [Finset.weightedVSubOfPoint_apply]
      rw [heq]
      have h := hdot_sum s
      rwa [hwsum, one_smul] at h
    rw [hlin]
    have hnonpos : ∀ i ∈ s, w i * r3Dot (V i - V k) (V k - g) ≤ 0 := by
      intro i hi
      by_cases heq : V i = V k
      · simp [heq, r3Dot_zero_left]
      · exact mul_nonpos_of_nonneg_of_nonpos (hw0 i hi) (hfin i heq).le
    have hex_neg : ∃ j ∈ s, w j * r3Dot (V j - V k) (V k - g) < 0 := by
      by_contra hall
      push Not at hall
      have hsame : ∀ i ∈ s, w i • V i = w i • V k := by
        intro i hi
        by_cases heq : V i = V k
        · rw [heq]
        · have hwi0 : w i = 0 := by
            by_contra hwne
            have hwpos : 0 < w i := lt_of_le_of_ne (hw0 i hi) (Ne.symm hwne)
            have := mul_neg_of_pos_of_neg hwpos (hfin i heq)
            linarith [hall i hi]
          simp [hwi0]
      have heq : s.affineCombination ℝ V w = V k := by
        rw [Finset.affineCombination_eq_weightedVSubOfPoint_vadd_of_sum_eq_one _ _ _ hwsum 0]
        simp only [Finset.weightedVSubOfPoint_apply, vsub_eq_sub, sub_zero, vadd_eq_add, add_zero]
        calc ∑ i ∈ s, w i • V i
            = ∑ i ∈ s, w i • V k := Finset.sum_congr rfl fun i hi => hsame i hi
          _ = (∑ i ∈ s, w i) • V k := (Finset.sum_smul).symm
          _ = V k := by rw [hwsum, one_smul]
      exact hne heq
    obtain ⟨j, hj, hnegj⟩ := hex_neg
    have hsplit : ∑ i ∈ s, w i * r3Dot (V i - V k) (V k - g) =
        w j * r3Dot (V j - V k) (V k - g) +
          ∑ i ∈ s.erase j, w i * r3Dot (V i - V k) (V k - g) :=
      (Finset.add_sum_erase s _ hj).symm
    have hrest : ∑ i ∈ s.erase j, w i * r3Dot (V i - V k) (V k - g) ≤ 0 :=
      Finset.sum_nonpos fun i hi => hnonpos i (Finset.mem_of_mem_erase hi)
    linarith

/-! ## Boundary-tie hazard for weak-blocker ratio pruning -/

/-- Strict projection-ratio test is sound: `a · b / |a|² < 1 ↔ a · b < |a|²`. -/
theorem blocker_strict_lt_one_iff {a b : R3} (ha : a ≠ 0) :
    r3Dot a b / r3Norm2 a < 1 ↔ r3Dot a b < r3Norm2 a :=
  div_lt_one (r3Norm2_pos ha)

/-- Explicit rational boundary-tie pair `(a, b) = ((1, 0, 0), (1, 1, 0))` showing that a
`proj_blocker_ratio ≤ 1` pruner rejects a genuine weak blocker (`|a|² ≤ a · b`, `|a|² < |b|²`,
exact tie `a · b / |a|² = 1`), whereas `ratio < 1` is sound. -/
theorem h6_weak_tie_hazard :
    ∃ a b : R3, a ≠ 0 ∧ a ≠ b ∧
      r3Norm2 a ≤ r3Dot a b ∧
      r3Dot a b / r3Norm2 a = 1 ∧
      ¬ (r3Dot a b / r3Norm2 a < 1) ∧
      r3Norm2 a < r3Norm2 b := by
  refine ⟨vec3 1 0 0, vec3 1 1 0, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro h; have := congrFun h 0; norm_num [vec3] at this
  · intro h; have := congrFun h 1; norm_num [vec3] at this
  · norm_num [r3Norm2, r3Dot, vec3]
  · norm_num [r3Norm2, r3Dot, vec3]
  · norm_num [r3Norm2, r3Dot, vec3]
  · norm_num [r3Norm2, vec3]

/-! ## Regular-tetrahedron multi-equilibrium control -/

/-- The four vertices of the centred regular tetrahedron. -/
def regTetV : Fin 4 → R3
  | 0 => vec3 1 1 1
  | 1 => vec3 1 (-1) (-1)
  | 2 => vec3 (-1) 1 (-1)
  | 3 => vec3 (-1) (-1) 1

/-- Outward H-representation `{x | ∀ k : Fin 4, (-regTetV k) · x ≤ 1}` of the regular
tetrahedron. -/
def regTetHPoly : HPoly where
  m := 4
  N k := -regTetV k
  h _ := 1

/-- The four positively oriented origin-based facet tetrahedra partitioning `regTetHPoly`. -/
def regTetCone : Fin 4 → Set R3
  | 0 => tet (regTetV 1) (regTetV 3) (regTetV 2)
  | 1 => tet (regTetV 0) (regTetV 2) (regTetV 3)
  | 2 => tet (regTetV 0) (regTetV 3) (regTetV 1)
  | 3 => tet (regTetV 0) (regTetV 1) (regTetV 2)

private theorem regTet_det_pos (k : Fin 4) :
    match k with
    | 0 => 0 < r3Det (regTetV 1) (regTetV 3) (regTetV 2)
    | 1 => 0 < r3Det (regTetV 0) (regTetV 2) (regTetV 3)
    | 2 => 0 < r3Det (regTetV 0) (regTetV 3) (regTetV 1)
    | 3 => 0 < r3Det (regTetV 0) (regTetV 1) (regTetV 2) := by
  fin_cases k <;> norm_num [r3Det, r3Dot, r3Cross, regTetV, vec3]

private theorem regTet_dot_self (k : Fin 4) : r3Dot (-regTetV k) (regTetV k) = -3 := by
  fin_cases k <;> norm_num [regTetV, r3Dot, vec3]

private theorem regTet_dot_ne {j k : Fin 4} (hjk : j ≠ k) :
    r3Dot (-regTetV j) (regTetV k) = 1 := by
  fin_cases j <;> fin_cases k <;> first | exact absurd rfl hjk | norm_num [regTetV, r3Dot, vec3]

private theorem regTet_N_ne_zero (k : Fin 4) : regTetHPoly.N k ≠ 0 := by
  intro h
  have := regTet_dot_self k
  change r3Dot (regTetHPoly.N k) (regTetV k) = -3 at this
  rw [h, r3Dot_zero_left] at this
  norm_num at this

private theorem regTet_N_dot_le (j k : Fin 4) : r3Dot (-regTetV j) (regTetV k) ≤ 1 := by
  by_cases h : j = k
  · subst h; linarith [regTet_dot_self j]
  · exact (regTet_dot_ne h).le

private theorem regTet_tet_subset (a b d : Fin 4) :
    tet (regTetV a) (regTetV b) (regTetV d) ⊆ regTetHPoly.toSet := by
  rintro x ⟨c, ⟨hc0, hc1, hc2, hcs⟩, rfl⟩ j
  have hlin : r3Dot (-regTetV j) (tetMap (regTetV a) (regTetV b) (regTetV d) c) =
      c 0 * r3Dot (-regTetV j) (regTetV a) + c 1 * r3Dot (-regTetV j) (regTetV b) +
        c 2 * r3Dot (-regTetV j) (regTetV d) := by
    simp only [tetMap, LinearMap.coe_mk, AddHom.coe_mk, r3Dot_add_right, r3Dot_smul_right]
  change r3Dot (-regTetV j) (tetMap (regTetV a) (regTetV b) (regTetV d) c) ≤ 1
  rw [hlin]
  nlinarith [regTet_N_dot_le j a, regTet_N_dot_le j b, regTet_N_dot_le j d]

private theorem regTet_cone_subset (k : Fin 4) : regTetCone k ⊆ regTetHPoly.toSet := by
  fin_cases k <;> exact regTet_tet_subset _ _ _

private theorem regTet_dot_sum_zero (x : R3) :
    r3Dot (-regTetV 0) x + r3Dot (-regTetV 1) x +
      r3Dot (-regTetV 2) x + r3Dot (-regTetV 3) x = 0 := by
  simp [regTetV, r3Dot, vec3]; ring

private theorem regTet_toSet_eq_union :
    regTetHPoly.toSet = ⋃ k ∈ (Finset.univ : Finset (Fin 4)), regTetCone k := by
  apply Subset.antisymm
  · intro x hx
    obtain ⟨k, _, hmax⟩ := Finset.exists_max_image (Finset.univ : Finset (Fin 4))
      (fun i => r3Dot (-regTetV i) x) Finset.univ_nonempty
    have htop : r3Dot (-regTetV k) x ≤ 1 := hx k
    have hs := regTet_dot_sum_zero x
    refine mem_iUnion₂.mpr ⟨k, Finset.mem_univ k, ?_⟩
    fin_cases k
    · have h1 : r3Dot (-regTetV 1) x ≤ r3Dot (-regTetV 0) x := hmax 1 (Finset.mem_univ 1)
      have h2 : r3Dot (-regTetV 2) x ≤ r3Dot (-regTetV 0) x := hmax 2 (Finset.mem_univ 2)
      have h3 : r3Dot (-regTetV 3) x ≤ r3Dot (-regTetV 0) x := hmax 3 (Finset.mem_univ 3)
      have ht : r3Dot (-regTetV 0) x ≤ 1 := htop
      refine ⟨vec3 ((r3Dot (-regTetV 0) x - r3Dot (-regTetV 1) x) / 4)
        ((r3Dot (-regTetV 0) x - r3Dot (-regTetV 3) x) / 4)
        ((r3Dot (-regTetV 0) x - r3Dot (-regTetV 2) x) / 4),
        ⟨by simp; linarith, by simp; linarith, by simp; linarith,
          by simp only [vec3_0, vec3_1, vec3_2]; linarith⟩, ?_⟩
      ext i; fin_cases i <;> simp [tetMap, regTetV, r3Dot, vec3] <;> ring
    · have h0 : r3Dot (-regTetV 0) x ≤ r3Dot (-regTetV 1) x := hmax 0 (Finset.mem_univ 0)
      have h2 : r3Dot (-regTetV 2) x ≤ r3Dot (-regTetV 1) x := hmax 2 (Finset.mem_univ 2)
      have h3 : r3Dot (-regTetV 3) x ≤ r3Dot (-regTetV 1) x := hmax 3 (Finset.mem_univ 3)
      have ht : r3Dot (-regTetV 1) x ≤ 1 := htop
      refine ⟨vec3 ((r3Dot (-regTetV 1) x - r3Dot (-regTetV 0) x) / 4)
        ((r3Dot (-regTetV 1) x - r3Dot (-regTetV 2) x) / 4)
        ((r3Dot (-regTetV 1) x - r3Dot (-regTetV 3) x) / 4),
        ⟨by simp; linarith, by simp; linarith, by simp; linarith,
          by simp only [vec3_0, vec3_1, vec3_2]; linarith⟩, ?_⟩
      ext i; fin_cases i <;> simp [tetMap, regTetV, r3Dot, vec3] <;> ring
    · have h0 : r3Dot (-regTetV 0) x ≤ r3Dot (-regTetV 2) x := hmax 0 (Finset.mem_univ 0)
      have h1 : r3Dot (-regTetV 1) x ≤ r3Dot (-regTetV 2) x := hmax 1 (Finset.mem_univ 1)
      have h3 : r3Dot (-regTetV 3) x ≤ r3Dot (-regTetV 2) x := hmax 3 (Finset.mem_univ 3)
      have ht : r3Dot (-regTetV 2) x ≤ 1 := htop
      refine ⟨vec3 ((r3Dot (-regTetV 2) x - r3Dot (-regTetV 0) x) / 4)
        ((r3Dot (-regTetV 2) x - r3Dot (-regTetV 3) x) / 4)
        ((r3Dot (-regTetV 2) x - r3Dot (-regTetV 1) x) / 4),
        ⟨by simp; linarith, by simp; linarith, by simp; linarith,
          by simp only [vec3_0, vec3_1, vec3_2]; linarith⟩, ?_⟩
      ext i; fin_cases i <;> simp [tetMap, regTetV, r3Dot, vec3] <;> ring
    · have h0 : r3Dot (-regTetV 0) x ≤ r3Dot (-regTetV 3) x := hmax 0 (Finset.mem_univ 0)
      have h1 : r3Dot (-regTetV 1) x ≤ r3Dot (-regTetV 3) x := hmax 1 (Finset.mem_univ 1)
      have h2 : r3Dot (-regTetV 2) x ≤ r3Dot (-regTetV 3) x := hmax 2 (Finset.mem_univ 2)
      have ht : r3Dot (-regTetV 3) x ≤ 1 := htop
      refine ⟨vec3 ((r3Dot (-regTetV 3) x - r3Dot (-regTetV 0) x) / 4)
        ((r3Dot (-regTetV 3) x - r3Dot (-regTetV 1) x) / 4)
        ((r3Dot (-regTetV 3) x - r3Dot (-regTetV 2) x) / 4),
        ⟨by simp; linarith, by simp; linarith, by simp; linarith,
          by simp only [vec3_0, vec3_1, vec3_2]; linarith⟩, ?_⟩
      ext i; fin_cases i <;> simp [tetMap, regTetV, r3Dot, vec3] <;> ring
  · intro x hx
    obtain ⟨k, _, hxk⟩ := mem_iUnion₂.mp hx
    exact regTet_cone_subset k hxk

private theorem regTet_tet_dot_ge {i j a b d : Fin 4} {x : R3}
    (ha : a ≠ i) (hb : b ≠ i) (hd : d ≠ i)
    (hx : x ∈ tet (regTetV a) (regTetV b) (regTetV d)) :
    r3Dot (-regTetV j) x ≤ r3Dot (-regTetV i) x := by
  rcases hx with ⟨c, ⟨hc0, hc1, hc2, _⟩, rfl⟩
  have hvk : ∀ m : Fin 4, m ≠ i → 0 ≤ r3Dot (-regTetV i - -regTetV j) (regTetV m) := by
    intro m hmi
    rw [r3Dot_sub_left, regTet_dot_ne hmi.symm]
    linarith [regTet_N_dot_le j m]
  have hlin : r3Dot (-regTetV i - -regTetV j) (tetMap (regTetV a) (regTetV b) (regTetV d) c) =
      c 0 * r3Dot (-regTetV i - -regTetV j) (regTetV a) +
      c 1 * r3Dot (-regTetV i - -regTetV j) (regTetV b) +
      c 2 * r3Dot (-regTetV i - -regTetV j) (regTetV d) := by
    simp only [tetMap, LinearMap.coe_mk, AddHom.coe_mk, r3Dot_add_right, r3Dot_smul_right]
  have hnn : 0 ≤ r3Dot (-regTetV i - -regTetV j) (tetMap (regTetV a) (regTetV b) (regTetV d) c) := by
    rw [hlin]; nlinarith [hvk a ha, hvk b hb, hvk d hd]
  rw [r3Dot_sub_left] at hnn
  linarith

private theorem regTet_cone_dot_ge {i j : Fin 4} {x : R3} (hx : x ∈ regTetCone i) :
    r3Dot (-regTetV j) x ≤ r3Dot (-regTetV i) x := by
  fin_cases i
  · exact regTet_tet_dot_ge (by decide) (by decide) (by decide) hx
  · exact regTet_tet_dot_ge (by decide) (by decide) (by decide) hx
  · exact regTet_tet_dot_ge (by decide) (by decide) (by decide) hx
  · exact regTet_tet_dot_ge (by decide) (by decide) (by decide) hx

private theorem regTet_cones_ae_disjoint {i j : Fin 4} (hij : i ≠ j) :
    volume (regTetCone i ∩ regTetCone j) = 0 := by
  have hsub : regTetCone i ∩ regTetCone j ⊆
      {x : R3 | r3Dot (-regTetV i - -regTetV j) x = 0} := by
    intro x ⟨hxi, hxj⟩
    have h1 := regTet_cone_dot_ge (j := j) hxi
    have h2 := regTet_cone_dot_ge (j := i) hxj
    change r3Dot (-regTetV i - -regTetV j) x = 0
    rw [r3Dot_sub_left]; linarith
  have hne : -regTetV i - -regTetV j ≠ 0 := by
    intro h0
    have heq := sub_eq_zero.mp h0
    have h1 := regTet_dot_self i
    have h2 := regTet_dot_ne (j := j) (k := i) hij.symm
    rw [heq] at h1; linarith
  exact measure_mono_null hsub (hyperplane_volume_zero _ hne 0)

private theorem regTet_isCompact : IsCompact regTetHPoly.toSet := by
  rw [regTet_toSet_eq_union]
  refine (Finset.univ : Finset (Fin 4)).isCompact_biUnion fun k _ => ?_
  fin_cases k <;> exact isCompact_tet _ _ _

private theorem regTet_polyVol : polyVol regTetHPoly.toSet = 8 / 3 := by
  rw [regTet_toSet_eq_union, polyVol_biUnion_ae_disjoint _ _
    (fun k _ => by fin_cases k <;> exact measurableSet_tet _ _ _)
    (fun k _ => by fin_cases k <;> exact (isCompact_tet _ _ _).measure_lt_top.ne)
    (fun i _ j _ hij => regTet_cones_ae_disjoint hij)]
  have hv : ∀ k : Fin 4, polyVol (regTetCone k) = 2 / 3 := by
    intro k
    fin_cases k
    · change polyVol (tet (regTetV 1) (regTetV 3) (regTetV 2)) = 2 / 3
      rw [polyVol_tet (regTet_det_pos 0)]; norm_num [r3Det, r3Dot, r3Cross, regTetV, vec3]
    · change polyVol (tet (regTetV 0) (regTetV 2) (regTetV 3)) = 2 / 3
      rw [polyVol_tet (regTet_det_pos 1)]; norm_num [r3Det, r3Dot, r3Cross, regTetV, vec3]
    · change polyVol (tet (regTetV 0) (regTetV 3) (regTetV 1)) = 2 / 3
      rw [polyVol_tet (regTet_det_pos 2)]; norm_num [r3Det, r3Dot, r3Cross, regTetV, vec3]
    · change polyVol (tet (regTetV 0) (regTetV 1) (regTetV 2)) = 2 / 3
      rw [polyVol_tet (regTet_det_pos 3)]; norm_num [r3Det, r3Dot, r3Cross, regTetV, vec3]
  simp [hv]; norm_num

private theorem regTet_integral_eq_zero : ∫ x in regTetHPoly.toSet, x = 0 := by
  rw [regTet_toSet_eq_union, setIntegral_biUnion_ae_disjoint _ _ _
    (fun k _ => by fin_cases k <;> exact measurableSet_tet _ _ _)
    (fun k _ => by
      fin_cases k <;> exact continuous_id.continuousOn.integrableOn_compact (isCompact_tet _ _ _))
    (fun i _ j _ hij => regTet_cones_ae_disjoint hij)]
  rw [Fin.sum_univ_four]
  have h0 : ∫ x in regTetCone 0, x = (4 / 24 : ℝ) • (regTetV 1 + regTetV 3 + regTetV 2) := by
    change ∫ x in tet (regTetV 1) (regTetV 3) (regTetV 2), x = _
    rw [setIntegral_tet (regTet_det_pos 0)]
    have : r3Det (regTetV 1) (regTetV 3) (regTetV 2) = 4 := by
      norm_num [r3Det, r3Dot, r3Cross, regTetV, vec3]
    rw [this]
  have h1 : ∫ x in regTetCone 1, x = (4 / 24 : ℝ) • (regTetV 0 + regTetV 2 + regTetV 3) := by
    change ∫ x in tet (regTetV 0) (regTetV 2) (regTetV 3), x = _
    rw [setIntegral_tet (regTet_det_pos 1)]
    have : r3Det (regTetV 0) (regTetV 2) (regTetV 3) = 4 := by
      norm_num [r3Det, r3Dot, r3Cross, regTetV, vec3]
    rw [this]
  have h2 : ∫ x in regTetCone 2, x = (4 / 24 : ℝ) • (regTetV 0 + regTetV 3 + regTetV 1) := by
    change ∫ x in tet (regTetV 0) (regTetV 3) (regTetV 1), x = _
    rw [setIntegral_tet (regTet_det_pos 2)]
    have : r3Det (regTetV 0) (regTetV 3) (regTetV 1) = 4 := by
      norm_num [r3Det, r3Dot, r3Cross, regTetV, vec3]
    rw [this]
  have h3 : ∫ x in regTetCone 3, x = (4 / 24 : ℝ) • (regTetV 0 + regTetV 1 + regTetV 2) := by
    change ∫ x in tet (regTetV 0) (regTetV 1) (regTetV 2), x = _
    rw [setIntegral_tet (regTet_det_pos 3)]
    have : r3Det (regTetV 0) (regTetV 1) (regTetV 2) = 4 := by
      norm_num [r3Det, r3Dot, r3Cross, regTetV, vec3]
    rw [this]
  rw [h0, h1, h2, h3]
  ext i; fin_cases i <;> norm_num [regTetV, vec3]

/-- The centred regular tetrahedron as a concrete `LeanGeom.Polytope`. -/
def regTet : Polytope where
  toSet := regTetHPoly.toSet
  isPolytope := ⟨regTetHPoly, rfl⟩
  bounded := regTet_isCompact.isBounded
  vol_pos := by rw [regTet_polyVol]; norm_num

theorem regTet_centroid_eq_zero : centroid regTet.toSet = 0 := by
  unfold centroid
  change (polyVol regTetHPoly.toSet)⁻¹ • ∫ x in regTetHPoly.toSet, x = 0
  rw [regTet_integral_eq_zero, smul_zero]

private theorem regTet_irredundant : regTetHPoly.Irredundant := by
  refine ⟨regTet_N_ne_zero, fun (k : Fin 4) => ⟨(-(1 / 3 : ℝ)) • regTetV k, ?_, ?_⟩⟩
  · change r3Dot (-regTetV k) ((-(1 / 3 : ℝ)) • regTetV k) = 1
    rw [r3Dot_smul_right, regTet_dot_self k]; norm_num
  · intro (j : Fin 4) hjk
    change r3Dot (-regTetV j) ((-(1 / 3 : ℝ)) • regTetV k) < 1
    rw [r3Dot_smul_right, regTet_dot_ne hjk]; norm_num

private theorem regTet_toSet_eq_convexHull :
    regTet.toSet = convexHull ℝ (Set.range regTetV) := by
  apply Subset.antisymm
  · change regTetHPoly.toSet ⊆ convexHull ℝ (Set.range regTetV)
    rw [regTet_toSet_eq_union]
    intro x hx
    obtain ⟨k, _, hxk⟩ := mem_iUnion₂.mp hx
    have h0_mem : (0 : R3) ∈ convexHull ℝ (Set.range regTetV) := by
      rw [convexHull_range_eq_exists_affineCombination]
      refine ⟨Finset.univ, fun _ => (1 / 4 : ℝ), fun _ _ => by norm_num, by simp, ?_⟩
      rw [Finset.affineCombination_eq_weightedVSubOfPoint_vadd_of_sum_eq_one _ _ _ (by simp) 0]
      ext i
      fin_cases i <;>
        simp [Finset.weightedVSubOfPoint_apply, Fin.sum_univ_four, regTetV, vec3]
    have htet_sub : ∀ a b d : Fin 4,
        tet (regTetV a) (regTetV b) (regTetV d) ⊆ convexHull ℝ (Set.range regTetV) := by
      rintro a b d _ ⟨c, ⟨hc0, hc1, hc2, hcs⟩, rfl⟩
      have hm : ∀ i : Fin 4, regTetV i ∈ convexHull ℝ (Set.range regTetV) :=
        fun i => subset_convexHull ℝ _ (Set.mem_range_self i)
      have hmem := (convex_convexHull ℝ (Set.range regTetV)).sum_mem
        (t := (Finset.univ : Finset (Fin 4)))
        (w := ![1 - c 0 - c 1 - c 2, c 0, c 1, c 2])
        (z := ![0, regTetV a, regTetV b, regTetV d])
        (fun i _ => by fin_cases i <;> simp <;> linarith)
        (by simp [Fin.sum_univ_four]; ring)
        (fun i _ => by fin_cases i <;> simp [h0_mem, hm])
      have heq : ∑ i : Fin 4,
          (![1 - c 0 - c 1 - c 2, c 0, c 1, c 2] : Fin 4 → ℝ) i •
          (![0, regTetV a, regTetV b, regTetV d] : Fin 4 → R3) i =
          tetMap (regTetV a) (regTetV b) (regTetV d) c := by
        simp [Fin.sum_univ_four, tetMap, add_assoc]
      rwa [heq] at hmem
    fin_cases k
    · exact htet_sub 1 3 2 hxk
    · exact htet_sub 0 2 3 hxk
    · exact htet_sub 0 3 1 hxk
    · exact htet_sub 0 1 2 hxk
  · refine convexHull_min ?_ ?_
    · rintro _ ⟨k, rfl⟩ j
      exact regTet_N_dot_le j k
    · intro x hx y hy a b ha hb hab j
      change r3Dot (regTetHPoly.N j) (a • x + b • y) ≤ 1
      have hxj : r3Dot (regTetHPoly.N j) x ≤ 1 := hx j
      have hyj : r3Dot (regTetHPoly.N j) y ≤ 1 := hy j
      rw [r3Dot_add_right, r3Dot_smul_right, r3Dot_smul_right]
      nlinarith

/-- **Regular-tetrahedron multi-equilibrium control:** on the exact same `LeanGeom.Polytope`
type, the centred regular tetrahedron has 4 facets, centroid `0`, ALL 4 facets `StableFacet`,
and ALL 4 vertices `UnstableVertex` (hence neither `Mono` nor `MonoUnstable`). -/
theorem regTet_all_facets_stable_and_all_vertices_unstable :
    regTet.numFacets = 4 ∧
    centroid regTet.toSet = 0 ∧
    (∀ k : Fin 4, IsFacet regTet.toSet (regTetHPoly.facet k) ∧
      StableFacet regTet.toSet (regTetHPoly.facet k)) ∧
    (∀ k : Fin 4, UnstableVertex regTet (regTetV k)) ∧
    ¬ regTet.Mono ∧ ¬ MonoUnstable regTet := by
  have hg : ∀ i : Fin regTetHPoly.m, r3Dot (regTetHPoly.N i) (0 : R3) < regTetHPoly.h i := by
    intro i; simp [regTetHPoly, r3Dot_zero_right]
  have hcent := regTet_centroid_eq_zero
  have hnf : regTet.numFacets = 4 := regTet.numFacets_eq regTetHPoly rfl regTet_irredundant hg
  have hfac : ∀ k : Fin 4, IsFacet regTet.toSet (regTetHPoly.facet k) ∧
      StableFacet regTet.toSet (regTetHPoly.facet k) := by
    intro k
    refine ⟨regTetHPoly.facet_isFacet regTet_irredundant k, ?_⟩
    change StableFacet regTetHPoly.toSet (regTetHPoly.facet k)
    rw [regTetHPoly.stableFacet_iff_polar regTet_irredundant hg hcent k]
    intro (j : Fin 4) hjk
    have hpol : ∀ i : Fin 4, regTetHPoly.polarRow 0 i = -regTetV i := by
      intro i; simp [HPoly.polarRow, regTetHPoly, r3Dot_zero_right]
    rw [hpol j, hpol k]
    fin_cases j <;> fin_cases k <;>
      first | exact absurd rfl hjk | norm_num [regTetV, r3Dot, r3Norm2, vec3]
  have hvtx : ∀ k : Fin 4, UnstableVertex regTet (regTetV k) := by
    intro k
    rw [unstableVertex_iff_finset regTet regTetV regTet_toSet_eq_convexHull k]
    intro j hne
    have hjk : j ≠ k := fun h => hne (congrArg regTetV h)
    rw [hcent, sub_zero]
    fin_cases j <;> fin_cases k <;>
      first | exact absurd rfl hjk | norm_num [regTetV, r3Dot, vec3]
  have hnot_mono : ¬ regTet.Mono := by
    rintro ⟨_, _, _, huniq⟩
    have h01 : regTetHPoly.facet (0 : Fin 4) = regTetHPoly.facet (1 : Fin 4) :=
      (huniq _ (hfac 0)).trans (huniq _ (hfac 1)).symm
    have h : (0 : Fin 4) = (1 : Fin 4) := regTetHPoly.facet_injective regTet_irredundant h01
    exact absurd h (by decide)
  have hnot_mu : ¬ MonoUnstable regTet := by
    rintro ⟨_, _, huniq⟩
    have h01 : regTetV 0 = regTetV 1 := (huniq _ (hvtx 0)).trans (huniq _ (hvtx 1)).symm
    have := congrFun h01 1
    norm_num [regTetV, vec3] at this
  exact ⟨hnf, hcent, hfac, hvtx, hnot_mono, hnot_mu⟩

end LeanGeom
