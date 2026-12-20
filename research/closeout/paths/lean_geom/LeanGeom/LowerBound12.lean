import LeanGeom.TopConcrete
import LeanGeom.Sec6Algebra

/-!
# Lower-bound (`F ≤ 12`) bridges: weak-blocker padding, polar contraction, and `hLow` reduction

This module formalizes the standalone bridges supporting the `F ≤ 12` lower-bound reduction:

1. **Weak-blocker padding (`L12d`, avoiding strict-only truncation `Lemma 10.2`):**
   `ValidWeakTree` matches the weak-blocker tree emitted by `br_of_mono`; `padRows12` / `padParent12`
   and `pad_weak_blocker_tree` pad any valid tree on `m + 1 ≤ 12` labels to `12` labels by
   appending copies of `F14.smul (1 / 2) (b 0)` with parent `0`, preserving `ValidWeakTree 11`,
   `F14.LinksGeOne`, and all original entries `i ≤ m`. `exists_valid_tree12_of_mono_le_12` applies
   this to any concrete monostable polytope with `K.numFacets ≤ 12`.
2. **Polar contraction duality (`L12b` core):**
   For `polarSet b := {x | ∀ i, F14.dot (b i) x ≤ 1}`, `polar_contraction_iff` characterizes
   `-P/3 ⊆ P` as `∀ x ∈ polarSet b, ∀ i, -3 ≤ F14.dot (b i) x`, and `polar_contraction_dual_support`
   derives both the two-sided strip `[-3, 1]` and the dual inner-product lower bound
   `-3 * F14.norm2 (b i) ≤ F14.dot (b j) (b i)`.
3. **12-label tree-exclusion bridge (`hLow` reduction) and auxiliary bounds:**
   `CentredPaddedTree12` captures padded weak-blocker trees of concrete monostable polytopes with
   at most `12` facets; `hLow_of_tree12_excluded`, `fmin_ge_13_of_tree12_excluded`, and
   `fmin_eq_14_of_tree12_and_x13` reduce `hLow` (and `F14.FMin ... 14`) to excluding
   `CentredPaddedTree12`. Also included are `section_ratio_eight_contradiction`,
   `section_ratio_eight_sub_contradiction`, and depth-`1, 2, 3, 4` wrappers of
   `chain_cap_cos_pow`.
-/

namespace LeanGeom

/-! ## Scalar-multiplication helpers for `F14.V3 ℝ` -/

theorem f14_dot_smul_left (c : ℝ) (v w : F14.V3 ℝ) :
    F14.dot (F14.smul c v) w = c * F14.dot v w := by
  simp [F14.dot, F14.smul]
  ring

theorem f14_dot_smul_right (c : ℝ) (v w : F14.V3 ℝ) :
    F14.dot v (F14.smul c w) = c * F14.dot v w := by
  simp [F14.dot, F14.smul]
  ring

theorem f14_norm2_smul (c : ℝ) (v : F14.V3 ℝ) :
    F14.norm2 (F14.smul c v) = c ^ 2 * F14.norm2 v := by
  simp [F14.norm2, F14.smul]
  ring

theorem f14_nonzero_smul {c : ℝ} (hc : c ≠ 0) {v : F14.V3 ℝ} (hv : F14.Nonzero v) :
    F14.Nonzero (F14.smul c v) := by
  rcases hv with hx | hy | hz
  · exact Or.inl (mul_ne_zero hc hx)
  · exact Or.inr (Or.inl (mul_ne_zero hc hy))
  · exact Or.inr (Or.inr (mul_ne_zero hc hz))

/-! ## 1. Weak-blocker padding lemma (`L12d`) -/

/-- Valid weak-blocker tree on `n + 1` labels, matching the output of `br_of_mono`:
root `0` fixes itself and strictly dominates all other rows; every non-root row `i` has a
distinct parent `p i` that weakly blocks `i` and has strictly larger squared norm. -/
def ValidWeakTree (n : ℕ) (b : Fin (n + 1) → F14.V3 ℝ) (p : Fin (n + 1) → Fin (n + 1)) : Prop :=
  p 0 = 0 ∧
  (∀ i, F14.Nonzero (b i)) ∧
  (∀ j, j ≠ 0 → F14.dot (b j) (b 0) < F14.norm2 (b 0)) ∧
  (∀ i, i ≠ 0 → p i ≠ i ∧ F14.norm2 (b i) ≤ F14.dot (b i) (b (p i)) ∧
    F14.norm2 (b i) < F14.norm2 (b (p i)))

/-- Every `ValidWeakTree` satisfies `F14.LinksGeOne`. -/
theorem linksGeOne_of_validWeakTree {n : ℕ} {b : Fin (n + 1) → F14.V3 ℝ}
    {p : Fin (n + 1) → Fin (n + 1)} (ht : ValidWeakTree n b p) :
    F14.LinksGeOne b p :=
  fun i => (ht.2.2.2 i.succ (Fin.succ_ne_zero i)).2.1

/-- Pad a row array on `m + 1` labels to `12` labels by appending `F14.smul (1 / 2) (b 0)` at
every index `i > m`. -/
noncomputable def padRows12 {m : ℕ} (b : Fin (m + 1) → F14.V3 ℝ) (i : Fin 12) : F14.V3 ℝ :=
  if h : i.val ≤ m then b ⟨i.val, by omega⟩ else F14.smul (1 / 2 : ℝ) (b 0)

/-- Pad a parent map on `m + 1 ≤ 12` labels to `12` labels by sending every index `i > m` to
the root `0`. -/
def padParent12 {m : ℕ} (hm : m ≤ 11) (p : Fin (m + 1) → Fin (m + 1)) (i : Fin 12) : Fin 12 :=
  if h : i.val ≤ m then ⟨(p ⟨i.val, by omega⟩).val, by omega⟩ else 0

/-- **Weak-blocker padding (`L12d`).** Any `ValidWeakTree m b p` with `m ≤ 11` pads to
`ValidWeakTree 11 (padRows12 b) (padParent12 hm p)` (and satisfies `F14.LinksGeOne`), preserving
all original rows and parents for `i ≤ m` and assigning `F14.smul (1 / 2) (b 0)` with parent `0`
for `i > m`. -/
theorem pad_weak_blocker_tree {m : ℕ} (hm : m ≤ 11)
    {b : Fin (m + 1) → F14.V3 ℝ} {p : Fin (m + 1) → Fin (m + 1)}
    (ht : ValidWeakTree m b p) :
    ValidWeakTree 11 (padRows12 b) (padParent12 hm p) ∧
    F14.LinksGeOne (padRows12 b) (padParent12 hm p) ∧
    (∀ i : Fin (m + 1), padRows12 b ⟨i.val, by omega⟩ = b i) ∧
    (∀ i : Fin (m + 1), padParent12 hm p ⟨i.val, by omega⟩ = ⟨(p i).val, by omega⟩) ∧
    (∀ i : Fin 12, m < i.val →
      padRows12 b i = F14.smul (1 / 2 : ℝ) (b 0) ∧ padParent12 hm p i = 0) := by
  obtain ⟨hp0, hnz, hrt, hblk⟩ := ht
  have hnorm0_pos : 0 < F14.norm2 (b 0) := F14.norm2_pos (hnz 0)
  have hb0 : padRows12 b 0 = b 0 := by
    simp [padRows12]
  have hpres_b : ∀ i : Fin (m + 1), padRows12 b ⟨i.val, by omega⟩ = b i := fun i => by
    have hi : i.val ≤ m := Nat.le_of_lt_succ i.isLt
    simp [padRows12, hi]
  have hpres_p : ∀ i : Fin (m + 1),
      padParent12 hm p ⟨i.val, by omega⟩ = ⟨(p i).val, by omega⟩ := fun i => by
    have hi : i.val ≤ m := Nat.le_of_lt_succ i.isLt
    simp [padParent12, hi]
  have hpad_tail : ∀ i : Fin 12, m < i.val →
      padRows12 b i = F14.smul (1 / 2 : ℝ) (b 0) ∧ padParent12 hm p i = 0 := fun i hi => by
    have hnot : ¬ i.val ≤ m := by omega
    simp [padRows12, padParent12, hnot]
  have hvalid : ValidWeakTree 11 (padRows12 b) (padParent12 hm p) := by
    refine ⟨?_, ?_, ?_, ?_⟩
    · apply Fin.ext
      simp [padParent12, hp0]
    · intro i
      by_cases hi : i.val ≤ m
      · simpa [padRows12, hi] using hnz ⟨i.val, by omega⟩
      · simp only [padRows12, hi, dite_false]
        exact f14_nonzero_smul (by norm_num) (hnz 0)
    · intro j hj0
      rw [hb0]
      by_cases hj : j.val ≤ m
      · let j0 : Fin (m + 1) := ⟨j.val, by omega⟩
        have hj0' : j0 ≠ 0 := fun h => hj0 (Fin.ext (by simpa [j0] using congrArg Fin.val h))
        simpa [padRows12, hj, j0] using hrt j0 hj0'
      · simp only [padRows12, hj, dite_false]
        rw [f14_dot_smul_left, F14.dot_self]
        linarith
    · intro i hi0
      by_cases hi : i.val ≤ m
      · let i0 : Fin (m + 1) := ⟨i.val, by omega⟩
        have hi0' : i0 ≠ 0 := fun h => hi0 (Fin.ext (by simpa [i0] using congrArg Fin.val h))
        have hbi : padRows12 b i = b i0 := by simp [padRows12, hi, i0]
        have hpi : padParent12 hm p i = ⟨(p i0).val, by omega⟩ := by
          simp [padParent12, hi, i0]
        have hbpi : padRows12 b (padParent12 hm p i) = b (p i0) := by
          rw [hpi]
          exact hpres_b (p i0)
        obtain ⟨hne, hdot, hlt⟩ := hblk i0 hi0'
        refine ⟨?_, ?_, ?_⟩
        · intro heq
          apply hne
          apply Fin.ext
          have := congrArg Fin.val heq
          simpa [hpi, i0] using this
        · rw [hbi, hbpi]; exact hdot
        · rw [hbi, hbpi]; exact hlt
      · have ⟨hbi, hpi⟩ := hpad_tail i (by omega)
        rw [hbi, hpi, hb0]
        refine ⟨hi0.symm, ?_, ?_⟩
        · rw [f14_norm2_smul, f14_dot_smul_left, F14.dot_self]
          linarith
        · rw [f14_norm2_smul]
          linarith
  exact ⟨hvalid, linksGeOne_of_validWeakTree hvalid, hpres_b, hpres_p, hpad_tail⟩

/-- Every concrete monostable polytope has at least one genuine facet. -/
theorem one_le_numFacets_of_mono (K : Polytope) (hM : K.Mono) : 1 ≤ K.numFacets := by
  obtain ⟨P, hKP, hIr, _, _⟩ := K.exists_irredundant
  have hg : ∀ i, r3Dot (P.N i) (centroid K.toSet) < P.h i := by
    have hint := hM.1
    rw [hKP, P.mem_interior_iff hIr.1] at hint
    rw [hKP]
    exact hint
  have hnum : K.numFacets = P.m := K.numFacets_eq P hKP hIr hg
  obtain ⟨F, ⟨hF_is, _⟩, _⟩ := hM.2
  rw [hKP] at hF_is
  obtain ⟨i, _⟩ := P.exists_facet_eq hIr hg hF_is
  have hi : i.val < P.m := i.isLt
  omega

/-- Every concrete monostable polytope with `K.numFacets ≤ 12` yields a centred weak-blocker tree
on `m + 1 ≤ 12` labels and a padded `ValidWeakTree 11` preserving all original rows. -/
theorem exists_valid_tree12_of_mono_le_12 (K : Polytope) (hM : K.Mono) (hF : K.numFacets ≤ 12) :
    ∃ (m : ℕ) (_ : m ≤ 11) (b0 : Fin (m + 1) → F14.V3 ℝ) (p0 : Fin (m + 1) → Fin (m + 1))
      (b : Fin 12 → F14.V3 ℝ) (p : Fin 12 → Fin 12),
      IsCentredRows b0 ∧ ValidWeakTree m b0 p0 ∧ ValidWeakTree 11 b p ∧
      (∀ i : Fin (m + 1), b ⟨i.val, by omega⟩ = b0 i) := by
  have hpos : 1 ≤ K.numFacets := one_le_numFacets_of_mono K hM
  let m : ℕ := K.numFacets - 1
  have hm : m ≤ 11 := by omega
  have hFm : K.numFacets = m + 1 := by omega
  obtain ⟨b0, p0, hb0, hp0, hnz, hrt, hblk, _⟩ := br_of_mono K hM hFm
  have ht0 : ValidWeakTree m b0 p0 := ⟨hp0, hnz, hrt, hblk⟩
  have hpad := pad_weak_blocker_tree hm ht0
  exact ⟨m, hm, b0, p0, padRows12 b0, padParent12 hm p0, hb0, ht0, hpad.1, hpad.2.2.1⟩

/-! ## 2. Polar contraction duality (`L12b` core) -/

/-- The polar body `{x : F14.V3 ℝ | ∀ i, b i · x ≤ 1}` defined by row family `b`. -/
def polarSet {ι : Type*} (b : ι → F14.V3 ℝ) : Set (F14.V3 ℝ) :=
  {x | ∀ i, F14.dot (b i) x ≤ 1}

/-- Polar contraction `-P/3 ⊆ P` holds if and only if every row functional is bounded below by
`-3` on `polarSet b`. -/
theorem polar_contraction_iff {ι : Type*} (b : ι → F14.V3 ℝ) :
    (∀ x ∈ polarSet b, F14.smul (-(1 / 3 : ℝ)) x ∈ polarSet b) ↔
    (∀ x ∈ polarSet b, ∀ i, (-3 : ℝ) ≤ F14.dot (b i) x) := by
  constructor
  · intro h x hx i
    have hi := h x hx i
    rw [f14_dot_smul_right] at hi
    linarith
  · intro h x hx i
    rw [f14_dot_smul_right]
    have hi := h x hx i
    linarith

/-- Under polar contraction `-P/3 ⊆ P` and `F14.Nonzero (b i)`, every `x ∈ polarSet b` satisfies
`-3 ≤ b i · x ≤ 1`, and if the normalized row `x = (1 / |b i|²) • b i` lies in `polarSet b` then
`-3 * |b i|² ≤ b j · b i` for every `j`. -/
theorem polar_contraction_dual_support {ι : Type*} {b : ι → F14.V3 ℝ}
    (hcon : ∀ x ∈ polarSet b, F14.smul (-(1 / 3 : ℝ)) x ∈ polarSet b)
    {i : ι} (hi : F14.Nonzero (b i)) :
    (∀ x ∈ polarSet b, (-3 : ℝ) ≤ F14.dot (b i) x ∧ F14.dot (b i) x ≤ 1) ∧
    (∀ x ∈ polarSet b, x = F14.smul (1 / F14.norm2 (b i)) (b i) →
      ∀ j, (-3 : ℝ) * F14.norm2 (b i) ≤ F14.dot (b j) (b i)) := by
  have hlow := (polar_contraction_iff b).mp hcon
  refine ⟨fun x hx => ⟨hlow x hx i, hx i⟩, fun x hx hxeq j => ?_⟩
  have hpos : 0 < F14.norm2 (b i) := F14.norm2_pos hi
  have hj := hlow x hx j
  rw [hxeq, f14_dot_smul_right] at hj
  have hmul := mul_le_mul_of_nonneg_right hj hpos.le
  have hcancel :
      1 / F14.norm2 (b i) * F14.dot (b j) (b i) * F14.norm2 (b i) = F14.dot (b j) (b i) := by
    field_simp [hpos.ne']
  rwa [hcancel] at hmul

/-! ## 3. 12-label tree-exclusion bridge and combined `F_min = 14` theorem -/

/-- `(b, p)` arises by padding the centred weak-blocker tree of a concrete monostable polytope
with at most `12` facets via `padRows12` / `padParent12`. -/
def CentredPaddedTree12 (b : Fin 12 → F14.V3 ℝ) (p : Fin 12 → Fin 12) : Prop :=
  ∃ (m : ℕ) (hm : m ≤ 11) (b0 : Fin (m + 1) → F14.V3 ℝ) (p0 : Fin (m + 1) → Fin (m + 1)),
    IsCentredRows b0 ∧ ValidWeakTree m b0 p0 ∧
    b = padRows12 b0 ∧ p = padParent12 hm p0

/-- Every `CentredPaddedTree12` satisfies `ValidWeakTree 11` and `F14.LinksGeOne`. -/
theorem validWeakTree_of_centredPaddedTree12 {b : Fin 12 → F14.V3 ℝ} {p : Fin 12 → Fin 12}
    (h : CentredPaddedTree12 b p) : ValidWeakTree 11 b p ∧ F14.LinksGeOne b p := by
  obtain ⟨_, hm, _, _, _, ht0, rfl, rfl⟩ := h
  have hp := pad_weak_blocker_tree hm ht0
  exact ⟨hp.1, hp.2.1⟩

/-- **`hLow` reduction:** excluding all `CentredPaddedTree12` instances implies that every
concrete monostable polytope has at least `13` facets. -/
theorem hLow_of_tree12_excluded
    (hX12 : ∀ b p, CentredPaddedTree12 b p → False) :
    ∀ K : Polytope, K.Mono → 13 ≤ K.numFacets := by
  intro K hM
  by_contra hlt
  have hle : K.numFacets ≤ 12 := by omega
  obtain ⟨m, hm, b0, p0, _, _, hb0, ht0, _, _⟩ := exists_valid_tree12_of_mono_le_12 K hM hle
  exact hX12 (padRows12 b0) (padParent12 hm p0) ⟨m, hm, b0, p0, hb0, ht0, rfl, rfl⟩

/-- Excluding `CentredPaddedTree12` unconditionally brackets `F_min` between `13` and `14`
(combining `hLow_of_tree12_excluded` with `exists_monostable_14`). -/
theorem fmin_ge_13_of_tree12_excluded
    (hX12 : ∀ b p, CentredPaddedTree12 b p → False) :
    (∀ K : Polytope, K.Mono → 13 ≤ K.numFacets) ∧
    (∃ K : Polytope, K.Mono ∧ K.numFacets = 14) :=
  ⟨hLow_of_tree12_excluded hX12, exists_monostable_14⟩

/-- **`F_min = 14` from padded `F ≤ 12` exclusion and `X13`.** Discharges `hLow` in
`fmin_eq_14_of_x13_concrete` via `hLow_of_tree12_excluded`. -/
theorem fmin_eq_14_of_tree12_and_x13
    (Adm : (Fin 13 → F14.V3 ℝ) → (Fin 13 → Fin 13) → Prop)
    (hX12 : ∀ b p, CentredPaddedTree12 b p → False)
    (hCEN : ∀ b p, IsCentredRows b → p 0 = 0 →
      (∀ i, F14.Nonzero (b i)) →
      (∀ j, j ≠ 0 → F14.dot (b j) (b 0) < F14.norm2 (b 0)) →
      (∀ i, i ≠ 0 → p i ≠ i ∧ F14.norm2 (b i) ≤ F14.dot (b i) (b (p i)) ∧
        F14.norm2 (b i) < F14.norm2 (b (p i))) →
      Adm b p)
    (hX13 : ∀ b p, Adm b p → F14.LinksGeOne b p → ¬ F14.HasWitness b p) :
    F14.FMin Polytope.numFacets Polytope.Mono 14 :=
  fmin_eq_14_of_x13_concrete Adm (hLow_of_tree12_excluded hX12) hCEN hX13

/-! ## Section-ratio-8 contradiction and chain-depth cosine wrappers -/

/-- Section-ratio contradiction: `0 < M`, `N ≤ 8 * M`, and `8 * M < N` are inconsistent
(equivalently `N / M ≤ 8` and `8 < N / M`). -/
theorem section_ratio_eight_contradiction (M N : ℝ)
    (hM : 0 < M) (hle : N ≤ 8 * M) (hgt : 8 * M < N) : False := by
  have h1 : N / M ≤ 8 := (div_le_iff₀ hM).mpr hle
  have h2 : (8 : ℝ) < N / M := (lt_div_iff₀ hM).mpr hgt
  linarith

/-- Margin form of `section_ratio_eight_contradiction`: `0 < N - 8 * M` contradicts `N ≤ 8 * M`. -/
theorem section_ratio_eight_sub_contradiction (M N : ℝ)
    (hpos : 0 < N - 8 * M) (hle : N ≤ 8 * M) : False := by
  linarith

/-- Depth-`1, 2, 3, 4` wrapper around `chain_cap_cos_pow`. -/
theorem chain_depth_cos_bound (k : ℕ) (hk : k = 1 ∨ k = 2 ∨ k = 3 ∨ k = 4)
    (q : Fin (k + 1) → R3)
    (hne : ∀ i, q i ≠ 0)
    (hstep : ∀ i : Fin k, r3Norm2 (q i.succ) ≤ r3Dot (q i.succ) (q i.castSucc)) :
    let Θ := ∑ i : Fin k, r3Angle (q i.succ) (q i.castSucc)
    Real.sqrt (r3Norm2 (q (Fin.last k))) ≤
      Real.sqrt (r3Norm2 (q 0)) * (Real.cos (Θ / k)) ^ k :=
  chain_cap_cos_pow (by rcases hk with rfl | rfl | rfl | rfl <;> omega) q hne hstep

/-- Depth-`1` specialization of `chain_depth_cos_bound`. -/
theorem chain_depth_cos_bound_one (q : Fin 2 → R3) (hne : ∀ i, q i ≠ 0)
    (hstep : ∀ i : Fin 1, r3Norm2 (q i.succ) ≤ r3Dot (q i.succ) (q i.castSucc)) :
    Real.sqrt (r3Norm2 (q 1)) ≤
      Real.sqrt (r3Norm2 (q 0)) * Real.cos (r3Angle (q 1) (q 0)) := by
  simpa [Fin.sum_univ_one] using chain_depth_cos_bound 1 (Or.inl rfl) q hne hstep

/-- Depth-`2` specialization of `chain_depth_cos_bound`. -/
theorem chain_depth_cos_bound_two (q : Fin 3 → R3) (hne : ∀ i, q i ≠ 0)
    (hstep : ∀ i : Fin 2, r3Norm2 (q i.succ) ≤ r3Dot (q i.succ) (q i.castSucc)) :
    Real.sqrt (r3Norm2 (q 2)) ≤
      Real.sqrt (r3Norm2 (q 0)) *
        (Real.cos ((r3Angle (q 1) (q 0) + r3Angle (q 2) (q 1)) / 2)) ^ 2 := by
  simpa [Fin.sum_univ_two] using chain_depth_cos_bound 2 (Or.inr (Or.inl rfl)) q hne hstep

/-- Depth-`3` specialization of `chain_depth_cos_bound`. -/
theorem chain_depth_cos_bound_three (q : Fin 4 → R3) (hne : ∀ i, q i ≠ 0)
    (hstep : ∀ i : Fin 3, r3Norm2 (q i.succ) ≤ r3Dot (q i.succ) (q i.castSucc)) :
    Real.sqrt (r3Norm2 (q 3)) ≤
      Real.sqrt (r3Norm2 (q 0)) *
        (Real.cos ((r3Angle (q 1) (q 0) + r3Angle (q 2) (q 1) + r3Angle (q 3) (q 2)) / 3)) ^ 3 := by
  simpa [Fin.sum_univ_three] using
    chain_depth_cos_bound 3 (Or.inr (Or.inr (Or.inl rfl))) q hne hstep

/-- Depth-`4` specialization of `chain_depth_cos_bound`. -/
theorem chain_depth_cos_bound_four (q : Fin 5 → R3) (hne : ∀ i, q i ≠ 0)
    (hstep : ∀ i : Fin 4, r3Norm2 (q i.succ) ≤ r3Dot (q i.succ) (q i.castSucc)) :
    Real.sqrt (r3Norm2 (q 4)) ≤
      Real.sqrt (r3Norm2 (q 0)) *
        (Real.cos ((r3Angle (q 1) (q 0) + r3Angle (q 2) (q 1) +
          r3Angle (q 3) (q 2) + r3Angle (q 4) (q 3)) / 4)) ^ 4 := by
  simpa [Fin.sum_univ_four] using
    chain_depth_cos_bound 4 (Or.inr (Or.inr (Or.inr rfl))) q hne hstep

end LeanGeom
