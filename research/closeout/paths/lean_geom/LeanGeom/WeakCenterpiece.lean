import LeanGeom.TopConcrete
import LeanGeom.Sec6Algebra

/-!
# Weak-blocker centerpiece lemmas: `Adm13`, Lemma Z, Theorem 6.1', Lemma A, and chain cap

This module formalizes four standalone pieces of the weak-blocker route for `F_min = 14`:

1. **Concrete 13-node two-arm census predicate (`X3`):**
   `IsRootedTree13`, `IsLiveTwoArm13` (root `0` has exactly two distinct children whose subtrees
   partition the remaining 12 nodes with arm sizes `(4, 8)`, `(5, 7)`, or `(6, 6)`, corresponding to
   `T7077`, `T7509`, `T7719`), `Adm13`, `adm13_isCentredRows` (closing `hAdmRows`),
   `adm13_isRootedTree13`, `adm13_linksGeOne`, and `fmin_eq_14_of_adm13` (instantiating
   `fmin_eq_14_of_x13_concrete`).
2. **Frame-only closed limit — Lemma Z and Theorem 6.1' (`J9`, `J12`):**
   `zero_row_wall_time_diverge` (positive floor `1 - ρ ≤ 1 + t * u_q` and divergence of
   `(1 + t * u_q) / |ε n * qE|` for a zero row `qK = 0`, `qE ≠ 0`), continuity lemmas
   `continuousAt_secF`, `continuousAt_secG`, `continuousAt_secG3`, `tendsto_score5`, and
   `score5_limit_contradiction`.
   Note on `score5_mono` direction: `score5 m np lp nm lm b` is nondecreasing in `m` and
   nonincreasing in `np, lp, nm, lm, b`, so deriving `score5 m np lp nm lm b ≤ score5 M Np Lp Nm Lm N < 0`
   requires upper bounding `m ≤ M` and lower bounding `Np ≤ np`, `Lp ≤ lp`, `Nm ≤ nm`, `Lm ≤ lm`,
   `N ≤ b` (with `0 < m`, `0 < Np`, `0 ≤ Lp`, `0 < Nm`, `0 ≤ Lm`, `0 < N`).
3. **Lemma A (`J11`) and height-≤-3 chain cap (`C2`):**
   `height_le_3_chain_cap_lt_one_third`, `weak_blocker_step_norm2_lt`,
   `weak_blocker_chain_norm_lt`, `weak_blocker_chain_norm_lt_root`, `affineTrialRow`, and
   `lemma_A_affine_no_y_bonus`.
-/

namespace LeanGeom

open Filter Topology

/-! ## 1. Concrete 13-node census predicate `Adm13` (`X3`) -/

/-- `v` reaches `u` by iterating the parent map `p : Fin 13 → Fin 13` at most 12 times.
On any rooted tree on `Fin 13`, this agrees with arbitrary finite iteration
(`reaches_iff_exists_nat`). -/
def reaches (p : Fin 13 → Fin 13) (v u : Fin 13) : Prop :=
  ∃ k : Fin 13, p^[k.val] v = u

instance instDecidableReaches (p : Fin 13 → Fin 13) (v u : Fin 13) : Decidable (reaches p v u) :=
  inferInstanceAs (Decidable (∃ k : Fin 13, p^[k.val] v = u))

/-- `p` is a rooted tree on `Fin 13` with unique root `0`: `0` is fixed, there are no non-root
cycles, and every node reaches `0`. Matches the exact conclusion of `parent_acyclic`. -/
def IsRootedTree13 (p : Fin 13 → Fin 13) : Prop :=
  p 0 = 0 ∧
  (∀ k i, 0 < k → p^[k] i = i → i = 0) ∧
  (∀ i, reaches p i 0)

private theorem p_iter_zero {p : Fin 13 → Fin 13} (hp0 : p 0 = 0) :
    ∀ k : Nat, p^[k] 0 = 0
  | 0 => rfl
  | k + 1 => by
    rw [Function.iterate_succ_apply', p_iter_zero hp0 k, hp0]

private theorem p_iter_eq_zero_of_le {p : Fin 13 → Fin 13} (hp0 : p 0 = 0)
    {v : Fin 13} {m k : Nat} (hm : p^[m] v = 0) (hle : m ≤ k) :
    p^[k] v = 0 := by
  have hk : k = (k - m) + m := by omega
  rw [hk, Function.iterate_add_apply, hm, p_iter_zero hp0]

/-- On a rooted tree on `Fin 13`, bounded reachability `reaches` is equivalent to unbounded
reachability `∃ k : Nat, p^[k] v = u`. -/
theorem reaches_iff_exists_nat {p : Fin 13 → Fin 13} (hT : IsRootedTree13 p)
    {v u : Fin 13} :
    reaches p v u ↔ ∃ k : Nat, p^[k] v = u := by
  constructor
  · rintro ⟨k, hk⟩
    exact ⟨k.val, hk⟩
  · intro hex
    classical
    let m : Nat := Nat.find hex
    have hm : p^[m] v = u := Nat.find_spec hex
    have hinj : Function.Injective (fun j : Fin (m + 1) => p^[j.val] v) := by
      intro a b hab
      dsimp only at hab
      by_contra hne
      have hlt_or : a.val < b.val ∨ b.val < a.val :=
        lt_or_gt_of_ne (fun h => hne (Fin.ext h))
      rcases hlt_or with hlt | hlt
      · have hfix : p^[b.val - a.val] (p^[a.val] v) = p^[a.val] v := by
          rw [← Function.iterate_add_apply, show b.val - a.val + a.val = b.val by omega, hab]
        have hzero : p^[a.val] v = 0 := hT.2.1 (b.val - a.val) (p^[a.val] v) (by omega) hfix
        have hu0 : u = 0 := by
          rw [← hm]
          exact p_iter_eq_zero_of_le hT.1 hzero (by omega)
        exact Nat.find_min hex (show a.val < m by omega) (by rw [hzero, hu0])
      · have hfix : p^[a.val - b.val] (p^[b.val] v) = p^[b.val] v := by
          rw [← Function.iterate_add_apply, show a.val - b.val + b.val = a.val by omega, hab.symm]
        have hzero : p^[b.val] v = 0 := hT.2.1 (a.val - b.val) (p^[b.val] v) (by omega) hfix
        have hu0 : u = 0 := by
          rw [← hm]
          exact p_iter_eq_zero_of_le hT.1 hzero (by omega)
        exact Nat.find_min hex (show b.val < m by omega) (by rw [hzero, hu0])
    have hcard : m + 1 ≤ 13 := by
      simpa using Fintype.card_le_of_injective _ hinj
    exact ⟨⟨m, by omega⟩, hm⟩

/-- Every non-root node of a rooted tree on `Fin 13` reaches a unique child of `0`. -/
theorem existsUnique_root_child_of_tree {p : Fin 13 → Fin 13} (hT : IsRootedTree13 p)
    {v : Fin 13} (hv : v ≠ 0) :
    ∃! c : Fin 13, c ≠ 0 ∧ p c = 0 ∧ reaches p v c := by
  classical
  have h0 : ∃ k : Nat, p^[k] v = 0 := (reaches_iff_exists_nat hT).mp (hT.2.2 v)
  let m : Nat := Nat.find h0
  have hm : p^[m] v = 0 := Nat.find_spec h0
  have hm_pos : 0 < m := by
    by_contra hle
    have hm0 : m = 0 := by omega
    rw [hm0, Function.iterate_zero, id_eq] at hm
    exact hv hm
  let c : Fin 13 := p^[m - 1] v
  have hc_ne : c ≠ 0 := Nat.find_min h0 (show m - 1 < m by omega)
  have hpc : p c = 0 := by
    change p (p^[m - 1] v) = 0
    rw [← Function.iterate_succ_apply' p (m - 1) v, show (m - 1).succ = m by omega, hm]
  have hrc : reaches p v c := (reaches_iff_exists_nat hT).mpr ⟨m - 1, rfl⟩
  refine ⟨c, ⟨hc_ne, hpc, hrc⟩, ?_⟩
  intro c' ⟨hc'_ne, hpc', hrc'⟩
  obtain ⟨k₁, hk₁⟩ := (reaches_iff_exists_nat hT).mp hrc'
  have hk_eq : k₁ = m - 1 := by
    by_contra hne
    rcases lt_or_gt_of_ne hne with hlt | hgt
    · have hzero : p^[k₁ + 1] v = 0 := by
        rw [Function.iterate_succ_apply', hk₁, hpc']
      exact Nat.find_min h0 (show k₁ + 1 < m by omega) hzero
    · have hzero : p^[k₁] v = 0 := p_iter_eq_zero_of_le hT.1 hm (by omega)
      rw [hk₁] at hzero
      exact hc'_ne hzero
  rw [← hk₁, hk_eq]

/-- A rooted 13-node tree belongs to the live two-arm census (`T7077`, `T7509`, `T7719`):
root `0` has exactly two distinct children whose subtrees partition the remaining 12 nodes
with arm sizes `(4, 8)`, `(5, 7)`, or `(6, 6)`. -/
def IsLiveTwoArm13 (p : Fin 13 → Fin 13) : Prop :=
  IsRootedTree13 p ∧
  ∃ (c₁ c₂ : Fin 13) (S₁ S₂ : Finset (Fin 13)),
    c₁ ≠ 0 ∧ c₂ ≠ 0 ∧ c₁ ≠ c₂ ∧
    p c₁ = 0 ∧ p c₂ = 0 ∧
    (∀ c : Fin 13, c ≠ 0 → p c = 0 → c = c₁ ∨ c = c₂) ∧
    (∀ v : Fin 13, v ∈ S₁ ↔ reaches p v c₁) ∧
    (∀ v : Fin 13, v ∈ S₂ ↔ reaches p v c₂) ∧
    Disjoint S₁ S₂ ∧
    S₁ ∪ S₂ = Finset.univ.erase 0 ∧
    ((S₁.card = 4 ∧ S₂.card = 8) ∨
     (S₁.card = 5 ∧ S₂.card = 7) ∨
     (S₁.card = 6 ∧ S₂.card = 6))

/-- Constructor for `IsLiveTwoArm13`: disjointness and coverage of `Finset.univ.erase 0` follow
automatically from `IsRootedTree13` and the two-child condition. -/
theorem isLiveTwoArm13_of_children_sizes {p : Fin 13 → Fin 13}
    (hT : IsRootedTree13 p)
    {c₁ c₂ : Fin 13} (hc₁ : c₁ ≠ 0) (hc₂ : c₂ ≠ 0) (hne : c₁ ≠ c₂)
    (hpc₁ : p c₁ = 0) (hpc₂ : p c₂ = 0)
    (honly : ∀ c : Fin 13, c ≠ 0 → p c = 0 → c = c₁ ∨ c = c₂)
    (hsizes :
      let S₁ := Finset.univ.filter (fun v : Fin 13 => reaches p v c₁)
      let S₂ := Finset.univ.filter (fun v : Fin 13 => reaches p v c₂)
      (S₁.card = 4 ∧ S₂.card = 8) ∨
      (S₁.card = 5 ∧ S₂.card = 7) ∨
      (S₁.card = 6 ∧ S₂.card = 6)) :
    IsLiveTwoArm13 p := by
  let S₁ : Finset (Fin 13) := Finset.univ.filter (fun v : Fin 13 => reaches p v c₁)
  let S₂ : Finset (Fin 13) := Finset.univ.filter (fun v : Fin 13 => reaches p v c₂)
  have h0_not_reach : ∀ {c : Fin 13}, c ≠ 0 → ¬ reaches p 0 c := by
    intro c hc hrc
    obtain ⟨k, hk⟩ := (reaches_iff_exists_nat hT).mp hrc
    rw [p_iter_zero hT.1 k] at hk
    exact hc hk.symm
  refine ⟨hT, c₁, c₂, S₁, S₂, hc₁, hc₂, hne, hpc₁, hpc₂, honly,
    fun v => by simp [S₁], fun v => by simp [S₂], ?_, ?_, hsizes⟩
  · refine Finset.disjoint_left.mpr fun v hv1 hv2 => ?_
    have hr1 : reaches p v c₁ := (Finset.mem_filter.mp hv1).2
    have hr2 : reaches p v c₂ := (Finset.mem_filter.mp hv2).2
    have hv0 : v ≠ 0 := fun h => h0_not_reach hc₁ (h ▸ hr1)
    obtain ⟨_, _, huniq⟩ := existsUnique_root_child_of_tree hT hv0
    exact hne ((huniq c₁ ⟨hc₁, hpc₁, hr1⟩).trans (huniq c₂ ⟨hc₂, hpc₂, hr2⟩).symm)
  · ext v
    simp only [S₁, S₂, Finset.mem_union, Finset.mem_filter, Finset.mem_univ, true_and,
      Finset.mem_erase, and_true]
    constructor
    · rintro (hr1 | hr2) hv0
      · exact h0_not_reach hc₁ (hv0 ▸ hr1)
      · exact h0_not_reach hc₂ (hv0 ▸ hr2)
    · intro hv0
      obtain ⟨c, ⟨hc_ne, hpc, hrc⟩, _⟩ := existsUnique_root_child_of_tree hT hv0
      rcases honly c hc_ne hpc with rfl | rfl
      · exact Or.inl hrc
      · exact Or.inr hrc

/-- Concrete admissible 13-facet weak-blocker configuration (`X3`): centred polar rows, valid
strictly norm-increasing weak-blocker links rooted at `0`, and tree topology in `IsLiveTwoArm13`. -/
def Adm13 (b : Fin 13 → F14.V3 ℝ) (p : Fin 13 → Fin 13) : Prop :=
  IsCentredRows b ∧
  p 0 = 0 ∧
  (∀ i : Fin 13, F14.Nonzero (b i)) ∧
  (∀ j : Fin 13, j ≠ 0 → F14.dot (b j) (b 0) < F14.norm2 (b 0)) ∧
  (∀ i : Fin 13, i ≠ 0 → p i ≠ i ∧ F14.norm2 (b i) ≤ F14.dot (b i) (b (p i)) ∧
    F14.norm2 (b i) < F14.norm2 (b (p i))) ∧
  IsLiveTwoArm13 p

/-- Discharges `hAdmRows` for `Adm13` (`X3`). -/
theorem adm13_isCentredRows (b : Fin 13 → F14.V3 ℝ) (p : Fin 13 → Fin 13)
    (h : Adm13 b p) : IsCentredRows b :=
  h.1

/-- Any `Adm13` configuration carries a rooted tree on `Fin 13` (also derivable directly from
`parent_acyclic`). -/
theorem adm13_isRootedTree13 (b : Fin 13 → F14.V3 ℝ) (p : Fin 13 → Fin 13)
    (h : Adm13 b p) : IsRootedTree13 p :=
  have ⟨hcyc, hreach⟩ := parent_acyclic (b := b) (p := p) h.2.1 (fun i hi => (h.2.2.2.2.1 i hi).2.2)
  have hT : IsRootedTree13 p := ⟨h.2.1, hcyc, fun i => by
    have ⟨k, hk⟩ := hreach i
    have hT0 : IsRootedTree13 p := h.2.2.2.2.2.1
    exact (reaches_iff_exists_nat hT0).mpr ⟨k, hk⟩⟩
  hT

/-- Any `Adm13` configuration satisfies `F14.LinksGeOne`. -/
theorem adm13_linksGeOne (b : Fin 13 → F14.V3 ℝ) (p : Fin 13 → Fin 13)
    (h : Adm13 b p) : F14.LinksGeOne b p :=
  fun i => (h.2.2.2.2.1 i.succ (Fin.succ_ne_zero i)).2.1

/-- **`F_min = 14` on concrete polytopes instantiated with `Adm13` (`X3`).** -/
theorem fmin_eq_14_of_adm13
    (hLow : ∀ K : Polytope, K.Mono → 13 ≤ K.numFacets)
    (hTreeCensus : ∀ (b : Fin 13 → F14.V3 ℝ) (p : Fin 13 → Fin 13),
      IsCentredRows b → p 0 = 0 →
      (∀ i, F14.Nonzero (b i)) →
      (∀ j, j ≠ 0 → F14.dot (b j) (b 0) < F14.norm2 (b 0)) →
      (∀ i, i ≠ 0 → p i ≠ i ∧ F14.norm2 (b i) ≤ F14.dot (b i) (b (p i)) ∧
        F14.norm2 (b i) < F14.norm2 (b (p i))) →
      IsLiveTwoArm13 p)
    (hX13 : ∀ (b : Fin 13 → F14.V3 ℝ) (p : Fin 13 → Fin 13),
      Adm13 b p → F14.LinksGeOne b p → ¬ F14.HasWitness b p) :
    F14.FMin Polytope.numFacets Polytope.Mono 14 :=
  fmin_eq_14_of_x13_concrete Adm13 hLow
    (fun b p hb hp0 hnz hrt hblk =>
      ⟨hb, hp0, hnz, hrt, hblk, hTreeCensus b p hb hp0 hnz hrt hblk⟩)
    hX13

/-! ## 2. Frame-only closed limit — Lemma Z and Theorem 6.1' (`J9`, `J12`) -/

/-- **Lemma Z (`J9`):** for a zero row `qK = 0` with `qE ≠ 0`, any wall-time parameter `t ≥ 0`
satisfying `u_q < 0 → t ≤ ρ * (-1 / u_q)` with `0 < ρ < 1` keeps the surviving numerator
strictly bounded below by `1 - ρ > 0`, and its quotient over `|ε n * qE|` diverges past every
real bound `B` as `ε n → 0⁺`. -/
theorem zero_row_wall_time_diverge
    {qK qE : ℝ} (hqK : qK = 0) (hqE : qE ≠ 0)
    {ε : ℕ → ℝ} (hε_pos : ∀ n, 0 < ε n)
    (hε_tendsto : Filter.Tendsto ε Filter.atTop (nhds 0))
    {u_q t ρ : ℝ} (ht : 0 ≤ t) (hρ_pos : 0 < ρ) (hρ_lt : ρ < 1)
    (hwall : u_q < 0 → t ≤ ρ * (-1 / u_q)) :
    (1 - ρ ≤ 1 + t * u_q ∧ 0 < 1 + t * u_q) ∧
    (∀ B : ℝ, ∃ N : ℕ, ∀ n, N ≤ n → B < (1 + t * u_q) / |qK + ε n * qE|) ∧
    (∀ B : ℝ, ∃ N : ℕ, ∀ n, N ≤ n → B < (1 + t * u_q) / |ε n * qE|) := by
  have hfloor : 1 - ρ ≤ 1 + t * u_q := by
    by_cases hu : u_q < 0
    · have ht_le : t ≤ ρ * (-1 / u_q) := hwall hu
      have hmul : ρ * (-1 / u_q) * u_q ≤ t * u_q :=
        mul_le_mul_of_nonpos_right ht_le hu.le
      have hsimp : ρ * (-1 / u_q) * u_q = -ρ := by
        field_simp [hu.ne]
      linarith
    · push Not at hu
      have htu : 0 ≤ t * u_q := mul_nonneg ht hu
      linarith
  have hpos : 0 < 1 + t * u_q := by linarith
  have hdiv : ∀ B : ℝ, ∃ N : ℕ, ∀ n, N ≤ n → B < (1 + t * u_q) / |ε n * qE| := by
    intro B
    let B' : ℝ := max B 1
    have hB'_pos : 0 < B' := lt_of_lt_of_le (by norm_num) (le_max_right B 1)
    have hB_le : B ≤ B' := le_max_left B 1
    have hqE_pos : 0 < |qE| := abs_pos.mpr hqE
    let δ : ℝ := (1 + t * u_q) / (B' * |qE|)
    have hδ_pos : 0 < δ := div_pos hpos (mul_pos hB'_pos hqE_pos)
    obtain ⟨N, hN⟩ := Metric.tendsto_atTop.mp hε_tendsto δ hδ_pos
    refine ⟨N, fun n hn => ?_⟩
    have hdist : |ε n| < δ := by
      simpa [Real.dist_eq] using hN n hn
    have hε_lt : ε n < δ := by
      rwa [abs_of_pos (hε_pos n)] at hdist
    have hden_pos : 0 < |ε n * qE| := by
      rw [abs_mul, abs_of_pos (hε_pos n)]
      exact mul_pos (hε_pos n) hqE_pos
    have hprod_lt : B' * |ε n * qE| < 1 + t * u_q := by
      rw [abs_mul, abs_of_pos (hε_pos n)]
      have hmul : B' * (ε n * |qE|) < B' * (δ * |qE|) :=
        mul_lt_mul_of_pos_left (mul_lt_mul_of_pos_right hε_lt hqE_pos) hB'_pos
      have hsimp : B' * (δ * |qE|) = 1 + t * u_q := by
        dsimp [δ]
        field_simp [hB'_pos.ne', hqE_pos.ne']
      linarith
    have hB'_lt : B' < (1 + t * u_q) / |ε n * qE| :=
      (lt_div_iff₀ hden_pos).mpr hprod_lt
    linarith
  refine ⟨⟨hfloor, hpos⟩, ?_, hdiv⟩
  intro B
  obtain ⟨N, hN⟩ := hdiv B
  exact ⟨N, fun n hn => by simpa [hqK] using hN n hn⟩

/-- `secF` is continuous at every point `(u, v)` with `0 < u` (including `v = 0`). -/
theorem continuousAt_secF {u v : ℝ} (hu : 0 < u) :
    ContinuousAt (fun p : ℝ × ℝ => secF p.1 p.2) (u, v) := by
  have h1 : ContinuousAt (fun p : ℝ × ℝ => p.1 ^ (-(1 : ℝ) / 3)) (u, v) :=
    continuousAt_fst.rpow_const (Or.inl hu.ne')
  have h2 : ContinuousAt (fun p : ℝ × ℝ => p.2 ^ ((2 : ℝ) / 3)) (u, v) :=
    continuousAt_snd.rpow_const (Or.inr (by norm_num))
  unfold secF
  exact (continuousAt_const.add (continuousAt_const.mul h1)).sub h2

/-- `secG` is continuous at every `a > 0`. -/
theorem continuousAt_secG {a : ℝ} (ha : 0 < a) :
    ContinuousAt secG a := by
  have hmax : ContinuousAt (fun x : ℝ => (max 0 (2 - x)) ^ 2) a :=
    (continuous_const.max (continuous_const.sub continuous_id)).pow 2 |>.continuousAt
  have hrat : ContinuousAt (fun x : ℝ => (1 + 3 / x ^ 2 + 2 / x ^ 3) ^ 2) a := by
    have h2 : ContinuousAt (fun x : ℝ => (3 : ℝ) / x ^ 2) a :=
      continuousAt_const.div (continuousAt_id.pow 2) (pow_ne_zero 2 ha.ne')
    have h3 : ContinuousAt (fun x : ℝ => (2 : ℝ) / x ^ 3) a :=
      continuousAt_const.div (continuousAt_id.pow 3) (pow_ne_zero 3 ha.ne')
    exact ((continuousAt_const.add h2).add h3).pow 2
  unfold secG
  exact (continuousAt_const.mul hmax).mul hrat

/-- `secG3` is continuous at every `β > 0`. -/
theorem continuousAt_secG3 {β : ℝ} (hβ : 0 < β) :
    ContinuousAt secG3 β :=
  ContinuousAt.comp (g := secG) (f := fun x : ℝ => x ^ ((1 : ℝ) / 3))
    (continuousAt_secG (Real.rpow_pos_of_pos hβ _))
    (continuousAt_id.rpow_const (Or.inr (by norm_num)))

/-- Convergence of `score5` along convergent parameter sequences when `m, np, nm, b > 0`. -/
theorem tendsto_score5
    {m_n np_n lp_n nm_n lm_n b_n : ℕ → ℝ}
    {m np lp nm lm b : ℝ}
    (hm_t : Filter.Tendsto m_n Filter.atTop (nhds m))
    (hnp_t : Filter.Tendsto np_n Filter.atTop (nhds np))
    (hlp_t : Filter.Tendsto lp_n Filter.atTop (nhds lp))
    (hnm_t : Filter.Tendsto nm_n Filter.atTop (nhds nm))
    (hlm_t : Filter.Tendsto lm_n Filter.atTop (nhds lm))
    (hb_t : Filter.Tendsto b_n Filter.atTop (nhds b))
    (hm_pos : 0 < m) (hnp_pos : 0 < np) (hnm_pos : 0 < nm) (hb_pos : 0 < b) :
    Filter.Tendsto (fun n => score5 (m_n n) (np_n n) (lp_n n) (nm_n n) (lm_n n) (b_n n))
      Filter.atTop (nhds (score5 m np lp nm lm b)) := by
  have hFp : Filter.Tendsto (fun n => secF (np_n n / m_n n) (lp_n n / m_n n))
      Filter.atTop (nhds (secF (np / m) (lp / m))) :=
    Filter.Tendsto.comp (g := fun p : ℝ × ℝ => secF p.1 p.2)
      (f := fun n => (np_n n / m_n n, lp_n n / m_n n))
      (continuousAt_secF (div_pos hnp_pos hm_pos)).tendsto
      ((hnp_t.div hm_t hm_pos.ne').prodMk_nhds (hlp_t.div hm_t hm_pos.ne'))
  have hFm : Filter.Tendsto (fun n => secF (nm_n n / m_n n) (lm_n n / m_n n))
      Filter.atTop (nhds (secF (nm / m) (lm / m))) :=
    Filter.Tendsto.comp (g := fun p : ℝ × ℝ => secF p.1 p.2)
      (f := fun n => (nm_n n / m_n n, lm_n n / m_n n))
      (continuousAt_secF (div_pos hnm_pos hm_pos)).tendsto
      ((hnm_t.div hm_t hm_pos.ne').prodMk_nhds (hlm_t.div hm_t hm_pos.ne'))
  have hG : Filter.Tendsto (fun n => secG3 (b_n n / m_n n))
      Filter.atTop (nhds (secG3 (b / m))) :=
    Filter.Tendsto.comp (g := secG3) (f := fun n => b_n n / m_n n)
      (continuousAt_secG3 (div_pos hb_pos hm_pos)).tendsto
      (hb_t.div hm_t hm_pos.ne')
  unfold score5
  exact (hFp.add hFm).add hG

/-- **Theorem 6.1' limit contradiction (`J12`):** if convergent sequences keep `score5 ≥ 0`,
and the limit parameters satisfy the monotonicity bounds `0 < m ≤ M`, `0 < Np ≤ np`, `0 ≤ Lp ≤ lp`,
`0 < Nm ≤ nm`, `0 ≤ Lm ≤ lm`, `0 < N ≤ b` with `score5 M Np Lp Nm Lm N < 0`, derive `False`. -/
theorem score5_limit_contradiction
    {m_n np_n lp_n nm_n lm_n b_n : ℕ → ℝ}
    {m np lp nm lm b M Np Lp Nm Lm N : ℝ}
    (hm_t : Filter.Tendsto m_n Filter.atTop (nhds m))
    (hnp_t : Filter.Tendsto np_n Filter.atTop (nhds np))
    (hlp_t : Filter.Tendsto lp_n Filter.atTop (nhds lp))
    (hnm_t : Filter.Tendsto nm_n Filter.atTop (nhds nm))
    (hlm_t : Filter.Tendsto lm_n Filter.atTop (nhds lm))
    (hb_t : Filter.Tendsto b_n Filter.atTop (nhds b))
    (hnn : ∀ n : ℕ, 0 ≤ score5 (m_n n) (np_n n) (lp_n n) (nm_n n) (lm_n n) (b_n n))
    (hm_pos : 0 < m) (hm_le : m ≤ M)
    (hNp_pos : 0 < Np) (hNp_le : Np ≤ np)
    (hLp_nn : 0 ≤ Lp) (hLp_le : Lp ≤ lp)
    (hNm_pos : 0 < Nm) (hNm_le : Nm ≤ nm)
    (hLm_nn : 0 ≤ Lm) (hLm_le : Lm ≤ lm)
    (hN_pos : 0 < N) (hN_le : N ≤ b)
    (hneg : score5 M Np Lp Nm Lm N < 0) :
    False := by
  have htend := tendsto_score5 hm_t hnp_t hlp_t hnm_t hlm_t hb_t
    hm_pos (lt_of_lt_of_le hNp_pos hNp_le) (lt_of_lt_of_le hNm_pos hNm_le)
    (lt_of_lt_of_le hN_pos hN_le)
  have hlim_nn : 0 ≤ score5 m np lp nm lm b :=
    ge_of_tendsto' htend hnn
  have hmono : score5 m np lp nm lm b ≤ score5 M Np Lp Nm Lm N :=
    score5_mono hm_pos hm_le hNp_pos hNp_le hLp_nn hLp_le hNm_pos hNm_le hLm_nn hLm_le hN_pos hN_le
  linarith

/-! ## 3. Lemma A (`J11`) and height-≤-3 chain cap (`C2`) -/

/-- Height-≤-3 weak-chain cap constants lie strictly below `1 / 3` (`C2`). -/
theorem height_le_3_chain_cap_lt_one_third :
    (0 : ℝ) < 1 / 3 ∧ (1 / 8 : ℝ) < 1 / 3 ∧ (1 / 4 : ℝ) < 1 / 3 := by
  norm_num

/-- Single weak-blocker step yields strict squared-norm increase whenever `x ≠ 0` and `y ≠ x`. -/
theorem weak_blocker_step_norm2_lt {x y : F14.V3 ℝ}
    (hx : F14.Nonzero x) (hle : F14.norm2 x ≤ F14.dot x y) (hne : y ≠ x) :
    F14.norm2 x < F14.norm2 y := by
  have hlag : 0 ≤ F14.norm2 x * F14.norm2 y - F14.dot x y ^ 2 := by
    rw [← F14.lagrange]
    exact F14.norm2_nonneg (F14.cross x y)
  have hx_pos : 0 < F14.norm2 x := F14.norm2_pos hx
  have hle_n : F14.norm2 x ≤ F14.norm2 y := by nlinarith
  refine lt_of_le_of_ne hle_n ?_
  intro heq_n
  have hdiff : (y.x - x.x) ^ 2 + (y.y - x.y) ^ 2 + (y.z - x.z) ^ 2 ≤ 0 := by
    have : (y.x - x.x) ^ 2 + (y.y - x.y) ^ 2 + (y.z - x.z) ^ 2 =
        F14.norm2 y + F14.norm2 x - 2 * F14.dot x y := by
      simp [F14.norm2, F14.dot]; ring
    linarith
  have hdx : y.x = x.x := by nlinarith [sq_nonneg (y.x - x.x), sq_nonneg (y.y - x.y), sq_nonneg (y.z - x.z)]
  have hdy : y.y = x.y := by nlinarith [sq_nonneg (y.x - x.x), sq_nonneg (y.y - x.y), sq_nonneg (y.z - x.z)]
  have hdz : y.z = x.z := by nlinarith [sq_nonneg (y.x - x.x), sq_nonneg (y.y - x.y), sq_nonneg (y.z - x.z)]
  cases x; cases y; simp only at hdx hdy hdz; subst hdx; subst hdy; subst hdz
  exact hne rfl

/-- Strict `F14.norm2` increase along any `k ≥ 1`-step weak-blocker chain not hitting `0` before
step `k`. -/
theorem weak_blocker_chain_norm_lt {n : Nat}
    (b : Fin (n + 1) → F14.V3 ℝ) (p : Fin (n + 1) → Fin (n + 1))
    (hnz : ∀ i, F14.Nonzero (b i))
    (hstep : ∀ i, i ≠ 0 → F14.norm2 (b i) ≤ F14.dot (b i) (b (p i)) ∧ b (p i) ≠ b i)
    {i : Fin (n + 1)} {k : Nat} (hk : 0 < k)
    (hpre : ∀ j, j < k → p^[j] i ≠ 0) :
    F14.norm2 (b i) < F14.norm2 (b (p^[k] i)) := by
  induction k with
  | zero => omega
  | succ m ih =>
    cases m with
    | zero =>
      have hi0 : i ≠ 0 := by simpa using hpre 0 (by omega)
      have hs := hstep i hi0
      simpa using weak_blocker_step_norm2_lt (hnz i) hs.1 hs.2
    | succ r =>
      have h1 : F14.norm2 (b i) < F14.norm2 (b (p^[r + 1] i)) :=
        ih (by omega) (fun j hj => hpre j (by omega))
      have hm_ne : p^[r + 1] i ≠ 0 := hpre (r + 1) (by omega)
      have hs := hstep (p^[r + 1] i) hm_ne
      have h2 : F14.norm2 (b (p^[r + 1] i)) < F14.norm2 (b (p (p^[r + 1] i))) :=
        weak_blocker_step_norm2_lt (hnz _) hs.1 hs.2
      rw [Function.iterate_succ_apply']
      exact h1.trans h2

/-- Root corollary: any non-root node reaching `0` along distinct weak-blocker steps has strictly
smaller `F14.norm2` than the root row `b 0`. -/
theorem weak_blocker_chain_norm_lt_root {n : Nat}
    (b : Fin (n + 1) → F14.V3 ℝ) (p : Fin (n + 1) → Fin (n + 1))
    (hnz : ∀ i, F14.Nonzero (b i))
    (hstep : ∀ i, i ≠ 0 → F14.norm2 (b i) ≤ F14.dot (b i) (b (p i)) ∧ b (p i) ≠ b i)
    {i : Fin (n + 1)} (hi : i ≠ 0) (hreach : ∃ k : Nat, p^[k] i = 0) :
    F14.norm2 (b i) < F14.norm2 (b 0) := by
  classical
  let k : Nat := Nat.find hreach
  have hk_eq : p^[k] i = 0 := Nat.find_spec hreach
  have hk_pos : 0 < k := by
    by_contra hle
    have hk0 : k = 0 := by omega
    rw [hk0, Function.iterate_zero, id_eq] at hk_eq
    exact hi hk_eq
  have hlt := weak_blocker_chain_norm_lt b p hnz hstep hk_pos (fun j hj => Nat.find_min hreach hj)
  rwa [hk_eq] at hlt

/-- Affine trial-row kernel `h + d * t - c * l`, independent of the rank/activity parameter `_y`. -/
def affineTrialRow (h d c t l _y : ℝ) : ℝ := h + d * t - c * l

/-- **Lemma A (`J11`):** `affineTrialRow` has no `y`-bonus (pointwise and uniformly in `t`), and
linear contraction `(t, l) ↦ (ρ * t, l)` equals the convex combination of the `t = 0` and `t`
rows, preserving nonnegativity, strict positivity, and row ordering for `0 ≤ ρ ≤ 1`. -/
theorem lemma_A_affine_no_y_bonus :
    (∀ (h d c t l y1 y2 : ℝ),
      affineTrialRow h d c t l y1 = affineTrialRow h d c t l y2) ∧
    (∀ (h d c l y1 y2 : ℝ),
      ∀ t : ℝ, affineTrialRow h d c t l y1 = affineTrialRow h d c t l y2) ∧
    (∀ (h d c t l y ρ : ℝ),
      affineTrialRow h d c (ρ * t) l y =
        (1 - ρ) * affineTrialRow h d c 0 l y + ρ * affineTrialRow h d c t l y) ∧
    (∀ (h d c t l y ρ : ℝ), 0 ≤ ρ → ρ ≤ 1 →
      0 ≤ affineTrialRow h d c 0 l y → 0 ≤ affineTrialRow h d c t l y →
      0 ≤ affineTrialRow h d c (ρ * t) l y) ∧
    (∀ (h d c t l y ρ : ℝ), 0 ≤ ρ → ρ ≤ 1 →
      0 < affineTrialRow h d c 0 l y → 0 < affineTrialRow h d c t l y →
      0 < affineTrialRow h d c (ρ * t) l y) ∧
    (∀ (h₁ d₁ c₁ h₂ d₂ c₂ t l y ρ : ℝ), 0 ≤ ρ → ρ ≤ 1 →
      affineTrialRow h₁ d₁ c₁ 0 l y ≤ affineTrialRow h₂ d₂ c₂ 0 l y →
      affineTrialRow h₁ d₁ c₁ t l y ≤ affineTrialRow h₂ d₂ c₂ t l y →
      affineTrialRow h₁ d₁ c₁ (ρ * t) l y ≤ affineTrialRow h₂ d₂ c₂ (ρ * t) l y) := by
  refine ⟨fun _ _ _ _ _ _ _ => rfl, fun _ _ _ _ _ _ _ => rfl, ?_, ?_, ?_, ?_⟩
  · intro h d c t l y ρ
    unfold affineTrialRow; ring
  · intro h d c t l y ρ hρ0 hρ1 h0 ht
    have hid : affineTrialRow h d c (ρ * t) l y =
        (1 - ρ) * affineTrialRow h d c 0 l y + ρ * affineTrialRow h d c t l y := by
      unfold affineTrialRow; ring
    rw [hid]; nlinarith
  · intro h d c t l y ρ hρ0 hρ1 h0 ht
    have hid : affineTrialRow h d c (ρ * t) l y =
        (1 - ρ) * affineTrialRow h d c 0 l y + ρ * affineTrialRow h d c t l y := by
      unfold affineTrialRow; ring
    rw [hid]
    by_cases hρz : ρ = 0
    · simp [hρz, h0]
    · have hρp : 0 < ρ := lt_of_le_of_ne hρ0 (Ne.symm hρz)
      nlinarith
  · intro h₁ d₁ c₁ h₂ d₂ c₂ t l y ρ hρ0 hρ1 h0 ht
    have hid₁ : affineTrialRow h₁ d₁ c₁ (ρ * t) l y =
        (1 - ρ) * affineTrialRow h₁ d₁ c₁ 0 l y + ρ * affineTrialRow h₁ d₁ c₁ t l y := by
      unfold affineTrialRow; ring
    have hid₂ : affineTrialRow h₂ d₂ c₂ (ρ * t) l y =
        (1 - ρ) * affineTrialRow h₂ d₂ c₂ 0 l y + ρ * affineTrialRow h₂ d₂ c₂ t l y := by
      unfold affineTrialRow; ring
    rw [hid₁, hid₂]; nlinarith

end LeanGeom
