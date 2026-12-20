import F14.Defs

/-!
# Lemma C″ and the cone `P̄(b)` (node C2)

The only analytic input is `Complete R`. The endpoint of a ray `M0 − tN` leaving the PSD cone is
`t* = sup {t ≥ 0 : M0 − tN ⪰ 0}`; closedness and maximality are algebraic (`perturb`).
Everything lives in `P̄(b)`: Lemma C″ walks the segment from a witness metric `M0 ∈ P̄` to a
point `M1 ∈ P̄`.

* `lemma_C2` (**Lemma C″**): a witness metric and a non-PSD `M1 ∈ int P̄` give a thin metric
  `(1 − t) M0 + t M1` on the segment.
* `not_witness_of_thin`: hence the thin theorem and a C″ certificate exclude a witness.
* `cone_dichotomy`: the same walk with `M1 ∈ P̄` only.
* `orbit_dichotomy`: under the thin theorem, `P̄ ∩ PD = ∅` or `int P̄ ⊆ PSD`.
* `exists_flat_iff`: `int P̄ ⊄ PSD ⟺ int P̄ ≠ ∅ ∧ P̄ ⊄ PSD` (the CPP kind; no completeness).

Nothing here uses that `p` is a tree or that `b` is centred.
-/

namespace F14
open Lean.Grind Std

variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]
variable {ι : Type}

/-- `t ≤ Q_{M0}(x) / Q_N(x)` whenever `M0 − tN` is nonnegative at `x` and `Q_N(x) > 0`. -/
private theorem le_ratio {M0 N : S3 R} {x : V3 R} {t : R} (hx : 0 < quad N x)
    (h : 0 ≤ quad (lin M0 N t) x) : t ≤ quad M0 x / quad N x := by
  rw [quad_lin] at h
  apply (Field.IsOrdered.mul_le_mul_iff_of_pos_right hx).mp
  have : quad M0 x / quad N x * quad N x = quad M0 x := by grind
  grind

/-- **Endpoint of the ray.** If `M0` is positive definite and `Q_N(v) > 0` for some `v`, then
`M0 − t*N` is PSD and singular for some `t* > 0`. -/
theorem exists_ray_endpoint (hlub : Complete R) {M0 N : S3 R} (hM0 : PosDef M0) {v : V3 R}
    (hv : 0 < quad N v) : ∃ t, 0 < t ∧ PSD (lin M0 N t) ∧ Singular (lin M0 N t) := by
  have h0 : PSD (lin M0 N 0) := fun x => by have := hM0.psd x; rw [quad_lin]; grind
  obtain ⟨s, hub, hleast⟩ := hlub (fun t => 0 ≤ t ∧ PSD (lin M0 N t)) ⟨0, by grind, h0⟩
    ⟨quad M0 v / quad N v, fun t ht => le_ratio hv (ht.2 v)⟩
  obtain ⟨e, he, hpe⟩ := perturb hM0 N
  have hs : 0 < s := by have := hub e ⟨Std.le_of_lt he, hpe⟩; grind
  -- closedness: `M0 − sN` is PSD
  have hpsd : PSD (lin M0 N s) := by
    intro x
    apply Classical.byContradiction
    intro hneg
    rw [quad_lin] at hneg
    have := hM0.psd x
    have hx : 0 < quad N x := pos_of_mul_pos hs (by grind)
    have hr : quad M0 x / quad N x < s := by
      apply (Field.IsOrdered.mul_lt_mul_iff_of_pos_right hx).mp
      have : quad M0 x / quad N x * quad N x = quad M0 x := by grind
      grind
    have := hleast _ fun t ht => le_ratio hx (ht.2 x)
    grind
  -- maximality: `M0 − sN` is not positive definite
  have ⟨w, hw, hq⟩ : ∃ w, Nonzero w ∧ quad (lin M0 N s) w = 0 := by
    apply Classical.byContradiction
    intro hn
    have hpd : PosDef (lin M0 N s) := fun w hw => by
      have := hpsd w
      have : quad (lin M0 N s) w ≠ 0 := fun h => hn ⟨w, hw, h⟩
      grind
    obtain ⟨e', he', hpe'⟩ := perturb hpd N
    have := hub (s + e') ⟨by grind, fun x => by rw [← lin_lin]; exact hpe' x⟩
    grind
  exact ⟨s, hs, hpsd, w, hw, psd_kernel hpsd hq⟩

/-- `M − N`. -/
def msub (M N : S3 R) : S3 R := ⟨M.a - N.a, M.b - N.b, M.c - N.c, M.d - N.d, M.e - N.e, M.f - N.f⟩

section Identities
omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

/-- `lin M0 (msub M0 M1) s = (1 − s) M0 + s M1`, the segment from `M0` to `M1`. -/
theorem quad_seg (M0 M1 : S3 R) (s : R) (v : V3 R) :
    quad (lin M0 (msub M0 M1) s) v = (1 - s) * quad M0 v + s * quad M1 v := by
  simp only [quad, bil, dot, mulVec, lin, msub]; grind

theorem u_seg (M0 M1 : S3 R) (s : R) (x y : V3 R) :
    u (lin M0 (msub M0 M1) s) x y = (1 - s) * u M0 x y + s * u M1 x y := by
  simp only [u, quad, bil, dot, mulVec, lin, msub]; grind

end Identities

/-- The PSD boundary point of the segment from a positive definite `M0` to a non-PSD `M1`:
`(1 − t) M0 + t M1` with `0 < t < 1` is PSD and singular. -/
theorem segment_endpoint (hlub : Complete R) {M0 M1 : S3 R} (hM0 : PosDef M0)
    (hM1 : ¬ PSD M1) :
    ∃ t, 0 < t ∧ t < 1 ∧ PSD (lin M0 (msub M0 M1) t) ∧ Singular (lin M0 (msub M0 M1) t) := by
  have ⟨v, hv⟩ := Classical.not_forall.mp hM1
  have hN : 0 < quad (msub M0 M1) v := by
    have := hM0.psd v
    have : quad (msub M0 M1) v = quad M0 v - quad M1 v := by
      simp only [quad, bil, dot, mulVec, msub]; grind
    grind
  obtain ⟨t, ht, hpsd, hsing⟩ := exists_ray_endpoint hlub hM0 hN
  refine ⟨t, ht, Classical.byContradiction fun h1 => hM1 fun w => ?_, hpsd, hsing⟩
  -- convexity: PSD at `0` and at `t ≥ 1` give PSD at `1`
  have h0 := hM0.psd w
  have ht' := hpsd w
  rw [quad_seg] at ht'
  have := OrderedRing.mul_nonneg (show 0 ≤ t - 1 by grind) h0
  apply Classical.byContradiction
  intro hn
  have := OrderedRing.mul_pos ht (show 0 < -quad M1 w by grind)
  grind

/-- **Lemma C″.** Let `M0` be positive definite with all links `≥ 1` (`M0 ∈ P̄`), and let
`M1 ∈ int P̄` (all `⟨M1,T_i⟩ < 0`) be not PSD. Then for some `0 < t < 1` the point
`(1 − t) M0 + t M1` of the segment is a thin metric: PSD, singular, and `q_i > 0`, `r_i > 1`
for every link. Any index set and any rows: neither the tree structure of `p` nor centring is
used. -/
theorem lemma_C2 (hlub : Complete R) {x y : ι → V3 R} {M0 M1 : S3 R}
    (hM0 : PosDef M0) (h0 : InP x y M0) (h1 : StrictIn x y M1) (hM1 : ¬ PSD M1) :
    ∃ t, 0 < t ∧ t < 1 ∧ ThinMetric x y (lin M0 (msub M0 M1) t) := by
  obtain ⟨t, ht, ht1, hpsd, hsing⟩ := segment_endpoint hlub hM0 hM1
  refine ⟨t, ht, ht1, hpsd, hsing, fun i => ?_⟩
  have hu : 0 < u (lin M0 (msub M0 M1) t) (x i) (y i) := by
    rw [u_seg]
    have := OrderedRing.mul_nonneg (show 0 ≤ 1 - t by grind) (h0 i)
    have := OrderedRing.mul_pos ht (h1 i)
    grind
  exact ⟨link_core hpsd hu, hu⟩

/-- **C″ excludes witnesses under the thin theorem.** If no thin metric exists and
`int P̄ ⊄ PSD`, then `P̄ ∩ PD = ∅`. -/
theorem not_witness_of_thin (hlub : Complete R) {x y : ι → V3 R} (hthin : Thin x y)
    (hF : ∃ M1, StrictIn x y M1 ∧ ¬ PSD M1) : ¬ ∃ M0, PosDef M0 ∧ InP x y M0 := by
  rintro ⟨M0, hM0, h0⟩
  obtain ⟨M1, h1, hn⟩ := hF
  obtain ⟨t, -, -, hM⟩ := lemma_C2 hlub hM0 h0 h1 hn
  exact hthin ⟨_, hM⟩

/-- **Cone dichotomy.** If `P̄` contains a positive definite `M0` and a non-PSD `M1`, it contains
a singular PSD `M*` on the segment. If `M1 ∈ int P̄`, `M*` has all links `> 1`; if
`u_i(M0) > 0`, then `q_i(M*) > 0`. It never claims `P̄ ∩ PSD = {0}` (cpp correction (a)). -/
theorem cone_dichotomy (hlub : Complete R) {x y : ι → V3 R} {M0 M1 : S3 R}
    (hM0 : PosDef M0) (h0 : InP x y M0) (h1 : InP x y M1) (hM1 : ¬ PSD M1) :
    ∃ M, PSD M ∧ Singular M ∧ InP x y M ∧
      (StrictIn x y M1 → AllLinks x y M) ∧
      (∀ i, 0 < u M0 (x i) (y i) → 0 < quad M (x i)) := by
  obtain ⟨t, ht, ht1, hpsd, hsing⟩ := segment_endpoint hlub hM0 hM1
  have hu : ∀ i, (1 - t) * u M0 (x i) (y i) ≤ u (lin M0 (msub M0 M1) t) (x i) (y i) ∧
      t * u M1 (x i) (y i) ≤ u (lin M0 (msub M0 M1) t) (x i) (y i) := fun i => by
    rw [u_seg]
    have := OrderedRing.mul_nonneg (show 0 ≤ 1 - t by grind) (h0 i)
    have := OrderedRing.mul_nonneg (Std.le_of_lt ht) (h1 i)
    grind
  refine ⟨_, hpsd, hsing, fun i => ?_, fun hs i => ?_, fun i hi => ?_⟩
  · have := hu i; have := OrderedRing.mul_nonneg (show 0 ≤ 1 - t by grind) (h0 i); grind
  · have hp : 0 < u (lin M0 (msub M0 M1) t) (x i) (y i) := by
      have := (hu i).2; have := OrderedRing.mul_pos ht (hs i); grind
    exact ⟨link_core hpsd hp, hp⟩
  · have hp : 0 < u (lin M0 (msub M0 M1) t) (x i) (y i) := by
      have := (hu i).1; have := OrderedRing.mul_pos (show 0 < 1 - t by grind) hi; grind
    exact link_core hpsd hp

/-- **Per-orbit dichotomy.** Under the thin theorem, either `P̄` has no positive definite point,
or `int P̄ ⊆ PSD`. The second disjunct gives `P̄ ⊆ PSD` (the WITNESS kind) only when
`int P̄ ≠ ∅`; on an orbit with `int P̄ = ∅` (the DEGENERATE and ZERO kinds) it is vacuous
(cpp correction (b)). -/
theorem orbit_dichotomy (hlub : Complete R) {x y : ι → V3 R} (hthin : Thin x y) :
    (¬ ∃ M0, PosDef M0 ∧ InP x y M0) ∨ ∀ M1, StrictIn x y M1 → PSD M1 := by
  by_cases hw : ∃ M0, PosDef M0 ∧ InP x y M0
  · exact Or.inr fun M1 h1 => Classical.byContradiction fun hn =>
      not_witness_of_thin hlub hthin ⟨M1, h1, hn⟩ hw
  · exact Or.inl hw

/-- **The CPP kind.** `int P̄ ⊄ PSD ⟺ int P̄ ≠ ∅ ∧ P̄ ⊄ PSD`: a non-PSD `M1 ∈ P̄` moves into
`int P̄` as `M1 + s M0` with `M0 ∈ int P̄` and `s > 0` small. No completeness. -/
theorem exists_flat_iff {x y : ι → V3 R} :
    (∃ M, StrictIn x y M ∧ ¬ PSD M) ↔ (∃ M, StrictIn x y M) ∧ ∃ M, InP x y M ∧ ¬ PSD M := by
  constructor
  · rintro ⟨M, hs, hn⟩
    exact ⟨⟨M, hs⟩, M, fun i => Std.le_of_lt (hs i), hn⟩
  · rintro ⟨⟨M0, h0⟩, M1, h1, hn⟩
    have ⟨v, hv⟩ := Classical.not_forall.mp hn
    have hq : 0 < quad M0 v ^ 2 + 1 := by have := OrderedRing.sq_nonneg (a := quad M0 v); grind
    obtain ⟨s, hs0, _, hsb⟩ := exists_small (e := (1 : R)) (by grind)
      (show 0 < -quad M1 v by grind) hq
    refine ⟨lin M1 M0 (-s), fun i => ?_, fun h => ?_⟩
    · rw [u_lin]; have := h1 i; have := OrderedRing.mul_pos hs0 (h0 i); grind
    · have := h v; rw [quad_lin] at this
      -- `s q ≤ s (q² + 1) − s (q² − q + 1) < −Q₁(v)`
      have := OrderedRing.mul_pos hs0
        (show 0 < quad M0 v ^ 2 - quad M0 v + 1 by
          have := OrderedRing.sq_nonneg (a := 2 * quad M0 v - 1); grind)
      grind

end F14
