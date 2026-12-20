import F14.Defs

/-!
# Perturbing thin metrics: rank two, inflation, flattening, and NONTHIN ⇒ TH

A *thin metric* (`ThinMetric`) is a singular PSD metric with all links `> 1`. Three small
perturbations of a thin metric `M` keep all links `> 1` (finitely many links, `small_eps`):

* `M + ε ggᵀ` (`g = w × M x₀`, `w ∈ ker M`) has rank exactly two (`rank_two_perturb`), so the
  rank-two thin theorem `Thin2` is equivalent to `Thin` (`thin_of_thin2`);
* `M − ε wwᵀ` lies in `int P̄` and is not PSD (`exists_flat_of_thinMetric`): a thin metric is a
  C″ certificate, with no witness metric needed;
* `M + εI` is positive definite (`inflate`). Hence a thin metric is a limit of witness metrics
  with all links `> 1` whose width tends to `0`. This gives node **E1** (`thin_of_no_witness`:
  the thin theorem is necessary for X13) and node **N1** (`thin_of_nonthin`: NONTHIN implies
  the thin theorem).

No completeness is used in this file.
-/

namespace F14
open Lean.Grind Std

variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

/-- `M + ε ggᵀ`. -/
def addOuter (M : S3 R) (g : V3 R) (ε : R) : S3 R :=
  ⟨M.a + ε*g.x*g.x, M.b + ε*g.x*g.y, M.c + ε*g.x*g.z,
   M.d + ε*g.y*g.y, M.e + ε*g.y*g.z, M.f + ε*g.z*g.z⟩

/-- `M + e·I`. -/
def addI (M : S3 R) (e : R) : S3 R := ⟨M.a + e, M.b, M.c, M.d + e, M.e, M.f + e⟩

section Identities
omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

theorem bil_addOuter (M : S3 R) (g : V3 R) (ε : R) (v w : V3 R) :
    bil (addOuter M g ε) v w = bil M v w + ε * dot g v * dot g w := by
  simp only [bil, dot, mulVec, addOuter]; grind

theorem mulVec_addOuter (M : S3 R) (g : V3 R) (ε : R) (w : V3 R) :
    mulVec (addOuter M g ε) w =
      ⟨(mulVec M w).x + ε*dot g w*g.x, (mulVec M w).y + ε*dot g w*g.y,
       (mulVec M w).z + ε*dot g w*g.z⟩ := by
  simp only [dot, mulVec, addOuter, V3.mk.injEq]; grind

theorem quad_addI (M : S3 R) (e : R) (v : V3 R) :
    quad (addI M e) v = quad M v + e * norm2 v := by
  simp only [quad, bil, dot, mulVec, addI, norm2]; grind

theorem u_addI (M : S3 R) (e : R) (x y : V3 R) :
    u (addI M e) x y = u M x y + e * (dot x y - norm2 x) := by
  simp only [u, quad, bil, dot, mulVec, addI, norm2]; grind

end Identities

/-- **Rank-two perturbation.** A thin metric `M` (at least one link) becomes, after adding
`ε ggᵀ` with `g = w × M x₀` (`w` a kernel vector), a thin metric of rank exactly two. -/
theorem rank_two_perturb {n : Nat} {x y : Fin (n+1) → V3 R} {M : S3 R}
    (hT : ThinMetric x y M) : ∃ M', ThinMetric x y M' ∧ RankGe2 M' := by
  obtain ⟨hM, ⟨w, hw, hMw⟩, hl⟩ := hT
  obtain ⟨r, hr⟩ : ∃ r, r = mulVec M (x 0) := ⟨_, rfl⟩
  obtain ⟨g, hg⟩ : ∃ g, g = cross w r := ⟨_, rfl⟩
  have hq0 := (hl 0).1
  have hwr : dot w r = 0 := by
    have := bil_comm M w (x 0)
    rw [hMw] at this
    simp only [bil, dot] at this
    rw [hr]; simp only [dot]; grind
  have hrn : 0 < norm2 r := by
    have hd : dot (x 0) r = quad M (x 0) := by rw [hr]; rfl
    have := dot_sq_le (x 0) r
    have := OrderedRing.mul_pos hq0 hq0
    have := norm2_nonneg r
    apply Classical.byContradiction
    intro hn
    have : norm2 r = 0 := by grind
    grind
  have hgn : 0 < norm2 g := by
    rw [hg, lagrange, hwr]
    have := OrderedRing.mul_pos (norm2_pos hw) hrn
    grind
  obtain ⟨e, he, hsm⟩ := small_eps (List.finRange (n+1)) (fun i => u M (x i) (y i))
    (fun i => dot g (x i) * (dot g (y i) - dot g (x i))) (fun i _ => (hl i).2)
  have hq : ∀ v, quad (addOuter M g e) v = quad M v + e * dot g v ^ 2 := fun v => by
    simp only [quad]; rw [bil_addOuter]; grind
  refine ⟨addOuter M g e, ⟨fun v => ?_, ⟨w, hw, ?_⟩, fun i => ⟨?_, ?_⟩⟩, ⟨x 0, g, ?_⟩⟩
  · rw [hq]
    have := OrderedRing.mul_nonneg (Std.le_of_lt he) (OrderedRing.sq_nonneg (a := dot g v))
    have := hM v
    grind
  · have hgw : dot g w = 0 := by rw [hg]; exact dot_cross_left w r
    rw [mulVec_addOuter, hMw, hgw]
    simp only [V3.mk.injEq]; grind
  · rw [hq]
    have := OrderedRing.mul_nonneg (Std.le_of_lt he) (OrderedRing.sq_nonneg (a := dot g (x i)))
    have := (hl i).1
    grind
  · have := hsm e he (by grind) i (List.mem_finRange i)
    simp only [u, quad] at this ⊢
    rw [bil_addOuter, bil_addOuter]
    grind
  · -- Gram determinant on `(x₀, g)` is at least `ε q₀ |g|⁴`, since `x₀ᵀMg = r·g = 0`
    have hb : bil M (x 0) g = 0 := by
      rw [bil_comm, ← hr, dot_comm, hg]; exact dot_cross_right w r
    simp only [quad]
    rw [bil_addOuter, bil_addOuter, bil_addOuter, hb, dot_self]
    have h1 := OrderedRing.mul_pos (OrderedRing.mul_pos he hq0) (OrderedRing.mul_pos hgn hgn)
    have hMg := hM g
    have h2 := OrderedRing.mul_nonneg (Std.le_of_lt hq0) hMg
    have h3 := OrderedRing.mul_nonneg (OrderedRing.mul_nonneg (Std.le_of_lt he)
      (OrderedRing.sq_nonneg (a := dot g (x 0)))) hMg
    simp only [quad] at h1 hMg h2 h3
    grind

/-- The rank-two thin theorem implies the thin theorem. -/
theorem thin_of_thin2 {n : Nat} {x y : Fin (n+1) → V3 R} (h2 : Thin2 x y) : Thin x y :=
  fun ⟨_, hT⟩ => h2 (rank_two_perturb hT)

/-- **A thin metric is a C″ certificate.** For a thin metric `M` with kernel vector `w`,
`M − ε wwᵀ` lies in `int P̄` for small `ε > 0` and is not PSD (`wᵀ(M − ε wwᵀ)w = −ε|w|⁴`). -/
theorem exists_flat_of_thinMetric {n : Nat} {x y : Fin n → V3 R} {M : S3 R}
    (hT : ThinMetric x y M) : ∃ M', StrictIn x y M' ∧ ¬ PSD M' := by
  obtain ⟨-, ⟨w, hw, hMw⟩, hl⟩ := hT
  obtain ⟨e, he, hsm⟩ := small_eps (List.finRange n) (fun i => u M (x i) (y i))
    (fun i => -(dot w (x i) * (dot w (y i) - dot w (x i)))) (fun i _ => (hl i).2)
  refine ⟨addOuter M w (-e), fun i => ?_, fun hp => ?_⟩
  · have := hsm e he (by grind) i (List.mem_finRange i)
    simp only [u, quad] at this ⊢
    rw [bil_addOuter, bil_addOuter]; grind
  · have h1 := hp w
    simp only [quad] at h1
    rw [bil_addOuter, dot_self] at h1
    have hq : bil M w w = 0 := by rw [bil, hMw]; simp only [dot]; grind
    have := OrderedRing.mul_pos he (OrderedRing.mul_pos (norm2_pos hw) (norm2_pos hw))
    grind

/-- **Inflation.** A PSD metric with all links `> 1` is, after adding `s·I` for every
`0 < s ≤ e`, positive definite with all links `> 1`. -/
theorem inflate {n : Nat} {x y : Fin n → V3 R} {M : S3 R} (hM : PSD M) (hl : AllLinks x y M) :
    ∃ e, 0 < e ∧ ∀ s, 0 < s → s ≤ e → PosDef (addI M s) ∧ AllLinks x y (addI M s) := by
  obtain ⟨e, he, hsm⟩ := small_eps (List.finRange n) (fun i => u M (x i) (y i))
    (fun i => dot (x i) (y i) - norm2 (x i)) (fun i _ => (hl i).2)
  refine ⟨e, he, fun s h0 h1 => ⟨fun v hv => ?_, fun i => ⟨?_, ?_⟩⟩⟩
  · rw [quad_addI]; have := hM v; have := OrderedRing.mul_pos h0 (norm2_pos hv); grind
  · rw [quad_addI]; have := (hl i).1
    have := OrderedRing.mul_nonneg (Std.le_of_lt h0) (norm2_nonneg (x i)); grind
  · rw [u_addI]; exact hsm s h0 h1 i (List.mem_finRange i)

/-- **Node E1: the thin theorem is necessary.** If no positive definite metric has all links
`> 1`, then no thin metric exists. -/
theorem thin_of_no_witness {n : Nat} {x y : Fin n → V3 R}
    (h : ¬ ∃ M0, PosDef M0 ∧ AllLinks x y M0) : Thin x y := fun ⟨_, hM, _, hl⟩ =>
  have ⟨e, he, hs⟩ := inflate hM hl
  h ⟨_, hs e he (by grind)⟩

/-- **Node N1: NONTHIN gives the thin theorem.** If every row of the links occurs among the
rows `z` and the orbit form of NONTHIN holds with a constant `c2 ≥ 0`, then no thin metric
exists.

Proof: for a thin metric `M` with kernel vector `w`, the inflated metrics `M + sI` are witness
metrics with eigenpair `(s, w)`; NONTHIN at the row `x₀` gives
`q₀(M) |w|² < c2 · s · (z_j·w)² ≤ c2 · s · B |w|²`, false for small `s`. -/
theorem thin_of_nonthin {m n : Nat} {c2 : R} (hc : 0 ≤ c2) {z : Fin m → V3 R}
    {x y : Fin (n+1) → V3 R} (hz : ∀ i, ∃ k, z k = x i) (hnt : Nonthin c2 z x y) :
    Thin x y := by
  rintro ⟨M, hM, ⟨w, hw, hMw⟩, hl⟩
  obtain ⟨e, he, hs⟩ := inflate hM hl
  obtain ⟨B, hB⟩ := exists_upper (List.finRange m) fun j => norm2 (z j)
  obtain ⟨k0, hk⟩ := hz 0
  have hq0 := (hl 0).1
  have hB0 : 0 ≤ B := by have := norm2_nonneg (z k0); have := hB k0 (List.mem_finRange k0); grind
  have hcb : 0 < c2 * B + 1 := by have := OrderedRing.mul_nonneg hc hB0; grind
  obtain ⟨s, hs0, hse, hsd⟩ := exists_small he hq0 hcb
  obtain ⟨hpd, hal⟩ := hs s hs0 hse
  have hmw : mulVec (addI M s) w = smul s w := by
    simp only [mulVec, V3.mk.injEq] at hMw
    simp only [mulVec, addI, smul, V3.mk.injEq]
    grind
  obtain ⟨j, hj⟩ := hnt _ s w hpd hal hw hmw k0
  rw [quad_addI, hk] at hj
  have hn := norm2_pos hw
  have hcs0 : 0 ≤ c2 * s := OrderedRing.mul_nonneg hc (Std.le_of_lt hs0)
  have := OrderedRing.mul_nonneg hcs0
    (show 0 ≤ norm2 (z j) * norm2 w - dot (z j) w ^ 2 by have := dot_sq_le (z j) w; grind)
  have := OrderedRing.mul_nonneg (OrderedRing.mul_nonneg hcs0 (Std.le_of_lt hn))
    (show 0 ≤ B - norm2 (z j) by have := hB j (List.mem_finRange j); grind)
  have := OrderedRing.mul_nonneg
    (OrderedRing.mul_nonneg (Std.le_of_lt hs0) (norm2_nonneg (x 0))) (Std.le_of_lt hn)
  have := OrderedRing.mul_nonneg (show 0 ≤ quad M (x 0) - s * (c2 * B + 1) by grind)
    (Std.le_of_lt hn)
  have := OrderedRing.mul_pos hs0 hn
  grind

end F14
