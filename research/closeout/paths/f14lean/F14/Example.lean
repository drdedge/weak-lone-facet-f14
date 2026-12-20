import F14.Top

/-!
# Non-vacuity checks over ℚ

Each definition and hypothesis shape of the chain is shown to be neither trivially true nor
trivially false on small row arrays, so no conditional theorem holds for a vacuous reason.

* `ex1` (rows `b₀ = (2,0,0)`, `b₁ = (1,0,0)`, one link): in the bridge frame (`LinksGeOne`), so
  it has a witness metric (`M0 = I`); `M = diag(1,−1,0) ∈ int P̄` is not PSD, so it is
  `Flattenable` (CPP kind, not WITNESS kind). Lemma C″ predicts a thin metric on the segment
  from `I` to `M`; `diag(2,0,1)` is one, of rank two, so `Thin2` fails; `Nonthin` fails for
  every `c2`.
* `ex2` (the simplex `b₀ = (−1,−1,−1)`, `e₁, e₂, e₃`, every parent the root): not in the bridge
  frame; `S(1,1,1) = I + J ≻ 0`, so `L4` holds, and hence `¬ HasWitness`, `Thin2` and
  `Nonthin`; it is still `Flattenable` (`M = −I`), so a C″ certificate alone excludes nothing.
* `fmin_hypotheses_consistent`: the hypotheses of `fmin_eq_14` can all hold at once.

Not covered: an orbit of WITNESS kind (`int P̄ ≠ ∅`, `P̄ ⊆ PSD`; `paths/cpp` lists exact ones,
none small), and an orbit where `Nonthin` holds together with a witness metric (that would itself
be a quantitative thin theorem). `ℚ` is not complete, so `Complete` is not instantiated here
(see `real/F14Real.lean`).
-/

namespace F14.Example
open F14

/-! ## `ex1`: a witness metric and a C″ certificate -/

/-- Rows `b₀ = (2,0,0)`, `b₁ = (1,0,0)`. -/
def b1 : Fin 2 → V3 Rat
  | 0 => ⟨2, 0, 0⟩
  | 1 => ⟨1, 0, 0⟩
/-- The parent map `p(1) = 0`. -/
def p1 : Fin 2 → Fin 2 := fun _ => 0
/-- `diag(1, −1, 0)`, a non-PSD point of `int P̄`. -/
def F1 : S3 Rat := ⟨1, 0, 0, -1, 0, 0⟩
/-- `diag(2, 0, 1)`, a thin metric of rank two. -/
def M1 : S3 Rat := ⟨2, 0, 0, 0, 0, 1⟩

/-- The child row of `ex1`. -/
theorem ch_b1 (i : Fin 1) : ch b1 i = ⟨1, 0, 0⟩ := by match i with | 0 => rfl
/-- The parent row of `ex1`. -/
theorem pa_b1 (i : Fin 1) : pa b1 p1 i = ⟨2, 0, 0⟩ := by match i with | 0 => rfl

/-- `ex1` is in the bridge frame. -/
theorem ex1_linksGeOne : LinksGeOne b1 p1 := fun i => by
  simp only [ch_b1, pa_b1, norm2, dot]; grind

/-- `ex1` has a witness metric (`M0 = I`). -/
theorem ex1_witness : HasWitness b1 p1 := hasWitness_of_rows ex1_linksGeOne

/-- `ex1` has a C″ certificate: `diag(1,−1,0) ∈ int P̄` is not PSD. -/
theorem ex1_flattenable : Flattenable b1 p1 := by
  refine ⟨F1, fun i => ?_, fun h => ?_⟩
  · simp only [ch_b1, pa_b1, u, quad, bil, dot, mulVec, F1]; grind
  · have := h ⟨0, 1, 0⟩
    simp only [quad, bil, dot, mulVec, F1] at this; grind

/-- Hence `ex1` is not of WITNESS kind. -/
theorem ex1_not_witnessKind : ¬ WitnessKind b1 p1 :=
  (flattenable_iff_not_witnessKind.mp ex1_flattenable).2

/-- `diag(2,0,1)` is a thin metric on `ex1`. -/
theorem ex1_thinMetric : ThinMetric (ch b1) (pa b1 p1) M1 := by
  refine ⟨fun v => ?_, ⟨⟨0, 1, 0⟩, Or.inr (Or.inl (by grind)), ?_⟩, fun i => ?_⟩
  · have := Lean.Grind.OrderedRing.sq_nonneg (a := v.x)
    have := Lean.Grind.OrderedRing.sq_nonneg (a := v.z)
    simp only [quad, bil, dot, mulVec, M1]; grind
  · simp only [mulVec, M1, V3.mk.injEq]; grind
  · simp only [ch_b1, pa_b1, u, quad, bil, dot, mulVec, M1]; grind

/-- The thin metric of `ex1` has rank two, so `Thin2` fails there. -/
theorem ex1_not_thin2 : ¬ Thin2 (ch b1) (pa b1 p1) := fun h =>
  h ⟨M1, ex1_thinMetric, ⟨1, 0, 0⟩, ⟨0, 0, 1⟩, by simp only [quad, bil, dot, mulVec, M1]; grind⟩

/-- `Nonthin` fails on `ex1` for every constant (eigenvector `e₂` of `I`). -/
theorem ex1_not_nonthin (c2 : Rat) : ¬ Nonthin c2 b1 (ch b1) (pa b1 p1) := by
  intro h
  obtain ⟨j, hj⟩ := h ident 1 ⟨0, 1, 0⟩ posDef_ident
    (fun i => by simp only [ch_b1, pa_b1, u, quad, bil, dot, mulVec, ident]; grind)
    (Or.inr (Or.inl (by grind))) (by simp only [mulVec, smul, ident, V3.mk.injEq]; grind) 0
  have : dot (b1 j) ⟨0, 1, 0⟩ = 0 := by match j with | 0 | 1 => simp only [b1, dot]; grind
  rw [this] at hj
  simp only [quad, bil, dot, mulVec, norm2, b1, ident] at hj; grind

/-! ## `ex2`: an L4 certificate -/

/-- The simplex: root `b₀ = (−1,−1,−1)`, rows `e₁, e₂, e₃`. -/
def b2 : Fin 4 → V3 Rat
  | 0 => ⟨-1, -1, -1⟩
  | 1 => ⟨1, 0, 0⟩
  | 2 => ⟨0, 1, 0⟩
  | 3 => ⟨0, 0, 1⟩
/-- Every link points to the root. -/
def p2 : Fin 4 → Fin 4 := fun _ => 0
/-- `I + J = [[2,1,1],[1,2,1],[1,1,2]]`. -/
def IJ : S3 Rat := ⟨2, 1, 1, 2, 1, 2⟩
/-- `−I`. -/
def negI : S3 Rat := ⟨-1, 0, 0, -1, 0, -1⟩

theorem ch_b2_0 : ch b2 0 = ⟨1, 0, 0⟩ := rfl
theorem ch_b2_1 : ch b2 1 = ⟨0, 1, 0⟩ := rfl
theorem ch_b2_2 : ch b2 2 = ⟨0, 0, 1⟩ := rfl
theorem pa_b2 (i : Fin 3) : pa b2 p2 i = ⟨-1, -1, -1⟩ := rfl

/-- `I + J` is positive definite: `Q(v) = |v|² + (v_x + v_y + v_z)²`. -/
theorem posDef_IJ : PosDef IJ := fun v hv => by
  have h1 := norm2_pos hv
  have h2 := Lean.Grind.OrderedRing.sq_nonneg (a := v.x + v.y + v.z)
  simp only [quad, bil, dot, mulVec, IJ, norm2] at h1 ⊢; grind

/-- `ex2` has an L4 certificate: `S(1,1,1) = I + J`. -/
theorem ex2_L4 : L4 b2 p2 := by
  refine ⟨fun _ => 1, fun _ => by grind, ?_⟩
  have : smu (List.finRange 3) (fun _ => (1 : Rat)) (ch b2) (pa b2 p2) = IJ := by
    rw [show List.finRange 3 = [0, 1, 2] from rfl]
    simp only [smu, List.foldr_cons, List.foldr_nil, ch_b2_0, ch_b2_1, ch_b2_2, pa_b2,
      maddSmul, linkT, IJ, S3.mk.injEq]
    grind
  rw [this]; exact posDef_IJ

/-- Hence `ex2` has no witness metric. -/
theorem ex2_not_witness : ¬ HasWitness b2 p2 := not_witness_of_L4 ex2_L4

/-- `ex2` is not in the bridge frame. -/
theorem ex2_not_linksGeOne : ¬ LinksGeOne b2 p2 := fun h => by
  have := h 0
  simp only [ch_b2_0, pa_b2, norm2, dot] at this; grind

/-- Hence the thin theorem holds on `ex2` (E1). -/
theorem ex2_thin2 : Thin2 (ch b2) (pa b2 p2) := fun ⟨M, hT, _⟩ =>
  thin_of_x13 ex2_not_witness ⟨M, hT⟩

/-- `Nonthin` holds on `ex2` (vacuously: no witness metric). -/
theorem ex2_nonthin : Nonthin (15129 : Rat) b2 (ch b2) (pa b2 p2) :=
  fun M _ _ hM hl => absurd ⟨M, hM, fun i => Std.le_of_lt (hl i).2⟩ ex2_not_witness

/-- `ex2` is nevertheless `Flattenable` (`−I ∈ int P̄`): RES is only asked on witness orbits. -/
theorem ex2_flattenable : Flattenable b2 p2 := by
  refine ⟨negI, fun i => ?_, fun h => ?_⟩
  · match i with
    | 0 | 1 | 2 =>
      simp only [ch_b2_0, ch_b2_1, ch_b2_2, pa_b2, u, quad, bil, dot, mulVec, negI]; grind
  · have := h ⟨1, 0, 0⟩
    simp only [quad, bil, dot, mulVec, negI] at this; grind

/-! ## The top theorem's hypotheses -/

/-- The hypotheses of `fmin_eq_14` are jointly satisfiable (one 14-facet body, `Adm` empty). -/
theorem fmin_hypotheses_consistent :
    ∃ (facets : Unit → Nat) (Mono : Unit → Prop)
      (Adm : (Fin 13 → V3 Rat) → (Fin 13 → Fin 13) → Prop),
      Setting facets Mono 11 Adm ∧
      (∀ b p, Adm b p → Nonthin (15129 : Rat) b (ch b) (pa b p)) ∧
      (∀ b p, Adm b p → LinksGeOne b p → Flattenable b p) :=
  ⟨fun _ => 14, fun _ => True, fun _ _ => False,
    ⟨⟨(), trivial, rfl⟩, fun _ _ => Nat.le_succ 13,
      fun _ _ h => ((by decide : (14 : Nat) ≠ 13) h).elim⟩,
    fun _ _ h => h.elim, fun _ _ h => h.elim⟩

end F14.Example
