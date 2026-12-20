import F14.Defs

/-!
# The L4 certificate excludes witnesses (node ALT)

`L4 b p`: weights `μ ≥ 0` with `S(μ) = Σ_i μ_i T_i ≻ 0`. For a positive definite `M`,
`⟨M, S(μ)⟩ = −Σ_i μ_i u_i(M)` is positive (`inner_pos`, by an explicit LDLᵀ identity for `M`),
so some link with `μ_i > 0` has `u_i(M) < 0`, i.e. `r_i(M) < 1` (`L4.dual`). Hence no witness
metric exists (`not_witness_of_L4`). No thin theorem and no completeness are used.
-/

namespace F14
open Lean.Grind Std

variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]
variable {ι : Type}

/-- The trace pairing `⟨M,S⟩ = tr(MS)`. -/
def inner (M S : S3 R) : R :=
  M.a*S.a + 2*M.b*S.b + 2*M.c*S.c + M.d*S.d + 2*M.e*S.e + M.f*S.f

/-- `⟨M, T⟩ = −u M x y`: the pairing with `T_i` is the link functional up to sign. -/
theorem inner_linkT (M : S3 R) (x y : V3 R) : inner M (linkT x y) = -u M x y := by
  simp only [inner, linkT, u, quad, bil, dot, mulVec]; grind

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
/-- The pairing is linear in its second argument. -/
theorem inner_maddSmul (M A B : S3 R) (c : R) :
    inner M (maddSmul A c B) = inner M A + c * inner M B := by
  simp only [inner, maddSmul]; grind

/-- `⟨M, S(μ)⟩ = −Σ_i μ_i u_i(M)`. -/
theorem inner_smu (M : S3 R) (L : List ι) (μ : ι → R) (x y : ι → V3 R) :
    inner M (smu L μ x y) = -(L.map fun i => μ i * u M (x i) (y i)).sum := by
  induction L with
  | nil => simp only [smu, List.foldr_nil, inner, List.map_nil, List.sum_nil]; grind
  | cons j L ih =>
    simp only [smu, List.foldr_cons, List.map_cons, List.sum_cons] at ih ⊢
    rw [inner_maddSmul, ih, inner_linkT]; grind

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
/-- LDLᵀ of `M = [[a,b,c],[b,d,e],[c,e,f]]` paired with `S`, with `m₂ = ad − b²`:
`a m₂ ⟨M,S⟩ = m₂ Q_S(a,b,c) + Q_S(0, m₂, ae − bc) + a det M · Q_S(0,0,1)`. -/
theorem inner_ldl (M S : S3 R) :
    M.a * (M.a*M.d - M.b^2) * inner M S =
      (M.a*M.d - M.b^2) * quad S ⟨M.a, M.b, M.c⟩ +
      quad S ⟨0, M.a*M.d - M.b^2, M.a*M.e - M.b*M.c⟩ + M.a * det M * quad S ⟨0, 0, 1⟩ := by
  simp only [inner, quad, bil, dot, mulVec, det]; grind

/-- `⟨M,S⟩ > 0` for positive definite `M` and `S`. -/
theorem inner_pos {M S : S3 R} (hM : PosDef M) (hS : PosDef S) : 0 < inner M S := by
  obtain ⟨ha, h2, hd⟩ := hM.minors
  have := OrderedRing.mul_nonneg (Std.le_of_lt h2) (hS.psd ⟨M.a, M.b, M.c⟩)
  have := hS.psd ⟨0, M.a*M.d - M.b^2, M.a*M.e - M.b*M.c⟩
  have := OrderedRing.mul_pos (OrderedRing.mul_pos ha hd)
    (hS ⟨0, 0, 1⟩ (Or.inr (Or.inr (by grind))))
  exact pos_of_mul_pos (OrderedRing.mul_pos ha h2) (by rw [inner_ldl]; grind)

private theorem exists_neg_of_sum_neg (L : List ι) (f : ι → R) (h : (L.map f).sum < 0) :
    ∃ i ∈ L, f i < 0 := by
  induction L with
  | nil => simp only [List.map_nil, List.sum_nil] at h; grind
  | cons j L ih =>
    simp only [List.map_cons, List.sum_cons] at h
    by_cases hj : f j < 0
    · exact ⟨j, by simp, hj⟩
    · obtain ⟨i, hi, hf⟩ := ih (by grind)
      exact ⟨i, List.mem_cons_of_mem j hi, hf⟩

/-- **L4, dual form.** With an L4 certificate `μ`, every positive definite metric has a link
with `μ_i > 0` and `u_i(M) < 0`, i.e. link ratio `r_i(M) < 1`. -/
theorem L4.dual {n : Nat} {b : Fin (n+1) → V3 R} {p : Fin (n+1) → Fin (n+1)} (h : L4 b p) :
    ∃ μ : Fin n → R, (∀ i, 0 ≤ μ i) ∧
      ∀ M : S3 R, PosDef M → ∃ i, 0 < μ i ∧ u M (ch b i) (pa b p i) < 0 := by
  obtain ⟨μ, hμ, hS⟩ := h
  refine ⟨μ, hμ, fun M hM => ?_⟩
  have := inner_pos hM hS
  rw [inner_smu] at this
  obtain ⟨i, _, hi⟩ := exists_neg_of_sum_neg (List.finRange n)
    (fun i => μ i * u M (ch b i) (pa b p i)) (by grind)
  refine ⟨i, ?_, ?_⟩ <;> apply Classical.byContradiction <;> intro hn
  · have : μ i = 0 := by have := hμ i; grind
    grind
  · have := OrderedRing.mul_nonneg (hμ i) (show 0 ≤ u M (ch b i) (pa b p i) by grind)
    grind

/-- **ALT.** An L4 certificate excludes every witness metric. -/
theorem not_witness_of_L4 {n : Nat} {b : Fin (n+1) → V3 R} {p : Fin (n+1) → Fin (n+1)}
    (h : L4 b p) : ¬ HasWitness b p := by
  rintro ⟨M0, hM0, h0⟩
  obtain ⟨μ, _, hμ⟩ := h.dual
  obtain ⟨i, _, hi⟩ := hμ M0 hM0
  have := h0 i
  grind

end F14
