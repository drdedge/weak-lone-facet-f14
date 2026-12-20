import Std

/-!
# Vectors and symmetric 3×3 forms over an ordered field

Everything is written out in coordinates over an arbitrary linearly ordered field `R`
(Lean's `Field`, `OrderedRing`, `IsLinearOrder`, `LawfulOrderLT`), with Std only.

* `V3 R`, `S3 R`: vectors and symmetric matrices `[[a,b,c],[b,d,e],[c,e,f]]`.
* `bil M x y = xᵀMy`, `quad M x = xᵀMx`, `dot`, `norm2`, `cross`.
* `PSD`, `PosDef`: the pointwise definitions (no eigenvalues).
* Quantitative definiteness: the leading minors of a positive definite form are positive
  (`PosDef.minors`), coercivity `det M · |v|² ≤ σ₂(M) · Q(v)` (`coercive`), and the
  explicit step `perturb` that replaces "positive definite is open".
* `small_eps`: finitely many affine functions positive at `0` stay positive near `0`.
* `Complete`: the least-upper-bound property, the only analytic input of the library (used by
  Lemma C″ alone; discharged over `ℝ` in `real/F14Real.lean`).
-/

namespace F14
open Lean.Grind Std

/-- A vector of `R³`. -/
structure V3 (R : Type) where
  x : R
  y : R
  z : R

/-- The symmetric matrix `[[a,b,c],[b,d,e],[c,e,f]]`. -/
structure S3 (R : Type) where
  a : R
  b : R
  c : R
  d : R
  e : R
  f : R

variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

/-- `M v`. -/
def mulVec (M : S3 R) (v : V3 R) : V3 R :=
  ⟨M.a*v.x + M.b*v.y + M.c*v.z, M.b*v.x + M.d*v.y + M.e*v.z, M.c*v.x + M.e*v.y + M.f*v.z⟩

/-- The Euclidean inner product `v·w`. -/
def dot (v w : V3 R) : R := v.x*w.x + v.y*w.y + v.z*w.z
/-- `|v|²`. -/
def norm2 (v : V3 R) : R := v.x^2 + v.y^2 + v.z^2
/-- The bilinear form `xᵀMy`. -/
def bil (M : S3 R) (x y : V3 R) : R := dot x (mulVec M y)
/-- The quadratic form `Q_M(x) = xᵀMx`. -/
def quad (M : S3 R) (x : V3 R) : R := bil M x x
/-- `c·v`. -/
def smul (c : R) (v : V3 R) : V3 R := ⟨c * v.x, c * v.y, c * v.z⟩
/-- The cross product `v × w`. -/
def cross (v w : V3 R) : V3 R :=
  ⟨v.y*w.z - v.z*w.y, v.z*w.x - v.x*w.z, v.x*w.y - v.y*w.x⟩
/-- The point `M - t N` of the ray from `M` in direction `-N`. -/
def lin (M N : S3 R) (t : R) : S3 R :=
  ⟨M.a - t*N.a, M.b - t*N.b, M.c - t*N.c, M.d - t*N.d, M.e - t*N.e, M.f - t*N.f⟩

/-- `v ≠ 0`. -/
def Nonzero (v : V3 R) : Prop := v.x ≠ 0 ∨ v.y ≠ 0 ∨ v.z ≠ 0
/-- Positive semidefinite: `vᵀMv ≥ 0` for every `v`. -/
def PSD (M : S3 R) : Prop := ∀ v, 0 ≤ quad M v
/-- Positive definite: `vᵀMv > 0` for every `v ≠ 0`. -/
def PosDef (M : S3 R) : Prop := ∀ v, Nonzero v → 0 < quad M v

/-- Trace `σ₁`. -/
def tr (M : S3 R) : R := M.a + M.d + M.f
/-- Second elementary symmetric function `σ₂` (sum of principal 2×2 minors). -/
def sig2 (M : S3 R) : R := (M.a*M.d - M.b^2) + (M.a*M.f - M.c^2) + (M.d*M.f - M.e^2)
/-- Determinant `σ₃`. -/
def det (M : S3 R) : R :=
  M.a*(M.d*M.f - M.e^2) - M.b*(M.b*M.f - M.c*M.e) + M.c*(M.b*M.e - M.c*M.d)
/-- Squared Frobenius norm. -/
def fro (N : S3 R) : R := N.a^2 + 2*N.b^2 + 2*N.c^2 + N.d^2 + 2*N.e^2 + N.f^2

/-- The least-upper-bound property: every nonempty set bounded above has a supremum. False over
`ℚ`, true over `ℝ` (`F14.complete_real`). -/
def Complete (R : Type) [LE R] : Prop :=
  ∀ P : R → Prop, (∃ x, P x) → (∃ b, ∀ x, P x → x ≤ b) →
    ∃ s, (∀ x, P x → x ≤ s) ∧ (∀ b, (∀ x, P x → x ≤ b) → s ≤ b)

/-! ## Ring identities (valid in any field) -/

section Identities
omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

theorem quad_lin (M N : S3 R) (t : R) (v : V3 R) :
    quad (lin M N t) v = quad M v - t * quad N v := by
  simp only [quad, bil, dot, mulVec, lin]; grind

theorem lin_lin (M N : S3 R) (t s : R) (v : V3 R) :
    quad (lin (lin M N t) N s) v = quad (lin M N (t+s)) v := by
  simp only [quad_lin]; grind

theorem bil_comm (M : S3 R) (v w : V3 R) : bil M v w = dot (mulVec M v) w := by
  simp only [bil, dot, mulVec]; grind

theorem dot_comm (v w : V3 R) : dot v w = dot w v := by simp only [dot]; grind

theorem dot_self (v : V3 R) : dot v v = norm2 v := by simp only [dot, norm2]; grind

/-- Expansion of `Q(r y - s x)`. -/
theorem quad_comb (M : S3 R) (x y : V3 R) (r s : R) :
    quad M ⟨r*y.x - s*x.x, r*y.y - s*x.y, r*y.z - s*x.z⟩ =
      r^2 * quad M y - 2*r*s*bil M x y + s^2 * quad M x := by
  simp only [quad, bil, dot, mulVec]; grind

/-- Lagrange's identity `|v × w|² = |v|²|w|² - (v·w)²`. -/
theorem lagrange (v w : V3 R) : norm2 (cross v w) = norm2 v * norm2 w - dot v w ^ 2 := by
  simp only [norm2, cross, dot]; grind

theorem dot_cross_left (v w : V3 R) : dot (cross v w) v = 0 := by
  simp only [cross, dot]; grind

theorem dot_cross_right (v w : V3 R) : dot (cross v w) w = 0 := by
  simp only [cross, dot]; grind

/-- Cayley–Hamilton in the form `σ₂ Q(v) - σ₃ |v|² = σ₁ |Mv|² - Q(Mv)`. -/
theorem cayley_hamilton (M : S3 R) (v : V3 R) :
    sig2 M * quad M v - det M * norm2 v =
      tr M * norm2 (mulVec M v) - quad M (mulVec M v) := by
  simp only [sig2, det, tr, norm2, quad, bil, dot, mulVec]; grind

/-- `M v = (vᵀMe₁, vᵀMe₂, vᵀMe₃)`. -/
theorem mulVec_eq (M : S3 R) (w : V3 R) :
    mulVec M w = ⟨bil M w ⟨1,0,0⟩, bil M w ⟨0,1,0⟩, bil M w ⟨0,0,1⟩⟩ := by
  simp only [bil, dot, mulVec, V3.mk.injEq]; grind

end Identities

/-! ## Scalar positivity -/

/-- `0 < a` and `0 < a b` give `0 < b`. -/
theorem pos_of_mul_pos {a b : R} (ha : 0 < a) (h : 0 < a*b) : 0 < b := by
  rcases OrderedRing.mul_pos_iff.mp h with h | h <;> grind

/-- `0 < a` gives `0 < a⁻¹`. -/
theorem inv_pos_of_pos {a : R} (ha : 0 < a) : 0 < a⁻¹ := pos_of_mul_pos ha (by grind)

/-- `a ≠ 0` gives `0 < a²`. -/
theorem sq_pos_of_ne {a : R} (h : a ≠ 0) : 0 < a^2 := by
  by_cases hp : 0 < a
  · have := OrderedRing.mul_pos hp hp; grind
  · have := OrderedRing.mul_pos_of_neg_of_neg (show a < 0 by grind) (show a < 0 by grind); grind

/-- For `0 < e`, `0 < a`, `0 < b` there is `0 < s ≤ e` with `s·b ≤ a`. -/
theorem exists_small {e a b : R} (he : 0 < e) (ha : 0 < a) (hb : 0 < b) :
    ∃ s, 0 < s ∧ s ≤ e ∧ s * b ≤ a := by
  have hd : 0 < a * b⁻¹ := OrderedRing.mul_pos ha (inv_pos_of_pos hb)
  have key : ∀ s, s ≤ a * b⁻¹ → s * b ≤ a := fun s hs => by
    have := OrderedRing.mul_le_mul_of_nonneg_right hs (Std.le_of_lt hb); grind
  by_cases h : e ≤ a * b⁻¹
  · exact ⟨e, he, by grind, key e h⟩
  · exact ⟨_, hd, by grind, key _ (by grind)⟩

/-- A finite list of values has an upper bound. -/
theorem exists_upper {ι : Type} (L : List ι) (f : ι → R) : ∃ B, ∀ j ∈ L, f j ≤ B := by
  induction L with
  | nil => exact ⟨0, by simp⟩
  | cons a L ih =>
    obtain ⟨B, hB⟩ := ih
    by_cases h : f a ≤ B
    · exact ⟨B, by simp only [List.mem_cons, forall_eq_or_imp]; exact ⟨h, hB⟩⟩
    · exact ⟨f a, by
        simp only [List.mem_cons, forall_eq_or_imp]
        exact ⟨by grind, fun j hj => by have := hB j hj; grind⟩⟩

/-- **Small steps.** Finitely many affine functions `a i + s·c i` that are positive at `s = 0`
stay positive for all `0 < s ≤ e`, for some `e > 0`. -/
theorem small_eps {ι : Type} (L : List ι) (a c : ι → R) (ha : ∀ i ∈ L, 0 < a i) :
    ∃ e, 0 < e ∧ ∀ s, 0 < s → s ≤ e → ∀ i ∈ L, 0 < a i + s * c i := by
  induction L with
  | nil => exact ⟨1, by grind, by simp⟩
  | cons j L ih =>
    obtain ⟨e, he, hs⟩ := ih fun i hi => ha i (List.mem_cons_of_mem j hi)
    have haj := ha j (by simp)
    have hq : 0 < 1 + c j ^ 2 := by have := OrderedRing.sq_nonneg (a := c j); grind
    obtain ⟨e', he', hee, hea⟩ := exists_small he haj hq
    refine ⟨e', he', fun s h0 h1 i hi => ?_⟩
    rcases List.mem_cons.mp hi with rfl | hi
    · -- `s c ≥ -s (1 + c²) ≥ -a`, because `1 + c + c² > 0`
      have := OrderedRing.mul_pos h0
        (show 0 < 1 + c i + c i ^ 2 by have := OrderedRing.sq_nonneg (a := 2 * c i + 1); grind)
      have := OrderedRing.mul_le_mul_of_nonneg_right h1 (Std.le_of_lt hq)
      grind
    · exact hs s h0 (by grind) i hi

/-- `|v|² ≥ 0`. -/
theorem norm2_nonneg (v : V3 R) : 0 ≤ norm2 v := by
  have := OrderedRing.sq_nonneg (a := v.x); have := OrderedRing.sq_nonneg (a := v.y)
  have := OrderedRing.sq_nonneg (a := v.z); simp only [norm2]; grind

/-- `|v|² > 0` for `v ≠ 0`. -/
theorem norm2_pos {v : V3 R} (h : Nonzero v) : 0 < norm2 v := by
  have := OrderedRing.sq_nonneg (a := v.x); have := OrderedRing.sq_nonneg (a := v.y)
  have := OrderedRing.sq_nonneg (a := v.z); simp only [norm2]
  rcases h with h | h | h <;> (have := sq_pos_of_ne h; grind)

/-- Euclidean Cauchy–Schwarz `(v·w)² ≤ |v|²|w|²`. -/
theorem dot_sq_le (v w : V3 R) : dot v w ^ 2 ≤ norm2 v * norm2 w := by
  have := lagrange v w; have := norm2_nonneg (cross v w); grind

/-! ## Semidefinite forms -/

/-- A PSD form vanishing at `x` is orthogonal to everything at `x`. -/
theorem psd_null {M : S3 R} (hM : PSD M) {x : V3 R} (hx : quad M x = 0) (y : V3 R) :
    bil M x y = 0 := by
  apply Classical.byContradiction
  intro hb
  have h := hM ⟨1*y.x - ((quad M y + 1)/(2*bil M x y))*x.x,
    1*y.y - ((quad M y + 1)/(2*bil M x y))*x.y, 1*y.z - ((quad M y + 1)/(2*bil M x y))*x.z⟩
  rw [quad_comb, hx] at h
  have : 2*((quad M y + 1)/(2*bil M x y))*bil M x y = quad M y + 1 := by grind
  grind

/-- A PSD form with a nonzero null vector is singular: `Q(w) = 0` gives `M w = 0`. -/
theorem psd_kernel {M : S3 R} (hM : PSD M) {w : V3 R} (hw : quad M w = 0) :
    mulVec M w = ⟨0, 0, 0⟩ := by
  rw [mulVec_eq, psd_null hM hw, psd_null hM hw, psd_null hM hw]

/-- Positive definite forms are PSD. -/
theorem PosDef.psd {M : S3 R} (hM : PosDef M) : PSD M := by
  intro v
  by_cases h : Nonzero v
  · exact Std.le_of_lt (hM v h)
  · have hx : v.x = 0 := Classical.byContradiction fun e => h (Or.inl e)
    have hy : v.y = 0 := Classical.byContradiction fun e => h (Or.inr (Or.inl e))
    have hz : v.z = 0 := Classical.byContradiction fun e => h (Or.inr (Or.inr e))
    simp only [quad, bil, dot, mulVec, hx, hy, hz]; grind

/-- For PSD `M`, `Q(v) ≤ tr M · |v|²`: the defect is a sum of three values of `Q`. -/
theorem quad_le_trace {M : S3 R} (hM : PSD M) (v : V3 R) :
    quad M v ≤ tr M * norm2 v := by
  have e : tr M * norm2 v - quad M v = quad M ⟨v.y, -v.x, 0⟩ + quad M ⟨v.z, 0, -v.x⟩ +
      quad M ⟨0, v.z, -v.y⟩ := by
    simp only [tr, norm2, quad, bil, dot, mulVec]; grind
  have := hM ⟨v.y, -v.x, 0⟩; have := hM ⟨v.z, 0, -v.x⟩; have := hM ⟨0, v.z, -v.y⟩
  grind

/-- **Sylvester, easy direction.** The leading minors `a`, `ad - b²`, `det M` of a positive
definite form are positive. -/
theorem PosDef.minors {M : S3 R} (hM : PosDef M) :
    0 < M.a ∧ 0 < M.a*M.d - M.b^2 ∧ 0 < det M := by
  have ha : 0 < M.a := by
    have := hM ⟨1, 0, 0⟩ (Or.inl (by grind)); simp only [quad, bil, dot, mulVec] at this; grind
  have h2 : 0 < M.a*M.d - M.b^2 := by
    have h := hM ⟨-M.b, M.a, 0⟩ (Or.inr (Or.inl (by grind)))
    have e : quad M ⟨-M.b, M.a, 0⟩ = M.a * (M.a*M.d - M.b^2) := by
      simp only [quad, bil, dot, mulVec]; grind
    exact pos_of_mul_pos ha (e ▸ h)
  have h := hM ⟨M.b*M.e - M.c*M.d, M.b*M.c - M.a*M.e, M.a*M.d - M.b^2⟩
    (Or.inr (Or.inr (by grind)))
  have e : quad M ⟨M.b*M.e - M.c*M.d, M.b*M.c - M.a*M.e, M.a*M.d - M.b^2⟩ =
      (M.a*M.d - M.b^2) * det M := by
    simp only [quad, bil, dot, mulVec, det]; grind
  exact ⟨ha, h2, pos_of_mul_pos h2 (e ▸ h)⟩

/-- **Coercivity** of a positive definite form: `det M · |v|² ≤ σ₂(M) · Q(v)`, both positive
(from Cayley–Hamilton and `quad_le_trace` applied to `M v`). -/
theorem coercive {M : S3 R} (hM : PosDef M) :
    0 < det M ∧ 0 < sig2 M ∧ ∀ v, det M * norm2 v ≤ sig2 M * quad M v := by
  have hd := hM.minors.2.2
  have hs : ∀ v, det M * norm2 v ≤ sig2 M * quad M v := fun v => by
    have := cayley_hamilton M v; have := quad_le_trace hM.psd (mulVec M v); grind
  refine ⟨hd, pos_of_mul_pos hM.minors.1 ?_, hs⟩
  have h1 := hs ⟨1, 0, 0⟩
  simp only [norm2, quad, bil, dot, mulVec] at h1
  grind

/-- `2 Q_N(v) ≤ (‖N‖² + 3) |v|²` for any form, by an explicit sum of squares. -/
theorem quad_le_fro (N : S3 R) (v : V3 R) : 2 * quad N v ≤ (fro N + 3) * norm2 v := by
  have e : (fro N + 3) * norm2 v - 2 * quad N v =
      ((N.a*v.x - v.x)^2 + (N.b*v.x - v.y)^2 + (N.c*v.x - v.z)^2 +
       (N.b*v.y - v.x)^2 + (N.d*v.y - v.y)^2 + (N.e*v.y - v.z)^2 +
       (N.c*v.z - v.x)^2 + (N.e*v.z - v.y)^2 + (N.f*v.z - v.z)^2) +
      ((N.a^2 + N.b^2 + N.c^2) * (v.y^2 + v.z^2) +
       (N.b^2 + N.d^2 + N.e^2) * (v.x^2 + v.z^2) +
       (N.c^2 + N.e^2 + N.f^2) * (v.x^2 + v.y^2)) := by
    simp only [fro, norm2, quad, bil, dot, mulVec]; grind
  have h : 0 ≤ (fro N + 3) * norm2 v - 2 * quad N v := by
    rw [e]
    have add_nonneg : ∀ {a b : R}, 0 ≤ a → 0 ≤ b → 0 ≤ a + b := fun _ _ => by grind
    repeat' first | apply add_nonneg | apply OrderedRing.mul_nonneg | exact OrderedRing.sq_nonneg
  grind

/-- **Positive definite is open, quantitatively.** `M - s N` is PSD for
`s = 2 det M / (σ₂(M) (‖N‖² + 3)) > 0`. -/
theorem perturb {M : S3 R} (hM : PosDef M) (N : S3 R) : ∃ s : R, 0 < s ∧ PSD (lin M N s) := by
  obtain ⟨hd, hs, hc⟩ := coercive hM
  have hF : 0 < fro N + 3 := by
    have := OrderedRing.sq_nonneg (a := N.a); have := OrderedRing.sq_nonneg (a := N.b)
    have := OrderedRing.sq_nonneg (a := N.c); have := OrderedRing.sq_nonneg (a := N.d)
    have := OrderedRing.sq_nonneg (a := N.e); have := OrderedRing.sq_nonneg (a := N.f)
    simp only [fro]; grind
  have hSF := OrderedRing.mul_pos hs hF
  refine ⟨2 * det M * (sig2 M * (fro N + 3))⁻¹,
    OrderedRing.mul_pos (by grind) (inv_pos_of_pos hSF), fun v => ?_⟩
  rw [quad_lin]
  have h1 := OrderedRing.mul_le_mul_of_nonneg_left (quad_le_fro N v) (Std.le_of_lt hd)
  have h2 := OrderedRing.mul_le_mul_of_nonneg_left (hc v) (Std.le_of_lt hF)
  have h3 : (2 * det M * (sig2 M * (fro N + 3))⁻¹ * quad N v) * (sig2 M * (fro N + 3)) ≤
      quad M v * (sig2 M * (fro N + 3)) := by
    have : (2 * det M * (sig2 M * (fro N + 3))⁻¹ * quad N v) * (sig2 M * (fro N + 3)) =
        det M * (2 * quad N v) := by grind
    grind
  have := (Field.IsOrdered.mul_le_mul_iff_of_pos_right hSF).mp h3
  grind

end F14
