import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.MeasureTheory.Measure.Lebesgue.EqHaar
import Mathlib.MeasureTheory.Integral.Bochner.Basic
import Mathlib.MeasureTheory.Integral.Bochner.Set
import Mathlib.Data.Set.Card
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import F14.Basic
import F14.UpCert

/-!
# Concrete 3-D convex polytopes, facets, centroids, and monostability

We work in `R3 := Fin 3 → ℝ`, which carries the standard 3-D Lebesgue measure
`MeasureTheory.volume = Measure.pi (fun _ => volume)` and the product topology (equivalent to the
Euclidean topology). Explicit bridges `toV3` / `ofV3` relate `R3` to `F14.V3 ℝ`, and `ofUPV3` embeds
integer triples from `UP.V3`.

All geometric predicates on `Polytope` are intrinsic to the set `toSet : Set R3`:
* `polyVol K := MeasureTheory.volume.real K`,
* `centroid K := (polyVol K)⁻¹ • ∫ x in K, x`,
* `IsFacet K F`: `F = {x ∈ K | n·x = c}` for some nonzero supporting `(n, c)` with nonempty
  relative interior in `{x | n·x = c}`,
* `StableFacet K F`: the centroid's foot on the supporting plane lies in the relative interior of
  `F` (boundary contact unstable, matching `F14/Defs.lean`),
* `Polytope.numFacets K := Set.ncard {F | IsFacet K.toSet F}`,
* `Polytope.Mono K`: `centroid K.toSet ∈ interior K.toSet` and exactly one facet is stable.

We also define half-space descriptions `HPoly` and prove that every irredundant H-representation
identifies the facets, interior, `numFacets`, and `Mono` with the polar-row inequalities
`q_j · q_k < |q_k|²` (for stability) and `|q_k|² ≤ q_j · q_k` (for instability), and that every
`Polytope` admits an irredundant H-representation.
-/

namespace LeanGeom

open MeasureTheory Set Filter Topology

/-- Standard 3-space `ℝ³`, carrying 3-D Lebesgue measure `volume`. -/
abbrev R3 := Fin 3 → ℝ

/-- Construct a vector in `ℝ³` from three coordinates. -/
def vec3 (a b c : ℝ) : R3 := ![a, b, c]

@[simp] theorem vec3_0 (a b c : ℝ) : vec3 a b c 0 = a := rfl
@[simp] theorem vec3_1 (a b c : ℝ) : vec3 a b c 1 = b := rfl
@[simp] theorem vec3_2 (a b c : ℝ) : vec3 a b c 2 = c := rfl

theorem r3_ext {x y : R3} (h0 : x 0 = y 0) (h1 : x 1 = y 1) (h2 : x 2 = y 2) : x = y := by
  funext i; fin_cases i <;> assumption

/-- Euclidean dot product in `ℝ³`. -/
def r3Dot (x y : R3) : ℝ := x 0 * y 0 + x 1 * y 1 + x 2 * y 2

/-- Squared Euclidean norm in `ℝ³`. -/
def r3Norm2 (x : R3) : ℝ := x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2

/-- Cross product in `ℝ³`. -/
def r3Cross (x y : R3) : R3 :=
  vec3 (x 1 * y 2 - x 2 * y 1) (x 2 * y 0 - x 0 * y 2) (x 0 * y 1 - x 1 * y 0)

/-- Determinant `x · (y × z)` in `ℝ³`. -/
def r3Det (x y z : R3) : ℝ := r3Dot x (r3Cross y z)

/-- Bridge to `F14.V3 ℝ`. -/
def toV3 (x : R3) : F14.V3 ℝ := ⟨x 0, x 1, x 2⟩

/-- Bridge from `F14.V3 ℝ`. -/
def ofV3 (v : F14.V3 ℝ) : R3 := vec3 v.x v.y v.z

/-- Embed an integer triple `UP.V3` into `ℝ³`. -/
def ofUPV3 (v : UP.V3) : R3 := vec3 (v.1 : ℝ) (v.2.1 : ℝ) (v.2.2 : ℝ)

@[simp] theorem toV3_ofV3 (v : F14.V3 ℝ) : toV3 (ofV3 v) = v := by
  cases v; rfl

@[simp] theorem ofV3_toV3 (x : R3) : ofV3 (toV3 x) = x :=
  r3_ext rfl rfl rfl

theorem f14_dot_toV3 (x y : R3) : F14.dot (toV3 x) (toV3 y) = r3Dot x y := rfl
theorem f14_norm2_toV3 (x : R3) : F14.norm2 (toV3 x) = r3Norm2 x := rfl

theorem f14_dot_ofV3 (x y : F14.V3 ℝ) : r3Dot (ofV3 x) (ofV3 y) = F14.dot x y := rfl
theorem f14_norm2_ofV3 (x : F14.V3 ℝ) : r3Norm2 (ofV3 x) = F14.norm2 x := rfl

theorem f14_nonzero_toV3_iff (x : R3) : F14.Nonzero (toV3 x) ↔ x ≠ 0 := by
  constructor
  · rintro (h | h | h) hx <;> apply h <;> simp [hx, toV3]
  · intro hx
    by_contra h
    simp only [F14.Nonzero, not_or, not_not, toV3] at h
    exact hx (r3_ext h.1 h.2.1 h.2.2)

theorem f14_nonzero_ofV3_iff (v : F14.V3 ℝ) : v ≠ ⟨0, 0, 0⟩ ↔ F14.Nonzero v := by
  cases v with
  | mk x y z =>
    constructor
    · intro h
      by_contra hn
      simp only [F14.Nonzero, not_or, not_not] at hn
      exact h (by simp [hn.1, hn.2.1, hn.2.2])
    · rintro (h | h | h) heq <;> cases heq <;> exact h rfl

theorem r3Dot_eq_sum (x y : R3) : r3Dot x y = ∑ i : Fin 3, x i * y i := by
  simp [r3Dot, Fin.sum_univ_three]

theorem r3Dot_comm (x y : R3) : r3Dot x y = r3Dot y x := by simp [r3Dot]; ring
theorem r3Dot_self (x : R3) : r3Dot x x = r3Norm2 x := by simp [r3Dot, r3Norm2]; ring

theorem r3Dot_zero_right (x : R3) : r3Dot x 0 = 0 := by simp [r3Dot]
theorem r3Dot_zero_left (x : R3) : r3Dot 0 x = 0 := by simp [r3Dot]

theorem r3Dot_add_left (x y z : R3) : r3Dot (x + y) z = r3Dot x z + r3Dot y z := by
  simp [r3Dot]; ring
theorem r3Dot_add_right (x y z : R3) : r3Dot x (y + z) = r3Dot x y + r3Dot x z := by
  simp [r3Dot]; ring
theorem r3Dot_sub_right (x y z : R3) : r3Dot x (y - z) = r3Dot x y - r3Dot x z := by
  simp [r3Dot]; ring
theorem r3Dot_sub_left (x y z : R3) : r3Dot (x - y) z = r3Dot x z - r3Dot y z := by
  simp [r3Dot]; ring
theorem r3Dot_smul_left (c : ℝ) (x y : R3) : r3Dot (c • x) y = c * r3Dot x y := by
  simp [r3Dot]; ring
theorem r3Dot_smul_right (c : ℝ) (x y : R3) : r3Dot x (c • y) = c * r3Dot x y := by
  simp [r3Dot]; ring
theorem r3Dot_neg_right (x y : R3) : r3Dot x (-y) = -r3Dot x y := by
  simp [r3Dot]; ring

theorem r3Norm2_smul (c : ℝ) (x : R3) : r3Norm2 (c • x) = c ^ 2 * r3Norm2 x := by
  simp [r3Norm2]; ring

theorem r3Norm2_nonneg (x : R3) : 0 ≤ r3Norm2 x := by
  simp only [r3Norm2]; positivity

theorem r3Norm2_eq_zero {x : R3} : r3Norm2 x = 0 ↔ x = 0 := by
  constructor
  · intro h
    simp only [r3Norm2] at h
    have h0 : x 0 = 0 := by nlinarith [sq_nonneg (x 1), sq_nonneg (x 2)]
    have h1 : x 1 = 0 := by nlinarith [sq_nonneg (x 0), sq_nonneg (x 2)]
    have h2 : x 2 = 0 := by nlinarith [sq_nonneg (x 0), sq_nonneg (x 1)]
    exact r3_ext h0 h1 h2
  · intro h; simp [h, r3Norm2]

theorem r3Norm2_pos {x : R3} (hx : x ≠ 0) : 0 < r3Norm2 x :=
  lt_of_le_of_ne (r3Norm2_nonneg x) (Ne.symm (mt r3Norm2_eq_zero.mp hx))

theorem r3Lagrange (x y : R3) :
    r3Norm2 (r3Cross x y) = r3Norm2 x * r3Norm2 y - r3Dot x y ^ 2 := by
  simp [r3Norm2, r3Cross, r3Dot]; ring

theorem r3Dot_cross_left (x y : R3) : r3Dot (r3Cross x y) x = 0 := by
  simp [r3Dot, r3Cross]; ring

theorem r3Dot_cross_right (x y : R3) : r3Dot (r3Cross x y) y = 0 := by
  simp [r3Dot, r3Cross]; ring

theorem r3Cross_self (x : R3) : r3Cross x x = 0 :=
  r3_ext (by simp [r3Cross]; ring) (by simp [r3Cross]; ring) (by simp [r3Cross]; ring)

theorem r3Cross_anticomm (x y : R3) : r3Cross x y = -r3Cross y x :=
  r3_ext (by simp [r3Cross]; ring) (by simp [r3Cross]; ring) (by simp [r3Cross]; ring)

theorem r3Dot_cross_comm (x y z : R3) : r3Dot (r3Cross x y) z = r3Dot x (r3Cross y z) := by
  simp [r3Dot, r3Cross]; ring

theorem r3Dot_cross_cycle (x y z : R3) : r3Dot x (r3Cross y z) = r3Dot y (r3Cross z x) := by
  simp [r3Dot, r3Cross]; ring

theorem r3Det_eq_matrix_det (v₁ v₂ v₃ : R3) :
    r3Det v₁ v₂ v₃ = Matrix.det (Matrix.of fun i j : Fin 3 => ![v₁, v₂, v₃] j i) := by
  simp [r3Det, r3Dot, r3Cross, Matrix.det_fin_three]
  ring

theorem r3Dot_sq_le (x y : R3) : r3Dot x y ^ 2 ≤ r3Norm2 x * r3Norm2 y := by
  have := r3Norm2_nonneg (r3Cross x y)
  linarith [r3Lagrange x y]

theorem r3Dot_eq_of_eq_norm_and_le {x y : R3} (hx : x ≠ 0)
    (h1 : r3Norm2 x ≤ r3Dot x y) (h2 : r3Norm2 y ≤ r3Norm2 x) : y = x := by
  have hxp : 0 < r3Norm2 x := r3Norm2_pos hx
  have hdiff : r3Norm2 (y - x) = r3Norm2 y - 2 * r3Dot x y + r3Norm2 x := by
    simp [r3Norm2, r3Dot]; ring
  have hle : r3Norm2 (y - x) ≤ 0 := by linarith
  exact sub_eq_zero.mp (r3Norm2_eq_zero.mp (le_antisymm hle (r3Norm2_nonneg _)))

theorem r3Cross_eq_zero_of_orth {n n' : R3} (h : ∀ v, r3Dot n v = 0 → r3Dot n' v = 0) :
    r3Cross n n' = 0 := by
  have hv : r3Dot n (r3Cross n (r3Cross n n')) = 0 := by
    rw [← r3Dot_cross_comm, r3Cross_self, r3Dot_zero_left]
  have hn' := h _ hv
  have hid : r3Dot n' (r3Cross n (r3Cross n n')) = -r3Norm2 (r3Cross n n') := by
    simp [r3Dot, r3Cross, r3Norm2]; ring
  exact r3Norm2_eq_zero.mp (by linarith)

theorem eq_smul_of_cross_eq_zero {n n' : R3} (hn : n ≠ 0) (hc : r3Cross n n' = 0) :
    ∃ c : ℝ, n' = c • n := by
  have hnp : 0 < r3Norm2 n := r3Norm2_pos hn
  refine ⟨r3Dot n n' / r3Norm2 n, ?_⟩
  have hdiff : r3Norm2 (n' - (r3Dot n n' / r3Norm2 n) • n) = 0 := by
    have hl : r3Norm2 n * r3Norm2 n' - r3Dot n n' ^ 2 = 0 := by
      have := r3Lagrange n n'
      rw [hc, r3Norm2_eq_zero.mpr rfl] at this
      linarith
    have hexp : r3Norm2 (n' - (r3Dot n n' / r3Norm2 n) • n) =
        r3Norm2 n' - 2 * (r3Dot n n' / r3Norm2 n) * r3Dot n n' +
          (r3Dot n n' / r3Norm2 n) ^ 2 * r3Norm2 n := by
      simp [r3Norm2, r3Dot]; ring
    rw [hexp]
    field_simp [hnp.ne']
    linarith
  exact sub_eq_zero.mp (r3Norm2_eq_zero.mp hdiff)

theorem eq_smul_of_orth {n n' : R3} (hn : n ≠ 0) (h : ∀ v, r3Dot n v = 0 → r3Dot n' v = 0) :
    ∃ c : ℝ, n' = c • n :=
  eq_smul_of_cross_eq_zero hn (r3Cross_eq_zero_of_orth h)

/-- The linear functional `x ↦ n · x` as a `ℝ`-linear map. -/
def r3DotLin (n : R3) : R3 →ₗ[ℝ] ℝ where
  toFun x := r3Dot n x
  map_add' x y := r3Dot_add_right n x y
  map_smul' c x := by simp [r3Dot_smul_right]

theorem r3Dot_continuous (n : R3) : Continuous (fun x : R3 => r3Dot n x) := by
  change Continuous (fun x : R3 => n 0 * x 0 + n 1 * x 1 + n 2 * x 2)
  fun_prop

theorem r3Dot_ofUPV3 (u v : UP.V3) : r3Dot (ofUPV3 u) (ofUPV3 v) = (UP.dot u v : ℝ) := by
  simp [r3Dot, ofUPV3, UP.dot]

theorem r3Cross_ofUPV3 (u v : UP.V3) : r3Cross (ofUPV3 u) (ofUPV3 v) = ofUPV3 (UP.cross u v) :=
  r3_ext (by simp [r3Cross, ofUPV3, UP.cross]) (by simp [r3Cross, ofUPV3, UP.cross])
    (by simp [r3Cross, ofUPV3, UP.cross])

theorem r3Det_ofUPV3 (u v w : UP.V3) :
    r3Det (ofUPV3 u) (ofUPV3 v) (ofUPV3 w) = (UP.det u v w : ℝ) := by
  rw [r3Det, r3Cross_ofUPV3, r3Dot_ofUPV3]; rfl

theorem ofUPV3_sub (u v : UP.V3) : ofUPV3 (UP.sub u v) = ofUPV3 u - ofUPV3 v :=
  r3_ext (by simp [ofUPV3, UP.sub]) (by simp [ofUPV3, UP.sub]) (by simp [ofUPV3, UP.sub])

theorem ofUPV3_add3 (u v w : UP.V3) :
    ofUPV3 (UP.add3 u v w) = ofUPV3 u + ofUPV3 v + ofUPV3 w :=
  r3_ext (by simp [ofUPV3, UP.add3]) (by simp [ofUPV3, UP.add3]) (by simp [ofUPV3, UP.add3])

theorem ofUPV3_vadd (u v : UP.V3) : ofUPV3 (UP.vadd u v) = ofUPV3 u + ofUPV3 v :=
  r3_ext (by simp [ofUPV3, UP.vadd]) (by simp [ofUPV3, UP.vadd]) (by simp [ofUPV3, UP.vadd])

theorem ofUPV3_smul (c : Int) (u : UP.V3) : ofUPV3 (UP.smul c u) = (c : ℝ) • ofUPV3 u :=
  r3_ext (by simp [ofUPV3, UP.smul]) (by simp [ofUPV3, UP.smul]) (by simp [ofUPV3, UP.smul])

theorem ofUPV3_zero : ofUPV3 (0, 0, 0) = 0 :=
  r3_ext (by simp [ofUPV3]) (by simp [ofUPV3]) (by simp [ofUPV3])

/-- Every affine hyperplane `{x | n · x = c}` with `n ≠ 0` has 3-D Lebesgue measure zero. -/
theorem hyperplane_volume_zero (n : R3) (hn : n ≠ 0) (c : ℝ) :
    volume {x : R3 | r3Dot n x = c} = 0 := by
  let S : AffineSubspace ℝ R3 :=
    { carrier := {x : R3 | r3Dot n x = c}
      smul_vsub_vadd_mem' := fun r p₁ p₂ p₃ hp₁ hp₂ hp₃ => by
        show r3Dot n (r • (p₁ - p₂) + p₃) = c
        rw [r3Dot_add_right, r3Dot_smul_right, r3Dot_sub_right, hp₁, hp₂, hp₃]; ring }
  have hne : S ≠ ⊤ := by
    intro htop
    have h0 : (0 : R3) ∈ S := by rw [htop]; trivial
    have hn_mem : n ∈ S := by rw [htop]; trivial
    have hc0 : c = 0 := by
      have : r3Dot n 0 = c := h0
      rw [r3Dot_zero_right] at this
      exact this.symm
    have hnn : r3Norm2 n = 0 := by
      have : r3Dot n n = c := hn_mem
      rw [← r3Dot_self, this, hc0]
    exact hn (r3Norm2_eq_zero.mp hnn)
  exact MeasureTheory.Measure.addHaar_affineSubspace volume S hne

/-- Volume (real-valued 3-D Lebesgue measure) of a subset of `ℝ³`. -/
noncomputable def polyVol (K : Set R3) : ℝ := volume.real K

/-- Centroid (center of mass for uniform density) of a subset of `ℝ³`. -/
noncomputable def centroid (K : Set R3) : R3 := (polyVol K)⁻¹ • ∫ x in K, x

/-- Orthogonal projection (foot) of `g` onto the plane `{x | n · x = c}`. -/
noncomputable def foot (n : R3) (c : ℝ) (g : R3) : R3 :=
  g + ((c - r3Dot n g) / r3Norm2 n) • n

theorem r3Dot_foot {n : R3} (hn : n ≠ 0) (c : ℝ) (g : R3) :
    r3Dot n (foot n c g) = c := by
  have hnp : 0 < r3Norm2 n := r3Norm2_pos hn
  simp only [foot, r3Dot_add_right, r3Dot_smul_right, r3Dot_self]
  field_simp [hnp.ne']
  ring

theorem foot_smul {n : R3} (hn : n ≠ 0) {lam : ℝ} (hlam : lam ≠ 0) (c : ℝ) (g : R3) :
    foot (lam • n) (lam * c) g = foot n c g := by
  have hnp : 0 < r3Norm2 n := r3Norm2_pos hn
  simp only [foot, r3Dot_smul_left, r3Norm2_smul, smul_smul]
  congr 2
  field_simp [hlam, hnp.ne']

/-- Relative interior of `F` inside the hyperplane `{y | n · y = c}`. -/
def IsRelInt (n : R3) (c : ℝ) (F : Set R3) (x₀ : R3) : Prop :=
  x₀ ∈ F ∧ ∃ ε > 0, ∀ y : R3, r3Dot n y = c → ‖y - x₀‖ < ε → y ∈ F

/-- A genuine facet of `K`: a supporting hyperplane intersection with nonempty relative
interior in that hyperplane. -/
def IsFacet (K : Set R3) (F : Set R3) : Prop :=
  ∃ (n : R3) (c : ℝ), n ≠ 0 ∧ (∀ x ∈ K, r3Dot n x ≤ c) ∧
    F = {x ∈ K | r3Dot n x = c} ∧ ∃ x₀, IsRelInt n c F x₀

/-- A facet is stable if the centroid's orthogonal projection onto its plane lies in its relative
interior (boundary contact unstable). -/
def StableFacet (K : Set R3) (F : Set R3) : Prop :=
  ∃ (n : R3) (c : ℝ), n ≠ 0 ∧ (∀ x ∈ K, r3Dot n x ≤ c) ∧
    F = {x ∈ K | r3Dot n x = c} ∧ IsRelInt n c F (foot n c (centroid K))

/-- A finite half-space presentation `{x | ∀ i : Fin m, N i · x ≤ h i}` in `ℝ³`. -/
structure HPoly where
  m : Nat
  N : Fin m → R3
  h : Fin m → ℝ

namespace HPoly

def toSet (P : HPoly) : Set R3 := {x : R3 | ∀ i, r3Dot (P.N i) x ≤ P.h i}

def facet (P : HPoly) (i : Fin P.m) : Set R3 := {x ∈ P.toSet | r3Dot (P.N i) x = P.h i}

theorem isClosed_toSet (P : HPoly) : IsClosed P.toSet := by
  have : P.toSet = ⋂ i : Fin P.m, {x : R3 | r3Dot (P.N i) x ≤ P.h i} := by
    ext x; simp [toSet]
  rw [this]
  exact isClosed_iInter fun i => isClosed_le (r3Dot_continuous (P.N i)) continuous_const

theorem measurableSet_toSet (P : HPoly) : MeasurableSet P.toSet :=
  P.isClosed_toSet.measurableSet

/-- Non-redundant H-representation: nonzero normals and a point on each face strictly inside all
other half-spaces. -/
def Irredundant (P : HPoly) : Prop :=
  (∀ i, P.N i ≠ 0) ∧
  ∀ i, ∃ x : R3, r3Dot (P.N i) x = P.h i ∧ ∀ j, j ≠ i → r3Dot (P.N j) x < P.h j

/-- Polar row `q_i = N_i / (h_i - N_i · g)` centred at `g`. -/
noncomputable def polarRow (P : HPoly) (g : R3) (i : Fin P.m) : R3 :=
  (P.h i - r3Dot (P.N i) g)⁻¹ • P.N i

theorem r3Dot_polarRow_lt_one (P : HPoly) {g x : R3} (hg : ∀ i, r3Dot (P.N i) g < P.h i)
    (i : Fin P.m) :
    r3Dot (P.polarRow g i) (x - g) ≤ 1 ↔ r3Dot (P.N i) x ≤ P.h i := by
  have hs : 0 < P.h i - r3Dot (P.N i) g := sub_pos.mpr (hg i)
  rw [polarRow, r3Dot_smul_left, r3Dot_sub_right]
  constructor
  · intro h
    have := mul_le_mul_of_nonneg_left h hs.le
    rw [← mul_assoc, mul_inv_cancel₀ hs.ne', one_mul, mul_one] at this
    linarith
  · intro h
    have : r3Dot (P.N i) x - r3Dot (P.N i) g ≤ P.h i - r3Dot (P.N i) g := by linarith
    have := mul_le_mul_of_nonneg_left this (inv_nonneg.mpr hs.le)
    rwa [inv_mul_cancel₀ hs.ne'] at this

theorem r3Dot_polarRow_lt_one_strict (P : HPoly) {g x : R3} (hg : ∀ i, r3Dot (P.N i) g < P.h i)
    (i : Fin P.m) :
    r3Dot (P.polarRow g i) (x - g) < 1 ↔ r3Dot (P.N i) x < P.h i := by
  have hs : 0 < P.h i - r3Dot (P.N i) g := sub_pos.mpr (hg i)
  rw [polarRow, r3Dot_smul_left, r3Dot_sub_right]
  constructor
  · intro h
    have := mul_lt_mul_of_pos_left h hs
    rw [← mul_assoc, mul_inv_cancel₀ hs.ne', one_mul, mul_one] at this
    linarith
  · intro h
    have : r3Dot (P.N i) x - r3Dot (P.N i) g < P.h i - r3Dot (P.N i) g := by linarith
    have := mul_lt_mul_of_pos_left this (inv_pos.mpr hs)
    rwa [inv_mul_cancel₀ hs.ne'] at this

theorem r3Dot_polarRow_eq_one (P : HPoly) {g x : R3} (hg : ∀ i, r3Dot (P.N i) g < P.h i)
    (i : Fin P.m) :
    r3Dot (P.polarRow g i) (x - g) = 1 ↔ r3Dot (P.N i) x = P.h i := by
  have hs : 0 < P.h i - r3Dot (P.N i) g := sub_pos.mpr (hg i)
  rw [polarRow, r3Dot_smul_left, r3Dot_sub_right]
  constructor
  · intro h
    have := congrArg (fun t => (P.h i - r3Dot (P.N i) g) * t) h
    simp only [← mul_assoc, mul_inv_cancel₀ hs.ne', one_mul, mul_one] at this
    linarith
  · intro h
    rw [h, inv_mul_cancel₀ hs.ne']

theorem r3Dot_polarRow_foot (P : HPoly) {g : R3} (hN : ∀ i, P.N i ≠ 0)
    (hg : ∀ i, r3Dot (P.N i) g < P.h i) (j k : Fin P.m) :
    r3Dot (P.polarRow g j) (foot (P.N k) (P.h k) g - g) =
      r3Dot (P.polarRow g j) (P.polarRow g k) / r3Norm2 (P.polarRow g k) := by
  have hsk : 0 < P.h k - r3Dot (P.N k) g := sub_pos.mpr (hg k)
  have hnk : 0 < r3Norm2 (P.N k) := r3Norm2_pos (hN k)
  simp only [foot, add_sub_cancel_left, polarRow, r3Dot_smul_right, r3Dot_smul_left,
    r3Norm2_smul]
  field_simp [hsk.ne', hnk.ne']

theorem polarRow_ne_zero (P : HPoly) {g : R3} (hN : ∀ i, P.N i ≠ 0)
    (hg : ∀ i, r3Dot (P.N i) g < P.h i) (i : Fin P.m) : P.polarRow g i ≠ 0 := by
  have hs : 0 < P.h i - r3Dot (P.N i) g := sub_pos.mpr (hg i)
  exact smul_ne_zero (inv_ne_zero hs.ne') (hN i)

/-- Continuity of finitely many linear inequalities: a point strictly inside every inequality in a
finset stays strictly inside on a ball. -/
theorem exists_ball_strict (P : HPoly) (S : Finset (Fin P.m)) {x : R3}
    (hx : ∀ j ∈ S, r3Dot (P.N j) x < P.h j) :
    ∃ ε > 0, ∀ y : R3, ‖y - x‖ < ε → ∀ j ∈ S, r3Dot (P.N j) y < P.h j := by
  induction S using Finset.induction_on with
  | empty => exact ⟨1, one_pos, by simp⟩
  | @insert a s ha ih =>
    obtain ⟨ε₁, hε₁, hball⟩ := ih (fun j hj => hx j (Finset.mem_insert_of_mem hj))
    have hcont : ContinuousAt (fun y : R3 => r3Dot (P.N a) y) x :=
      (r3Dot_continuous (P.N a)).continuousAt
    have hopen : ∀ᶠ y in 𝓝 x, r3Dot (P.N a) y < P.h a :=
      hcont.eventually (Iio_mem_nhds (hx a (Finset.mem_insert_self a s)))
    rw [Metric.eventually_nhds_iff] at hopen
    obtain ⟨ε₂, hε₂, hball₂⟩ := hopen
    refine ⟨min ε₁ ε₂, lt_min hε₁ hε₂, fun y hy j hj => ?_⟩
    rcases Finset.mem_insert.mp hj with rfl | hj'
    · exact hball₂ (by simpa [dist_eq_norm] using lt_of_lt_of_le hy (min_le_right _ _))
    · exact hball y (lt_of_lt_of_le hy (min_le_left _ _)) j hj'

private theorem norm_step_lt (v : R3) {ε : ℝ} (hε : 0 < ε) :
    ‖(ε / (2 * (‖v‖ + 1))) • v‖ < ε := by
  have ht : 0 < ε / (2 * (‖v‖ + 1)) := by positivity
  rw [norm_smul, Real.norm_of_nonneg ht.le]
  have hden : 0 < ‖v‖ + 1 := by positivity
  have hle : ‖v‖ < ‖v‖ + 1 := by linarith
  calc (ε / (2 * (‖v‖ + 1))) * ‖v‖
      < (ε / (2 * (‖v‖ + 1))) * (‖v‖ + 1) := by gcongr
    _ = ε / 2 := by field_simp [hden.ne']
    _ < ε := by linarith

/-- Characterization of the interior of an H-polyhedron with nonzero normals. -/
theorem mem_interior_iff (P : HPoly) (hN : ∀ i, P.N i ≠ 0) (x : R3) :
    x ∈ interior P.toSet ↔ ∀ i, r3Dot (P.N i) x < P.h i := by
  constructor
  · intro hx i
    have hle : r3Dot (P.N i) x ≤ P.h i := interior_subset hx i
    refine lt_of_le_of_ne hle ?_
    intro heq
    rw [mem_interior_iff_mem_nhds, Metric.mem_nhds_iff] at hx
    obtain ⟨ε, hε, hball⟩ := hx
    let t : ℝ := ε / (2 * (‖P.N i‖ + 1))
    have ht : 0 < t := by positivity
    have hmem : x + t • P.N i ∈ P.toSet := by
      apply hball
      simpa [Metric.mem_ball, dist_eq_norm, add_sub_cancel_left] using norm_step_lt (P.N i) hε
    have hstep := hmem i
    rw [r3Dot_add_right, r3Dot_smul_right, r3Dot_self, heq] at hstep
    have hnp : 0 < r3Norm2 (P.N i) := r3Norm2_pos (hN i)
    nlinarith
  · intro hx
    obtain ⟨ε, hε, hball⟩ := P.exists_ball_strict Finset.univ (fun j _ => hx j)
    rw [mem_interior_iff_mem_nhds, Metric.mem_nhds_iff]
    refine ⟨ε, hε, fun y hy j => (hball y (by simpa [Metric.mem_ball, dist_eq_norm] using hy) j
      (Finset.mem_univ j)).le⟩

/-- If `x₀ ∈ IsRelInt n c F` lies on `{x | n · x = c}` and `(n', c')` supports `F` tightly at
`x₀` while strictly below at some `x_int`, then `(n', c') = (λ n, λ c)` for some `λ > 0`. -/
theorem normal_pos_smul_of_relInt {n n' : R3} {c c' : ℝ} {F : Set R3} {x₀ x_int : R3}
    (hn : n ≠ 0) (hrel : IsRelInt n c F x₀) (hx₀_eq : r3Dot n x₀ = c)
    (hsupp : ∀ x ∈ F, r3Dot n' x ≤ c') (htight : r3Dot n' x₀ = c')
    (hint : r3Dot n x_int < c) (hint' : r3Dot n' x_int < c') :
    ∃ lam : ℝ, 0 < lam ∧ n' = lam • n ∧ c' = lam * c := by
  obtain ⟨_, ε, hε, hball⟩ := hrel
  have horth : ∀ v : R3, r3Dot n v = 0 → r3Dot n' v = 0 := by
    intro v hv
    let t : ℝ := ε / (2 * (‖v‖ + 1))
    have ht : 0 < t := by positivity
    have hnorm : ‖t • v‖ < ε := norm_step_lt v hε
    have hp : x₀ + t • v ∈ F := hball (x₀ + t • v)
      (by rw [r3Dot_add_right, r3Dot_smul_right, hv, mul_zero, add_zero, hx₀_eq])
      (by simpa [add_sub_cancel_left] using hnorm)
    have hm : x₀ - t • v ∈ F := hball (x₀ - t • v)
      (by rw [r3Dot_sub_right, r3Dot_smul_right, hv, mul_zero, sub_zero, hx₀_eq])
      (by simpa [sub_sub_cancel_left, norm_neg] using hnorm)
    have h1 := hsupp _ hp
    have h2 := hsupp _ hm
    rw [r3Dot_add_right, r3Dot_smul_right, htight] at h1
    rw [r3Dot_sub_right, r3Dot_smul_right, htight] at h2
    nlinarith
  obtain ⟨lam, hlam⟩ := eq_smul_of_orth hn horth
  have hc' : c' = lam * c := by
    rw [← htight, hlam, r3Dot_smul_left, hx₀_eq]
  have hpos : 0 < lam := by
    rw [hlam, r3Dot_smul_left, hc'] at hint'
    nlinarith
  exact ⟨lam, hpos, hlam, hc'⟩

theorem facet_isRelInt_of_strict (P : HPoly) {i : Fin P.m} {x₀ : R3}
    (h1 : r3Dot (P.N i) x₀ = P.h i) (h2 : ∀ j, j ≠ i → r3Dot (P.N j) x₀ < P.h j) :
    IsRelInt (P.N i) (P.h i) (P.facet i) x₀ := by
  have hx₀ : x₀ ∈ P.facet i := by
    refine ⟨fun j => ?_, h1⟩
    by_cases hji : j = i
    · subst hji; exact h1.le
    · exact (h2 j hji).le
  let S : Finset (Fin P.m) := Finset.univ.erase i
  obtain ⟨ε, hε, hball⟩ := P.exists_ball_strict S (fun j hj => h2 j (Finset.mem_erase.mp hj).1)
  refine ⟨hx₀, ε, hε, fun y hy hdist => ⟨fun j => ?_, hy⟩⟩
  by_cases hji : j = i
  · subst hji; exact hy.le
  · exact (hball y hdist j (Finset.mem_erase.mpr ⟨hji, Finset.mem_univ j⟩)).le

theorem facet_isFacet (P : HPoly) (hIr : P.Irredundant) (i : Fin P.m) :
    IsFacet P.toSet (P.facet i) := by
  obtain ⟨x₀, h1, h2⟩ := hIr.2 i
  exact ⟨P.N i, P.h i, hIr.1 i, fun x hx => hx i, rfl, x₀, P.facet_isRelInt_of_strict h1 h2⟩

theorem facet_injective (P : HPoly) (hIr : P.Irredundant) : Function.Injective P.facet := by
  intro i j hij
  by_contra hne
  obtain ⟨xᵢ, hi1, hi2⟩ := hIr.2 i
  have hmem : xᵢ ∈ P.facet i := by
    refine ⟨fun k => ?_, hi1⟩
    by_cases hki : k = i
    · subst hki; exact hi1.le
    · exact (hi2 k hki).le
  rw [hij] at hmem
  exact (hi2 j (Ne.symm hne)).ne hmem.2

theorem exists_facet_eq (P : HPoly) (hIr : P.Irredundant) {g : R3}
    (hg : ∀ i, r3Dot (P.N i) g < P.h i) {F : Set R3} (hF : IsFacet P.toSet F) :
    ∃ i : Fin P.m, F = P.facet i := by
  obtain ⟨n, c, hn, hsupp, hFeq, x₀, hrel⟩ := hF
  have hx₀K : x₀ ∈ P.toSet := (hFeq ▸ hrel.1).1
  have hx₀eq : r3Dot n x₀ = c := (hFeq ▸ hrel.1).2
  have hhit : ∃ i : Fin P.m, r3Dot (P.N i) x₀ = P.h i := by
    by_contra hall
    push Not at hall
    have hlt : ∀ i : Fin P.m, r3Dot (P.N i) x₀ < P.h i := fun i => lt_of_le_of_ne (hx₀K i) (hall i)
    have hint : x₀ ∈ interior P.toSet := (P.mem_interior_iff hIr.1 x₀).mpr hlt
    rw [mem_interior_iff_mem_nhds, Metric.mem_nhds_iff] at hint
    obtain ⟨ε, hε, hball⟩ := hint
    let t : ℝ := ε / (2 * (‖n‖ + 1))
    have ht : 0 < t := by positivity
    have hmem : x₀ + t • n ∈ P.toSet := by
      apply hball
      simpa [Metric.mem_ball, dist_eq_norm, add_sub_cancel_left] using norm_step_lt n hε
    have hle := hsupp _ hmem
    rw [r3Dot_add_right, r3Dot_smul_right, r3Dot_self, hx₀eq] at hle
    have hnp : 0 < r3Norm2 n := r3Norm2_pos hn
    nlinarith
  obtain ⟨i, hi⟩ := hhit
  have hg_lt : r3Dot n g < c := by
    have hg_int : g ∈ interior P.toSet := (P.mem_interior_iff hIr.1 g).mpr hg
    refine lt_of_le_of_ne (hsupp g (interior_subset hg_int)) ?_
    intro hgeq
    rw [mem_interior_iff_mem_nhds, Metric.mem_nhds_iff] at hg_int
    obtain ⟨ε, hε, hball⟩ := hg_int
    let t : ℝ := ε / (2 * (‖n‖ + 1))
    have ht : 0 < t := by positivity
    have hmem : g + t • n ∈ P.toSet := by
      apply hball
      simpa [Metric.mem_ball, dist_eq_norm, add_sub_cancel_left] using norm_step_lt n hε
    have hle := hsupp _ hmem
    rw [r3Dot_add_right, r3Dot_smul_right, r3Dot_self, hgeq] at hle
    have hnp : 0 < r3Norm2 n := r3Norm2_pos hn
    nlinarith
  obtain ⟨lam, hlam, hNeq, hheq⟩ := normal_pos_smul_of_relInt hn hrel hx₀eq
    (fun x hx => (hFeq ▸ hx).1 i) hi hg_lt (hg i)
  refine ⟨i, ?_⟩
  rw [hFeq]
  ext x
  simp only [facet, Set.mem_ofPred_eq, hNeq, hheq, r3Dot_smul_left]
  constructor
  · rintro ⟨hx, h⟩; exact ⟨hx, by rw [h]⟩
  · rintro ⟨hx, h⟩; exact ⟨hx, mul_left_cancel₀ hlam.ne' h⟩

/-- Every polytope with positive volume and nonzero normals admits a strictly interior point. -/
theorem exists_strict_interior_of_vol_pos (P : HPoly) (hN : ∀ i, P.N i ≠ 0)
    (hvol : 0 < polyVol P.toSet) : ∃ g : R3, ∀ i, r3Dot (P.N i) g < P.h i := by
  let H : Set R3 := ⋃ i : Fin P.m, {x : R3 | r3Dot (P.N i) x = P.h i}
  have hH0 : volume H = 0 :=
    measure_iUnion_null fun i => hyperplane_volume_zero (P.N i) (hN i) (P.h i)
  have hpos : 0 < volume P.toSet := by
    change 0 < (volume P.toSet).toReal at hvol
    exact ENNReal.toReal_pos_iff.mp hvol |>.1
  have hdiff_ne : (P.toSet \ H).Nonempty := by
    by_contra hemp
    rw [Set.not_nonempty_iff_eq_empty, Set.sdiff_eq_empty] at hemp
    have : volume P.toSet ≤ volume H := measure_mono hemp
    rw [hH0] at this
    exact (not_le_of_gt hpos) this
  obtain ⟨g, hgP, hgH⟩ := hdiff_ne
  refine ⟨g, fun i => lt_of_le_of_ne (hgP i) ?_⟩
  intro heq
  exact hgH (Set.mem_iUnion.mpr ⟨i, heq⟩)

theorem facets_eq_range (P : HPoly) (hIr : P.Irredundant) {g : R3}
    (hg : ∀ i, r3Dot (P.N i) g < P.h i) :
    {F : Set R3 | IsFacet P.toSet F} = Set.range P.facet := by
  ext F
  constructor
  · intro hF; obtain ⟨i, hi⟩ := P.exists_facet_eq hIr hg hF; exact ⟨i, hi.symm⟩
  · rintro ⟨i, rfl⟩; exact P.facet_isFacet hIr i

theorem numFacets_eq_of_irredundant (P : HPoly) (hIr : P.Irredundant) {g : R3}
    (hg : ∀ i, r3Dot (P.N i) g < P.h i) :
    Set.ncard {F : Set R3 | IsFacet P.toSet F} = P.m := by
  rw [P.facets_eq_range hIr hg, Set.ncard_range_of_injective (P.facet_injective hIr),
    Nat.card_fin]

theorem stableFacet_iff_polar (P : HPoly) (hIr : P.Irredundant) {g : R3}
    (hg : ∀ i, r3Dot (P.N i) g < P.h i) (heq : centroid P.toSet = g) (k : Fin P.m) :
    StableFacet P.toSet (P.facet k) ↔
      ∀ j, j ≠ k → r3Dot (P.polarRow g j) (P.polarRow g k) < r3Norm2 (P.polarRow g k) := by
  have hqk_pos : 0 < r3Norm2 (P.polarRow g k) := r3Norm2_pos (P.polarRow_ne_zero hIr.1 hg k)
  constructor
  · rintro ⟨n, c, hn, hsupp, hFeq, hrel⟩ j hjk
    have hg_lt : r3Dot n g < c := by
      have hg_int : g ∈ interior P.toSet := (P.mem_interior_iff hIr.1 g).mpr hg
      refine lt_of_le_of_ne (hsupp g (interior_subset hg_int)) ?_
      intro hgeq
      rw [mem_interior_iff_mem_nhds, Metric.mem_nhds_iff] at hg_int
      obtain ⟨ε, hε, hball⟩ := hg_int
      let t : ℝ := ε / (2 * (‖n‖ + 1))
      have ht : 0 < t := by positivity
      have hmem : g + t • n ∈ P.toSet := by
        apply hball
        simpa [Metric.mem_ball, dist_eq_norm, add_sub_cancel_left] using norm_step_lt n hε
      have hle := hsupp _ hmem
      rw [r3Dot_add_right, r3Dot_smul_right, r3Dot_self, hgeq] at hle
      have hnp : 0 < r3Norm2 n := r3Norm2_pos hn
      nlinarith
    have hp_eq_c : r3Dot n (foot n c g) = c := r3Dot_foot hn c g
    rw [heq] at hrel
    have hp_Fk : foot n c g ∈ P.facet k := hrel.1
    obtain ⟨lam, hlam, hNeq, hheq⟩ := normal_pos_smul_of_relInt hn hrel hp_eq_c
      (fun x hx => (hFeq ▸ hx).1 k) hp_Fk.2 hg_lt (hg k)
    have hfoot_eq : foot n c g = foot (P.N k) (P.h k) g := by
      rw [hNeq, hheq, foot_smul hn hlam.ne']
    have hp_le : r3Dot (P.N j) (foot (P.N k) (P.h k) g) ≤ P.h j := by
      rw [← hfoot_eq]; exact hp_Fk.1 j
    rw [hfoot_eq] at hrel
    have hp_lt : r3Dot (P.N j) (foot (P.N k) (P.h k) g) < P.h j := by
      refine lt_of_le_of_ne hp_le ?_
      intro heqj
      have hrel' : IsRelInt (P.N k) (P.h k) (P.facet k) (foot (P.N k) (P.h k) g) := by
        obtain ⟨hp, ε, hε, hball⟩ := hrel
        refine ⟨hp, ε, hε, fun y hy hd => hball y ?_ hd⟩
        rw [hNeq, r3Dot_smul_left, hheq] at hy
        exact mul_left_cancel₀ hlam.ne' hy
      obtain ⟨μ, hμ, hNμ, hhμ⟩ := normal_pos_smul_of_relInt (hIr.1 k) hrel'
        (r3Dot_foot (hIr.1 k) (P.h k) g) (fun x hx => hx.1 j) heqj (hg k) (hg j)
      obtain ⟨xk, hxk1, hxk2⟩ := hIr.2 k
      have hxk_lt : r3Dot (P.N j) xk < P.h j := hxk2 j hjk
      rw [hNμ, hhμ, r3Dot_smul_left, hxk1] at hxk_lt
      exact hxk_lt.false
    have hq_lt := (P.r3Dot_polarRow_lt_one_strict hg j).mpr hp_lt
    rw [P.r3Dot_polarRow_foot hIr.1 hg j k] at hq_lt
    exact (div_lt_one hqk_pos).mp hq_lt
  · intro hpol
    refine ⟨P.N k, P.h k, hIr.1 k, fun x hx => hx k, rfl, ?_⟩
    rw [heq]
    apply P.facet_isRelInt_of_strict (r3Dot_foot (hIr.1 k) (P.h k) g)
    intro j hjk
    apply (P.r3Dot_polarRow_lt_one_strict hg j).mp
    rw [P.r3Dot_polarRow_foot hIr.1 hg j k]
    exact (div_lt_one hqk_pos).mpr (hpol j hjk)

theorem mono_iff_polar (P : HPoly) (hIr : P.Irredundant) {g : R3}
    (hg : ∀ i, r3Dot (P.N i) g < P.h i) (heq : centroid P.toSet = g) :
    (centroid P.toSet ∈ interior P.toSet ∧
      ∃! F : Set R3, IsFacet P.toSet F ∧ StableFacet P.toSet F) ↔
    ∃ r : Fin P.m,
      (∀ j, j ≠ r → r3Dot (P.polarRow g j) (P.polarRow g r) < r3Norm2 (P.polarRow g r)) ∧
      (∀ k, k ≠ r → ∃ j, j ≠ k ∧
        r3Norm2 (P.polarRow g k) ≤ r3Dot (P.polarRow g j) (P.polarRow g k)) := by
  have hgi : centroid P.toSet ∈ interior P.toSet := by
    rw [heq]; exact (P.mem_interior_iff hIr.1 g).mpr hg
  constructor
  · rintro ⟨_, F, ⟨hF, hS⟩, huniq⟩
    obtain ⟨r, rfl⟩ := P.exists_facet_eq hIr hg hF
    refine ⟨r, (P.stableFacet_iff_polar hIr hg heq r).mp hS, fun k hkr => ?_⟩
    have hns : ¬ StableFacet P.toSet (P.facet k) := fun hkS =>
      hkr (P.facet_injective hIr (huniq (P.facet k) ⟨P.facet_isFacet hIr k, hkS⟩))
    rw [P.stableFacet_iff_polar hIr hg heq k] at hns
    push Not at hns
    exact hns
  · rintro ⟨r, hroot, hoth⟩
    refine ⟨hgi, P.facet r, ⟨P.facet_isFacet hIr r,
      (P.stableFacet_iff_polar hIr hg heq r).mpr hroot⟩, ?_⟩
    rintro F ⟨hF, hS⟩
    obtain ⟨k, rfl⟩ := P.exists_facet_eq hIr hg hF
    by_cases hkr : k = r
    · subst hkr; rfl
    · obtain ⟨j, hjk, hle⟩ := hoth k hkr
      have hlt := (P.stableFacet_iff_polar hIr hg heq k).mp hS j hjk
      linarith

/-- Given an H-polyhedron of positive volume, there is an irredundant H-polyhedron defining the
exact same set (with a strict interior point). -/
theorem exists_irredundant_of_vol_pos (P₀ : HPoly) (hvol : 0 < polyVol P₀.toSet) :
    ∃ P : HPoly, P₀.toSet = P.toSet ∧ P.Irredundant ∧
      ∃ g : R3, ∀ i, r3Dot (P.N i) g < P.h i := by
  have hpos : 0 < volume P₀.toSet := by
    change 0 < (volume P₀.toSet).toReal at hvol
    exact ENNReal.toReal_pos_iff.mp hvol |>.1
  have hne : P₀.toSet.Nonempty := by
    by_contra hemp
    rw [Set.not_nonempty_iff_eq_empty] at hemp
    rw [hemp, measure_empty] at hpos
    exact lt_irrefl _ hpos
  let nz : Finset (Fin P₀.m) := Finset.univ.filter fun i => P₀.N i ≠ 0
  have heq_nz : P₀.toSet = {x : R3 | ∀ i ∈ nz, r3Dot (P₀.N i) x ≤ P₀.h i} := by
    ext x
    constructor
    · intro hx i hi; exact hx i
    · intro hx i
      by_cases h0 : P₀.N i = 0
      · obtain ⟨x₀, hx₀⟩ := hne
        have := hx₀ i
        simp [h0, r3Dot_zero_left] at this ⊢
        exact this
      · exact hx i (Finset.mem_filter.mpr ⟨Finset.mem_univ i, h0⟩)
  have hex_min : ∃ S : Finset (Fin P₀.m), S ⊆ nz ∧
      P₀.toSet = {x : R3 | ∀ i ∈ S, r3Dot (P₀.N i) x ≤ P₀.h i} ∧
      ∀ S' ⊂ S, P₀.toSet ≠ {x : R3 | ∀ i ∈ S', r3Dot (P₀.N i) x ≤ P₀.h i} := by
    let p : Nat → Prop := fun k => ∃ S : Finset (Fin P₀.m), S.card = k ∧ S ⊆ nz ∧
      P₀.toSet = {x : R3 | ∀ i ∈ S, r3Dot (P₀.N i) x ≤ P₀.h i}
    have hex : ∃ k, p k := ⟨nz.card, nz, rfl, Finset.Subset.refl _, heq_nz⟩
    classical
    obtain ⟨S, hcard, hsub, hSeq⟩ := Nat.find_spec hex
    refine ⟨S, hsub, hSeq, fun S' hss hS'eq => ?_⟩
    have hlt : S'.card < Nat.find hex := by rw [← hcard]; exact Finset.card_lt_card hss
    exact Nat.find_min hex hlt ⟨S', rfl, hss.subset.trans hsub, hS'eq⟩
  obtain ⟨S, hsub, hSeq, hmin⟩ := hex_min
  let e : Fin S.card ≃ S := (S.equivFin).symm
  let P : HPoly :=
    { m := S.card
      N := fun k => P₀.N (e k).val
      h := fun k => P₀.h (e k).val }
  have hPeq : P₀.toSet = P.toSet := by
    rw [hSeq]; ext x
    constructor
    · intro hx k; exact hx (e k).val (e k).property
    · intro hx i hi
      let k := e.symm ⟨i, hi⟩
      have := hx k
      have hk : (e k).val = i := by simp [k]
      simpa [P, hk] using this
  have hPN : ∀ k, P.N k ≠ 0 := fun k =>
    (Finset.mem_filter.mp (hsub (e k).property)).2
  have hvolP : 0 < polyVol P.toSet := by rwa [← hPeq]
  obtain ⟨g, hg⟩ := P.exists_strict_interior_of_vol_pos hPN hvolP
  refine ⟨P, hPeq, ⟨hPN, fun k => ?_⟩, g, hg⟩
  let i := (e k).val
  have hi : i ∈ S := (e k).property
  have hne' := hmin (S.erase i) (Finset.erase_ssubset hi)
  have hsub_set : P₀.toSet ⊆ {x : R3 | ∀ j ∈ S.erase i, r3Dot (P₀.N j) x ≤ P₀.h j} := by
    rw [hSeq]; intro x hx j hj; exact hx j (Finset.mem_erase.mp hj).2
  have hex_y : ∃ y : R3, (∀ j ∈ S.erase i, r3Dot (P₀.N j) y ≤ P₀.h j) ∧
      P₀.h i < r3Dot (P₀.N i) y := by
    by_contra hno
    push Not at hno
    apply hne'
    apply Set.Subset.antisymm hsub_set
    intro y hy
    rw [hSeq]
    intro j hj
    by_cases hji : j = i
    · subst hji; exact hno y hy
    · exact hy j (Finset.mem_erase.mpr ⟨hji, hj⟩)
  obtain ⟨y, hy_rest, hy_gt⟩ := hex_y
  have hg_lt : r3Dot (P₀.N i) g < P₀.h i := hg k
  have hden : 0 < r3Dot (P₀.N i) y - r3Dot (P₀.N i) g := by linarith
  let t : ℝ := (P₀.h i - r3Dot (P₀.N i) g) / (r3Dot (P₀.N i) y - r3Dot (P₀.N i) g)
  have ht0 : 0 < t := div_pos (sub_pos.mpr hg_lt) hden
  have ht1 : t < 1 := (div_lt_one hden).mpr (by linarith)
  refine ⟨(1 - t) • g + t • y, ?_, fun k' hk' => ?_⟩
  · change r3Dot (P₀.N i) ((1 - t) • g + t • y) = P₀.h i
    rw [r3Dot_add_right, r3Dot_smul_right, r3Dot_smul_right]
    dsimp [t]
    field_simp [hden.ne']
    ring
  · change r3Dot (P₀.N (e k').val) ((1 - t) • g + t • y) < P₀.h (e k').val
    have hne_val : (e k').val ≠ i := fun heq => hk' (e.injective (Subtype.ext heq))
    have h1 := hy_rest (e k').val (Finset.mem_erase.mpr ⟨hne_val, (e k').property⟩)
    have h2 : r3Dot (P₀.N (e k').val) g < P₀.h (e k').val := hg k'
    rw [r3Dot_add_right, r3Dot_smul_right, r3Dot_smul_right]
    nlinarith

end HPoly

/-- A concrete bounded 3-D convex polytope of positive volume. -/
structure Polytope where
  toSet : Set R3
  isPolytope : ∃ P : HPoly, toSet = P.toSet
  bounded : Bornology.IsBounded toSet
  vol_pos : 0 < polyVol toSet

/-- The number of genuine facets of a concrete polytope. -/
noncomputable def Polytope.numFacets (K : Polytope) : Nat :=
  Set.ncard {F : Set R3 | IsFacet K.toSet F}

/-- Monostability of a homogeneous convex polytope (boundary contact unstable):
the centroid lies strictly inside `K` and exactly one facet has the centroid's foot in its
relative interior. -/
def Polytope.Mono (K : Polytope) : Prop :=
  centroid K.toSet ∈ interior K.toSet ∧
  ∃! F : Set R3, IsFacet K.toSet F ∧ StableFacet K.toSet F

theorem Polytope.exists_irredundant (K : Polytope) :
    ∃ P : HPoly, K.toSet = P.toSet ∧ P.Irredundant ∧
      ∃ g : R3, ∀ i, r3Dot (P.N i) g < P.h i := by
  obtain ⟨P₀, hP₀⟩ := K.isPolytope
  have hvol : 0 < polyVol P₀.toSet := by rw [← hP₀]; exact K.vol_pos
  obtain ⟨P, hPeq, hIr, hg⟩ := P₀.exists_irredundant_of_vol_pos hvol
  exact ⟨P, hP₀.trans hPeq, hIr, hg⟩

theorem Polytope.numFacets_eq (K : Polytope) (P : HPoly) (hK : K.toSet = P.toSet)
    (hIr : P.Irredundant) {g : R3} (hg : ∀ i, r3Dot (P.N i) g < P.h i) :
    K.numFacets = P.m := by
  unfold Polytope.numFacets
  rw [hK]
  exact P.numFacets_eq_of_irredundant hIr hg

end LeanGeom
