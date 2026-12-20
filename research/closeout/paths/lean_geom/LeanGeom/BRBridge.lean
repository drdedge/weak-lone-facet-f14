import LeanGeom.Polytope
import Mathlib.Analysis.Matrix.PosDef
import Mathlib.Analysis.Matrix.Spectrum
import Mathlib.MeasureTheory.Function.Jacobian
import Mathlib.MeasureTheory.Group.Measure
import F14.Defs

/-!
# Concrete bridges for BR and NONTHIN

Two concrete geometry-to-orbit bridges parameterized by facet count `m` (specializing to `m = 13`):
1. `br_of_mono`: every concrete monostable `(n+1)`-facet polytope gives centred polar rows
   `b : Fin (n+1) → F14.V3 ℝ` (with row `0` the unique stable facet) and a parent map `p` with
   `p 0 = 0`, `F14.LinksGeOne b p`, and strictly increasing norms `|b_i|² < |b_{p i}|²` on all
   non-root facets (hence acyclicity and unique root `0`, `parent_acyclic`).
2. `nonthin_of_body_nonthin`: the 4-bullet eigenpair argument of `f14review/REVIEW.md` §1.1.
   If every concrete monostable 13-facet polytope satisfies `BodyNonthin 123 K`, then every
   centred 13-facet row array `(b, p)` satisfies `F14.Nonthin 15129 b (ch b) (pa b p)`.
-/

namespace LeanGeom

open MeasureTheory Set Matrix

/-! ## Elementary 3×3 matrix / dot-product helpers -/

private theorem r3Dot_mulVec_left (M : Matrix (Fin 3) (Fin 3) ℝ) (x y : R3) :
    r3Dot (M *ᵥ x) y = r3Dot x (Mᵀ *ᵥ y) := by
  simp [r3Dot, Matrix.mulVec, dotProduct, Fin.sum_univ_three, Matrix.transpose_apply]; ring

private theorem r3Dot_mulVec_right (M : Matrix (Fin 3) (Fin 3) ℝ) (x y : R3) :
    r3Dot x (M *ᵥ y) = r3Dot (Mᵀ *ᵥ x) y := by
  simp [r3Dot, Matrix.mulVec, dotProduct, Fin.sum_univ_three, Matrix.transpose_apply]; ring

private theorem dotProduct_eq_r3Dot (x y : R3) : x ⬝ᵥ y = r3Dot x y := by
  simp [dotProduct, r3Dot, Fin.sum_univ_three]

/-! ## Centred row arrays and `BR` -/

/-- `b` is the centred polar row array (in some facet ordering) of a concrete bounded polytope
with centroid in its interior. -/
def IsCentredRows {m : Nat} (b : Fin m → F14.V3 ℝ) : Prop :=
  ∃ (K : Polytope) (P : HPoly) (e : Fin m ≃ Fin P.m),
    K.toSet = P.toSet ∧ P.Irredundant ∧
    (∀ i : Fin P.m, r3Dot (P.N i) (centroid K.toSet) < P.h i) ∧
    ∀ i : Fin m, b i = toV3 (P.polarRow (centroid K.toSet) (e i))

/-- Strictly norm-increasing parent map on `Fin (n+1)` fixing `0` is acyclic and reaches `0`. -/
theorem parent_acyclic {n : Nat} {b : Fin (n + 1) → F14.V3 ℝ} {p : Fin (n + 1) → Fin (n + 1)}
    (hp0 : p 0 = 0)
    (hinc : ∀ i, i ≠ 0 → F14.norm2 (b i) < F14.norm2 (b (p i))) :
    (∀ k i, 0 < k → p^[k] i = i → i = 0) ∧
    (∀ i, ∃ k, p^[k] i = 0) := by
  have hreach : ∀ i, ∃ k, p^[k] i = 0 := by
    intro i
    by_contra hno
    push Not at hno
    have hstep : ∀ k, F14.norm2 (b (p^[k] i)) < F14.norm2 (b (p^[k + 1] i)) := by
      intro k
      rw [Function.iterate_succ_apply']
      exact hinc _ (hno k)
    have hmono : StrictMono (fun k => F14.norm2 (b (p^[k] i))) :=
      strictMono_nat_of_lt_succ hstep
    have hinj : Function.Injective (fun k : Nat => p^[k] i) := fun k₁ k₂ heq =>
      hmono.injective (congrArg (fun j => F14.norm2 (b j)) heq)
    exact not_injective_infinite_finite (fun k : Nat => p^[k] i) hinj
  refine ⟨fun k i hk hfix => ?_, hreach⟩
  by_contra hi0
  have hno : ∀ m, p^[m] i ≠ 0 := by
    intro m hm
    have hstay : ∀ d, p^[m + d] i = 0 := by
      intro d
      induction d with
      | zero => simpa using hm
      | succ d ih =>
        rw [show m + (d + 1) = (m + d) + 1 by omega, Function.iterate_succ_apply', ih, hp0]
    have hdiv : p^[k * (m + 1)] i = i := by
      have : ∀ t, p^[k * t] i = i := by
        intro t
        induction t with
        | zero => simp
        | succ t ih =>
          rw [Nat.mul_succ, Function.iterate_add_apply, hfix, ih]
      exact this (m + 1)
    have hge : m ≤ k * (m + 1) := by nlinarith
    have := hstay (k * (m + 1) - m)
    rw [show m + (k * (m + 1) - m) = k * (m + 1) by omega, hdiv] at this
    exact hi0 this
  have hstep : ∀ m, F14.norm2 (b (p^[m] i)) < F14.norm2 (b (p^[m + 1] i)) := by
    intro m
    rw [Function.iterate_succ_apply']
    exact hinc _ (hno m)
  have hmono : StrictMono (fun m => F14.norm2 (b (p^[m] i))) :=
    strictMono_nat_of_lt_succ hstep
  have hlt := hmono hk
  simp only [Function.iterate_zero, id_eq, hfix] at hlt
  exact lt_irrefl _ hlt

/-- **BR (arbitrary facet count `n + 1`).** Every concrete monostable `(n + 1)`-facet polytope
yields centred polar rows `b` (row `0` = unique stable facet) and a strictly norm-increasing
weak-blocker parent map `p` with `p 0 = 0` and `F14.LinksGeOne b p`. -/
theorem br_of_mono {n : Nat} (K : Polytope) (hM : K.Mono) (hF : K.numFacets = n + 1) :
    ∃ (b : Fin (n + 1) → F14.V3 ℝ) (p : Fin (n + 1) → Fin (n + 1)),
      IsCentredRows b ∧
      p 0 = 0 ∧
      (∀ i, F14.Nonzero (b i)) ∧
      (∀ j, j ≠ 0 → F14.dot (b j) (b 0) < F14.norm2 (b 0)) ∧
      (∀ i, i ≠ 0 → p i ≠ i ∧ F14.norm2 (b i) ≤ F14.dot (b i) (b (p i)) ∧
        F14.norm2 (b i) < F14.norm2 (b (p i))) ∧
      F14.LinksGeOne b p := by
  obtain ⟨P, hKP, hIr, _, _⟩ := K.exists_irredundant
  have hg : ∀ i, r3Dot (P.N i) (centroid K.toSet) < P.h i := by
    have hint := hM.1
    rw [hKP, P.mem_interior_iff hIr.1] at hint
    rw [hKP]
    exact hint
  have hm : P.m = n + 1 := (K.numFacets_eq P hKP hIr hg).symm.trans hF
  have hmono_P : ∃ r : Fin P.m,
      (∀ j, j ≠ r → r3Dot (P.polarRow (centroid K.toSet) j) (P.polarRow (centroid K.toSet) r) <
        r3Norm2 (P.polarRow (centroid K.toSet) r)) ∧
      (∀ k, k ≠ r → ∃ j, j ≠ k ∧
        r3Norm2 (P.polarRow (centroid K.toSet) k) ≤
          r3Dot (P.polarRow (centroid K.toSet) j) (P.polarRow (centroid K.toSet) k)) := by
    have := hM
    unfold Polytope.Mono at this
    rw [hKP] at this
    exact (P.mono_iff_polar hIr hg (by rw [← hKP])).mp this
  obtain ⟨r, hroot, hoth⟩ := hmono_P
  let e0 : Fin (n + 1) ≃ Fin P.m := finCongr hm.symm
  let r0 : Fin (n + 1) := e0.symm r
  let e : Fin (n + 1) ≃ Fin P.m := (Equiv.swap (0 : Fin (n + 1)) r0).trans e0
  have he0 : e 0 = r := by simp [e, r0]
  let g := centroid K.toSet
  let b : Fin (n + 1) → F14.V3 ℝ := fun i => toV3 (P.polarRow g (e i))
  have hblk : ∀ i : Fin (n + 1), i ≠ 0 → ∃ j : Fin (n + 1), j ≠ i ∧
      r3Norm2 (P.polarRow g (e i)) ≤ r3Dot (P.polarRow g (e j)) (P.polarRow g (e i)) := by
    intro i hi0
    have heir : e i ≠ r := fun h => hi0 (e.injective (h.trans he0.symm))
    obtain ⟨j', hj'i, hle⟩ := hoth (e i) heir
    refine ⟨e.symm j', fun h => hj'i (by simpa using congrArg e h), by simpa using hle⟩
  classical
  let p : Fin (n + 1) → Fin (n + 1) := fun i =>
    if hi : i = 0 then 0 else Classical.choose (hblk i hi)
  have hnorm_lt : ∀ i j : Fin (n + 1), j ≠ i →
      r3Norm2 (P.polarRow g (e i)) ≤ r3Dot (P.polarRow g (e j)) (P.polarRow g (e i)) →
      r3Norm2 (P.polarRow g (e i)) < r3Norm2 (P.polarRow g (e j)) := by
    intro i j hji hle
    have hqi_ne : P.polarRow g (e i) ≠ 0 := P.polarRow_ne_zero hIr.1 hg (e i)
    have hqi_pos : 0 < r3Norm2 (P.polarRow g (e i)) := r3Norm2_pos hqi_ne
    have hcs := r3Dot_sq_le (P.polarRow g (e j)) (P.polarRow g (e i))
    have hle_norm : r3Norm2 (P.polarRow g (e i)) ≤ r3Norm2 (P.polarRow g (e j)) := by nlinarith
    refine lt_of_le_of_ne hle_norm ?_
    intro heq_n
    have hqj_eq : P.polarRow g (e j) = P.polarRow g (e i) :=
      r3Dot_eq_of_eq_norm_and_le hqi_ne (by rwa [r3Dot_comm]) heq_n.symm.le
    obtain ⟨xi, hxi1, hxi2⟩ := hIr.2 (e i)
    have h1 : r3Dot (P.polarRow g (e i)) (xi - g) = 1 :=
      (P.r3Dot_polarRow_eq_one hg (e i)).mpr hxi1
    rw [← hqj_eq] at h1
    have h2 : r3Dot (P.N (e j)) xi = P.h (e j) :=
      (P.r3Dot_polarRow_eq_one hg (e j)).mp h1
    have hlt := hxi2 (e j) (fun h => hji (e.injective h))
    linarith
  refine ⟨b, p, ⟨K, P, e, hKP, hIr, hg, fun _ => rfl⟩, by simp [p], ?_, ?_, ?_, ?_⟩
  · intro i
    exact (f14_nonzero_toV3_iff _).mpr (P.polarRow_ne_zero hIr.1 hg (e i))
  · intro j hj0
    rw [show b j = toV3 (P.polarRow g (e j)) from rfl,
      show b 0 = toV3 (P.polarRow g r) from by simp [b, he0],
      f14_dot_toV3, f14_norm2_toV3]
    exact hroot (e j) (fun h => hj0 (e.injective (h.trans he0.symm)))
  · intro i hi0
    have hpi : p i = Classical.choose (hblk i hi0) := by simp [p, hi0]
    have hspec := Classical.choose_spec (hblk i hi0)
    rw [hpi]
    refine ⟨hspec.1, ?_, ?_⟩
    · rw [f14_norm2_toV3, f14_dot_toV3, r3Dot_comm]
      exact hspec.2
    · rw [f14_norm2_toV3, f14_norm2_toV3]
      exact hnorm_lt i _ hspec.1 hspec.2
  · intro i
    have hi0 : i.succ ≠ 0 := Fin.succ_ne_zero i
    have hpi : p i.succ = Classical.choose (hblk i.succ hi0) := by simp [p, hi0]
    have hspec := Classical.choose_spec (hblk i.succ hi0)
    change F14.norm2 (b i.succ) ≤ F14.dot (b i.succ) (b (p i.succ))
    rw [hpi, f14_norm2_toV3, f14_dot_toV3, r3Dot_comm]
    exact hspec.2

/-! ## Symmetric positive definite 3×3 matrix square root -/

/-- Embed `F14.S3 ℝ` as a real 3×3 matrix. -/
def s3ToMat (M : F14.S3 ℝ) : Matrix (Fin 3) (Fin 3) ℝ :=
  Matrix.of ![![M.a, M.b, M.c], ![M.b, M.d, M.e], ![M.c, M.e, M.f]]

theorem s3ToMat_isHermitian (M : F14.S3 ℝ) : (s3ToMat M).IsHermitian := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [s3ToMat, Matrix.conjTranspose_apply]

theorem s3ToMat_mulVec (M : F14.S3 ℝ) (x : R3) :
    s3ToMat M *ᵥ x = ofV3 (F14.mulVec M (toV3 x)) := by
  ext i
  fin_cases i <;> simp [s3ToMat, Matrix.mulVec, dotProduct, Fin.sum_univ_three, ofV3, F14.mulVec,
    toV3, vec3]

theorem dot_s3ToMat_mulVec (M : F14.S3 ℝ) (x y : R3) :
    r3Dot x (s3ToMat M *ᵥ y) = F14.bil M (toV3 x) (toV3 y) := by
  rw [s3ToMat_mulVec]
  simp [r3Dot, F14.bil, F14.dot, toV3, ofV3, vec3]

theorem s3ToMat_posDef {M : F14.S3 ℝ} (hM : F14.PosDef M) : (s3ToMat M).PosDef := by
  refine Matrix.posDef_iff_dotProduct_mulVec.mpr ⟨s3ToMat_isHermitian M, fun x hx => ?_⟩
  rw [star_trivial, dotProduct_eq_r3Dot, dot_s3ToMat_mulVec]
  exact hM (toV3 x) ((f14_nonzero_toV3_iff x).mpr hx)

/-- Existence of a symmetric positive definite square root `A` of `s3ToMat M` with inverse `B`. -/
theorem exists_posDef_sqrt {M : F14.S3 ℝ} (hM : F14.PosDef M) :
    ∃ A B : Matrix (Fin 3) (Fin 3) ℝ,
      Aᵀ = A ∧ Bᵀ = B ∧ A * A = s3ToMat M ∧ A * B = 1 ∧ B * A = 1 ∧ A.PosDef := by
  have hPD : (s3ToMat M).PosDef := s3ToMat_posDef hM
  let hH := hPD.isHermitian
  let U : Matrix (Fin 3) (Fin 3) ℝ := (hH.eigenvectorUnitary : Matrix (Fin 3) (Fin 3) ℝ)
  let ev : Fin 3 → ℝ := hH.eigenvalues
  have hev_pos : ∀ i, 0 < ev i := hPD.eigenvalues_pos
  have hU_mul : U * Uᵀ = 1 := by
    simpa [U, Matrix.star_eq_conjTranspose, Matrix.conjTranspose_eq_transpose_of_trivial] using
      Unitary.coe_mul_star_self hH.eigenvectorUnitary
  have hU_mul' : Uᵀ * U = 1 := by
    simpa [U, Matrix.star_eq_conjTranspose, Matrix.conjTranspose_eq_transpose_of_trivial] using
      Unitary.coe_star_mul_self hH.eigenvectorUnitary
  let Ds : Matrix (Fin 3) (Fin 3) ℝ := Matrix.diagonal fun i => Real.sqrt (ev i)
  let Di : Matrix (Fin 3) (Fin 3) ℝ := Matrix.diagonal fun i => (Real.sqrt (ev i))⁻¹
  let A : Matrix (Fin 3) (Fin 3) ℝ := U * Ds * Uᵀ
  let B : Matrix (Fin 3) (Fin 3) ℝ := U * Di * Uᵀ
  have hAT : Aᵀ = A := by simp [A, Ds, Matrix.transpose_mul, Matrix.mul_assoc]
  have hBT : Bᵀ = B := by simp [B, Di, Matrix.transpose_mul, Matrix.mul_assoc]
  have hAA : A * A = s3ToMat M := by
    have hDs2 : Ds * Ds = Matrix.diagonal ev := by
      rw [Matrix.diagonal_mul_diagonal]
      congr 1; ext i; exact Real.mul_self_sqrt (hev_pos i).le
    have hspec : U * Matrix.diagonal ev * Uᵀ = s3ToMat M := by
      simpa [U, ev, Unitary.conjStarAlgAut_apply, Matrix.star_eq_conjTranspose,
        Matrix.conjTranspose_eq_transpose_of_trivial, RCLike.ofReal_real_eq_id, id_eq] using
        hH.spectral_theorem.symm
    calc A * A = U * Ds * (Uᵀ * U) * Ds * Uᵀ := by simp only [A, Matrix.mul_assoc]
      _ = U * (Ds * Ds) * Uᵀ := by rw [hU_mul', Matrix.mul_one]; simp only [Matrix.mul_assoc]
      _ = s3ToMat M := by rw [hDs2, hspec]
  have hAB : A * B = 1 := by
    have hDsDi : Ds * Di = 1 := by
      rw [Matrix.diagonal_mul_diagonal]
      convert Matrix.diagonal_one using 2; ext i
      exact mul_inv_cancel₀ (Real.sqrt_pos.mpr (hev_pos i)).ne'
    calc A * B = U * Ds * (Uᵀ * U) * Di * Uᵀ := by simp only [A, B, Matrix.mul_assoc]
      _ = U * (Ds * Di) * Uᵀ := by rw [hU_mul', Matrix.mul_one]; simp only [Matrix.mul_assoc]
      _ = 1 := by rw [hDsDi, Matrix.mul_one, hU_mul]
  have hBA : B * A = 1 := by
    have hDiDs : Di * Ds = 1 := by
      rw [Matrix.diagonal_mul_diagonal]
      convert Matrix.diagonal_one using 2; ext i
      exact inv_mul_cancel₀ (Real.sqrt_pos.mpr (hev_pos i)).ne'
    calc B * A = U * Di * (Uᵀ * U) * Ds * Uᵀ := by simp only [A, B, Matrix.mul_assoc]
      _ = U * (Di * Ds) * Uᵀ := by rw [hU_mul', Matrix.mul_one]; simp only [Matrix.mul_assoc]
      _ = 1 := by rw [hDiDs, Matrix.mul_one, hU_mul]
  have hAPD : A.PosDef := by
    refine Matrix.posDef_iff_dotProduct_mulVec.mpr
      ⟨by simpa [Matrix.IsHermitian, Matrix.conjTranspose_eq_transpose_of_trivial] using hAT,
       fun x hx => ?_⟩
    let y : R3 := Uᵀ *ᵥ x
    have hy_ne : y ≠ 0 := by
      intro h0
      have : x = 0 := by
        calc x = (U * Uᵀ) *ᵥ x := by rw [hU_mul, Matrix.one_mulVec]
          _ = U *ᵥ y := by rw [Matrix.mulVec_mulVec]
          _ = 0 := by rw [h0, Matrix.mulVec_zero]
      exact hx this
    have hval : star x ⬝ᵥ (A *ᵥ x) = ∑ i : Fin 3, Real.sqrt (ev i) * y i ^ 2 := by
      rw [star_trivial, dotProduct_eq_r3Dot]
      calc r3Dot x ((U * Ds * Uᵀ) *ᵥ x)
          = r3Dot x (U *ᵥ (Ds *ᵥ y)) := by rw [Matrix.mulVec_mulVec, Matrix.mulVec_mulVec]
        _ = r3Dot y (Ds *ᵥ y) := r3Dot_mulVec_right U x (Ds *ᵥ y)
        _ = ∑ i : Fin 3, Real.sqrt (ev i) * y i ^ 2 := by
            simp [Ds, r3Dot, Matrix.mulVec_diagonal, Fin.sum_univ_three]; ring
    rw [hval]
    have hex_nz : ∃ i : Fin 3, y i ≠ 0 := by
      by_contra hall; push Not at hall; exact hy_ne (funext hall)
    obtain ⟨i₀, hi₀⟩ := hex_nz
    exact lt_of_lt_of_le (mul_pos (Real.sqrt_pos.mpr (hev_pos i₀)) (sq_pos_of_ne_zero hi₀))
      (Finset.single_le_sum (fun i _ => mul_nonneg (Real.sqrt_nonneg _) (sq_nonneg _))
        (Finset.mem_univ i₀))
  exact ⟨A, B, hAT, hBT, hAA, hAB, hBA, hAPD⟩

/-! ## `NONTHIN` bridge (`f14review/REVIEW.md` §1.1) -/

/-- Body-level NONTHIN property on a concrete polytope `K`: for every irredundant H-presentation
and every unit vector `w`, some polar row `q_j` satisfies `max_k |q_k|² < c² (q_j · w)²`. -/
def BodyNonthin (c : ℝ) (K : Polytope) : Prop :=
  ∀ (P : HPoly), K.toSet = P.toSet → P.Irredundant →
    (∀ i, r3Dot (P.N i) (centroid K.toSet) < P.h i) →
    ∀ w : R3, r3Norm2 w = 1 →
      ∃ j : Fin P.m, ∀ k : Fin P.m,
        r3Norm2 (P.polarRow (centroid K.toSet) k) <
          c ^ 2 * r3Dot (P.polarRow (centroid K.toSet) j) w ^ 2

/-- **NONTHIN → `F14.Nonthin 15129` (`f14review/REVIEW.md` §1.1).**
If every concrete monostable 13-facet polytope satisfies `BodyNonthin 123 K`, then every centred
13-facet row array `(b, p)` satisfies `F14.Nonthin 15129 b (ch b) (pa b p)`. -/
theorem nonthin_of_body_nonthin
    (hBodyNT : ∀ K : Polytope, K.Mono → K.numFacets = 13 → BodyNonthin 123 K)
    {b : Fin 13 → F14.V3 ℝ} {p : Fin 13 → Fin 13}
    (hb : IsCentredRows b) :
    F14.Nonthin (15129 : ℝ) b (F14.ch b) (F14.pa b p) := by
  intro M lam w hPD hAll hw_nz heig k₀
  obtain ⟨K, P, e, hKP, hIr, hg, hb_eq⟩ := hb
  obtain ⟨A, B, hAT, hBT, hAA, hAB, hBA, hAPD⟩ := exists_posDef_sqrt hPD
  have hdetB : B.det ≠ 0 := by
    have : B.det * A.det = 1 := by rw [← Matrix.det_mul, hBA, Matrix.det_one]
    exact left_ne_zero_of_mul_eq_one this
  let g := centroid K.toSet
  let a : Fin 13 → R3 := fun i => A *ᵥ ofV3 (b i)
  have hdot_a : ∀ i j : Fin 13, r3Dot (a i) (a j) = F14.bil M (b i) (b j) := by
    intro i j
    calc r3Dot (A *ᵥ ofV3 (b i)) (A *ᵥ ofV3 (b j))
        = r3Dot (ofV3 (b i)) (Aᵀ *ᵥ (A *ᵥ ofV3 (b j))) := r3Dot_mulVec_left A _ _
      _ = r3Dot (ofV3 (b i)) (s3ToMat M *ᵥ ofV3 (b j)) := by rw [hAT, Matrix.mulVec_mulVec, hAA]
      _ = F14.bil M (b i) (b j) := by rw [dot_s3ToMat_mulVec, toV3_ofV3, toV3_ofV3]
  have hnorm_a : ∀ i : Fin 13, r3Norm2 (a i) = F14.quad M (b i) := by
    intro i; rw [← r3Dot_self, hdot_a i i]; rfl
  have hdot_AB : ∀ u v : R3, r3Dot (A *ᵥ u) (B *ᵥ v) = r3Dot u v := by
    intro u v
    calc r3Dot (A *ᵥ u) (B *ᵥ v)
        = r3Dot u (Aᵀ *ᵥ (B *ᵥ v)) := r3Dot_mulVec_left A u (B *ᵥ v)
      _ = r3Dot u ((A * B) *ᵥ v) := by rw [hAT, Matrix.mulVec_mulVec]
      _ = r3Dot u v := by rw [hAB, Matrix.one_mulVec]
  let P' : HPoly := { m := 13, N := a, h := fun _ => 1 }
  let f : R3 →ₗ[ℝ] R3 := B.toLin'
  let fCLM : R3 →L[ℝ] R3 := f.toContinuousLinearMap
  have hdetf : f.det = B.det := by
    rw [← LinearMap.det_toMatrix']
    have : f.toMatrix' = B := LinearMap.toMatrix'_toLin' B
    rw [this]
  have hK'_eq : P'.toSet = (fun x => f (x - g)) '' K.toSet := by
    ext y
    constructor
    · intro hy
      refine ⟨g + A *ᵥ y, ?_, ?_⟩
      · rw [hKP]
        intro j
        let i := e.symm j
        have hi : e i = j := e.apply_symm_apply j
        rw [← hi, ← P.r3Dot_polarRow_lt_one hg (e i), add_sub_cancel_left]
        have hbi : P.polarRow g (e i) = ofV3 (b i) := by rw [hb_eq i, ofV3_toV3]
        rw [hbi]
        have heq_dot : r3Dot (ofV3 (b i)) (A *ᵥ y) = r3Dot (a i) y := by
          rw [r3Dot_mulVec_right, hAT]
        rw [heq_dot]; exact hy i
      · simp [f, add_sub_cancel_left, Matrix.mulVec_mulVec, hBA]
    · rintro ⟨x, hxK, rfl⟩ i
      have hxP : x ∈ P.toSet := hKP ▸ hxK
      have hle := (P.r3Dot_polarRow_lt_one hg (e i)).mpr (hxP (e i))
      have hbi : P.polarRow g (e i) = ofV3 (b i) := by rw [hb_eq i, ofV3_toV3]
      rw [hbi] at hle
      change r3Dot (A *ᵥ ofV3 (b i)) (B *ᵥ (x - g)) ≤ 1
      rw [hdot_AB]; exact hle
  have hK_comp : IsCompact K.toSet :=
    Metric.isCompact_of_isClosed_isBounded (hKP ▸ P.isClosed_toSet) K.bounded
  let eShift : R3 ≃ᵐ R3 := MeasurableEquiv.addRight (-g)
  have hmpShift : MeasurePreserving eShift volume volume := measurePreserving_add_right volume (-g)
  have hshift_eq : (fun x : R3 => x - g) '' K.toSet = eShift '' K.toSet := by
    ext z; simp [eShift, sub_eq_add_neg]
  have hS_comp : IsCompact ((fun x : R3 => x - g) '' K.toSet) :=
    hK_comp.image (continuous_id.sub continuous_const)
  have hK'_bdd : Bornology.IsBounded P'.toSet := by
    rw [hK'_eq]
    have himg : (fun x => f (x - g)) '' K.toSet = fCLM '' ((fun x => x - g) '' K.toSet) := by
      rw [Set.image_image]; rfl
    rw [himg]
    exact (hS_comp.image fCLM.continuous).isBounded
  have hK'_vol_eq : polyVol P'.toSet = |B.det| * polyVol K.toSet := by
    have hshift_vol : polyVol ((fun x => x - g) '' K.toSet) = polyVol K.toSet := by
      unfold polyVol
      rw [Measure.real, Measure.real, hshift_eq, eShift.image_eq_preimage_symm]
      have hsymm : (eShift.symm : R3 → R3) = fun x => x + g := by
        ext x; simp [eShift]
      rw [hsymm, (measurePreserving_add_right volume g).measure_preimage
        (hKP ▸ P.measurableSet_toSet).nullMeasurableSet]
    rw [hK'_eq]
    have himg : (fun x => f (x - g)) '' K.toSet = f '' ((fun x => x - g) '' K.toSet) := by
      rw [Set.image_image]
    rw [himg]
    unfold polyVol
    rw [Measure.real, Measure.addHaar_image_linearMap volume f _, hdetf,
      ENNReal.toReal_mul, ENNReal.toReal_ofReal (abs_nonneg _)]
    exact congrArg (|B.det| * ·) hshift_vol
  have hK'_vol_pos : 0 < polyVol P'.toSet := by
    rw [hK'_vol_eq]; exact mul_pos (abs_pos.mpr hdetB) K.vol_pos
  have hK'_cent : centroid P'.toSet = 0 := by
    have hK_int : IntegrableOn (fun x : R3 => x) K.toSet volume :=
      continuous_id.continuousOn.integrableOn_compact hK_comp
    have hshift_int : ∫ x in (fun z => z - g) '' K.toSet, x = 0 := by
      rw [hshift_eq, hmpShift.setIntegral_image_emb eShift.measurableEmbedding (fun x : R3 => x) K.toSet]
      have hsum : ∫ z in K.toSet, eShift z = (∫ z in K.toSet, z) - polyVol K.toSet • g := by
        have : (fun z : R3 => eShift z) = (fun z => z - g) := by
          ext z; simp [eShift, sub_eq_add_neg]
        rw [this, integral_sub hK_int (integrableOn_const (hs := hK_comp.measure_lt_top.ne)),
          setIntegral_const]; rfl
      have hvol_ne : polyVol K.toSet ≠ 0 := K.vol_pos.ne'
      have hg_mul : polyVol K.toSet • g = ∫ z in K.toSet, z := by
        dsimp [g, centroid]; rw [smul_smul, mul_inv_cancel₀ hvol_ne, one_smul]
      rw [hsum, hg_mul, sub_self]
    have himg : P'.toSet = fCLM '' ((fun z => z - g) '' K.toSet) := by
      rw [hK'_eq, Set.image_image]; rfl
    have hinj : Set.InjOn fCLM ((fun z => z - g) '' K.toSet) := fun x _ y _ hxy => by
      have := congrArg (fun v => A *ᵥ v) hxy
      simpa [fCLM, f, Matrix.mulVec_mulVec, hAB] using this
    have hcov := integral_image_eq_integral_abs_det_fderiv_smul volume hS_comp.isClosed.measurableSet
      (fun x _ => fCLM.hasFDerivAt.hasFDerivWithinAt) hinj (fun x : R3 => x)
    unfold centroid
    rw [himg, hcov]
    have hdet_abs : |(fCLM : R3 →ₗ[ℝ] R3).det| = |B.det| := by change |f.det| = _; rw [hdetf]
    simp_rw [hdet_abs]
    have hS_int : IntegrableOn (fun x : R3 => x) ((fun z => z - g) '' K.toSet) volume :=
      continuous_id.continuousOn.integrableOn_compact hS_comp
    have hcomm := fCLM.integral_comp_comm hS_int
    rw [integral_smul, hcomm, hshift_int, map_zero, smul_zero, smul_zero]
  let K' : Polytope := ⟨P'.toSet, ⟨P', rfl⟩, hK'_bdd, hK'_vol_pos⟩
  have hP'_ir : P'.Irredundant := by
    refine ⟨fun i => ?_, fun i => ?_⟩
    · intro h0
      change a i = 0 at h0
      have hb0 : ofV3 (b i) = 0 := by
        calc ofV3 (b i) = (B * A) *ᵥ ofV3 (b i) := by rw [hBA, Matrix.one_mulVec]
          _ = B *ᵥ a i := by rw [Matrix.mulVec_mulVec]
          _ = 0 := by rw [h0, Matrix.mulVec_zero]
      have := P.polarRow_ne_zero hIr.1 hg (e i)
      rw [hb_eq i, ofV3_toV3] at hb0
      exact this hb0
    · obtain ⟨xi, hxi1, hxi2⟩ := hIr.2 (e i)
      refine ⟨f (xi - g), ?_, fun j hji => ?_⟩
      · change r3Dot (A *ᵥ ofV3 (b i)) (B *ᵥ (xi - g)) = 1
        rw [hdot_AB]
        have hbi : P.polarRow g (e i) = ofV3 (b i) := by rw [hb_eq i, ofV3_toV3]
        rw [← hbi]; exact (P.r3Dot_polarRow_eq_one hg (e i)).mpr hxi1
      · change r3Dot (A *ᵥ ofV3 (b j)) (B *ᵥ (xi - g)) < 1
        rw [hdot_AB]
        have hbj : P.polarRow g (e j) = ofV3 (b j) := by rw [hb_eq j, ofV3_toV3]
        rw [← hbj]
        exact (P.r3Dot_polarRow_lt_one_strict hg (e j)).mpr
          (hxi2 (e j) (fun h => hji (e.injective h)))
  have hg' : ∀ i : Fin 13, r3Dot (P'.N i) (centroid K'.toSet) < P'.h i := fun i => by
    change r3Dot (a i) (centroid P'.toSet) < 1
    rw [hK'_cent, r3Dot_zero_right]; norm_num
  have hpol_a : ∀ i : Fin 13, P'.polarRow (centroid K'.toSet) i = a i := fun i => by
    change (1 - r3Dot (a i) (centroid P'.toSet))⁻¹ • a i = a i
    rw [hK'_cent, r3Dot_zero_right, sub_zero, inv_one, one_smul]
  have hK'_num : K'.numFacets = 13 := K'.numFacets_eq P' rfl hP'_ir hg'
  have hK'_mono : K'.Mono := by
    unfold Polytope.Mono
    change centroid P'.toSet ∈ interior P'.toSet ∧ _
    rw [P'.mono_iff_polar hP'_ir hg' rfl]
    simp_rw [hpol_a]
    obtain ⟨r, _, hmax⟩ := Finset.exists_max_image Finset.univ (fun i : Fin 13 => r3Norm2 (a i))
      ⟨0, Finset.mem_univ 0⟩
    have hroot : ∀ j : Fin 13, j ≠ r → r3Dot (a j) (a r) < r3Norm2 (a r) := by
      intro j hjr
      have hle_n : r3Norm2 (a j) ≤ r3Norm2 (a r) := hmax j (Finset.mem_univ j)
      have hcs := r3Dot_sq_le (a j) (a r)
      have har_pos : 0 < r3Norm2 (a r) := r3Norm2_pos (hP'_ir.1 r)
      have hle_d : r3Dot (a j) (a r) ≤ r3Norm2 (a r) := by nlinarith
      refine lt_of_le_of_ne hle_d ?_
      intro heq_d
      have hjeq : a j = a r := r3Dot_eq_of_eq_norm_and_le (hP'_ir.1 r) (by rw [r3Dot_comm, heq_d]) hle_n
      obtain ⟨xr, hxr1, hxr2⟩ := hP'_ir.2 r
      have := hxr2 j hjr
      change r3Dot (a j) xr < 1 at this
      rw [hjeq] at this
      change r3Dot (a r) xr = 1 at hxr1
      linarith
    have hblock : ∀ k : Fin 13, k ≠ 0 → ∃ j : Fin 13, j ≠ k ∧ r3Norm2 (a k) < r3Dot (a j) (a k) := by
      intro k hk0
      let i : Fin 12 := ⟨k.val - 1, by omega⟩
      have hsucc : i.succ = k := Fin.ext (by simp [i]; omega)
      have hall_i := (hAll i).2
      simp only [F14.u, F14.ch, F14.pa, hsucc] at hall_i
      have hlt : r3Norm2 (a k) < r3Dot (a (p k)) (a k) := by
        rw [hnorm_a k, hdot_a (p k) k]
        have hsym : F14.bil M (b k) (b (p k)) = F14.bil M (b (p k)) (b k) := by
          simp [F14.bil, F14.dot, F14.mulVec]; ring
        linarith
      have hne : p k ≠ k := by
        intro heq; rw [heq, r3Dot_self] at hlt; exact lt_irrefl _ hlt
      exact ⟨p k, hne, hlt⟩
    have hr0 : r = 0 := by
      by_contra hne
      obtain ⟨j, hjr, hlt⟩ := hblock r hne
      linarith [hroot j hjr]
    subst hr0
    exact ⟨0, hroot, fun k hk0 => let ⟨j, hj, hlt⟩ := hblock k hk0; ⟨j, hj, hlt.le⟩⟩
  have hw_pos : 0 < F14.norm2 w := F14.norm2_pos hw_nz
  have hlam_pos : 0 < lam := by
    have hq := hPD w hw_nz
    simp only [F14.quad, F14.bil, heig] at hq
    have : F14.dot w (F14.smul lam w) = lam * F14.norm2 w := by
      simp [F14.dot, F14.smul, F14.norm2]; ring
    rw [this] at hq
    nlinarith
  have hAw : A *ᵥ ofV3 w = Real.sqrt lam • ofV3 w := by
    have hM_eig : s3ToMat M *ᵥ ofV3 w = lam • ofV3 w := by
      rw [s3ToMat_mulVec, toV3_ofV3, heig]
      ext i; fin_cases i <;> simp [ofV3, F14.smul, vec3]
    let dvec : R3 := (A - Real.sqrt lam • (1 : Matrix (Fin 3) (Fin 3) ℝ)) *ᵥ ofV3 w
    have hmul0 : (A + Real.sqrt lam • (1 : Matrix (Fin 3) (Fin 3) ℝ)) *ᵥ dvec = 0 := by
      dsimp [dvec]
      rw [Matrix.mulVec_mulVec]
      have hprod : (A + Real.sqrt lam • (1 : Matrix (Fin 3) (Fin 3) ℝ)) *
          (A - Real.sqrt lam • (1 : Matrix (Fin 3) (Fin 3) ℝ)) =
          s3ToMat M - lam • (1 : Matrix (Fin 3) (Fin 3) ℝ) := by
        rw [Matrix.add_mul, Matrix.mul_sub, Matrix.mul_sub, hAA,
          Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_one, Matrix.one_mul,
          Matrix.smul_mul, Matrix.one_mul, smul_smul,
          Real.mul_self_sqrt hlam_pos.le]
        abel
      rw [hprod, Matrix.sub_mulVec, hM_eig, Matrix.smul_mulVec, Matrix.one_mulVec, sub_self]
    have hd0 : dvec = 0 := by
      by_contra hne
      have h1 : 0 < dvec ⬝ᵥ (A *ᵥ dvec) := by
        simpa [star_trivial] using (Matrix.posDef_iff_dotProduct_mulVec.mp hAPD).2 hne
      have h2 : 0 < Real.sqrt lam * (dvec ⬝ᵥ dvec) := by
        refine mul_pos (Real.sqrt_pos.mpr hlam_pos) ?_
        rw [dotProduct_eq_r3Dot, r3Dot_self]; exact r3Norm2_pos hne
      have h3 : dvec ⬝ᵥ ((A + Real.sqrt lam • (1 : Matrix (Fin 3) (Fin 3) ℝ)) *ᵥ dvec) = 0 := by
        rw [hmul0, dotProduct_zero]
      rw [Matrix.add_mulVec, dotProduct_add, Matrix.smul_mulVec, Matrix.one_mulVec,
        dotProduct_smul, smul_eq_mul] at h3
      linarith
    have : A *ᵥ ofV3 w - Real.sqrt lam • ofV3 w = 0 := by
      simpa [dvec, Matrix.sub_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec] using hd0
    exact sub_eq_zero.mp this
  let wh : R3 := (Real.sqrt (F14.norm2 w))⁻¹ • ofV3 w
  have hwh_norm : r3Norm2 wh = 1 := by
    rw [r3Norm2_smul, f14_norm2_ofV3, inv_pow, Real.sq_sqrt hw_pos.le, inv_mul_cancel₀ hw_pos.ne']
  obtain ⟨j, hj⟩ := hBodyNT K' hK'_mono hK'_num P' rfl hP'_ir hg' wh hwh_norm
  refine ⟨j, ?_⟩
  have hjk := hj k₀
  rw [hpol_a k₀, hpol_a j, hnorm_a k₀] at hjk
  have hdot_aj : r3Dot (a j) wh =
      (Real.sqrt lam / Real.sqrt (F14.norm2 w)) * F14.dot (b j) w := by
    have h2 : A *ᵥ wh = (Real.sqrt lam / Real.sqrt (F14.norm2 w)) • ofV3 w := by
      dsimp [wh]; rw [Matrix.mulVec_smul, hAw, smul_smul, div_eq_inv_mul, mul_comm]
    change r3Dot (A *ᵥ ofV3 (b j)) wh = _
    rw [r3Dot_mulVec_left, hAT, h2, r3Dot_smul_right, f14_dot_ofV3]
  rw [hdot_aj, mul_pow, div_pow, Real.sq_sqrt hlam_pos.le, Real.sq_sqrt hw_pos.le] at hjk
  have h15129 : (123 : ℝ) ^ 2 = (15129 : ℝ) := by norm_num
  rw [h15129] at hjk
  have := mul_lt_mul_of_pos_right hjk hw_pos
  have hsimp : (15129 : ℝ) * (lam / F14.norm2 w * F14.dot (b j) w ^ 2) * F14.norm2 w =
      (15129 : ℝ) * lam * F14.dot (b j) w ^ 2 := by
    field_simp [hw_pos.ne']
  rwa [hsimp] at this

end LeanGeom
