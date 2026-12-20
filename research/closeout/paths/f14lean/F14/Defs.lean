import F14.Basic

/-!
# Links, cones and the predicates of the proof map

Notation of `PROOF_MAP.md`. A body is `K = {X : b_i·X ≤ 1}` with rows `b_0, …, b_{n+1}`,
row `0` the root, and parent map `p`. Link `i` compares the row `b_i` with its parent `b_{p(i)}`:

* `T_i = sym(b_i (b_i − b_{p(i)})ᵀ)` and `⟨M,T_i⟩ = b_iᵀM(b_i − b_{p(i)})`;
* the link `r_i(M) = b_iᵀMb_{p(i)} / b_iᵀMb_i`, so `r_i ≥ 1 ⟺ ⟨M,T_i⟩ ≤ 0` when `q_i > 0`.

**Contact convention** (REFERENCE §2, the census and NONTHIN): a facet is stable only if the
centroid's foot lies in its relative interior; a foot on the boundary is blocked. So a
monostable body gives links `r_i(I) ≥ 1` (weak), not `> 1` (`LinksGeOne`).

In Lean a link is a pair of vectors `(x, y) = (b_i, b_{p(i)})` and the sign is flipped:
`u M x y = −⟨M,T_i⟩`. A family of links is a pair `x y : ι → V3 R`.

| here | proof map |
|---|---|
| `AllLinks x y M` | `q_i(M) > 0` and `r_i(M) > 1` for all `i` |
| `InP x y M` | `M ∈ P̄(b)`: `⟨M,T_i⟩ ≤ 0` for all `i` |
| `StrictIn x y M` | `M ∈ int P̄(b)`: `⟨M,T_i⟩ < 0` for all `i` |
| `ThinMetric x y M` | a thin metric: PSD, singular, all links `> 1` |
| `Thin x y`, `Thin2 x y` | node TH: no thin metric (of rank two) |
| `LinksGeOne b p` | the bridge frame: `b_i·b_{p(i)} ≥ \|b_i\|²`, all links `≥ 1` at `M = I` |
| `HasWitness b p` | a positive definite `M0 ∈ P̄(b)` (a witness metric) |
| `Flattenable b p` | a C″ certificate, `int P̄(b) ⊄ PSD` (node RES; the CPP kind) |
| `WitnessKind b p` | the WITNESS kind of `paths/cpp`: `int P̄ ≠ ∅` and `P̄ ⊆ PSD` |
| `L4 b p` | an L4 certificate: `μ ≥ 0` with `Σ μ_i T_i ≻ 0` (node ALT) |
| `Nonthin c2 z x y` | the orbit form of NONTHIN (node NT) |

`HasWitness` ("has a witness metric") is not the WITNESS kind: `Example.ex1` has a witness
metric and is of CPP kind.
-/

namespace F14
open Lean.Grind Std

variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]
variable {ι κ : Type}

/-- The link functional `u M x y = xᵀMy − xᵀMx`. For `x = b_i`, `y = b_{p(i)}` this is
`−⟨M,T_i⟩ = q_i(M) (r_i(M) − 1)`. -/
def u (M : S3 R) (x y : V3 R) : R := bil M x y - quad M x

/-- Singular: a nonzero kernel vector. -/
def Singular (M : S3 R) : Prop := ∃ w, Nonzero w ∧ mulVec M w = ⟨0, 0, 0⟩
/-- Rank at least two: some 2×2 Gram determinant `Q(v₁)Q(v₂) − B(v₁,v₂)²` is positive. -/
def RankGe2 (M : S3 R) : Prop := ∃ v₁ v₂, 0 < quad M v₁ * quad M v₂ - bil M v₁ v₂ ^ 2

/-- Every link exceeds one: `q_i(M) > 0` and `u_i(M) > 0`, i.e. `r_i(M) > 1`
(see `allLinks_iff`). -/
def AllLinks (x y : ι → V3 R) (M : S3 R) : Prop := ∀ i, 0 < quad M (x i) ∧ 0 < u M (x i) (y i)
/-- The closed cone `P̄(b) = {M : ⟨M,T_i⟩ ≤ 0 ∀ i}` (all links `≥ 1`, any signature). -/
def InP (x y : ι → V3 R) (M : S3 R) : Prop := ∀ i, 0 ≤ u M (x i) (y i)
/-- The open cone `int P̄(b) = {M : ⟨M,T_i⟩ < 0 ∀ i}`. -/
def StrictIn (x y : ι → V3 R) (M : S3 R) : Prop := ∀ i, 0 < u M (x i) (y i)

/-- A **thin metric**: a singular PSD metric with all links `> 1`. -/
def ThinMetric (x y : ι → V3 R) (M : S3 R) : Prop := PSD M ∧ Singular M ∧ AllLinks x y M
/-- No thin metric exists. -/
def Thin (x y : ι → V3 R) : Prop := ¬ ∃ M, ThinMetric x y M
/-- **Node TH** (the thin theorem on one orbit): no thin metric of rank exactly two.
Equivalent to `Thin` for a nonempty finite family (`thin_of_thin2`). -/
def Thin2 (x y : ι → V3 R) : Prop := ¬ ∃ M, ThinMetric x y M ∧ RankGe2 M

/-! ## Row arrays and parent maps -/

/-- Child rows of the links: `ch b i = b_{i+1}`, the non-root rows. -/
def ch {n : Nat} (b : Fin (n+1) → V3 R) : Fin n → V3 R := fun i => b i.succ
/-- Parent rows of the links: `pa b p i = b_{p(i+1)}`. -/
def pa {n : Nat} (b : Fin (n+1) → V3 R) (p : Fin (n+1) → Fin (n+1)) : Fin n → V3 R :=
  fun i => b (p i.succ)

/-- **The bridge frame**: every non-root row satisfies `|b_i|² ≤ b_i·b_{p(i)}`, i.e. all links
are `≥ 1` at `M = I` (weak, by the contact convention above). This is what BR delivers. -/
def LinksGeOne {n : Nat} (b : Fin (n+1) → V3 R) (p : Fin (n+1) → Fin (n+1)) : Prop :=
  ∀ i, norm2 (ch b i) ≤ dot (ch b i) (pa b p i)

/-- `(b, p)` **has a witness metric**: some positive definite `M0` with all links `≥ 1`,
`M0 ∈ P̄(b) ∩ PD`. The bridge frame gives one with `M0 = I` (`hasWitness_of_rows`). -/
def HasWitness {n : Nat} (b : Fin (n+1) → V3 R) (p : Fin (n+1) → Fin (n+1)) : Prop :=
  ∃ M0, PosDef M0 ∧ InP (ch b) (pa b p) M0

/-- A **C″ certificate** (node RES): some `M ∈ int P̄(b)` is not PSD, `int P̄(b) ⊄ PSD`.
This is exactly the CPP kind of `paths/cpp` (`flattenable_iff_cpp`). -/
def Flattenable {n : Nat} (b : Fin (n+1) → V3 R) (p : Fin (n+1) → Fin (n+1)) : Prop :=
  ∃ M, StrictIn (ch b) (pa b p) M ∧ ¬ PSD M

/-- The **WITNESS kind** of `paths/cpp`: `int P̄(b) ≠ ∅` and `P̄(b) ⊆ PSD`. With
`int P̄ ≠ ∅`, it is the negation of `Flattenable` (`flattenable_iff_not_witnessKind`). -/
def WitnessKind {n : Nat} (b : Fin (n+1) → V3 R) (p : Fin (n+1) → Fin (n+1)) : Prop :=
  (∃ M, StrictIn (ch b) (pa b p) M) ∧ ∀ M, InP (ch b) (pa b p) M → PSD M

/-! ## The L4 certificate -/

/-- `T = sym(x (x − y)ᵀ)`, so that `⟨M,T⟩ = xᵀM(x − y) = −u M x y` (`inner_linkT`). -/
def linkT (x y : V3 R) : S3 R :=
  ⟨x.x*(x.x - y.x), (x.x*(x.y - y.y) + x.y*(x.x - y.x))/2,
   (x.x*(x.z - y.z) + x.z*(x.x - y.x))/2, x.y*(x.y - y.y),
   (x.y*(x.z - y.z) + x.z*(x.y - y.y))/2, x.z*(x.z - y.z)⟩

/-- `A + c·B`. -/
def maddSmul (A : S3 R) (c : R) (B : S3 R) : S3 R :=
  ⟨A.a + c*B.a, A.b + c*B.b, A.c + c*B.c, A.d + c*B.d, A.e + c*B.e, A.f + c*B.f⟩

/-- `S(μ) = Σ_{i ∈ L} μ_i T_i`. -/
def smu (L : List ι) (μ : ι → R) (x y : ι → V3 R) : S3 R :=
  L.foldr (fun i S => maddSmul S (μ i) (linkT (x i) (y i))) ⟨0, 0, 0, 0, 0, 0⟩

/-- An **L4 certificate**: weights `μ ≥ 0` with `S(μ) = Σ_i μ_i T_i` positive definite. -/
def L4 {n : Nat} (b : Fin (n+1) → V3 R) (p : Fin (n+1) → Fin (n+1)) : Prop :=
  ∃ μ : Fin n → R, (∀ i, 0 ≤ μ i) ∧ PosDef (smu (List.finRange n) μ (ch b) (pa b p))

/-! ## NONTHIN -/

/-- **Orbit form of NONTHIN** (node NT), tested on eigenpairs and free of square roots.
`z` lists the rows. For every positive definite `M` with all links `> 1`, every eigenpair
`M w = λ w` (`w ≠ 0`) and every row `z_k` there is a row `z_j` with
`(z_kᵀ M z_k) |w|² < c2 · λ · (z_j·w)²`.

**Bridge from NONTHIN** (`c2 = 123²`; REVIEW §1.1, routine, not in Lean). Let `M ≻ 0` have all
links `> 1` on a centred admissible orbit and put `a_k = M^{1/2} z_k`, the rows of
`K′ = M^{−1/2} K`.
* `K′` is centred and bounded with 13 genuine facets (a linear image).
* Its links at `I` are `r_i(M) > 1`, so every non-root foot is blocked strictly and the nearest
  facet is the only stable one, under either contact convention.
* NONTHIN for `K′`: `max_j |a_j·ŵ| > max_k |a_k| / 123` for every unit `ŵ`.
* For an eigenpair `M w = λ w`: `|a_k|² = z_kᵀMz_k` and `a_j·ŵ = √λ z_j·w / |w|`; squaring
  gives this inequality verbatim, strict, over the same 13 rows.

Weaker than NONTHIN: only eigen-directions `ŵ` are tested. -/
def Nonthin (c2 : R) (z : κ → V3 R) (x y : ι → V3 R) : Prop :=
  ∀ (M : S3 R) (lam : R) (w : V3 R), PosDef M → AllLinks x y M → Nonzero w →
    mulVec M w = smul lam w →
    ∀ k, ∃ j, quad M (z k) * norm2 w < c2 * lam * dot (z j) w ^ 2

/-! ## Basic facts about links -/

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
/-- `u` is affine along a ray: `u(M − tN) = u(M) − t u(N)`. -/
theorem u_lin (M N : S3 R) (t : R) (x y : V3 R) :
    u (lin M N t) x y = u M x y - t * u N x y := by
  simp only [u, quad, bil, dot, mulVec, lin]; grind

/-- For `q > 0`: `u > 0 ⟺` the link ratio `xᵀMy / xᵀMx` exceeds one. -/
theorem u_pos_iff {M : S3 R} {x y : V3 R} (hq : 0 < quad M x) :
    0 < u M x y ↔ 1 < bil M x y / quad M x := by
  have e : bil M x y / quad M x * quad M x = bil M x y := by grind
  have h := Field.IsOrdered.mul_lt_mul_iff_of_pos_right (a := 1) (b := bil M x y / quad M x) hq
  rw [e] at h
  simp only [u]; grind

/-- For `q > 0`: `u ≥ 0 ⟺` the link ratio is at least one. -/
theorem u_nonneg_iff {M : S3 R} {x y : V3 R} (hq : 0 < quad M x) :
    0 ≤ u M x y ↔ 1 ≤ bil M x y / quad M x := by
  have e : bil M x y / quad M x * quad M x = bil M x y := by grind
  have h := Field.IsOrdered.mul_le_mul_iff_of_pos_right (a := 1) (b := bil M x y / quad M x) hq
  rw [e] at h
  simp only [u]; grind

/-- `AllLinks` is literally "`q_i(M) > 0` and `r_i(M) > 1` for every link". -/
theorem allLinks_iff {x y : ι → V3 R} {M : S3 R} :
    AllLinks x y M ↔ ∀ i, 0 < quad M (x i) ∧ 1 < bil M (x i) (y i) / quad M (x i) :=
  forall_congr' fun _ => ⟨fun h => ⟨h.1, (u_pos_iff h.1).mp h.2⟩,
    fun h => ⟨h.1, (u_pos_iff h.1).mpr h.2⟩⟩

/-- `HasWitness` is literally "some positive definite `M0` has every link ratio `r_i(M0) ≥ 1`",
provided the child rows are nonzero (genuine facets). -/
theorem hasWitness_iff {n : Nat} {b : Fin (n+1) → V3 R} {p : Fin (n+1) → Fin (n+1)}
    (hb : ∀ i, Nonzero (ch b i)) :
    HasWitness b p ↔ ∃ M0, PosDef M0 ∧ ∀ i, 1 ≤ bil M0 (ch b i) (pa b p i) / quad M0 (ch b i) :=
  ⟨fun ⟨M0, hM, h⟩ => ⟨M0, hM, fun i => (u_nonneg_iff (hM _ (hb i))).mp (h i)⟩,
    fun ⟨M0, hM, h⟩ => ⟨M0, hM, fun i => (u_nonneg_iff (hM _ (hb i))).mpr (h i)⟩⟩

/-- On a PSD form, `u > 0` forces `q > 0`. -/
theorem link_core {M : S3 R} (hM : PSD M) {x y : V3 R} (hu : 0 < u M x y) : 0 < quad M x := by
  rcases PartialOrder.le_iff_lt_or_eq.mp (hM x) with h | h
  · exact h
  · have := psd_null hM h.symm y
    simp only [u] at hu
    grind

/-- The identity metric. -/
def ident : S3 R := ⟨1, 0, 0, 1, 0, 1⟩

/-- The identity metric is positive definite. -/
theorem posDef_ident : PosDef (ident : S3 R) := fun v hv => by
  have := norm2_pos hv
  simp only [quad, bil, dot, mulVec, ident, norm2] at this ⊢; grind

/-- **Bridge, row level.** In the bridge frame (all links `≥ 1` at `M = I`), `M0 = I` is a
witness metric. -/
theorem hasWitness_of_rows {n : Nat} {b : Fin (n+1) → V3 R} {p : Fin (n+1) → Fin (n+1)}
    (h : LinksGeOne b p) : HasWitness b p :=
  ⟨ident, posDef_ident, fun i => by
    have := h i; simp only [u, quad, bil, dot, mulVec, ident, norm2] at this ⊢; grind⟩

end F14
