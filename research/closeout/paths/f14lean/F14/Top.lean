import F14.Chain
import F14.L4

/-!
# F_min = 14, conditionally (node T)

**This file does not prove F_min = 14.** It proves that F_min = 14 follows from named
hypotheses, each a node of `PROOF_MAP.md` that is not formalised here.

Bodies are an abstract type `Body` with a facet count `facets` and a predicate `Mono`
("homogeneous convex polyhedron with exactly one stable facet"); neither is defined in Lean.
**Contact convention:** a facet is stable only if the centroid's foot lies in its relative
interior; a foot on the boundary is blocked, so BR delivers weak links `≥ 1` (`LinksGeOne`).
Centred row arrays enter only through the opaque predicate `Adm b p` ("`b` is the centred row
array of a bounded polytope with 13 genuine facets and `p` is one of the parent maps 4+8, 5+7,
6+6 surviving the census"). `FMin facets Mono m` is "a monostable body with `m` facets exists
and none has fewer".

| hypothesis | node | status |
|---|---|---|
| `Setting.up`  | UP: a monostable 14-facet body exists | exact computation outside Lean (a rational certificate is still to be written) |
| `Setting.low` | L12: no monostable body with `≤ 12` facets | inherited, credited |
| `Setting.br`  | BR + CEN: a monostable 13-facet body yields `(b, p)` with `Adm b p` and `LinksGeOne b p` | CEN inherited, credited; BR an informal bridge (routine, about one page) |
| `hNT`  | NT: NONTHIN in orbit form, `c2 = 123²` | inherited, credited; NONTHIN → `Nonthin` an informal bridge (routine, see `Nonthin`) |
| `hRES` | RES: in the bridge frame, `int P̄(b) ⊄ PSD` | **the only open hypothesis** of `fmin_eq_14` |
| `hTH`  | TH (only in `fmin_eq_14_of_thin`) | closed by `hNT` through `thin_of_nonthin`; kept as the NONTHIN-free variant |
| `hL4`  | L4ALL (only in `fmin_eq_14_of_L4`) | open, stronger than RES |

**DEGENERATE orbits.** In the bridge frame `I ∈ P̄(b) ∩ PD`, and `Flattenable` needs
`int P̄(b) ≠ ∅`. So `hRES` asserts two things (`flattenable_iff_not_witnessKind`): no frame orbit
is of WITNESS kind, **and** no frame orbit has `int P̄(b) = ∅` (DEGENERATE with the positive
definite point `I`). A box certificate with a strict `N` (advisor4) covers the degenerate set
automatically; a pointwise or structural argument for "not WITNESS kind" does not, and needs a
separate argument for it.
-/

namespace F14
open Lean.Grind Std

variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]
variable {Body : Type}

/-- `F_min = m`: a body with `m` facets satisfies `Mono`, and every body satisfying `Mono` has at
least `m` facets. -/
def FMin (facets : Body → Nat) (Mono : Body → Prop) (m : Nat) : Prop :=
  (∃ K, Mono K ∧ facets K = m) ∧ ∀ K, Mono K → m ≤ facets K

/-- **The setting of node T at facet count `n + 3`**: UP, the lower bound below `n + 2`, and the
bridge BR + CEN from monostable `(n+2)`-facet bodies to admissible row arrays in the bridge
frame. For F_min = 14, `n = 11`. -/
structure Setting (facets : Body → Nat) (Mono : Body → Prop) (n : Nat)
    (Adm : (Fin (n+2) → V3 R) → (Fin (n+2) → Fin (n+2)) → Prop) : Prop where
  /-- UP: a monostable body with `n + 3` facets exists. -/
  up : ∃ K, Mono K ∧ facets K = n + 3
  /-- L12 (for `n = 11`): every monostable body has at least `n + 2` facets. -/
  low : ∀ K, Mono K → n + 2 ≤ facets K
  /-- BR + CEN: a monostable `(n+2)`-facet body gives an admissible orbit in the bridge frame. -/
  br : ∀ K, Mono K → facets K = n + 2 → ∃ b p, Adm b p ∧ LinksGeOne b p

/-- **Lower bound, any facet count.** If no monostable body has fewer than `n + 2` facets, every
monostable `(n+2)`-facet body gives an admissible orbit in the bridge frame, and no such orbit
has a witness metric (X13), then every monostable body has at least `n + 3` facets. -/
theorem lower_of_x13 {facets : Body → Nat} {Mono : Body → Prop} {n : Nat}
    {Adm : (Fin (n+2) → V3 R) → (Fin (n+2) → Fin (n+2)) → Prop}
    (hLow : ∀ K, Mono K → n + 2 ≤ facets K)
    (hBR : ∀ K, Mono K → facets K = n + 2 → ∃ b p, Adm b p ∧ LinksGeOne b p)
    (hX13 : ∀ b p, Adm b p → LinksGeOne b p → ¬ HasWitness b p) :
    ∀ K, Mono K → n + 3 ≤ facets K := fun K hK => by
  have := hLow K hK
  have : facets K ≠ n + 2 := fun h =>
    have ⟨b, p, hA, hrows⟩ := hBR K hK h
    hX13 b p hA hrows (hasWitness_of_rows hrows)
  omega

/-- **Assembly, any facet count.** In the setting, X13 on admissible frame orbits gives
`F_min = n + 3`. -/
theorem fmin_eq_of_x13 {facets : Body → Nat} {Mono : Body → Prop} {n : Nat}
    {Adm : (Fin (n+2) → V3 R) → (Fin (n+2) → Fin (n+2)) → Prop} (S : Setting facets Mono n Adm)
    (hX13 : ∀ b p, Adm b p → LinksGeOne b p → ¬ HasWitness b p) : FMin facets Mono (n + 3) :=
  ⟨S.up, lower_of_x13 S.low S.br hX13⟩

/-- **F_min = 14 from UP, L12, BR + CEN, NONTHIN and RES.** The only open hypothesis is `hRES`:
for every admissible orbit with all links `≥ 1` at `M = I`, some `M ∈ int P̄(b)` is not PSD.
By the contact convention (weak links), `hRES` also asserts that no such orbit has
`int P̄(b) = ∅` (DEGENERATE with the witness `I`); see the module docstring. -/
theorem fmin_eq_14 (hlub : Complete R) {facets : Body → Nat} {Mono : Body → Prop}
    (Adm : (Fin 13 → V3 R) → (Fin 13 → Fin 13) → Prop) (S : Setting facets Mono 11 Adm)
    (hNT : ∀ b p, Adm b p → Nonthin (15129 : R) b (ch b) (pa b p))
    (hRES : ∀ b p, Adm b p → LinksGeOne b p → Flattenable b p) :
    FMin facets Mono 14 :=
  fmin_eq_of_x13 S fun b p hA hr =>
    x13_of_nonthin hlub (OrderedRing.ofNat_nonneg 15129) (hNT b p hA) fun _ => hRES b p hA hr

/-- **F_min = 14 from UP, L12, BR + CEN, TH and RES**, without NONTHIN. -/
theorem fmin_eq_14_of_thin (hlub : Complete R) {facets : Body → Nat} {Mono : Body → Prop}
    (Adm : (Fin 13 → V3 R) → (Fin 13 → Fin 13) → Prop) (S : Setting facets Mono 11 Adm)
    (hTH : ∀ b p, Adm b p → Thin2 (ch b) (pa b p))
    (hRES : ∀ b p, Adm b p → LinksGeOne b p → Flattenable b p) :
    FMin facets Mono 14 :=
  fmin_eq_of_x13 S fun b p hA hr => x13_of_thin hlub (hTH b p hA) fun _ => hRES b p hA hr

/-- **F_min = 14 from UP, L12, BR + CEN and L4ALL.** No thin theorem and no completeness. -/
theorem fmin_eq_14_of_L4 {facets : Body → Nat} {Mono : Body → Prop}
    (Adm : (Fin 13 → V3 R) → (Fin 13 → Fin 13) → Prop) (S : Setting facets Mono 11 Adm)
    (hL4 : ∀ b p, Adm b p → L4 b p) :
    FMin facets Mono 14 :=
  fmin_eq_of_x13 S fun b p hA _ => not_witness_of_L4 (hL4 b p hA)

end F14
