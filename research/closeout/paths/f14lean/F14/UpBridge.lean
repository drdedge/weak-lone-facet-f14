import F14.Variant
import F14.UpWitness14

/-!
# UP from the rational certificate (corollaries of the route variants)

**Labelled corollary; the bridge is a hypothesis.** `UP.Cert d` (module `F14.UpCert`) is a finite
exact statement about rational data: fourteen planes, the vertices and faces of the polytope they
cut out, its exact centroid by cone volumes, and the residual signs (one facet `< 0`, every other
`≥ 0`). The kernel checks `UP.Cert UP.Witness14.data` (Paper A's witness) by `decide +kernel`.

The step from `UP.Cert d` to a body `K` with `Mono K ∧ facets K = 14` is geometry about real
polytopes, which `Mono` and `facets` (opaque here) do not let Lean see. It enters as the explicit
hypothesis `hB : CertBridge facets Mono` below, stated for **every** certificate, not for one body.
Its informal proof is in `research/closeout/paths/uplean/README.md`, "The bridge".

These theorems replace the hypothesis `S.up` (UP) of `Setting` by `hB`; nothing else changes.
-/

namespace F14
open Lean.Grind Std

variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]
variable {Body : Type}

/-- **The UP bridge** (informal, a hypothesis): every rational certificate describes a homogeneous
convex polyhedron with 14 facets and exactly one stable facet (boundary contact unstable). -/
def CertBridge (facets : Body → Nat) (Mono : Body → Prop) : Prop :=
  ∀ d : UP.Data, UP.Cert d → ∃ K, Mono K ∧ facets K = 14

/-- UP from the bridge and the kernel-checked certificate of Paper A's witness. -/
theorem up_of_cert {facets : Body → Nat} {Mono : Body → Prop} (hB : CertBridge facets Mono) :
    ∃ K, Mono K ∧ facets K = 14 :=
  hB _ UP.Witness14.cert

omit [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
/-- `Setting` at 14 facets with `up` supplied by the certificate. -/
theorem setting_of_cert {facets : Body → Nat} {Mono : Body → Prop}
    {Adm : (Fin 13 → V3 R) → (Fin 13 → Fin 13) → Prop} (hB : CertBridge facets Mono)
    (hlow : ∀ K, Mono K → 13 ≤ facets K)
    (hbr : ∀ K, Mono K → facets K = 13 → ∃ b p, Adm b p ∧ LinksGeOne b p) :
    Setting facets Mono 11 Adm :=
  ⟨up_of_cert hB, hlow, hbr⟩

/-- `fmin_eq_14_of_x13` with UP from the certificate (bridge `hB` as a hypothesis). -/
theorem fmin_eq_14_of_x13_cert {facets : Body → Nat} {Mono : Body → Prop}
    (Adm : (Fin 13 → V3 R) → (Fin 13 → Fin 13) → Prop) (hB : CertBridge facets Mono)
    (hlow : ∀ K, Mono K → 13 ≤ facets K)
    (hbr : ∀ K, Mono K → facets K = 13 → ∃ b p, Adm b p ∧ LinksGeOne b p)
    (hX13 : ∀ b p, Adm b p → LinksGeOne b p → ¬ HasWitness b p) :
    FMin facets Mono 14 :=
  fmin_eq_14_of_x13 Adm (setting_of_cert hB hlow hbr) hX13

/-- `fmin_eq_14_of_no13` with UP from the certificate (bridge `hB` as a hypothesis). -/
theorem fmin_eq_14_of_no13_cert {facets : Body → Nat} {Mono : Body → Prop}
    (hB : CertBridge facets Mono) (hlow : ∀ K, Mono K → 13 ≤ facets K)
    (h13 : ∀ K, Mono K → facets K ≠ 13) :
    FMin facets Mono 14 :=
  fmin_eq_14_of_no13 (up_of_cert hB) hlow h13

/-- `fmin_eq_14_either` with UP from the certificate (bridge `hB` as a hypothesis). -/
theorem fmin_eq_14_either_cert (hlub : Complete R) {facets : Body → Nat} {Mono : Body → Prop}
    (Adm : (Fin 13 → V3 R) → (Fin 13 → Fin 13) → Prop) (hB : CertBridge facets Mono)
    (hlow : ∀ K, Mono K → 13 ≤ facets K)
    (hbr : ∀ K, Mono K → facets K = 13 → ∃ b p, Adm b p ∧ LinksGeOne b p)
    (h : (∀ b p, Adm b p → Nonthin (15129 : R) b (ch b) (pa b p)) ∧
           (∀ b p, Adm b p → LinksGeOne b p → Flattenable b p) ∨
         (∀ b p, Adm b p → LinksGeOne b p → ¬ HasWitness b p)) :
    FMin facets Mono 14 :=
  fmin_eq_14_either hlub Adm (setting_of_cert hB hlow hbr) h

/-- `fmin_eq_14` (route RES) with UP from the certificate (bridge `hB` as a hypothesis). -/
theorem fmin_eq_14_cert (hlub : Complete R) {facets : Body → Nat} {Mono : Body → Prop}
    (Adm : (Fin 13 → V3 R) → (Fin 13 → Fin 13) → Prop) (hB : CertBridge facets Mono)
    (hlow : ∀ K, Mono K → 13 ≤ facets K)
    (hbr : ∀ K, Mono K → facets K = 13 → ∃ b p, Adm b p ∧ LinksGeOne b p)
    (hNT : ∀ b p, Adm b p → Nonthin (15129 : R) b (ch b) (pa b p))
    (hRES : ∀ b p, Adm b p → LinksGeOne b p → Flattenable b p) :
    FMin facets Mono 14 :=
  fmin_eq_14 hlub Adm (setting_of_cert hB hlow hbr) hNT hRES

end F14
