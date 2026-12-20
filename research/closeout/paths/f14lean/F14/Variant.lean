import F14.Top

/-!
# Route variants of node T

Both routes use the same `Setting` (UP, L12, BR + CEN). They differ only in how the 13-facet
hypothesis X13 (`¬ HasWitness` on admissible frame orbits) is supplied.

* Route RES: X13 from NONTHIN + RES (`fmin_eq_14`, unchanged).
* Route nonstrict13: X13 supplied directly, from the preprint's argument restated for weak
  comparisons. A witness metric `M0` on a frame orbit gives the body `M0^{-1/2} K`, centred, 13
  facets, all links `≥ 1` and the root strictly longest, i.e. monostable under boundary contact
  unstable; so a body-level exclusion gives `hX13` through the same GL bridge as `hNT` (informal).
* `fmin_eq_14_of_no13`: the body-level form, without `Adm`, BR or CEN.
-/

namespace F14
open Lean.Grind Std

variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]
variable {Body : Type}

/-- Route nonstrict13, orbit form: the same `Setting`, X13 as the 13-facet hypothesis. -/
theorem fmin_eq_14_of_x13 {facets : Body → Nat} {Mono : Body → Prop}
    (Adm : (Fin 13 → V3 R) → (Fin 13 → Fin 13) → Prop) (S : Setting facets Mono 11 Adm)
    (hX13 : ∀ b p, Adm b p → LinksGeOne b p → ¬ HasWitness b p) :
    FMin facets Mono 14 :=
  fmin_eq_of_x13 S hX13

/-- Route nonstrict13, body form: UP, L12 and "no monostable body has exactly 13 facets". -/
theorem fmin_eq_14_of_no13 {facets : Body → Nat} {Mono : Body → Prop}
    (hup : ∃ K, Mono K ∧ facets K = 14) (hlow : ∀ K, Mono K → 13 ≤ facets K)
    (h13 : ∀ K, Mono K → facets K ≠ 13) :
    FMin facets Mono 14 :=
  ⟨hup, fun K hK => by have := hlow K hK; have := h13 K hK; omega⟩

/-- Both routes in one statement: X13 from either RES (with NONTHIN) or a direct exclusion. -/
theorem fmin_eq_14_either (hlub : Complete R) {facets : Body → Nat} {Mono : Body → Prop}
    (Adm : (Fin 13 → V3 R) → (Fin 13 → Fin 13) → Prop) (S : Setting facets Mono 11 Adm)
    (h : (∀ b p, Adm b p → Nonthin (15129 : R) b (ch b) (pa b p)) ∧
           (∀ b p, Adm b p → LinksGeOne b p → Flattenable b p) ∨
         (∀ b p, Adm b p → LinksGeOne b p → ¬ HasWitness b p)) :
    FMin facets Mono 14 := by
  rcases h with ⟨hNT, hRES⟩ | hX13
  · exact fmin_eq_14 hlub Adm S hNT hRES
  · exact fmin_eq_14_of_x13 Adm S hX13

end F14
