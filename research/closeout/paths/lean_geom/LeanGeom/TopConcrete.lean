import LeanGeom.CertBridge
import LeanGeom.BRBridge
import F14Real

/-!
# Concrete top-level theorems for `F_min = 14`

We instantiate `F14.fmin_eq_14_of_x13_cert` and `F14.fmin_eq_14_cert` with concrete 3-D convex
polytopes (`Polytope`, `Polytope.numFacets`, `Polytope.Mono`).

* **Discharged completely (zero hypotheses beyond Lean's standard axioms):**
  - `certBridge_concrete : F14.CertBridge Polytope.numFacets Polytope.Mono`
  - `exists_monostable_14 : ∃ K : Polytope, Polytope.Mono K ∧ K.numFacets = 14` (UP)
  - `br_of_mono`: any concrete monostable `(n+1)`-facet polytope gives centred polar rows and an
    acyclic weak-blocker tree with `F14.LinksGeOne`
  - `nonthin_of_body_nonthin`: body-level `BodyNonthin 123` implies `F14.Nonthin 15129`
* **Remaining external hypotheses (inherited or open, explicit arguments below):**
  - `hLow`: L12 (no concrete monostable polytope has `≤ 12` facets)
  - `hCEN`: CEN (every valid weak-blocker tree of a centred 13-facet monostable polytope lies in
    the surviving census predicate `Adm`)
  - `hBodyNT` / `hNT`: NONTHIN (inherited, credited)
  - `hX13` / `hRES`: the 13-facet exclusion (route nonstrict13 or route RES)
-/

namespace LeanGeom

/-- Concrete `Setting` at 14 facets with `up` discharged by `UP.Witness14.cert` and `br` split
into `br_of_mono` + `hCEN`. -/
theorem setting_concrete
    (Adm : (Fin 13 → F14.V3 ℝ) → (Fin 13 → Fin 13) → Prop)
    (hLow : ∀ K : Polytope, K.Mono → 13 ≤ K.numFacets)
    (hCEN : ∀ b p, IsCentredRows b → p 0 = 0 →
      (∀ i, F14.Nonzero (b i)) →
      (∀ j, j ≠ 0 → F14.dot (b j) (b 0) < F14.norm2 (b 0)) →
      (∀ i, i ≠ 0 → p i ≠ i ∧ F14.norm2 (b i) ≤ F14.dot (b i) (b (p i)) ∧
        F14.norm2 (b i) < F14.norm2 (b (p i))) →
      Adm b p) :
    F14.Setting Polytope.numFacets Polytope.Mono 11 Adm :=
  F14.setting_of_cert certBridge_concrete hLow fun K hM hF => by
    obtain ⟨b, p, hb, hp0, hnz, hrt, hblk, hlinks⟩ := br_of_mono K hM hF
    exact ⟨b, p, hCEN b p hb hp0 hnz hrt hblk, hlinks⟩

/-- **`F_min = 14` on concrete polytopes (route nonstrict13).**
`UP` (`CertBridge`) and `BR` are completely discharged; remaining hypotheses are `hLow` (L12),
`hCEN` (census of 13-facet weak-blocker trees), and `hX13`. -/
theorem fmin_eq_14_of_x13_concrete
    (Adm : (Fin 13 → F14.V3 ℝ) → (Fin 13 → Fin 13) → Prop)
    (hLow : ∀ K : Polytope, K.Mono → 13 ≤ K.numFacets)
    (hCEN : ∀ b p, IsCentredRows b → p 0 = 0 →
      (∀ i, F14.Nonzero (b i)) →
      (∀ j, j ≠ 0 → F14.dot (b j) (b 0) < F14.norm2 (b 0)) →
      (∀ i, i ≠ 0 → p i ≠ i ∧ F14.norm2 (b i) ≤ F14.dot (b i) (b (p i)) ∧
        F14.norm2 (b i) < F14.norm2 (b (p i))) →
      Adm b p)
    (hX13 : ∀ b p, Adm b p → F14.LinksGeOne b p → ¬ F14.HasWitness b p) :
    F14.FMin Polytope.numFacets Polytope.Mono 14 :=
  F14.fmin_eq_14_of_x13_cert Adm certBridge_concrete hLow
    (fun K hM hF => by
      obtain ⟨b, p, hb, hp0, hnz, hrt, hblk, hlinks⟩ := br_of_mono K hM hF
      exact ⟨b, p, hCEN b p hb hp0 hnz hrt hblk, hlinks⟩)
    hX13

/-- **`F_min = 14` on concrete polytopes (route RES, with orbit-level `hNT`).**
`UP` (`CertBridge`) and `BR` are completely discharged; remaining hypotheses are `hLow` (L12),
`hCEN`, `hNT` (NONTHIN orbit form), and `hRES`. -/
theorem fmin_eq_14_concrete
    (Adm : (Fin 13 → F14.V3 ℝ) → (Fin 13 → Fin 13) → Prop)
    (hLow : ∀ K : Polytope, K.Mono → 13 ≤ K.numFacets)
    (hCEN : ∀ b p, IsCentredRows b → p 0 = 0 →
      (∀ i, F14.Nonzero (b i)) →
      (∀ j, j ≠ 0 → F14.dot (b j) (b 0) < F14.norm2 (b 0)) →
      (∀ i, i ≠ 0 → p i ≠ i ∧ F14.norm2 (b i) ≤ F14.dot (b i) (b (p i)) ∧
        F14.norm2 (b i) < F14.norm2 (b (p i))) →
      Adm b p)
    (hNT : ∀ b p, Adm b p → F14.Nonthin (15129 : ℝ) b (F14.ch b) (F14.pa b p))
    (hRES : ∀ b p, Adm b p → F14.LinksGeOne b p → F14.Flattenable b p) :
    F14.FMin Polytope.numFacets Polytope.Mono 14 :=
  F14.fmin_eq_14_cert F14.complete_real Adm certBridge_concrete hLow
    (fun K hM hF => by
      obtain ⟨b, p, hb, hp0, hnz, hrt, hblk, hlinks⟩ := br_of_mono K hM hF
      exact ⟨b, p, hCEN b p hb hp0 hnz hrt hblk, hlinks⟩)
    hNT hRES

/-- **`F_min = 14` on concrete polytopes (route RES, with body-level `hBodyNT`).**
`UP`, `BR`, and the `NONTHIN → F14.Nonthin 15129` bridge are all discharged; remaining hypotheses
are `hLow` (L12), `hCEN`, `hBodyNT` (body-level NONTHIN with constant `123`), and `hRES`. -/
theorem fmin_eq_14_body_concrete
    (Adm : (Fin 13 → F14.V3 ℝ) → (Fin 13 → Fin 13) → Prop)
    (hAdmRows : ∀ b p, Adm b p → IsCentredRows b)
    (hLow : ∀ K : Polytope, K.Mono → 13 ≤ K.numFacets)
    (hCEN : ∀ b p, IsCentredRows b → p 0 = 0 →
      (∀ i, F14.Nonzero (b i)) →
      (∀ j, j ≠ 0 → F14.dot (b j) (b 0) < F14.norm2 (b 0)) →
      (∀ i, i ≠ 0 → p i ≠ i ∧ F14.norm2 (b i) ≤ F14.dot (b i) (b (p i)) ∧
        F14.norm2 (b i) < F14.norm2 (b (p i))) →
      Adm b p)
    (hBodyNT : ∀ K : Polytope, K.Mono → K.numFacets = 13 → BodyNonthin 123 K)
    (hRES : ∀ b p, Adm b p → F14.LinksGeOne b p → F14.Flattenable b p) :
    F14.FMin Polytope.numFacets Polytope.Mono 14 :=
  fmin_eq_14_concrete Adm hLow hCEN
    (fun b p hA => nonthin_of_body_nonthin hBodyNT (hAdmRows b p hA))
    hRES

end LeanGeom
