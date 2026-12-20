import Mathlib.Algebra.Order.Archimedean.Real.Basic
import F14

/-!
# The chain over ℝ

The Std library is stated over any linearly ordered field `R` and asks for the
least-upper-bound property as the explicit hypothesis `F14.Complete R`. Mathlib supplies the
ordered-field instances on `ℝ` used by the Std library and the least-upper-bound property
(`complete_real`), so over `ℝ` the completeness hypothesis disappears. Theorems that never
use completeness (`fmin_eq_14_of_L4`, `thin_of_nonthin`, …) apply to `ℝ` as they stand.
-/

namespace F14

/-- `ℝ` has the least-upper-bound property. -/
theorem complete_real : Complete ℝ := by
  rintro P ⟨x, hx⟩ ⟨b, hb⟩
  obtain ⟨s, hs⟩ := Real.exists_isLUB (s := {x | P x}) ⟨x, hx⟩ ⟨b, fun y hy => hb y hy⟩
  exact ⟨s, fun y hy => hs.1 hy, fun c hc => hs.2 fun y hy => hc y hy⟩

/-- **Lemma C″ over ℝ.** -/
theorem lemma_C2_real {ι : Type} {x y : ι → V3 ℝ} {M0 M1 : S3 ℝ}
    (hM0 : PosDef M0) (h0 : InP x y M0) (h1 : StrictIn x y M1) (hM1 : ¬ PSD M1) :
    ∃ t, 0 < t ∧ t < 1 ∧ ThinMetric x y (lin M0 (msub M0 M1) t) :=
  lemma_C2 complete_real hM0 h0 h1 hM1

/-- **X13 ⟺ TH ∧ RES over ℝ.** -/
theorem x13_iff_real {n : Nat} {b : Fin (n+2) → V3 ℝ} {p : Fin (n+2) → Fin (n+2)} :
    ¬ HasWitness b p ↔ Thin (ch b) (pa b p) ∧ (HasWitness b p → Flattenable b p) :=
  x13_iff complete_real

/-- **F_min = 14 over ℝ, conditionally** (`F14.fmin_eq_14` with `R = ℝ`). Open hypothesis:
`hRES`. -/
theorem fmin_eq_14_real {Body : Type} {facets : Body → Nat} {Mono : Body → Prop}
    (Adm : (Fin 13 → V3 ℝ) → (Fin 13 → Fin 13) → Prop) (S : Setting facets Mono 11 Adm)
    (hNT : ∀ b p, Adm b p → Nonthin (15129 : ℝ) b (ch b) (pa b p))
    (hRES : ∀ b p, Adm b p → LinksGeOne b p → Flattenable b p) :
    FMin facets Mono 14 :=
  fmin_eq_14 complete_real Adm S hNT hRES

/-- **F_min = 14 over ℝ from TH + RES, conditionally** (`F14.fmin_eq_14_of_thin`, `R = ℝ`). -/
theorem fmin_eq_14_of_thin_real {Body : Type} {facets : Body → Nat} {Mono : Body → Prop}
    (Adm : (Fin 13 → V3 ℝ) → (Fin 13 → Fin 13) → Prop) (S : Setting facets Mono 11 Adm)
    (hTH : ∀ b p, Adm b p → Thin2 (ch b) (pa b p))
    (hRES : ∀ b p, Adm b p → LinksGeOne b p → Flattenable b p) :
    FMin facets Mono 14 :=
  fmin_eq_14_of_thin complete_real Adm S hTH hRES

end F14
