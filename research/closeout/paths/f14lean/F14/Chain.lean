import F14.Cone
import F14.Thin

/-!
# The chain on one orbit (node X13)

Per row array `b : Fin (n+2) → V3 R` (root `0`, `n+1` links) and parent map `p`, write
W = `HasWitness b p`, T = "a thin metric exists" (`¬ Thin`), and RES = `W → Flattenable b p`.

* **CERT** (`flattenable_iff_not_thin`): on an orbit with a witness metric, a C″ certificate
  exists if and only if a thin metric exists. Lemma C″ is the forward half (`lemma_C2`);
  the backward half is `M − ε wwᵀ` (`exists_flat_of_thinMetric`) and needs neither a witness
  nor completeness. So RES says "every witness orbit has a thin metric".
* **X13 ⟺ TH ∧ RES** (`x13_iff`): this is the tautology `¬W ⟺ ¬T ∧ (W → T)`. The split into
  TH and RES loses nothing, and RES is not a reduction of X13: it is X13 once TH holds.
* `x13_of_thin`, `x13_of_nonthin`: the two directions used by the top theorems, with TH in
  rank-two form or replaced by NONTHIN (node N1).
* `flattenable_iff_cpp`, `flattenable_iff_not_witnessKind`: `Flattenable` is exactly the CPP
  kind of `paths/cpp`, i.e. `int P̄ ≠ ∅` and not the WITNESS kind.

The third route, L4 (`not_witness_of_L4`), needs neither TH nor completeness.
Nothing here uses that `p` is a tree, that `b` is centred, or that `n + 2 = 13`.
-/

namespace F14
open Lean.Grind Std

variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]
variable {n : Nat} {b : Fin (n+2) → V3 R} {p : Fin (n+2) → Fin (n+2)}

/-- **CPP kind.** `Flattenable ⟺ int P̄ ≠ ∅ ∧ P̄ ⊄ PSD`. -/
theorem flattenable_iff_cpp :
    Flattenable b p ↔
      (∃ M, StrictIn (ch b) (pa b p) M) ∧ ∃ M, InP (ch b) (pa b p) M ∧ ¬ PSD M :=
  exists_flat_iff

/-- **Kinds.** `Flattenable ⟺ int P̄ ≠ ∅ ∧ ¬ WitnessKind`. So on an orbit in the bridge frame,
RES excludes the WITNESS kind *and* the orbits with `int P̄ = ∅` (DEGENERATE). -/
theorem flattenable_iff_not_witnessKind :
    Flattenable b p ↔ (∃ M, StrictIn (ch b) (pa b p) M) ∧ ¬ WitnessKind b p := by
  rw [flattenable_iff_cpp]
  constructor
  · rintro ⟨hs, M, hM, hn⟩
    exact ⟨hs, fun ⟨_, h⟩ => hn (h M hM)⟩
  · rintro ⟨hs, hw⟩
    exact ⟨hs, Classical.byContradiction fun h =>
      hw ⟨hs, fun M hM => Classical.byContradiction fun hn => h ⟨M, hM, hn⟩⟩⟩

/-- **A thin metric gives a C″ certificate** (no witness, no completeness). -/
theorem flattenable_of_thinMetric {M : S3 R} (hT : ThinMetric (ch b) (pa b p) M) :
    Flattenable b p :=
  exists_flat_of_thinMetric hT

/-- **CERT: on a witness orbit, C″ certificate ⟺ thin metric.** -/
theorem flattenable_iff_not_thin (hlub : Complete R) (hw : HasWitness b p) :
    Flattenable b p ↔ ¬ Thin (ch b) (pa b p) :=
  ⟨fun hf ht => not_witness_of_thin hlub ht hf hw, fun ht =>
    have ⟨_, hT⟩ := Classical.not_not.mp ht
    flattenable_of_thinMetric hT⟩

/-- **X13 implies TH** (node E1): an orbit without a witness metric has no thin metric. -/
theorem thin_of_x13 (h : ¬ HasWitness b p) : Thin (ch b) (pa b p) :=
  thin_of_no_witness fun ⟨M0, hM0, hl⟩ => h ⟨M0, hM0, fun i => Std.le_of_lt (hl i).2⟩

/-- **X13 ⟺ TH ∧ RES**, unconditionally (`¬W ⟺ ¬T ∧ (W → T)`). -/
theorem x13_iff (hlub : Complete R) :
    ¬ HasWitness b p ↔ Thin (ch b) (pa b p) ∧ (HasWitness b p → Flattenable b p) :=
  ⟨fun h => ⟨thin_of_x13 h, fun hw => absurd hw h⟩,
    fun ⟨ht, hres⟩ hw => not_witness_of_thin hlub ht (hres hw) hw⟩

/-- **X13 from TH + RES** (Lemma C″ and the rank-two reduction). -/
theorem x13_of_thin (hlub : Complete R) (hTH : Thin2 (ch b) (pa b p))
    (hRES : HasWitness b p → Flattenable b p) : ¬ HasWitness b p :=
  (x13_iff hlub).mpr ⟨thin_of_thin2 hTH, hRES⟩

/-- **X13 from NONTHIN + RES** (node N1 in place of TH). `c2 = 123²` in the application. -/
theorem x13_of_nonthin (hlub : Complete R) {c2 : R} (hc : 0 ≤ c2)
    (hNT : Nonthin c2 b (ch b) (pa b p)) (hRES : HasWitness b p → Flattenable b p) :
    ¬ HasWitness b p :=
  (x13_iff hlub).mpr ⟨thin_of_nonthin hc (fun i => ⟨i.succ, rfl⟩) hNT, hRES⟩

end F14
