import F14.Basic
import F14.Defs
import F14.Cone
import F14.Thin
import F14.L4
import F14.Chain
import F14.Top
import F14.Variant
import F14.UpCert
import F14.UpWitness14
import F14.UpBridge
import F14.Example

/-!
# F14: the reduction chain for F_min = 14

Root module. Import order follows the lemma DAG of `PROOF_MAP.md`:

`Basic` (forms over an ordered field) → `Defs` (links, cones, node predicates) →
{`Cone` (Lemma C″, node C2), `Thin` (rank two, flattening, inflation, nodes E1 and N1),
`L4` (node ALT)} → `Chain` (node X13 on one orbit: CERT, X13 ⟺ TH ∧ RES) →
`Top` (node T, conditional) → `Variant` (route variants of node T: X13 supplied directly,
body-level form, either route) → `Example` (non-vacuity over ℚ).

UP certificate: `UpCert` (the rational certificate predicate) → `UpWitness14` (Paper A's
witness satisfies it, kernel-checked) → `UpBridge` (the route theorems with `S.up` replaced
by the certificate and an explicit bridge hypothesis `CertBridge`).
-/
