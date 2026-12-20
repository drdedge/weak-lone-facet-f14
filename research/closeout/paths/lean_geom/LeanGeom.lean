import LeanGeom.Polytope
import LeanGeom.SimplexIntegral
import LeanGeom.FanPartition
import LeanGeom.CertBridge
import LeanGeom.BRBridge
import LeanGeom.TopConcrete
import LeanGeom.Sec6Algebra
import LeanGeom.MonoUnstableTransfer
import LeanGeom.Spec
import LeanGeom.SpecBridge
import LeanGeom.IntervalCert
import LeanGeom.WeakCenterpiece
import LeanGeom.LowerBound12

/-!
# LeanGeom: concrete 3-D convex polytopes and bridges for `F14`

Root module. Import order:

`Polytope` (concrete `Polytope`, `polyVol`, `centroid`, `IsFacet`, `StableFacet`, `numFacets`,
`Mono`, irredundant H-representations) → `SimplexIntegral` (tetrahedron volume and first moment via
linear change of variables + 3-D Fubini) → `FanPartition` (radial gauge + neighbor-halfplane proof
for `UP.Cert d`) → {`CertBridge` (discharges `F14.CertBridge` and proves `exists_monostable_14`
unconditionally), `BRBridge` (`br_of_mono`, `parent_acyclic`, and `nonthin_of_body_nonthin`)} →
`TopConcrete` (`fmin_eq_14_of_x13_concrete`, `fmin_eq_14_concrete`, `fmin_eq_14_body_concrete`),
plus transferable modules `Sec6Algebra` (coupling/interpolation `Lemma 6.4`, `R11` arm-combination
Jensen + 16-assignment check, weak-chain cap, and `Lemma W`), `MonoUnstableTransfer`
(`UnstableVertex`, `MonoUnstable`, finite certificate test, weak-tie hazard witness, and regular
tetrahedron multi-equilibrium control), `Spec` (frozen Mathlib-only Euclidean 3-polytope spec),
`SpecBridge` (equivalence bridges and frozen exports), `IntervalCert` (kernel-checked
`Q`/`Iv` rational interval certificates), `WeakCenterpiece` (named `Adm13` census predicate,
frame-only closed-limit `Lemma Z`/`Theorem 6.1'`, `Lemma A` non-dependence, and height-≤-3 caps),
and `LowerBound12` (weak-blocker padding `L12d`, polar contraction duality `L12b`, and `hLow`
12-label tree-exclusion reduction).
-/
