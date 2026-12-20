import LeanGeom.FanPartition
import F14.UpBridge

/-!
# Discharging `F14.CertBridge` and proving UP unconditionally

We instantiate `F14.CertBridge` with concrete 3-D convex polytopes (`Polytope`,
`Polytope.numFacets`, `Polytope.Mono`) and deduce the unconditional existence of a concrete
14-facet monostable homogeneous convex polyhedron from Paper A's kernel-checked certificate
`UP.Witness14.cert`.
-/

namespace LeanGeom

/-- **Concrete UP bridge (discharged).** Every rational certificate `UP.Cert d` produces a
concrete bounded 14-facet monostable polytope. -/
theorem certBridge_concrete : F14.CertBridge Polytope.numFacets Polytope.Mono :=
  fun d hc => ⟨polytopeOfCert d hc, polytopeOfCert_mono hc, polytopeOfCert_numFacets hc⟩

/-- **UP (unconditional).** There exists a concrete homogeneous convex polyhedron in `ℝ³` with
14 genuine facets and exactly one stable facet (boundary contact unstable), witnessed by
`UP.Witness14.cert`. -/
theorem exists_monostable_14 : ∃ K : Polytope, Polytope.Mono K ∧ K.numFacets = 14 :=
  F14.up_of_cert certBridge_concrete

end LeanGeom
