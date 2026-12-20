import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.MeasureTheory.Measure.Lebesgue.EqHaar
import Mathlib.MeasureTheory.Integral.Bochner.Basic
import Mathlib.MeasureTheory.Integral.Bochner.Set
import Mathlib.Data.Set.Card

/-!
# Frozen Euclidean 3-Polytope Specification (`LeanGeom.Spec`)

This module is the self-contained, auditable specification surface for `LeanGeom`.
It imports **only** Mathlib (zero local or project imports) and is checked with
`autoImplicit := false`.

An independent auditor only needs to read this file to inspect the exact
mathematical statements proved about concrete 3-D homogeneous convex polytopes:

* `V3 := Fin 3 → ℝ` with Euclidean dot product `dot3` and squared norm `normSq3`;
* `HPoly3`: finite half-space presentation `{x | ∀ i, N i · x ≤ h i}`;
* `Polytope3`: bounded 3-D H-polytope of strictly positive 3-D Lebesgue volume `vol3`;
* `centroid3`: uniform-density center of mass `(vol3 K)⁻¹ • ∫ x in K, x`;
* `IsFacet3`: supporting hyperplane intersection with nonempty 2-D relative interior;
* `StableFacet3`: the centroid's orthogonal projection (`foot3`) lies in the relative interior
  of the facet (**boundary contact is unstable**);
* `Mono3`: `centroid3 K.toSet ∈ interior K.toSet` and exactly one facet is `StableFacet3`;
* `numFacets3`: cardinality of `{F | IsFacet3 K.toSet F}`;
* `SpecExistsMono14`: unconditional existence of a 14-facet monostable 3-polytope;
* `SpecFMin m` and `SpecFMin14OfNo13`: `F_min = 14` conditional on lower bound `≥ 13` and
  exclusion of `13` facets.
-/

namespace LeanGeom.Spec

open MeasureTheory Set

/-- Standard Euclidean 3-space `ℝ³` carrying 3-D Lebesgue measure `MeasureTheory.volume`. -/
abbrev V3 := Fin 3 → ℝ

/-- Euclidean dot product in `ℝ³`. -/
def dot3 (x y : V3) : ℝ := x 0 * y 0 + x 1 * y 1 + x 2 * y 2

/-- Squared Euclidean norm in `ℝ³`. -/
def normSq3 (x : V3) : ℝ := x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2

/-- Finite half-space presentation `{x : V3 | ∀ i : Fin m, dot3 (N i) x ≤ h i}`. -/
structure HPoly3 where
  m : Nat
  N : Fin m → V3
  h : Fin m → ℝ

/-- Point set defined by an H-representation `HPoly3`. -/
def HPoly3.toSet (P : HPoly3) : Set V3 :=
  {x : V3 | ∀ i : Fin P.m, dot3 (P.N i) x ≤ P.h i}

/-- Real-valued 3-D Lebesgue volume of a subset of `ℝ³`. -/
noncomputable def vol3 (K : Set V3) : ℝ :=
  MeasureTheory.volume.real K

/-- Uniform-density centroid (center of mass) of a subset of `ℝ³`. -/
noncomputable def centroid3 (K : Set V3) : V3 :=
  (vol3 K)⁻¹ • ∫ x in K, x

/-- Orthogonal projection (foot) of `g` onto the affine plane `{x | dot3 n x = c}`. -/
noncomputable def foot3 (n : V3) (c : ℝ) (g : V3) : V3 :=
  g + ((c - dot3 n g) / normSq3 n) • n

/-- Relative interior of `F` inside the hyperplane `{y : V3 | dot3 n y = c}`. -/
def IsRelInt3 (n : V3) (c : ℝ) (F : Set V3) (x₀ : V3) : Prop :=
  x₀ ∈ F ∧ ∃ ε : ℝ, 0 < ε ∧ ∀ y : V3, dot3 n y = c → ‖y - x₀‖ < ε → y ∈ F

/-- A genuine 2-D facet of `K`: a supporting hyperplane intersection with nonempty relative
interior in that hyperplane. -/
def IsFacet3 (K : Set V3) (F : Set V3) : Prop :=
  ∃ (n : V3) (c : ℝ), n ≠ 0 ∧ (∀ x ∈ K, dot3 n x ≤ c) ∧
    F = {x ∈ K | dot3 n x = c} ∧ ∃ x₀ : V3, IsRelInt3 n c F x₀

/-- A facet is stable iff the centroid's orthogonal projection onto its supporting plane lies
in its 2-D relative interior (boundary contact counts as unstable). -/
def StableFacet3 (K : Set V3) (F : Set V3) : Prop :=
  ∃ (n : V3) (c : ℝ), n ≠ 0 ∧ (∀ x ∈ K, dot3 n x ≤ c) ∧
    F = {x ∈ K | dot3 n x = c} ∧ IsRelInt3 n c F (foot3 n c (centroid3 K))

/-- A concrete bounded 3-D convex polytope of strictly positive volume. -/
structure Polytope3 where
  toSet : Set V3
  isPolytope : ∃ P : HPoly3, toSet = P.toSet
  bounded : Bornology.IsBounded toSet
  vol_pos : 0 < vol3 toSet

/-- Number of genuine 2-D facets of a concrete 3-polytope. -/
noncomputable def numFacets3 (K : Polytope3) : Nat :=
  Set.ncard {F : Set V3 | IsFacet3 K.toSet F}

/-- Monostability of a homogeneous convex 3-polytope (boundary contact unstable):
the centroid lies in the topological interior of `K`, and exactly one facet is stable. -/
def Mono3 (K : Polytope3) : Prop :=
  centroid3 K.toSet ∈ interior K.toSet ∧
  ∃! F : Set V3, IsFacet3 K.toSet F ∧ StableFacet3 K.toSet F

/-- Frozen target 1: unconditional existence of a 14-facet monostable 3-polytope. -/
def SpecExistsMono14 : Prop :=
  ∃ K : Polytope3, Mono3 K ∧ numFacets3 K = 14

/-- Frozen minimum-facet-count specification `F_min = m`. -/
def SpecFMin (m : Nat) : Prop :=
  (∃ K : Polytope3, Mono3 K ∧ numFacets3 K = m) ∧ ∀ K : Polytope3, Mono3 K → m ≤ numFacets3 K

/-- Frozen target 2: `F_min = 14` conditional on lower bound `≥ 13` and `≠ 13`. -/
def SpecFMin14OfNo13 : Prop :=
  (∀ K : Polytope3, Mono3 K → 13 ≤ numFacets3 K) →
  (∀ K : Polytope3, Mono3 K → numFacets3 K ≠ 13) →
  SpecFMin 14

end LeanGeom.Spec
