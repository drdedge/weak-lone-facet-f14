# LeanGeom Trust Boundary & Formalization Scope

This document defines the exact verification boundary of `LeanGeom` (Lean `v4.36.0`, Mathlib `v4.36.0`).

## 1. Frozen Specification Surface (`LeanGeom/Spec.lean`)

An independent auditor only needs to inspect [`LeanGeom/Spec.lean`](LeanGeom/Spec.lean) to verify the mathematical definitions and target statements:

- **Import purity:** `LeanGeom/Spec.lean` imports **only** `Mathlib` (zero local `LeanGeom`, `F14`, or `F14Real` imports), enforced by `verify.py` and checked with `autoImplicit = false`.
- **Geometry:** `V3 := Fin 3 → ℝ`, half-space presentations `HPoly3`, bounded positive-Lebesgue-volume polytopes `Polytope3`, uniform-density centroid `centroid3`, genuine 2-D facets `IsFacet3`, and relative-interior stability `StableFacet3` (explicitly encoding **boundary contact = unstable**).
- **Frozen targets:**
  - `LeanGeom.Spec.SpecExistsMono14` (unconditional existence of a 14-facet monostable 3-polytope).
  - `LeanGeom.Spec.SpecFMin 14` and `LeanGeom.Spec.SpecFMin14OfNo13`.

[`LeanGeom/SpecBridge.lean`](LeanGeom/SpecBridge.lean) proves definitional/logical equivalence between `LeanGeom`'s internal `Polytope` / `F14.FMin` layer and `LeanGeom.Spec`, exporting `exists_monostable_14_frozen`, `fmin_eq_14_of_no13_frozen`, `fmin_eq_14_of_x13_frozen`, and `fmin_eq_14_body_frozen` with all external hypotheses cleanly parameterized.

## 2. What Is Kernel-Checked Inside Lean

All theorems in `verify.py`'s audit list depend **only** on Lean's three standard axioms `['Classical.choice', 'Quot.sound', 'propext']`, with zero `sorry`, `admit`, `axiom`, `unsafe`, `implemented_by`, `native_decide`, `extern`, `set_option`, or custom syntax/macros:

1. **Unconditional UP (`U1`, `U2`, `U3`):** `UP.Witness14.cert` produces a concrete bounded 14-facet monostable 3-polytope (`exists_monostable_14`, `exists_monostable_14_frozen`) via radial gauge, neighbor half-plane restriction, 3-D Fubini simplex integration, and irredundant H-representation (`Polytope`, `SimplexIntegral`, `FanPartition`, `CertBridge`, `SpecBridge`).
2. **Concrete BR bridge (`X3`):** Every monostable `(n+1)`-facet polytope produces centred polar rows and an acyclic, strictly norm-increasing weak-blocker tree with `F14.LinksGeOne` (`br_of_mono`, `parent_acyclic`).
3. **NONTHIN eigenpair bridge (`X3`):** `BodyNonthin 123` on concrete 13-facet monostable polytopes implies orbit-level `F14.Nonthin 15129` (`nonthin_of_body_nonthin`, via symmetric positive-definite `M^{-1/2}` spectral square root).
4. **Section-6 & Lemma W analytic/combinatorial core (`J6`, `J10`, `S66q`):** `secF` monotonicity and joint convexity; `Lemma 6.4` (`secG` and `secG3` monotonicity/convexity); `score5` homogeneity, monotonicity, and `R11` arm-combination Jensen inequality; exhaustive 16-assignment `R11` check (`r11_all_16_assignments`); weak-blocker cosine-power chain cap and `lemma_W_wall_bound` (`Sec6Algebra`).
5. **Control & tie-hazard lemmas (`H6_TIE`, `REG_TET`):** `unstableVertex_iff_finset`, `h6_weak_tie_hazard`, and `regTet_all_facets_stable_and_all_vertices_unstable` (`MonoUnstableTransfer`).
6. **Kernel-checked rational intervals (`IntervalCert`):** Exact `Q := (num, denPred)` rationals (positive denominator by type), sound interval arithmetic `Iv` (including sign-aware multiplication and certified `sqrt_mem`), and `decide +kernel` bounds (`nonthin_sq_eq`, `wall_cutoff_lt_235741`, `secG` / `secG3` / `Lemma W` enclosures).

## 3. What Remains Outside Lean (Trust Boundary)

The following components are **not** formalized in Lean and enter top-level theorems (`TopConcrete`, `SpecBridge`) only as explicit theorem hypotheses (or stay in Python/Rust/paper proofs):

- **`F ≠ 13` / branch-and-bound / census searches (`X4`):**
  - `hLow` (`L12a`–`L12c`): the 4,766-tree `F ≤ 12` exclusion and its analytic lemmas are outside Lean.
  - `hCEN` (`C1`–`C8`, `C4`): the 12,486-tree 13-node enumeration, stage exclusions, and credited geometric census lemmas are outside Lean.
  - `hX13` / `hRES` (`S66*`, `S57*`, `S48*`, Rust `rust66_*` / Python exact branch-and-bound covers): the 13-facet exclusion searches and full `Theorem 6.1` / trial-inequality cell-level geometric derivations (`J6`, `J7`) are outside Lean.
  - `hBodyNT` / `hNT`: body-level `BodyNonthin 123` is an inherited external hypothesis.
- **External kernel checker (`nanoda`):** `nanoda` is not installed in this environment (`enable_nanoda: false` in `comparator_spec.json`); trust rests on Lean `v4.36.0`'s kernel, `#print axioms`, `Spec.lean` import-purity checks, and `verify.py --tamper`.
