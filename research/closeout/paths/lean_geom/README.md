# LeanGeom: Concrete 3-D Convex Polytopes and Bridges for `F14`

Formalization in Lean 4 (`v4.36.0`) and Mathlib (`v4.36.0`) of concrete bounded 3-D convex
polytopes, their exact volume/centroid/facet/stability semantics, and bridges connecting
`F14` (including Paper A's rational certificate `UP.Witness14.cert`) to real 3-D geometry.

All proofs use the **radial gauge + neighbor-halfplane + simplex change-of-variables** route
(no Steinitz theorem, Balinski theorem, or algebraic topology). Zero `sorry`, `admit`, `axiom`,
`native_decide`, `unsafe`, `implemented_by`, `extern`, `set_option`, or custom macro/syntax
declarations appear anywhere in this directory.

## Modules

1. [`LeanGeom/Polytope.lean`](LeanGeom/Polytope.lean)
   - Concrete `R3 := Fin 3 → ℝ`, half-space representation `HPoly`, `toSet`, `polyVol`
     (`MeasureTheory.volume.real`), Bochner-integral `centroid`, `foot`, `IsRelInt`, `IsFacet`,
     `StableFacet`, `Irredundant`, `polarRow`, and intrinsic `Polytope` (`toSet`, `isPolytope`,
     `bounded`, `vol_pos`), `Polytope.numFacets`, and weak-convention `Polytope.Mono` (centroid in
     interior, exactly one facet whose centroid foot lies in its relative interior).
   - Main theorems:
     - `hyperplane_volume_zero`
     - `HPoly.numFacets_eq_of_irredundant`
     - `HPoly.stableFacet_iff_polar`
     - `HPoly.mono_iff_polar`
     - `HPoly.exists_irredundant_of_vol_pos`
     - `Polytope.exists_irredundant`
     - `Polytope.numFacets_eq`
2. [`LeanGeom/SimplexIntegral.lean`](LeanGeom/SimplexIntegral.lean)
   - Standard 3-simplex `stdSimplex`, linear tetrahedron map `tetMap` / `tet`, Fubini evaluation
     on `stdSimplex`, linear change-of-variables for positive-determinant tetrahedra, and finite
     a.e.-disjoint union additivity for volume and Bochner integrals.
   - Main theorems:
     - `polyVol_stdSimplex : polyVol stdSimplex = 1 / 6`
     - `setIntegral_stdSimplex_id`
     - `polyVol_tet` (`r3Det v₁ v₂ v₃ / 6`)
     - `setIntegral_tet` (`(r3Det v₁ v₂ v₃ / 24) • (v₁ + v₂ + v₃)`)
     - `polyVol_biUnion_ae_disjoint`
     - `setIntegral_biUnion_ae_disjoint`
3. [`LeanGeom/FanPartition.lean`](LeanGeom/FanPartition.lean)
   - Vector/plane helpers (`r3Cross_parallel_of_plane`, `r3Det_on_plane`, `cramer_ker`,
     `eq_smul_of_orth_two`, `barycentric_on_plane`, `discrete_ivt`, `convex_polygon_orient_pos`).
   - From any certificate `hc : UP.Cert d`:
     - Edge-reversal involution via `SimpleVertices` yields the divergence identity and rules out
       `∀ i, N_i · x ≤ 0` for `x ≠ 0` (`cert_exists_pos_dot`).
     - `EdgeMatch` + `FacesDistinct` + `Convex` restrict every neighbor half-space to the exact
       edge half-plane, covering each face by its fan triangles (`cert_face_fan_cover`).
     - Radial gauge `max_i (N_i · x) / h_i` gives `cert_toSet_eq_union` (hence compactness and
       boundedness); gauge-tie and fan-ray hyperplanes give `cert_cones_ae_disjoint`.
     - Exact formulas `cert_polyVol_eq`, `cert_integral_eq`, `cert_centroid_eq`,
       `cert_irredundant`, `polytopeOfCert_numFacets`, and `polytopeOfCert_mono`.
4. [`LeanGeom/CertBridge.lean`](LeanGeom/CertBridge.lean)
   - `certBridge_concrete : F14.CertBridge Polytope.numFacets Polytope.Mono`
   - `exists_monostable_14 : ∃ K : Polytope, Polytope.Mono K ∧ K.numFacets = 14`
     (unconditional existence of a concrete 14-facet monostable homogeneous convex polyhedron,
     discharged directly from Paper A's `UP.Witness14.cert`).
5. [`LeanGeom/BRBridge.lean`](LeanGeom/BRBridge.lean)
   - `IsCentredRows`, `parent_acyclic` (strict norm increase implies acyclicity and reachability
     to root `0`), and `br_of_mono` (arbitrary facet count `n + 1`: centred polar rows and an
     acyclic weak-blocker tree with `F14.LinksGeOne`).
   - Spectral symmetric positive-definite square root `exists_posDef_sqrt` and
     `nonthin_of_body_nonthin` (transforming `K' = M^{-1/2}(K - g)` and applying the eigenpair
     argument to obtain `F14.Nonthin 15129`).
6. [`LeanGeom/TopConcrete.lean`](LeanGeom/TopConcrete.lean)
   - `setting_concrete`
   - `fmin_eq_14_of_x13_concrete` (route nonstrict13, `UP` and `BR` discharged)
   - `fmin_eq_14_concrete` (route RES with orbit-level `hNT`, `UP` and `BR` discharged)
   - `fmin_eq_14_body_concrete` (route RES with body-level `hBodyNT`, `UP`, `BR`, and
     `NONTHIN → F14.Nonthin 15129` all discharged)
7. [`LeanGeom/Sec6Algebra.lean`](LeanGeom/Sec6Algebra.lean)
   - Transferable real-analytic and combinatorial core of the two-sided section test (§6) and the
     weak-blocker chain cap (`Lemma W`).
   - Defines `secF`, `secG`, `secG3`, `score5`, `r3Angle`, and the R11 block/swap/plan/transfer
     encoding (`r11LocP5`, `r11LocP6`, `r11LocPlan`, `r11LocTransfer`, `r11LocOfGlob`,
     `r11GlobPlanCount`, `r11BlockMatches`, `r11PairValid`).
   - Proves `Lemma 6.4` (`secG3_antitoneOn`, `secG3_convexOn`) directly via the exact rational
     factorization `secG a = (3/16) * (max 0 (secH a))^2` and sum-of-squares certificates for
     `secH'` and `secH3''` — avoiding any overstated multivariable product-convexity claim and
     requiring no Sturm sequences.
   - Main theorems (25):
     - `secF_antitone_left`, `secF_antitone_right`, `secF_mono`, `secF_convexOn`
     - `secG_nonneg`, `secG_eq_zero_of_ge_two`, `secG_eq_secH`, `secG_antitoneOn`, `secG_convexOn`
     - `secG3_nonneg`, `secG3_eq_zero_of_ge_eight`, `secG3_antitoneOn`, `secG3_convexOn`
     - `score5_homog`, `score5_mono`, `score5_r11_jensen`, `score5_r11_neg`
     - `r11_all_16_assignments` (kernel `decide`), `r11_transfer_eq_own_minus_other`
     - `weak_blocker_cos_step`, `r3Angle_triangle`, `log_cos_concaveOn`,
       `prod_cos_le_cos_sum_div_pow`, `chain_cap_cos_pow`, `lemma_W_wall_bound`
8. [`LeanGeom/MonoUnstableTransfer.lean`](LeanGeom/MonoUnstableTransfer.lean)
   - Empirical transferability on the exact same `LeanGeom.Polytope` type with zero third-party
     data.
   - Defines `UnstableVertex`, `MonoUnstable`, `regTetV`, `regTetHPoly`, `regTetCone`, and
     `regTet`.
   - Main theorems (5):
     - `unstableVertex_iff_finset` (finite vertex-equilibrium certificate test on
       `convexHull ℝ (Set.range V)`)
     - `blocker_strict_lt_one_iff` (`a · b / |a|² < 1 ↔ a · b < |a|²`)
     - `h6_weak_tie_hazard` (explicit rational tie witness `((1, 0, 0), (1, 1, 0))` showing
       `ratio ≤ 1` falsely rejects a valid weak blocker)
     - `regTet_centroid_eq_zero`
     - `regTet_all_facets_stable_and_all_vertices_unstable` (centred regular tetrahedron with
       `numFacets = 4`, centroid `0`, all 4 facets `StableFacet`, all 4 vertices `UnstableVertex`,
       and `¬ regTet.Mono ∧ ¬ MonoUnstable regTet`)
9. [`LeanGeom/Spec.lean`](LeanGeom/Spec.lean)
   - Self-contained, frozen Mathlib-only Euclidean 3-polytope specification (`V3`, `HPoly3`,
     `Polytope3`, `vol3`, `centroid3`, `foot3`, `IsRelInt3`, `IsFacet3`, `StableFacet3` with
     boundary contact = unstable, `numFacets3`, `Mono3`, `SpecExistsMono14`, `SpecFMin`,
     `SpecFMin14OfNo13`). Zero local/project imports; checked with `autoImplicit = false`.
10. [`LeanGeom/SpecBridge.lean`](LeanGeom/SpecBridge.lean)
    - Definitional/logical equivalence bridges (`toSpecPolytope`, `ofSpecPolytope`,
      `spec_numFacets_eq`, `spec_mono_iff`, `specFMin_iff_f14`) and frozen exports
      `exists_monostable_14_frozen`, `fmin_eq_14_of_no13_frozen`, `fmin_eq_14_of_x13_frozen`,
      `fmin_eq_14_body_frozen`, plus frozen-spec anchors `br_of_mono_frozen`,
      `nonthin_of_body_nonthin_frozen`, `secG_convexOn_frozen`, `lemma_W_wall_bound_frozen`,
      `h6_weak_tie_hazard_frozen`, and `regTet_all_facets_stable_and_all_vertices_unstable_frozen`
      (15 audited theorems).
11. [`LeanGeom/IntervalCert.lean`](LeanGeom/IntervalCert.lean)
    - Clean-room kernel-checked rational/interval certificate library: `Q` (`num / (denPred + 1)`
      with nonzero denominator by type), sound `Q` ops (`add`, `sub`, `mul`, `div`, `pow`, `ble`,
      `blt`, `beq`), closed rational intervals `Iv` (`add`, `sub`, `mul` covering all signs, `pow`,
      `sqrt_mem`, `sqrt_mem_of_iv`, `mono`), and `decide +kernel` bounds (`nonthin_sq_eq`,
      `wall_cutoff_lt_235741`, `secG_3_2_enclosure`, `secG_interval_3_2_to_7_4`,
      `secG3_interval_27_8_to_343_64`, `lemma_W_wall_iv_bound`, `lemma_W_concrete_bound_sample`)
      (23 audited theorems).
12. [`LeanGeom/WeakCenterpiece.lean`](LeanGeom/WeakCenterpiece.lean)
    - Named concrete 13-node census predicate `Adm13` (`IsRootedTree13`, `IsLiveTwoArm13`,
      `adm13_isCentredRows`, `fmin_eq_14_of_adm13`), frame-only closed-limit lemmas (`zero_row_wall_time_diverge`,
      `continuousAt_secF`, `continuousAt_secG`, `continuousAt_secG3`, `tendsto_score5`,
      `score5_limit_contradiction` for `Lemma Z` / `Theorem 6.1'`), `Lemma A` structural non-dependence
      (`lemma_A_affine_no_y_bonus`), and height-≤-3 chain caps (`height_le_3_chain_cap_lt_one_third`,
      `weak_blocker_chain_norm_lt`) (18 audited theorems).
13. [`LeanGeom/LowerBound12.lean`](LeanGeom/LowerBound12.lean)
    - Weak-blocker padding to 12 labels avoiding strict-only Lemma 10.2 truncation (`ValidWeakTree`,
      `pad_weak_blocker_tree`, `one_le_numFacets_of_mono`, `exists_valid_tree12_of_mono_le_12`),
      polar contraction duality (`polar_contraction_iff`, `polar_contraction_dual_support`),
      `hLow` reduction bridge (`CentredPaddedTree12`, `hLow_of_tree12_excluded`,
      `fmin_ge_13_of_tree12_excluded`, `fmin_eq_14_of_tree12_and_x13`), section-ratio-8 contradiction,
      and depth-1..4 chain cosine bounds (21 audited theorems).
14. [`LeanGeom.lean`](LeanGeom.lean) — root module importing all thirteen submodules (138 audited main theorems total).

## Registry & Scope Files

- [`comparator_spec.json`](comparator_spec.json): pins `LeanGeom.Spec`, `LeanGeom.SpecBridge`,
  `LeanGeom.IntervalCert`, `spec_targets`, `theorem_names`, `permitted_axioms`, `lean-toolchain`,
  and `enable_nanoda: false` (`nanoda` is not installed in this environment).
- [`formalization.yaml`](formalization.yaml): structured claim-to-Lean mapping (`U1`–`U3`,
  `X1`–`X5`, `J6`, `J10`, `S66q`, `S66v`, `L12a`–`L12c`, `C1_C3`, `C4`, `H6_TIE`, `REG_TET`) with
  line ranges and status (`kernel_checked`, `conditional_in_lean`, `rust_or_python_outside_lean`,
  `paper_only`).
- [`SCOPE.md`](SCOPE.md): trust-boundary and formalization scope documentation (explicitly noting
  that `F ≠ 13` / `F ≤ 12` / `F = 13` B&B and census searches remain outside Lean).

## Remaining Open / External Hypotheses

In [`LeanGeom/TopConcrete.lean`](LeanGeom/TopConcrete.lean) and
[`LeanGeom/SpecBridge.lean`](LeanGeom/SpecBridge.lean), the following are explicit theorem
parameters rather than proved results in this directory:

- `hLow`: L12 (no concrete monostable polytope has `≤ 12` facets).
- `hCEN`: CEN (every strictly norm-increasing weak-blocker tree of a centred 13-facet monostable
  polytope satisfies the surviving census predicate `Adm`).
- `hBodyNT` / `hNT`: NONTHIN (inherited constant `123`, squared to `15129`).
- `hX13` / `hRES`: the 13-facet exclusion (route nonstrict13 or route RES).

`UP` (`certBridge_concrete`, `exists_monostable_14`, and `exists_monostable_14_frozen`), `BR`
(`br_of_mono` and `parent_acyclic`), and the `BodyNonthin 123 → F14.Nonthin 15129` reduction
(`nonthin_of_body_nonthin`) are proved unconditionally from Lean's standard axioms.

## Replay & Verification

Requires Lean `v4.36.0` (e.g. via `elan`) and the prebuilt Mathlib `v4.36.0` olean cache at
`../cpp_lean/real/.lake/packages` (symlinked at `.lake/packages`). `verify.py` never downloads or
compiles Mathlib from source.

```bash
ln -sfn ../../cpp_lean/real/.lake/packages .lake/packages
ELAN_HOME="$HOME/.elan" PATH="$HOME/.elan/bin:$PATH" python3 -IBS verify.py
ELAN_HOME="$HOME/.elan" PATH="$HOME/.elan/bin:$PATH" python3 -IBS verify.py --tamper
sha256sum -c SHA256SUMS
```

Latest verification output is saved in [`verify.log`](verify.log):

- `verify.py`: `PASS LeanGeom (242.44s, 12 modules, 99 main theorems)`. Confirms `Spec.lean` imports
  only Mathlib and passes standalone `-DautoImplicit=false`, verifies `comparator_spec.json` and
  `formalization.yaml`, and checks that all 99 audited theorems depend only on
  `['Classical.choice', 'Quot.sound', 'propext']`.
- `verify.py --tamper`: `PASS LeanGeom tamper tests (8/8 rejected)` (covers the 6 original checks
  — `sorry` with scan on/off, injected `axiom`, renamed main theorem, broken theorem body,
  `set_option maxHeartbeats 0` — plus `non-Mathlib import in Spec.lean` and `sorry in IntervalCert`).
- Upstream `../f14lean` (with `../uplean/variant_up.patch` applied): `verify.py --real` passed
  (13 Std modules in `30.84s`, 110 Std theorems; `real/F14Real` in `29.05s`, 5 `ℝ` theorems;
  standard axioms only), `verify.py --tamper` rejected 6/6, and `sha256sum -c SHA256SUMS` passed
  (22/22 OK).

## Axiom Audit List (99 Main Theorems)

- `LeanGeom.hyperplane_volume_zero`
- `LeanGeom.HPoly.numFacets_eq_of_irredundant`
- `LeanGeom.HPoly.stableFacet_iff_polar`
- `LeanGeom.HPoly.mono_iff_polar`
- `LeanGeom.HPoly.exists_irredundant_of_vol_pos`
- `LeanGeom.Polytope.exists_irredundant`
- `LeanGeom.Polytope.numFacets_eq`
- `LeanGeom.polyVol_stdSimplex`
- `LeanGeom.setIntegral_stdSimplex_id`
- `LeanGeom.polyVol_tet`
- `LeanGeom.setIntegral_tet`
- `LeanGeom.polyVol_biUnion_ae_disjoint`
- `LeanGeom.setIntegral_biUnion_ae_disjoint`
- `LeanGeom.cert_toSet_eq_union`
- `LeanGeom.cert_cones_ae_disjoint`
- `LeanGeom.cert_polyVol_eq`
- `LeanGeom.cert_integral_eq`
- `LeanGeom.cert_centroid_eq`
- `LeanGeom.cert_irredundant`
- `LeanGeom.polytopeOfCert_numFacets`
- `LeanGeom.polytopeOfCert_mono`
- `LeanGeom.certBridge_concrete`
- `LeanGeom.exists_monostable_14`
- `LeanGeom.parent_acyclic`
- `LeanGeom.br_of_mono`
- `LeanGeom.exists_posDef_sqrt`
- `LeanGeom.nonthin_of_body_nonthin`
- `LeanGeom.setting_concrete`
- `LeanGeom.fmin_eq_14_of_x13_concrete`
- `LeanGeom.fmin_eq_14_concrete`
- `LeanGeom.fmin_eq_14_body_concrete`
- `LeanGeom.secF_antitone_left`
- `LeanGeom.secF_antitone_right`
- `LeanGeom.secF_mono`
- `LeanGeom.secF_convexOn`
- `LeanGeom.secG_nonneg`
- `LeanGeom.secG_eq_zero_of_ge_two`
- `LeanGeom.secG_eq_secH`
- `LeanGeom.secG_antitoneOn`
- `LeanGeom.secG_convexOn`
- `LeanGeom.secG3_nonneg`
- `LeanGeom.secG3_eq_zero_of_ge_eight`
- `LeanGeom.secG3_antitoneOn`
- `LeanGeom.secG3_convexOn`
- `LeanGeom.score5_homog`
- `LeanGeom.score5_mono`
- `LeanGeom.score5_r11_jensen`
- `LeanGeom.score5_r11_neg`
- `LeanGeom.r11_all_16_assignments`
- `LeanGeom.r11_transfer_eq_own_minus_other`
- `LeanGeom.weak_blocker_cos_step`
- `LeanGeom.r3Angle_triangle`
- `LeanGeom.log_cos_concaveOn`
- `LeanGeom.prod_cos_le_cos_sum_div_pow`
- `LeanGeom.chain_cap_cos_pow`
- `LeanGeom.lemma_W_wall_bound`
- `LeanGeom.unstableVertex_iff_finset`
- `LeanGeom.blocker_strict_lt_one_iff`
- `LeanGeom.h6_weak_tie_hazard`
- `LeanGeom.regTet_centroid_eq_zero`
- `LeanGeom.regTet_all_facets_stable_and_all_vertices_unstable`
- `LeanGeom.toSpecPolytope_ofSpec`
- `LeanGeom.ofSpecPolytope_toSpec`
- `LeanGeom.spec_numFacets_eq`
- `LeanGeom.spec_mono_iff`
- `LeanGeom.specFMin_iff_f14`
- `LeanGeom.exists_monostable_14_frozen`
- `LeanGeom.fmin_eq_14_of_no13_frozen`
- `LeanGeom.fmin_eq_14_of_x13_frozen`
- `LeanGeom.fmin_eq_14_body_frozen`
- `LeanGeom.br_of_mono_frozen`
- `LeanGeom.nonthin_of_body_nonthin_frozen`
- `LeanGeom.secG_convexOn_frozen`
- `LeanGeom.lemma_W_wall_bound_frozen`
- `LeanGeom.h6_weak_tie_hazard_frozen`
- `LeanGeom.regTet_all_facets_stable_and_all_vertices_unstable_frozen`
- `LeanGeom.Q.toReal_add`
- `LeanGeom.Q.toReal_sub`
- `LeanGeom.Q.toReal_mul`
- `LeanGeom.Q.toReal_div`
- `LeanGeom.Q.toReal_pow`
- `LeanGeom.Q.le_of_ble`
- `LeanGeom.Q.lt_of_blt`
- `LeanGeom.Q.eq_of_beq`
- `LeanGeom.Iv.mem_add`
- `LeanGeom.Iv.mem_sub`
- `LeanGeom.Iv.mem_mul`
- `LeanGeom.Iv.mem_pow`
- `LeanGeom.Iv.sqrt_mem`
- `LeanGeom.Iv.sqrt_mem_of_iv`
- `LeanGeom.nonthin_sq_eq`
- `LeanGeom.wall_cutoff_lt_235741`
- `LeanGeom.secGRat_toReal`
- `LeanGeom.secG_iv_of_Icc`
- `LeanGeom.secG_3_2_enclosure`
- `LeanGeom.secG_interval_3_2_to_7_4`
- `LeanGeom.secG3_interval_27_8_to_343_64`
- `LeanGeom.lemma_W_wall_iv_bound`
- `LeanGeom.lemma_W_concrete_bound_sample`
