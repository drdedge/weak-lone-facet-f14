# Specification concordance

Version 1 is the canonical specification for the 4+8 and 5+7 cases. The following comparison identifies differences from the earlier version.

## (a) File Mapping

### `spec48/` (11 local v0 files $\to$ 18 Reviewed v1 files)

| Local v0 (`HEAD`) | Reviewed v1 (`88a61112`) | Notes |
|---|---|---|
| `README.md` | `README.md` | Rewritten summary, `CHANGES from v0`, strictness & open-item list |
| `COMMON_48_meridian.md` | `COMMON_meridian48.md` | Modularized; negative-tilt abscissa & floor-derivation fixes |
| — *(merged into `COMMON_48_meridian.md`)* | `COMMON_chord48.md` | Split out chord-strip machinery for `h42M/N/Q/R` |
| — *(merged into `z41mn_azimuth.md`)* | `COMMON_tilted3d48.md` | Split out 3-D tilted test (`K`/`O`), `ε`/`ν` recipes, `1.024e9` fix |
| `z41prefix_short.md` | `z41prefix.md`, `z41short.md` | Split and rewritten from `z41A/B/E/F` |
| `z41_two_meridian.md` | `z41AJ.md` | Per-run constant tables & labelled controls |
| `h42radius_bridge.md` | `h42radius.md`, `h42bridge.md` | Split into `C..F` radius bridge and logical implication |
| `z41mn_azimuth.md` | `z41MN.md`, `z41ko.md` | Split `z41MN` (`lf48b`-replayed) from `K/O` tilted-volume sweep |
| `z41extension.md` | `z41extension.md` | Updated to match `COMMON_tilted3d48.md` & `ratio > 1` |
| `z41lower.md` | `z41lower.md` | Added per-run constants and labelled controls |
| `h42_fourth_pivot.md` | `h42M.md`, `h42N.md`, `h42Q.md`, `h42R.md` | Split into primary (`M, Q`) and replay (`N, R`) specs |
| `SHA256SUMS` | `SHA256SUMS` | Regenerated for the 17 other v1 files |

### `spec57/` (11 local v0 files $\to$ 12 Reviewed v1 files)

| Local v0 (`HEAD`) | Reviewed v1 (`d6f269f5`) | Notes |
|---|---|---|
| `README.md` | `README.md` | Rewritten summary, `CHANGES from v0`, open ambiguities |
| `COMMON_meridian57.md` | `COMMON_meridian57.md` | Added v1 review notes (`L_4` order 4, `G_4` closed form, `κ` table) |
| `COMMON_3d_57.md` | `COMMON_sections3d57.md`, `COMMON_moment57.md` | Split 3-D volume/inclined sections from 3-D tilted moment test |
| `e28angle.md` | `e28angle.md` | Driver calls, assertions, ray supports, split rules, ambiguities |
| — *(not in v0)* | `e28pos.md` | **New** supporting positive-chart spec (not one of the 6 core closures) |
| `e28high.md` | `e28high.md` | Rewritten against `e28high/low/long/four` C/Python drivers |
| `c28four.md`, `c28extra.md` | `c28four.md` | Merged (`c28extra` absorbed as `extra` run in `c28four.md`) |
| `l26azwide.md` | `l26azwide.md` | Rewritten; resolved `s ↔ γ`, box orders, independent `a28angle` |
| `l26eps57.md` | `l26eps57.md` | Rewritten; fixed band-tuple columns, arcs/slabs, `ν/ε`, discard rule |
| `l26short.md` | `l26short.md` | Rewritten; fixed `κ` switch, middle band tuples, analytic `-0.089` |
| `SHA256SUMS` | `SHA256SUMS` | Regenerated for the 11 other v1 files |

---

## (b) Substantive Differences

### 1. `spec48/` (`88a61112`)

1. **Withdrawn `1.024` threshold misreading (`COMMON_tilted3d48.md`, `z41ko.md`, `z41extension.md`, `README.md`):**
   - *v0 error:* Interpreted Kernel O's printed `1024000002` / `1024000911` as a tighter acceptance floor `N_low > 1.024 * M_up`.
   - *v1 fix:* Kernel O scales ratios by `1,024,000,000 = 1.024 × 10^9`, so `1024000002` represents `1 + 2.0e-9` and `1024000911` represents `1 + 8.9e-7`. Both K (`10^9`) and O (`1.024e9`) enforce the **same** strict inequality `N_low > M_up` (`ratio > 1`).
2. **`z41prefix.md` & `z41short.md` rewritten from drivers (`z41A/B/E/F`):**
   - *v0 gap/typo:* `z41prefix_short.md` omitted exact ray/tilt lists and wrote `.07 ... 40` for tilts.
   - *v1 fix:* Exact ray lists (`69` angle rays `t = -1.56 + 0.04 i`; `71` circle rays `j = -43..27`), exact hundredths tilt lists (`7..40` angle, `6..40` circle), complete `solve(n, cut, shift, p, low, j)` semantics, heading depth schedules, and resolved `z41short` $\psi$ ranges (`1.5816` in `z41E`, `arccos(0.1) ≈ 1.4706` in `z41F`).
3. **`COMMON_meridian48.md` negative-tilt abscissa & floor-derivation rule:**
   - *v0 error:* Negative-tilt abscissa bound used `u_hi` instead of `u_lo`, and inferred "`h42` versions are sound".
   - *v1 fix:* Negative-tilt abscissa uses `u_lo`; explicitly proves both `0.8` and `2/3` constant families are sound *for their own cutoff floor* (only mixing floors/constants is unsound), with an exact rational constants ledger (`G_2(0.8)/0.8 = 1.125`, `G_3(0.8)/0.8 < 1.17`, `(3/2)G_3(2/3) < 1.335`, `(3/2)G_4(2/3) < 1.374`, `cos(4α/3) > 0.554` with `3e-7` margin).
4. **`COMMON_tilted3d48.md` `ε` condition, sign, and missing edge cases:**
   - *v0 error:* Stated `ε`-reduction test checked the *upper* end of `B_-`, and assumed `ε >= 0` as in `spec57`.
   - *v1 fix:* `ε`-reduction condition (`c <= 500` / `e <= 510`) tests the **lower** end of `B_-`; `ε ∈ (-1, 1)` **can be negative** in `spec48` (`k ± 14` in K, `slope ± 145` in O depending on which arm is `"+"`); added `m = 0` penultimate-pivot support (`z41O2.c`) and `m = 5` `G_5` tangent formula.
5. **`COMMON_chord48.md` & `h42M/N/Q/R.md` precision & control relabeling:**
   - Clarified unit normalizations (`10^-6` primary `M, Q` vs `10^-8` replay `N, R`), real thresholds (`37.30 + 0.85j` for M/N, `35.80 + 0.43j` for Q, `36.00 + 0.50j` for R), margin criterion (`inf_S + inf_L > 0`), rational ball guard `(400/267 - x)^2 > y^2 + x^2(1 + β^2 * 0.08)`, `short_height` soundness, and split math-forced negative controls (`M1..M3`) from heuristic regression guards.

### 2. `spec57/` (`d6f269f5`)

1. **New `e28pos.md`:** Added clean-room spec for the supporting positive-chart check (absent from v0).
2. **`e28high.md` rewritten:** Un-garbled claim (`u_A2 > .10, u_B2 > .08, a >= .78`), corrected `A_4` order to `4` (not `7`), fixed `G_4` closed form, removed extra lower bounds not present in the 4-box drivers, and aligned Stage 1–3 boxes and circle/square kernel parameters (`N = 30`, `D = 24`) with the C/Python drivers.
3. **`c28four.md` rewritten (absorbing `c28extra.md`):**
   - *v0 error:* Misread "first" vs "second" calculation as two long chains.
   - *v1 fix:* "First" = tangent tables + square fan `D = 21` + 12 penultimate bins; "second" = inverse Chebyshev tables (`K = 8192/16384/32768`) + unit-circle rays (`N = 24`, 49 rays) + 16 bins + cube mesh (`Z = 3`). Fixed pivot gloss, added 32/48-piece `reject` grids, `captrim`/`disk`/`σK` second-calc trim, exact 12/16 bin grids for `extra`, and per-partition TARGETS.
4. **`l26eps57.md` & `l26short.md` band-tuple semantics & slabs:**
   - *v0 error:* Misread `(s_lo, s_hi, n, width, b, j)` as `n = fan resolution` and `width = B-cell step`.
   - *v1 fix:* `n` = octahedron mesh level (`||P||_1 = n`), `width` = azimuth-arc width unit, `b` = B-grid step, `j` = number of slabs (`i = 0..j`). Added exact `l26eps57` discard rule, `l26short` `κ` switch (`1.125` on cosine switch `caps85` vs `1.301` on cotangent switch `less`), and analytic `-0.089` derivation.
5. **`l26azwide.md`, `COMMON_meridian57.md`, `COMMON_sections3d57.md`, `COMMON_moment57.md`:**
   - Resolved `s ↔ γ` (`s < 0.28 <=> γ < -527/625`); fixed plain-test floor to `D/8` (not `1/8`) for square fans; documented exact kernel fans (`D = 24`, `D = 21`, `N = 24/26`); noted vacuous `r*u > ratio*L` ratio cap in `c28`; unified `S = 10^9` vs `1.024 × 10^9` as one strict test `N_low > M_up`; added `L_1` relaxation (`m = 1`) for `S_3`.

---

