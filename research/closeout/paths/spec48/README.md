# spec48: mathematical specifications of the Lone Facet 4+8 (tree T7077) domain-exclusion computations

**Status: v1 (20 Dec).** Nothing here has been run. v1 replaces the v0 draft: the prefix lists and tuple semantics, the ν/ε/arc/slab/depth schedules, the chord δ-lists and units, and the floor-dependent constants are now recorded from the archive kernels (read as text). Negative controls are labelled "must FAIL" (forced by arithmetic) or "regression guard". Remaining open items are listed at the end of this README. The v1 author did not re-read the edited files after writing them; the coordinator checked the README constants (G_2(.8)/.8, G_3(.8)/.8, (3/2)G_3(2/3), (3/2)G_4(2/3), cos(4α/3) > .554 with margin 3.3e-7) in floating point only.


Purpose: precise, code-free specifications of the computer searches behind ledger row S48k (domain exclusions for the 4+8 tree: prefix/radius limits, the 2/3 cutoff, the temporary fourth long pivot, the azimuth theorem and the lower-cosine exclusion), so that an exact integer prover can be written from these files alone. The analytic part S48l (meridian-box semantics, lattice/edge transport bound) is NOT here.

Status of every file: SPECIFICATION (label P, hand-derived from the archive's own notes/kernels, read as text only; no archive code was run, copied or imported). No computation here has been run by us. Check values come from the archive's logs/tables and are TARGETS, not our results; where lf48d confirmed them at data level this is said. Citations are `member:line` of the archive (`src arms.tex` = arms:NNNN; notes `z41…md`, `h42…md`; kernels `z41…py/.c`, `h42…`). Our own earlier text: `../lf48/README.md`, `../lf48b/README.md`, `../lf48d/README.md` (G6, G7), kernel `../lf48b/m41.py`; companion format `../spec66/`; the 5+7 specs (`spec57`) are by another agent.

## Index

| name | claim (short) | domain dimension | expected size (archive) | check values | main ambiguities |
|---|---|---|---|---|---|
| `COMMON_meridian48.md` | shared 4+8 meridian machinery (pole codes, section test, corrections, volume test, κ/cut/B_pre per run) | — | — | — | κ/B_pre/cut variants per run (§2, §8) |
| `COMMON_chord48.md` | shared sheared-chord test for temporary L_4 (h42M/N/Q/R) | — | — | — | δ-lists, grids, thresholds |
| `COMMON_tilted3d48.md` | shared tilted 3-D moment test, kernels K (octahedron) / O (cube), local meridian return | — | — | — | ν/ε schedules, meshes |
| `z41prefix` | a_i^L > .616 (i=2..4), a_i^S > .78 (i=2,3), u_2^S > 0 given a long pole with L_j·e ≤ −1/3 | 1–2 (first-crossing, z, tilt) | integral leaves 47 / 14,842 / 13,605 (angle), 30 / 18,423 / 15,850 (circle) | min N/M 8.01713814 / 8.00000949 / 8.00000577; min N−8M 1.1337284 / .0000567 / .0000051 | tilt/ray lists, tuple meaning |
| `z41short` | u_3^S < .8 | as prefix | 7,140 (angle), 9,294 (circle) | 8.00009718; .0013836 | range of ψ |
| `z41AJ` | two-meridian runs C–J: u_2^L > .10, a_2^L > .78, a_3^L, a_4^L > .78 conditionally; L_5/L_6 first-crossing; γ ≥ −1/2 (wide) and L_4 γ ≥ −.84 | 5 (u_L,a_L,u_S,a_S,γ) | 8 + 8 + 8 + 6 + 6 + 4 box families; up to 1.02M nodes | min gaps in tables (e.g. 1 to 26067 µ) | cut/κ versions, truncated lines |
| `h42radius` | u_2^L ≥ 2/3 ⇒ a_3^L > .80; u_2,u_3 ≥ 2/3 ⇒ a_4^L > .80, u_4^L < 2/3 | 5 | 8 box rows × 2 kernels, up to 771,567 nodes | min gaps 1…9837 | κ/B_pre 2/3 variants, cotangent bounds |
| `h42bridge` | u_2^L ≥ 2/3 ⇒ u_3^L < .74; u_3^L ≥ 2/3 ⇒ u_2^S < .8 (reduction to L_4/S_2) | logic + `h42Q`/`h42R` | see Q, R | margins 6, 322, 209, 1781 | which branch is covered elsewhere |
| `z41MN` | L_4 with S_2/S_3: γ < −1/2 (s < 1/2) under the 2/3 selection rule | 5 | 11,991 … 17,787 nodes per row | min gaps 7035, 3922, 366, 3625 | γ range, digit conventions |
| `z41ko` | azimuth theorem s < .316/.300/.310/.282/.282/.282 (ledger), s ≥ .282 for L_4 | 3-D tilted cells (Q,R,B_+,B_−,arcs,slabs) × s-band | K 72 / O 71 passing segments, 2.9M / 3.4M moment cells | least scores: K 1.000000040 (ratio); O printed 1024000002 on the 1.024e9 scale (ratio ≈ 1 + 2.0e-9; NOT a 1.024 threshold) | ν/ε, meshes, depth |
| `z41extension` | .316 ≤ s ≤ .5 for 2/3 ≤ u_3^L < .74 (L_3, S_2) | 3-D tilted, two orderings | K 78,610 / O 176,864 moment cells; 8 segments each | least scores: K 1.000000817 (ratio); O printed 1024000911 on the 1.024e9 scale (ratio ≈ 1 + 8.9e-7) | tiling depths |
| `z41lower` | u_3^L > −.05 (S_2) / > 0 (S_3), γ ∈ [−1,−.5] | 5 | 36,751 … 113,503 nodes | boxes [−.300,−.05], [−.300,0]; min gaps 2…92 | b-bound constants |
| `h42M` | no L_4/S_3 body with z = s² ≤ .08 (primary) | (b,a,z) × time/x segments, per side | 3,223 … 12,727 nodes per band-side | margins 373, 293, 1229, 210 | thresholds, δ-lists |
| `h42N` | independent replay of h42M | as h42M | 1,937 … 10,647 nodes | margins 69,967 / 69,698 / 126,722 / 74,723 (10⁻⁸) | replay stopping rule |
| `h42Q` | no L_4/S_2 body with z ≤ .08 (primary) | as h42M | 2,829 … 73,407 nodes | margins 6, 322, 209, 1781 | S_2 first-pole row |
| `h42R` | independent replay of h42Q | as h42M | 6,189 … 38,115 nodes | margins 6,463 / 10,737 / 16,999 / 8,926 (10⁻⁸) | thresholds 36.00+.5j |

Replay figures (second implementations) are in each file next to the primary ones. The tables list EXACTLY the archive's quoted numbers; counts depend on the archive's meshes and are not requirements.

## CHANGES from v0
* z41prefix: rewritten. Exact ray lists (angle: 69 rays t = −1.56 + .04i; circle: 71 rays j = −43..27), tilts (hundredths 7..40 angle, 6..40 circle; the v0 ".07 … 40" was a typo for this range), full semantics of the `solve(n, cut, shift, p, low, j)` tuple, the three runs, search loop, heading function check, depth schedules, soundness conditions, new controls.
* z41short: ψ range resolved (1.5816 angle kernel, arccos .1 circle kernel), support formula, kernels E/F constants.
* COMMON_meridian48: negative-tilt abscissa bound uses u_lo (v0 had u_hi); floor-derivation rule replacing the v0 "h42 versions are sound" inference (both constant families are sound for their own floor; only mixing is unsound), per-kernel constants table, caps-table recipe, verified constants ledger, labelled controls.
* COMMON_tilted3d48: verified ν/ε recipes for K and O (ε reduction tests the LOWER end of B_−, v0 said upper); arcs, slabs, R and B grids, driver loops, ledger; validity conditions; sign conventions resolved; the O scale 1,024,000,000 is a unit and acceptance is ratio > 1 (v0 "1.024 floor" withdrawn).
* z41ko, z41extension: same correction, free-heuristic status of schedules stated, controls relabelled.
* COMMON_chord48, h42M/N/Q/R: unit normalisation, thresholds as real numbers (37.30 + .85j, 35.80 + .43j, 36.00 + .50j), margin logic (only inf S + inf L > 0 matters), fixed constants, replay stopping rules, strict vs non-strict, `short_height` soundness, controls relabelled (threshold-shift controls are guards only).
* z41AJ, z41MN, z41lower, h42radius, h42bridge: per-run constants table, labelled controls with exact arithmetic witnesses (e.g. B_pre .8945 breaks 5B² < 4; κ = 1.33 < 1.3313).
* Constants re-verified in exact rational arithmetic: G_2(.8)/.8 = 1.125; G_3(.8)/.8 < 1.17; (3/2)G_3(2/3) < 1.335; (3/2)G_4(2/3) < 1.374; G_3(2/3) < .88751; G_3(.74) < .912438; cos(4α/3) > .43 (α = arccos 2/3) and > .554 (α = arccos .74, margin 3e-7); S_3 cap b ≤ .56; tangent triples (.8944, 1.5118, .5093), (1.100195, 1.629419, .625987), (1.333, 1.8516, .6665); 2/√5 > .8944, √5/3 < .745357.

## Common definitions
* **Hypothetical body.** Root e (unit), long chain L_1..L_8 and short chain S_1..S_4, weak comparisons q_{i−1}·q_i ≥ ‖q_i‖² (ties allowed), q_0 = e, bounded solid {X : q·X ≤ 1 for all 13 poles}, volume centroid 0, long support ≥ 1/3 toward −e (for the D1 domain reductions). (`COMMON_meridian48.md` §0.)
* **Selection rule** (arms:1944-1966; `z41middle.md`): long pivot = first long pole from the second with u_i < 2/3 (one of L_2, L_3, L_4); short pivot = first short pole from the second with u_i < .8 (S_2, S_3). s = ½|v_L + v_S|, γ = v_L·v_S = 2s² − 1, z = s².
* **u, a, G, H.** u_i = cosθ_i, G_i(u) = cos^i(arccos(u)/i), a_i = r_i/G_i(u_i) (nonincreasing along an arm), B_i = cotθ_i, H_i(B) = √(1+B²)/G_i(B/√(1+B²)).
* **Section lemma.** For a centred body N = 12∫F_−² ≤ 8M = 96∫F_+² in the meridian/chord tests; first-moment tests (volume, K/O kernels) use factor 1: N_low > M_up.

## Conventions
1. All arithmetic exact: integers or rationals (i128 suffices at the archive scales 10⁻⁶ and 10⁻⁸ and 10⁹); no floating point in any deciding comparison; square roots by integer isqrt certified by squaring.
2. Boundary contact is unstable: every deciding comparison is STRICT (N_low > 8·M_up, N_low > M_up, r_lo > bound, 3·r_hi·G(−u_lo) < 1, volume test > 81, threshold budgets > ±T).
3. Outward rounding: upper bounds (M, radii, supports, κ, norms) UP; lower bounds (N, Δ, heights, a_min) DOWN; trig/cubic functions only through rational tangent/secant bounds or integer inverse tables.
4. Boxes closed; children are closed halves sharing the cut face; a box of width ≤ step is never split; a node limit or an unsplittable failing box FAILS the whole run. Binary-tree identity nodes + 1 = 2·leaves is a self-check.
5. Domain excluded by other items is stated per file (e.g. s ≥ .5 by `z41MN`/`z41AJ`; z ≤ .08 chord items are only a small-azimuth completion; the lone-facet analytic reductions S48l are elsewhere).

## Negative controls (policy)
"Must FAIL" means failure follows from the mathematics or from an arithmetic assertion: tie leaves (N_low = 8M_up, N_low = M_up, margin minS + minL = 0), axial test tie (r = 1/3, u = −1 not excluded), perturbed constants that break a stated inequality (B_pre .8945, κ 1.33, cut .8 on a floor-2/3 witness), strictness of the ball guard. "Regression guard" means the failure depends on kernel strength (widened domains, shifted thresholds, removed corrections): expected but not forced. No full-body counterexample is known, so full-test domain-widening controls are guards.

## Open items for the prover authors
1. Heading-depth, ray-count and mesh/grid schedules (prefix, K/O) are heuristics: any complete cover is sound.
2. z41prefix: exact `top(i,l,cut)` pre-prune cap is the generic monotone cap of arm A; implement the conservative form.
3. Per-box predecessor floor must be carried as a parameter (COMMON_meridian48 §3.1).
4. Archive counts are TARGETS for different meshes; do not require equality.
5. h42bridge branch 2/3 ≤ u_3^L < .74 relies on z41extension; the cos(4α/3) > .554 margin is only 3e-7: use the recorded rational bracket.

## Folder contents
`README.md`, `COMMON_meridian48.md`, `COMMON_chord48.md`, `COMMON_tilted3d48.md`, `z41prefix.md`, `z41short.md`, `z41AJ.md`, `h42radius.md`, `h42bridge.md`, `z41MN.md`, `z41ko.md`, `z41extension.md`, `z41lower.md`, `h42M.md`, `h42N.md`, `h42Q.md`, `h42R.md`, `SHA256SUMS`.
