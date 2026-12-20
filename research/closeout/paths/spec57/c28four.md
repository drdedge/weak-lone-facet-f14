# c28four + c28extra: u_{L4} < .86 (and < W = .7926 when the short second cosine ≥ W; extra: u_{S2} ≥ .75)

Common: `COMMON_meridian57.md` (§1-§7 and v1 notes), `COMMON_sections3d57.md` (volume `solid`, inclined `meridian`, fans), `COMMON_moment57.md` (not used here). Archive (v1 reading, text only): `tmp/c28four.md`, `tmp/c28extra.md`; kernels `c28both.c`, `c28unbound.c`, `c28tallboth.c`/`c28steepboth.c`, `c28three.c`/`c28threerev`; drivers `c28report.py`, `c28both.py`, `c28three.py`, `c28threerev.py`, `c28extra.py`; data `c28stats.json`, `c28extra.json`; dependencies read as text: `c26four.md`, `c27four.md`, `l22right.c`; `c27joint.c` / `c27review.c` not needed (the `extra` step is derived below from `c28both.c` and `c27four.md`). Archive figures are TARGETS.

## Claim
With the hypotheses of `e28high`: the fourth long pole L4 (pivot; its cosine is the first coordinate of every box, partitioned per run) has cosine u_{L4} < .86; moreover if the short second cosine u_{S2} ≥ W = .7926 then u_{L4} < W. Extra: u_{S2} ≥ .75 ⇒ u_{L4} < .7926. The third long pole (L3, the predecessor) is hypothesised to have cosine ≥ CUT (CUT = .86 for the 4+2 run, .7926 for 4+3 and extra); this is what the predecessor caps use. (v0 slip fixed: the pivot is L4; "u_3^L" is the third pole's cosine, a hypothesis, not the box coordinate.)

## Runs
| run | assumed | short pivot | orders | κ | CUT | B (long) | B (short) | A |
|---|---|---|---|---|---|---|---|---|
| 4+2 | u_{S2} ≤ W, u_{L4} ≥ .86 | S2 | L4: 4, S2: 4 | 1.131 | .86 | 1.685 | | .62 (.61 second) |
| 4+3 | u_{S2} ≥ W, u_{L4} ≥ W | S3 | L4: 4, S3: 3 | 1.175 (1.1746) | .7926 | 1.2997 | | .62 (.61 second) |
| extra | u_{S2} ≥ .75, u_{L4} ≥ W | S3 | as 4+3 | 1.175 | .7926 | 1.2997 | 1.1338 (1.13385 in the second calc) | .62 |
Second 4+2: B = 1.6852. In `extra`, SPLIT = .75 is the S2 predecessor cut (the S3 reject uses roots from .75 to 1). B, A are lower bounds of cotangents/slopes of the predecessor poles (6.2): any valid, strictly weaker value is sound.

"First" calculation = tangent tables + square fan D = 21 + 12 angular bins per arm for `extra`. "Second" calculation = inverse Chebyshev tables (argument rounded UP to a multiple of 1/K, K = 8192/16384/32768, then integer bisection of T_j(h) ≥ m/K above cos(π/j)) + rational unit-circle rays (N = 24, 49 rays) + 16 bins + cube mesh Z = 3. (v0 slip fixed: the two calculations are NOT two long chains.)

## Box (5 variables) and partitions
Internal box [cos L4, cos S, r_{L4} (actual radius), ρ_S (4+2: normalised, r_S = (1+u_S)ρ/2) or r_S (4+3, extra: actual), γ]. Initial box mode 0 (4+2): lows {−1, −1, 0, 0, −1}, highs {1, SPLIT = .7926, 1, 1, 1}, the first coordinate overwritten by the partition part [p_0, p_1]; mode 1 (4+3): cos S up to 1. Each part is a separate run:
| run | partition of cos L4 (first) | (second) |
|---|---|---|
| 4+2 | −1, .3, .45, .6, 1 | −1, .3, .5, .6, 1 |
| 4+3 | −1, .45, 1 | −1, .6, 1 |
| extra | −1, .35, .45, .55, 1 | −1, .35, .45, .6, 1 |
Step 160 (units 10⁻⁶), node limit 12·10⁶ (c28both) or 5·10⁶ (c28three); weights (cos L4 3, cos S 3, r_L 5, ρ_S/r_S 4, γ 1); split at the midpoint, right half first; FAIL if unsplittable or over limit. Orders/tables: table(5) at offset 0, table(4) at 4002, G_3 at 8004; the L4 arm uses the order-4 table (off 4002), S2 maps to the order-4 table, S3 to order 3 (off 8004); the common early G_3 term uses the order-3 table.

## Tests per box, in order (strict; any success excludes; outward rounding)
1. Empty/cap tests: fourth-pivot radius cap with CUT (`fourth()`): derivative test (2 + 2a)·u·v ≤ (2a + 2a² − 1)·w at a = CUT gives top = ((2+a)/3)·(a·u + v·w)_+, otherwise R ≤ (3+u)/4 (COMMON_meridian57 §4). Empty radius range r_lo > R_hi excludes.
2. Mode 1 (S3): `reject`: 32 sub-intervals from W to 1 for the S3 predecessor, using the G_3 tangent at z = max(.82, min(1, .888889 + u/9)).
3. Union axial test (both arms fail ⇒ excluded; COMMON_meridian57 §3).
4. Inclined test with α = (1 + γ_lo)·5/11 + .083 when γ_lo ≤ .25 (archive function `meridian`; counted in OUT[18]).
5. Volume (octahedron GRID = 5) when γ_lo ≥ −.81 (OUT[19]).
6. Inclined test with α = .26 when γ_lo ≤ .25.
7. Plain two-plane check, both pivot orders: square fan D = 21, tilts {.20, .29, .12, .35, .06, .03, .42, .52}, with the own-meridian slope cut 6.3 and the first-pole correction 6.1 only when off = 0; the inclined test applies `prune` and, for the S2 arm, max(`prune`, `captrim`) only when the pivot lines are nonnegative at x = 1.
8. `extra` (joint-gain; optional, see below) applied only when 5·cost ≤ gain ≤ 8·cost.
EXCLUDE iff N_low > 8·M_up strictly.

### c28-specific corrections of the inclined test
* `prune`: predecessor P ≥ B‖Q‖, ‖Q‖ ≤ A, and r > u + A·s′·w; F = c′√(B² − (u/w)²); E_0 = α + s′u/w; D_0 = s′w − αu; Y = (c′w − √(B²(r−u)² − (αr − s′w)²))/r; the triangle weight is (x_0² + 2x_0 + 3).
* `captrim` / `disk` for the S2 pivot: z = 2r − u = ρ + (ρ − 1)u, δ = √(1 − z²), require w·c′ > δ; Y = (w c′ d + δ√(d² + α²(w²c′² − δ²)))/(w²c′² − δ²) with d = (2(r−u) − w s′ α)_+. The kernel takes max(prune, captrim) for the S2 arm. Second 4+2 calculation: σK(vu + w√(1−u²)) trim with K = .953084, w = .510295 (u ≤ .6), 48-piece reject, γ stored as the half-angle cosine (γ = 2c² − 1).
* `extra` (joint penultimate-direction gain, derived from `c28both.c` and `c27four.md`): for each arm with pivot order j put k = j − 2 and bin the penultimate pole's cosine in 12 (first) or 16 (second) bins with grid points a: k = 2: .500, .705, .780, .810, .830, .850, .867, .883, .900, .920, .945, .970, 1.000; k = 1: .500, .785, .820, .850, .870, .885, .900, .914, .930, .945, .963, .985, 1.000. Per bin [a, b], cap(z) = max{G_k(z), (a^k/2)(1 + Cz + √((1−C²)(1−z²)))}, C = T_k(a): use a = bin lower end if z < T_{k+2}(a), the upper end if z > T_{k+2}(b), otherwise the trivial cap 1. z-grid step 1/4000; each ray's z/e rounded UP. Mass derivative: ray j on its triangle gets wt·(b² + 2bf + 3f²), ray j−1 gets wt·(3b² + 2bf + f²). Increment ε_k = (val − y_k)/y_k summed per owner arm, minimum over bins, sum over the two arms. Sound to omit entirely.
Table-column labels: "Inclined" = `meridian`; "Meridian" (table) = plain check = moment leaves − inclined − volume; "Volume" = `solid`; gap = OUT[3] (minimum).

## Archive TARGETS: nodes / other / inclined / volume / plain-meridian / min gap (millionths)
| run | nodes | other | inclined | volume | meridian | min gap |
|---|---|---|---|---|---|---|
| 4+2 first | 962696 | 112744 | 192049 | 10201 | 166356 | 1 |
| 4+2 second | 2220006 | 74541 | 680772 | 7852 | 346840 | 5 |
| 4+3 first | 593666 | 53213 | 193459 | 4593 | 45569 | 13 |
| 4+3 second | 819868 | 50154 | 300853 | 2816 | 56112 | 4 |
| extra first | 4148610 | 286720 | 1652169 | 16975 | 118443 | 1 |
| extra second | 3769678 | 133321 | 1645688 | 6855 | 98977 | 1 |
Per-partition TARGETS [lo,hi: nodes, other, moment, mingap, inclined, volume] (checker asserts nodes + 1 = 2·(other + moment) and min(inclined, volume, moment − inclined − volume) ≥ 0):
* c28both (4+2 first): [−1,.3]: 32829, 1655, 14760, 14, 6834, 1307; [.3,.45]: 236725, 5878, 112485, 2, 66043, 3083; [.45,.6]: 374573, 8510, 178777, 11, 95045, 3580; [.6,1]: 318569, 96701, 62584, 1, 24127, 2231.
* c28unbound (4+2 second): [−1,.3]: 119545, 1309, 58464, 25, 40803, 2328; [.3,.5]: 1126157, 70, 563009, 9, 413819, 2913; [.5,.6]: 544543, 40, 272232, 5, 177415, 957; [.6,1]: 429761, 73122, 141759, 16, 48735, 1654.
* c28tallboth (4+3 first): [−1,.45]: 385717, 29197, 163662, 15, 137609, 3177; [.45,1]: 207949, 24016, 79959, 13, 55850, 1416.
* c28steepboth (4+3 second): [−1,.6]: 676763, 20054, 318328, 4, 286532, 2290; [.6,1]: 143105, 30100, 41453, 16, 14321, 526.
* c28three (extra first): [−1,.35]: 679615, 42785, 297023, 3, 265291, 5772; [.35,.45]: 2427677, 160517, 1053322, 1, 1001030, 7636; [.45,.55]: 883583, 60517, 381275, 1, 353411, 2536; [.55,1]: 157735, 22901, 55967, 15, 32437, 1031.
* c28threerev (extra second): [−1,.35]: 766733, 23626, 359741, 1, 331402, 2848; [.35,.45]: 1966105, 53411, 929642, 1, 898325, 2209; [.45,.6]: 868781, 23513, 410878, 3, 393858, 1170; [.6,1]: 168059, 32771, 51259, 31, 22103, 628.
The 4+2 first totals reproduce 962696 / 112744 / 192049 / 10201 / 166356.

## Ambiguities
Resolved: (1) first/second calculation meaning; (2) which pole is the pivot; (3) the `extra` step (derived, optional); (4) bin grids; (5) the 32-piece `reject` grid.
Open: (6) kernel-level details of `c28unbound`, `c28steepboth`, `c28threerev` beyond the differences stated here (they follow `c28both`/`c28three` with the second-calculation tables); settle by reading those sources; (7) whether `captrim` is required for 4+2 closure (a prover may drop it and see); (8) node counts are not reproducible with other fans/splits; (9) the section lemma's tex is absent (use `../../centring_ineq`).

## Negative controls (expected FAIL)
(1) W = .90 in 4+3; (2) drop `solid` and inclined: FAIL by width at high cosine; (3) κ = 1.0 with a third-pivot setting: unsound, must be rejected; (4) CUT = .80 in 4+2 (true value .86); (5) halve B; (6) partition the first coordinate up to 1.2 (outside the domain); (7) accept at N_low = 8·M_up (boundary): must be treated as not excluded.
