# spec66: mathematical specifications of the Lone Facet 6+6 (tree T7719) computations

Purpose: precise, code-free specifications of the box computations behind ledger row S66u (√z ≥ .24, i.e. s ≥ .24: `l23split`, `l24broad`, `l26region`, `l26pivot`) and of the R10 dependencies (`e17prefix`, `c17high`, `c17both`, `c17angles`, `c18proof`, `a17joint`, `l22quarter`), so that an exact integer (`i128`) prover can be written from the math alone. All formulas were re-typed in our own words from the text of K. Jiang's "Lone Facet Theorem" archive (Zenodo 10.5281/zenodo.25196536; read only as data with `zipfile`, nothing run, imported or compiled; no code reproduced). Citations are `member:line` into that archive (members `tmp/…` of the proof-data zip; the sources zip for `src:article/…`).

Status of every file: SPECIFICATION (label P, hand-derived or transcribed); no computation here has been run by us. Where a check value is quoted it comes from the archive's own logs/tables and is a *target*, not a result of ours.

## Index

| name | claim (short) | domain dimension | expected size (archive) | check values | main ambiguities |
|---|---|---|---|---|---|
| `COMMON_3d_moment.md` | shared S66u machinery (frame, slab, T, M, N, radii) | — | — | — | see file §9 |
| `COMMON_meridian.md` | shared R10 machinery (support H, section lemma, fans, covers) | — | — | — | see file |
| `l23split` | no body with B_± ∈ [0,1], s ∈ [.24,.708], ρ_max = 1.4251 | s, B_+, B_−, R, orientation grid (bands) | 947,764 boxes (+15,720 infeasible) | ratio floor 1.000000004 | ν table, ρ_max, stopping rule |
| `l24broad` | same for B_σ up to the broad range, ρ_max = 5/4 | as above | 5,753,519 / 15,576 (broad); 3,786,908 / 12,270 (all-section) | 1.000000025 / 1.000000002 | fixed grids, band edges |
| `l26region` | 4th-pole slab for the region with pivot index 3 | s, B, R, ψ, azimuth | 2,130,066 (region), 4,569,341 (mixed), 3,000,861 / 5,920,550 (checked) | 1.000000016 / .011 / 1.024000044 / .003 | fixed B grid, λ endpoint rule, ν |
| `l26pivot` | pivot types 2/3, cube and octahedron triangulations | 5 + pivot type | octahedral 311,446 / 100,082 / 1,029,749; cube 843,764 / 252,859 / 83,853 | 1.000000101 … 1.024002649 | pivot-type reading |
| `e17prefix` | prefix length theorem: normalised 2r_2/(1+d_2) ∈ [.701754,1]; root term C_max(J,i) | (θ, r) ∈ [.55,2.13]×[.333,1] angular box | see file | margins J=3: 1.4242 vs 1.4228, J=4: 1.4294 vs 1.4249 | strict bounds (4)-(8) |
| `c17angles` | no arm with u > .1 and ρ > .833334 on the same arm | 5 (d,f,two lengths,γ) | modes 2–5: 14,531 / 65,525 / 153,659 / 6,443 nodes | min gap 1,139 / 65 / 142 / 3,876 (µ) | mode 5 box, L/H split |
| `c17both` | both second poles have u > 0 | 5 | modes 6–9: 54,959 / 402,175 / 80,051 / 7,817 | min gap 11 / 11 / 3,689 / 5,109 | κ for third pivots |
| `c17high` | each second pole has u < .999 | 5 | modes 10–13: 2.0M / 2.6M / 85,473 / 78,445 | min gap 2 / 2 / 157 / 157 | M box [0,.93] |
| `c18proof` | γ = v_2^A·v_2^B < 7/10 | 5 | modes 9–12: 40,497 / 1.35M / 1.62M / 298,053 | min gap 1,267 / 6 / 6 / 76 | mode numbering, step |
| `a17joint` | some arm has .1 < u < .96 and ρ > .833334 | 5 | 484,319 (E,E) … 226,743 (H,E) | min gap 18 / 566 / 566 / 513 / 404 | cap meaning |
| `l22quarter` | v_2^A·v_2^B < 1/4 (s < √(5/8)) | 5 | 55,905 … 975,519 nodes per pivot order | min gap 53 / 3 / 6 (first), 99 / 5 / 35 (second) | truncated text lines |

Replay figures (second implementations) are in each file next to the primary ones.

## Common definitions
* **Hypothetical body.** Unit root e; two chains of six poles q_1..q_6 on each arm with weak comparisons q_i·q_{i−1} ≥ ‖q_i‖² (q_0 = e); bounded solid {X : q·X ≤ 1 for all 13 poles}; volume centroid 0. Each computation shows no such body exists in its parameter box.
* **Score** (comparison-tree level, `../lf66`, `../lf66b`): Φ = max over the compatible face-count splits [F(n_+/m, l_+/m) + F(n_−/m, l_−/m)] + G((b/m)^{1/3}) < 0, with F(u,v) = 3 + 2u^{−1/3} − v^{2/3} and G(a) = (3/16)(2−a)_+²(1 + 3/a² + 2/a³)². (This is the tree-level certificate that the R10/S66u boxes feed; boxes themselves do not use it.)
* **S66u residual:** certified ratio N_low/M_up > 1 STRICTLY for every accepted box (COMMON_3d_moment). The archive's "least ratio ≈ 1.000000004" is a stopping-rule artifact (a box is split until the margin is positive at a floor ≈ 10⁻⁹), not tightness.
* **R10 residual:** gap = N_low − 8·M_up > 0 strictly per leaf (section lemma N ≤ 8M for a centred body); volume test (l22quarter) 24∫T_− lower · Δ lower > 81; angular test N/M > 8.
* **F, G_j:** G_j(u) = cos^j(arccos(u)/j); F_3(l) = cos³(arccos(l)/3) with tangent F_3(l) ≤ (l+2t)/(4−1/t²) (`COMMON_3d_moment.md`).

## Conventions
1. All arithmetic exact: integers or rationals (`i128` suffices for the archive's scales of 10⁶ in the c17 family and 10⁹ in S66u); no floating point in a deciding comparison.
2. Boundary contact is unstable: ties must be EXCLUDED, i.e. every deciding comparison is strict (N_low > 8·M_up, r_lo > bound, 3·r_hi·G(−u_lo) < 1, ratio > 1).
3. Outward rounding: upper bounds of M, of radii, of supports H(P), of κ are rounded UP; lower bounds of N, Δ, r_lo are rounded DOWN; trig/cubic functions are replaced by rational tangent bounds (never evaluated in floating point).
4. Boxes are closed; children are closed halves sharing the cut face; a box of width ≤ step is never split; a node limit or an unsplittable failing box FAILS the whole run (never accepts). Check the binary-tree identity nodes + 1 = 2·leaves.
5. Excluded sub-regions are stated per file (the S66u domains exclude s < .24 and s > .708, handled by other results: `l22right`, `l22quarter`).

## Suggested negative controls (the prover must FAIL / reject)
Honest labels: none of these has a genuine counterexample behind it (no such body exists); they are logic or hypothesis perturbations. "Expected" means expected from the structure of the argument, not verified, unless the file says "computed".
1. **Ties:** replace each strict `>` by `≥` on a constructed box whose margin is exactly zero (unit test with exact rational data): the strict prover must reject, the weak one accept.
2. **Sign/rounding flips:** round M_up DOWN (or N_low UP) by one unit: the prover's self-test should show accepted boxes with margin < 1 unit become accepted incorrectly; require the exact-rational shadow check to catch it.
3. **Hypothesis perturbations:** raise ρ_max from 5/4 (or 1.4251 in `l23split`) to 3/2; take ν with u = 1 − ν(B_+ + B_−)/2 ≤ 0; use b = 0 in `l22quarter`; raise the J threshold to .9999 in `c17high`; remove κ for third pivots; remove the axial test; remove the opposite-cut (f = 0) in the c17 family. Each should cause failure by node budget/width (expected).
4. **Domain enlargement:** extend s below .24 (S66u) or γ below b (R10): expected failure at the old boundary.
5. **Endpoint rule:** use independent multipliers λ at the two B endpoints in `l26region` (single λ required): the prover should flag unsoundness.
6. **Order-of-arms:** in `l22quarter` test the axial rule with "either arm fails" instead of "both fail": unsound; must be rejected.
7. **Check-value reproduction:** with the archive's own fans, tilt lists and bisection rules, node counts should match the tables; any deviation is NOT an error by itself (different but valid cover) but must be explained.

## Consolidated ambiguities (full lists in each file)
1. S66u: ν-table reading (≈ .47–.60), exact fan/azimuth grids, ρ_max values 1.4251 vs 5/4, fixed B grids vs bisection, the single-λ rule, exact band edges and the "least ratio" floor.
2. R10: first-pole correction scope (u_hi thresholds .1 / .85), mode numbering reuse (c17both vs c18proof), cap parameters in a17joint, κ roundings (1.038 / 1.0377 / 1.021 / 1.020834 / 1.056 / 1.055556), M box lower end in c17high, truncated long lines in l22quarter (:57, :59, :82, :106, :133).
3. Unstated node limits / steps in some a17 and c18 commands.

## Folder contents
COMMON_3d_moment.md, COMMON_meridian.md, l23split.md, l24broad.md, l26region.md, l26pivot.md, e17prefix.md, c17angles.md, c17both.md, c17high.md, c18proof.md, a17joint.md, l22quarter.md, SHA256SUMS.
