# Claims ledger: F_min = 14 (computer-assisted; not a Lean theorem)

Author: David S. Edgeley, Independent Researcher, ORCID 0009-0005-9120-0802.


**F_min** is the minimum number of facets of a homogeneous convex polyhedron with exactly one stable facet.
Conventions (NB denotes historical audit references): boundary contact counts as unstable
(links ≥ 1, a tie m = 0 is unstable); NONTHIN is credited.

**Labels.** E = replayed exactly by our code. P = proof checked (read and re-derived here; includes "P + E").
A = taken as stated (text or archive read but not re-derived, not replayed, or a scope assumption).
A "—" label marks a composite row that only assembles other rows. Counts at the end exclude composites.

**Notation.** `P/` abbreviates `research/closeout/paths/`. NB and RM identifiers record historical checks. Some historical source paths and comparisons are outside this release: section 10 lists them. The independent RES route remains open and is not used by the preprint.

## 0. Top level

| ID | Claim | Precise statement | Label | Where checked | Replay | Depends on |
|---|---|---|---|---|---|---|
| T0 | Main result | F_min = 14: LB gives F_min ≥ 14 and UB gives F_min ≤ 14. Computer-assisted, at the labels of the rows it assembles; not a Lean theorem. In Lean only F_min ≤ 14 is unconditional (U3); F_min = 14 is proved there from explicit hypotheses (X1, X2, X5), and F ≠ 13 is not formalised (X4) | — | NB header; preprint Theorem 1.2 (`P/pub_package/build/sections/01-introduction.tex`); `P/lean_geom`, `P/f14lean` | RM-20, RM-21, RM-32 | LB, UB |
| LB | Lower bound | No homogeneous convex polyhedron with exactly one stable facet has ≤ 13 facets (F_min ≥ 14) | — | NB step 7 (a)–(f) | — | L12, N13 |
| N13 | No 13-facet body | The 12,486 rooted 13-node trees are all excluded: 12,483 by census + T5888/T6597 (E at replay level), 3 live trees by the preprint route | — | NB 47, 49, 51, 55, 66–68 | — | C-group, T-group, J-group, S66, S57, S48 |
| UB | Upper bound | A 14-facet homogeneous convex polyhedron with exactly one stable facet exists | — | NB 56 | RM-21 | U-group |

## 1. Conventions and verifier criterion

| ID | Claim | Precise statement | Label | Where checked | Replay | Depends on |
|---|---|---|---|---|---|---|
| G1 | Contact convention and credits | Boundary contact is unstable; links weak (≥ 1); NONTHIN, its census and the ≤ 12 exclusion are credited | A (conventions) | NB "Decisions" 5, 6 | — | — |
| G2 | Weak criterion across code | Every credited or relied-on verifier uses z ≥ 0 (or only excludes on strict violations/positive integer surplus on closed domains); 261 decision sites: 140 SAFE-WEAK, 78 SAFE-STRICT, 39 N/A, 4 HAZARD (none relied on), 0 UNCLEAR | E | `P/zcrit`, NB 46 | RM-11 | G1 |
| G3 | Consistency across F = 4…14 | Every stable-facet implementation agrees on 35 exact bodies (8 tie controls, the 14-facet witnesses, 16 route-F controls, random centred bodies at F = 10, 12, 13); the strict z > 0 is wrong on exactly 4 of the 8 tie controls | E | `P/optimise`, `P/optimise2`, `P/consistency`, NB 45, 54, 62 | RM-11, RM-22 | G2 |
| G4 | Preprint class vs ours | The preprint's "strictly monostable" class equals "monostable when boundary contact counts as stable"; so it gives F_min = 14 in the opposite convention and only F_min ≤ 14 in ours | P | `P/consistency/CONSISTENCY.md`, NB 45 | — | G1 |

## 2. F ≤ 12 (L12)

| ID | Claim | Precise statement | Label | Where checked | Replay | Depends on |
|---|---|---|---|---|---|---|
| L12a | Finite calculation | All 4,766 rooted trees on twelve labels are excluded, by two separately written readers | E | `export/papers/thirteen-faces` (`run.py --full`), NB 62, 68 | RM-10 | G1 |
| L12b | Analytic lemmas of the ≤ 12 argument | Weak blockers, padding, contraction, fibre integrals, slot proposition, section ratio 8, chain bound, sector cost. Proofs in `P/l12_proofs` cover the twelve-label argument. Independent review (independent review §1): §1–§4 correct in every step; the §5–§6 analytic lemmas hold. **All 5 review fixes applied and verified in the final audit (`e3e635cd`):** verifier scope qualified, §§5–6 & §3.4 `5+6` walk labeled P modulo reader correspondence, Lemma 3.4 ancestor-closed hypothesis added (`PROOFS.md:530`), `c_{h-3}=1` at `PROOFS.md:921`, 20-slice budget inequality direction clarified (`PROOFS.md:1175-1181`); `verify_l12_proofs.py` `PASS [1]..[10]`, `12/12` mutation controls caught. Weak-tie handling sound | P (§3.4 5+6 walk and §§5–6 modulo reader correspondence) | `P/l12_proofs`, independent review, NB 77, 81 | RM-31, RM-40 | L12a |
| L12c | Section ratio ≤ 8 | Lemma 5.2 (via Ball 1988) re-proved here; tight on the triangular prism | P | `P/centring_ineq`, NB 36 | — | Ball's theorem (cited) |
| L12d | No truncation step | Each F < 12 is excluded directly by padding to 12 labels; the preprint's Lemma 10.2 (truncation) is strict-only and is not used | P | `P/consistency`, NB 45 | — | L12b |
| L12e | ≤ 12 route under weak ties | Route-F readers decide stability weakly; 16 controls (F ≤ 12 ones have ≥ 2 stable facets under the non-strict rule; control 4 has 2 exact ties) | E | `P/zcrit`, NB 46 | RM-11 | L12a |

## 3. Census (13 nodes)

| ID | Claim | Precise statement | Label | Where checked | Replay | Depends on |
|---|---|---|---|---|---|---|
| C1 | Enumeration | 12,486 rooted trees on 13 nodes by two independent enumerations (A000081); ACE rank of every tree equals the repo's index and the preprint's tree index | E | `closeout/census`, `P/treeledger`, `P/lonefacet_audit` (t5), NB 47, 38 | RM-02, RM-03 | — |
| C2 | Height ≤ 3 | 1,001 trees are excluded by an exact-integer chain-cap test (c₁, c₂, c₃ = 0, 1/8, 1/4 < 1/3); tie-safe | E | `closeout/census/lemmas_facet.py`, `P/treeledger`, NB 47 | RM-02, RM-03 | C1 |
| C3 | Stage readers (replay level) | 12,481 trees are excluded by our census stages (12,367 at #164, 47 at #171, 29 at #177, 18 at #185, 20 whole trees at #192); with T5888 and T6597, 12,483 YES of 12,486, 0 NO | E | `P/treeledger`, `P/censusties`, `P/replay67`, `P/replaymore`, NB 47, 49, 55, 68 | RM-03 – RM-06 | C1 |
| C4 | Census analytic content | Geometric lemmas inside the stage readers (stem10 ball, deep13 tilt integrals, axis13 interval pricing, span13 binding, chain caps), proved by hand and checked exactly (independent Track C, `P/census_audit`; `28/28` controls, `WEAK-OK`, cosmetic fixes landed in the final audit `e3e635cd`). Independent review (independent review §2) re-derived the tightest two: the axis13 0.746 enclosure (f(x*) = 0.74595535, reader enclosure 0.74595557, slack 4.44e-5) and the deep13 triangle ratio 1.0000041 (outward rounding throughout) | P (P + E) | `P/census_audit`, independent review, NB 77, 81 | RM-31, RM-40 | G1 |
| C5 | Census at ties | No census step is strict-only: every route ends in a strict violation of a closed inequality; only axis13/six's pair bound is sharp (max .7459553, enclosure ≤ .7459571 < .746); alternative-parent rule correct under weak blockers | P | `P/censusties`, NB 49 | RM-04 | C3, C4 |
| C6 | 67 YES-A trees | #177 29/29, #185 18/18, #192 20/20 certificates replayed; every reader reproduces its committed transcript; tightest margin 1 integer unit (J130, J138) | E | `P/replay67`, `P/replaymore`, NB 55, 68 | RM-05, RM-06 | C3 |
| C7 | 4,090 previously unreproduced exclusions | 3,955 re-derived combinatorially; the other 135 are 19 axis13 (repo predicate) and 116 by set arithmetic (114 census cases plus the two arm cases) | E | `P/treeledger`, NB 47 | RM-03 | C1 |
| C8 | Tie ledger merge | `censusties/tie_status.tsv` (12,414 YES) + `replay67/tie_status_update.tsv` (67 YES-A → YES) + T5888/T6597 (NB 51) merged into one ledger: 12,486 trees, 12,483 YES, 3 LIVE, 0 NO; every count asserted by script; inputs unchanged | E | `P/tiemerge` (scope decision, 19 Dec) | RM-26 | C6 |

## 4. T5888 (2+10) and T6597 (3+9)

| ID | Claim | Precise statement | Label | Where checked | Replay | Depends on |
|---|---|---|---|---|---|---|
| T1 | Band covers | All six band menus are closed unions; 38,237 closed shared junctions, really used; negative control detected | E | `P/ties5888`, NB 51 | RM-07 | — |
| T2 | Scalar lemmas | L1–L5b exact; left-tail saving is an exact identity | P | `P/ties5888` (`scalar_lemmas`, `saving_identity`), NB 51 | RM-07 | — |
| T3 | Reader replays | T5888 `tilt_menu` 11,953 boxes, `tip_run` 9,308, `two_side`, `s50menu`, `construct/two` (margin 21,695,299), `joint50`, `check50`; T6597 `menu39 --replay` 111,185 boxes / 123,790,201 nodes (min surplus 4), `early39`, `last39`, `arms39`, `audit39` 236/236; all match receipts | E | `P/ties5888`, NB 51 | RM-08 | T1, T4–T6 |
| T4 | Internal pricing lemmas, group 1 | Signed-walk DP and rounding bound (C6), VERTICAL width lemma, SORTED with BALANCED tilts (C7, balanced form) | P | `P/pricing1`, NB 57 | RM-09 | — |
| T5 | Internal pricing lemmas, group 2 | CHART/REACH lenses (C8), LEAF / SHORT3 / ANCHOR39 credits, six39 | P | `P/pricing2`, NB 58 (made unconditional by NB 60) | RM-09 | T4, T6 |
| T6 | Internal pricing lemmas, group 3 | C5 sector integration; SHARE rule (λ = .068, .083, .125, .136, margin .162%); levels fallback (F1–F7) | P | `P/pricing3`, NB 60 | RM-09 | T4 |
| T7 | Second upper reader | `multi39 --pair` (166 bands) byte-identical; `--triple` rows 0–35 byte-identical, rows 36–69 need `--hull`/`--fast` as the committed receipts did; EARLY39 chain identical; `audit39` 166/166, 70/70 | E | `P/replaymore` item 1, NB 68 | RM-06 | T6 |
| T8 | Tie review | No step needs general position, a strict link or a body perturbation; every exclusion is a strictly positive integer surplus on closed outward-rounded boxes; band-skip rule safe | P | `P/ties5888`, NB 51 | RM-07 | T1–T7 |

Note: the preprint's own steps for 2+10 and 3+9 are strict-only at text level (`nonstrict13/STRICT_core.md:408` (O2) and `:420` (O9), as cited in `P/treeledger/README.md`);
our closures T1–T8 replace them.

## 5. Jiang's Lone Facet Theorem and `nonstrict13` (live trees T7077, T7509, T7719)

Source: K. Jiang, *The Lone Facet Theorem*, Zenodo 10.5281/zenodo.25196536 (proves: no strictly monostable 13-facet
body). Archive hashes in REPLAY_MANIFEST RM-01.

| ID | Claim | Precise statement | Label | Where checked | Replay | Depends on |
|---|---|---|---|---|---|---|
| J1 | Preprint theorem (strict case) | No strictly monostable homogeneous convex polyhedron has 13 facets | A (cited) | `P/lonefacet_audit`, NB 38 | — | J3–J8 |
| J2 | Hand-proved sections | §§2–6 redone by hand: sound; §6.6 (parallel facets) UNCLEAR (limit argument); Lemma 6.4 over-stated but used only where true | P (unreviewed) | `P/lonefacet_audit` (Task 4), NB 38 | — | — |
| J3 | Certificates Thm 3.1, Prop 3.3 | 16- and 8-corner certificates rebuilt exactly; every printed minor floor reproduced | E | `P/lonefacet_audit` (t3), NB 38 | `t3_certificates.py` | — |
| J4 | Necessary conditions | Lemmas 2.2–2.3, Thm 4.1, (4.2)–(4.9), Lemmas 5.2–5.4, Thm 6.1/(6.7), Lemmas 6.2–6.3 hold on 10,000 random + 103 near-witness bodies + Reshetov; 1,708 float near-violations are exact equalities. Tests, not proofs | E | `P/lonefacet_audit` (t2), NB 38 | `t2_run.py`, `t2_exact.py` | — |
| J5 | Reduction accounting | Otter counts, Tables 2–3, five final trees; per-tree last step of the preprint's `assignment.json.gz` reproduces its Table 4 at all 16 steps | E | `P/lonefacet_audit` (t5), `P/treeledger`, NB 38, 47 | RM-03 | C1 |
| J6 | **Theorem 6.1** (two-sided section / Ball-body test) | The score (6.7) is a valid upper bound for every body in a record's cell, for every admissible support slope, every choice of minimal-height references and every simultaneous assignment; without the assignment bonus it equals Lemma 5.2. Nearly sharp (Φ = 8.64e-4 on an exactly centred tetrahedron). Scope: finite partitions (not the §8.3 2+10 continuum trial) | P | `P/thm61` (PROOF.md, 37-step ledger), `P/thm61review` (independent, AGREE-WITH-CAVEAT), NB 71 | RM-24 | L12c, Ball's theorem |
| J7 | **Trial inequality** (preprint (6.10)/(6.11), §6.3) | The trial functional is bounded below by the node quadrature used for each record, exactly when every jump weight is > 0 (asserted by lf66 R12 and lf57 V5); quadrature on vertex values only | P | `P/thm61`, `P/thm61review`, NB 71 | RM-24 | J6 |
| J8 | Lemma 2.1 scope hole | Lemma 2.1 and Lemma 10.2 fail/are strict-only for marginal feet (exact counterexample: a Reshetov-derived body with m₇ = 0; 103 of 200 perturbations bistable). We do not use them | E | `P/lonefacet_audit` (t1), NB 38 | `t1_marginal.py` | — |
| J9 | Lemma Z (zero rows) | Frame-only closed limit, following §6.6 of the preprint; the body is never perturbed; correct given Thm 6.1 and certificates meeting (Z1)–(Z3) cell by cell with mirrored records | P | `P/nonstrict13`, `P/nsreview`, `P/nonstrict13_audit`, NB 42, 48, 53 | RM-12 | J6, S66–S48 certificates |
| J10 | Lemma W (wall times) | Every zero-row wall time is strictly above its cutoff (25 intervals / 23 classes; thinnest +.00122 on 4+8 L₈, b ∈ [.30, .40]); certified three independent ways | E | `P/nonstrict13` (`walltime_exact`), `P/nsreview` (`wall_indep`), `P/nonstrict13_audit` (`walltime_lflib`), NB 42, 48, 53 | RM-12 | J9 |
| J11 | Lemma A (activity bonus unused) | (a), (b) from the text; (c) code trace: every kernel evaluates h·w₀ + d·w₁/2 − c·w₃ with c constant per row (authors' kernels read, not run) | P (a, b); code part read-only | `P/nonstrict13_audit`, `P/lfread`, NB 53, 59 | — | J6 |
| J12 | Theorem 6.1′ (parallel rows) | Closed limit over frames, following §6.6 of the preprint; body never perturbed; covers the symmetric case | P | `P/twosided` §8, `P/nsreview`, NB 44, 48 | RM-12 | J6 |
| J13 | 63-step weak ledger | Of 63 steps in §§2–6: 37 hold as written, 17 after restatement, 8 dropped; independent review: 26 items, 17 confirmed, 4 with fix, 1 gap (census at ties; closed at replay level by C5/C6), 5 not checkable then (see J16) | P | `P/nonstrict13`, `P/nsreview`, NB 42, 48 | RM-12 | J9–J12 |
| J14 | Marks | Choose a maximum tree (exists under ties); depth ≤ 3 out (1/4 < 1/3), depth 4 by Cor 3.2, leaves 7509/5 by `mar:short`; 6+6 needs no mark; receipts 140, 145, 146 not needed on this route | P | `P/nsreview` (`marks.py`), NB 48 | RM-12 | C3, C5 |
| J15 | Upstream items D1–D4 | Confirmed, with six X rows and 24 of the 63 steps | P | `P/nsreview`, NB 48 | — | — |
| J16 | Code-vs-text items (NB 48's five) | Lemma A(c), cutoff ≤ k_L incl. 4+8 tail, trial shape and sign-zero domain, sign maps, mirrored records (10e for 6+6, 5+7, 4+8 L₈/L₇), z41extension is a section-ratio sweep, marks used only existentially: CONFIRMED by reading and replaying; archive code never run | P | `P/lfread`, `P/lfread2`, `P/lfcheck`, NB 59, 64, 67 | RM-14, RM-18, RM-19 | J9, J11 |
| J17 | External programs | Jiang’s code was not run. The archive was consulted as data only. | A (archive policy) | `P/lfcheck` | — | — |

## 6. 6+6 (T7719)

Domain DOM66: pivot 2 (a24: .10 ≤ b₂ ≤ 1, √z ≤ .24; a26: 1 ≤ b₂ ≤ 1.4) and pivot 3 (a27: −.02 ≤ b₃ ≤ 1.30), plus the √z ≥ .24 exclusions.

| ID | Claim | Precise statement | Label | Where checked | Replay | Depends on |
|---|---|---|---|---|---|---|
| S66a | Records a24 | 741/741 terminal records rebuilt bit for bit (n, n_σ, l_σ, Pareto front, sc, g, worst entry) and negative under our exact bound; largest Φ_hi = −2.5728e-4 (s ∈ [.23, .24], b = .10, k = 1.255). These 741 are the first 6+6 range only, not "the 6+6 arm" | E | `P/lf66`, `P/lfread`, NB 59, 61 | RM-14 | J6, J7 |
| S66b | Records a26 | 351/351; largest Φ_hi −3.9652e-4; g off by 1e-7 in one record unless the archive's rounding rule (`grule.py`) is applied | E | `P/lf66b`, NB 63 | RM-15 | J6, J7 |
| S66c | Records a27 | 82/82; largest −0.48386; entry counts 82,825 and 3,718 match the authors' notes | E | `P/lf66b`, NB 63 | RM-15 | J6, J7 |
| S66d | Exact re-score | All 1,174 records re-scored exactly with `lflib.score_hi` (G squared): 0 failures | E | `P/lfcheck`, NB 67 | RM-19 | S66a–c |
| S66e | Domain cover | The authors' three-step case tree covers DOM66 and the b₂ > 1.4 / pivot-3 branch with no gaps; dropping the reversed l26mixed order leaves the gap [1.2, 1.4] × [.1, 1.0] (perturbation fails as required) | E | `P/lf66b` (`domain.py`), `P/lfcheck`, NB 63, 67 | RM-15, RM-19 | — |
| S66f | m ≥ M (R9) | a24: 468/468 rectangles; a26: 208/208; a27: 40/40 b-intervals | P | `P/lf66`, `P/lf66b`, NB 61, 63 | RM-14, RM-15 | — |
| S66g | R1 scale and k range | P(b), k ∈ [1, 1.255]; a26 margin 4.46e-9 (tightest anywhere, strict in exact arithmetic); upper k bound from the radius theorem is E (see S66m2, S66p) | P | `P/lf66`, `P/lf66b`, NB 61, 63, 83 | RM-14, RM-15 | S66m, S66m2 |
| S66h | R2/R2b rows | First-pole row 1.99 + .70t; second-pole row kP + bt (exact identity) | P | `P/lf66`, NB 61 | RM-14 | — |
| S66i | R3 opposite-arm row / flip | a24 row 2.04 − .10t (72 tests; no radius theorem needed); a26 N − 8M ≥ 6.363 strict; a27 certificate ≥ 7.210. Envelope `lem:cos` (setup.tex:99-116) re-derived under weak comparisons (attained by equal-turn planar chains); concavity of C₃–C₅ by exact identities; the a26 flip logic (c25flip.md) re-derived with its 13 constants exact; N ≤ 8M is Lemma 5.2 (L12c). Uses e23bound twice (k < 1.25; rg > .4(g+b); closed via S66p) | P | `P/lf66`, `P/lf66b`, `P/lf66r` §4, NB 61, 63, 73, 83 | RM-14, RM-15, RM-27 | J6, S66p, L12c |
| S66j | R4 chords, R5 fifth pole, Rcap | 3,276 / 1,456 / 560 chord intervals (own Bernstein test); pole-5 reference exclusion; gap .0135 | P | `P/lf66`, `P/lf66b`, NB 61, 63 | RM-14, RM-15 | — |
| S66k | R6 tails, a27 strip support | 18,720 endpoint tests (margin ≥ 6.38e-8) + 7,904 concavity tests; 28,800 strip tests | P | `P/lf66`, `P/lf66b`, NB 61, 63 | RM-14, RM-15 | — |
| S66l | R7 table test and its meaning | 6,194,760 (a24) and 2,007,720 (a26) integer comparisons pass (E); the table's meaning derived from the radial estimates (row condition, offsets, worst s, interpolation in b, x, y, t, reference atoms); interpolation inequalities F1–F4 checked by exact Bernstein code on every box (a24 666 + 19,314, a26 200 + 5,800; 0 failures; box counts equal the authors'); stored o, p columns equal the rebuilt ones | P (P + E) | `P/lf66`, `P/lf66b`, `P/lf66r` §3, NB 61, 63, 73 | RM-14, RM-15, RM-27 | S66m |
| S66m | R8 fourth-angle clamp and radial estimates | R₄ = H₄(1 + δ/A), R₅ = H₅(1 + δ/(A+u)) proved (attained at δ = 0; 2,766-chain stress test, control fails); lf66b clamp P + E, with the pole-5/6 exterior-x argument (c23clamp.md:43-56) re-derived (documentation fix noted in lf66b); axial limits n₄ = ±e | P | `P/lf66b`, `P/lf66c`, `P/lf66r` §§2–3, NB 63, 65, 73 | RM-15, RM-27 | — |
| S66m2 | 6+6 radius theorems (c22low, e23bound, e25third) | Statements and every translation used by consumers proved (lf66r §5: g/r < 1.25H ⇔ G₂(u)/r bound, κ < 1.255; a27 κ₃ < 1.255 from e25third); the theorems themselves are the R10 covers, now CLOSED (E) via `S66p` and `S66p2` with zero caveats | P (P + E via S66p, S66p2) | `P/lf66r` §5, `P/shared_terminal_axial`, `P/rust66_mixed_audit`, NB 73, 83 | RM-37, RM-41, RM-42 | S66p, S66p2 |
| S66n | R10 preliminary ranges | Q and R ranges for l23split, l24broad, l26region, l26pivot inside their claims, given the radius theorems; parameter cover and tiling | P | `P/lf66b`, NB 63 | RM-15 | S66m |
| S66o | R10 parts proved | c17baseline (mode 0: 756,203 nodes; mode 1: 26,247); e23bound mode 5 (562,027 nodes); c26four/c27four lower endpoints (`r10exact`) | P | `P/lf66c`, NB 65 | RM-16 | S66m |
| S66p | R10 remaining covers | **CLOSED (`E`, zero caveats; dual independent `c27up` closeouts):** `e23bound` mode-2 (`2,613,435`/`2,612,967`), `c22low` (`c22m0` `5,651,525`/`5,597,845`, `c22m3` `13,495`), `e25third` (`e25m2` `3,350,865`/`3,350,359`, `e25m3` `23,331`), `l22right` (`l22_22`, `l22_33`, `l22_32` `1,412,871` `csum 06b8e0d51dddd30e`), `c26up` (`c26up_g0_f5` `1,013,401` `csum 20f395fcb3fdd4f1` + `g1..g7`), `c27up` `g0c` + `g1..g7` (`9/9` `lf66d` Linux exact replays), and the 7 read-only deps (`S66p2`). **Closeout A (`P/shared_terminal_axial`, zero seam gap):** 100% of `c27up_g0a_tri2` ∪ `c27up_g0b_tri2` (`gamma ∈ [-1, -0.80]`) closed by `corners.py` (`af3c2320273e8489`) + `#[forbid(unsafe_code)]` Rust `i128`/`U256`/`I256` `shear.rs` (`6bdfc265b523ebd8`), zero floats, zero Node/V8 in `E` trust base, 4.15x faster than legacy JS; explicit `raw(s,x)` guard; 9/9 Rust + 6/6 Python controls rejected `rc=1`; `28/28` `SHA256SUMS` OK; the weak convention strict `gap > 0`. **Closeout B (`P/rust66_s66p_tail` `ec4c6f577` + `P/rust66_mixed_audit` `a9b76b17`, `SOUND`):** `c27up` `8,192/8,192` closed (`58/58` `SHA256SUMS` OK) via **`8,179` direct `cov4b`/`tri2` parents + `13` standalone exact Rust `tail13.rs` sheared-section exclusions** (SHA-256 `a1ec1f110bcf4776`, byte-identical to `a7cd22086:tail13.rs`, Linux==GCP bit-for-bit, `tail13 --control` `rc=1`, `6/6` reconciler controls caught); joined totals **`g0a`: `4,092+4=4,096` (`16,338,499` nodes / `8,169,250` leaves); `g0b`: `4,087+9=4,096` (`24,855,649` nodes / `12,427,825` leaves)**; `nodes + 1 == 2 * leaves` exact per slab (note: the 13 replacements are standalone sheared-section exclusions, NOT direct `cov4b` `PASS`) | E | `P/shared_terminal_axial`, `P/rust66_mixed_audit`, `P/rust66_tail_audit`, `P/rust66_s66p_tail`, `P/cov4b_review`, `P/lf66d`, NB 80–83 | RM-37, RM-41, RM-42 | S66o, S66p2 |
| S66p2 | R10 read-only dependencies | All 7 deps CLOSED with zero caveats: `c17angles`, `c17both`, `c17high`, `a17joint` cross-OS verified `SOUND` (`P/rust66_audit`, `c8640ec8`); `l22quarter` (`td^2*m_ref`, signed `own_py`, `c1<0`, adaptive `turn_exceeds`, `ulim=0.85`, `3,3` ordering), `e17prefix` (`cot`/`sin`/`alpha` outward rounding), and `c18proof` (`div_ceil`) fixed and closed in `P/rust66_r10deps_fix` (`9bb1e09a`: `l22q_22` `119,681` nodes `min_gap 6.797e-6`, `l22q_33` `242,827` nodes `min_gap 1.128e-5`, `l22q_32` `1,024/1,024` shards `min_gap 2.059e-6`, `c18proof_m9` bit-for-bit `b1216910c973bcd5`, `9/9` negative controls caught in `verify_fixes.py`, `ctl-fail-exit` `rc=1`) | E | `P/rust66_audit`, `P/rust66_r10deps_fix`, NB 80, 81 | RM-34, RM-36 | spec66 |
| S66q | R11 assignment and arm combination | Exhaustive exact check of all 16 global assignments incl. the (7,4) transfer and mixed pivot-2/pivot-3 pairs; Jensen convexity re-derived; controls fail 8/16; the paper's literal rule gives 0 failures | P (given Thm 6.1) | `P/lf66c`, NB 65 | RM-16 | J6 |
| S66r | H* (a27 scale bound) | Bound switches form at b* = cot(3α/2) ≈ .745200, C¹ there, convex on both sides; minimum slack 1.28e-9; corrects a junction subtlety at knot .74 in lf66b | P | `P/lf66c`, NB 65 | RM-16 | — |
| S66s | a27angle = l26angle | Own exact kernel closes case 32 (6,341 nodes) and 33 (3,851 nodes) at Z 4 / N 40; control γ from −1 fails; e23bound and e25third closed via S66p | P | `P/lf66c`, NB 65, 83 | RM-16 | S66p |
| S66t | R12 six_weights quadrature | Rebuilt exactly; all jumps > 0; lower bound for the trial functional | P | `P/lf66`, NB 61 | RM-14 | J7 |
| S66u | √z ≥ .24 box runs | l23split, l24broad (a, b1, b2), l26region, l26mixed (a1, a2, b), l26pivot (23, 32, 33): full closed-box covers with `muld -> mulu` fixed, zero caveats (`6cc59568` Windows 11/11 + `7e3157789` GCP Linux Spot 11/11 bit-for-bit cross-OS match, `1,005,802,733` nodes, `502,901,372` leaves, `nodes + 1 == 2 * leaves`, `min_ratio >= 1,000,000,001`, incl. `l26mixed_a1` `csum 8fe03d0565202971`; 9/9 tiling; valid-band `REJECT inward M` witness replayed on Linux from byte-identical `f9464102` in `P/rust66_audit/logs/s66u_f94_controls.log`; `P/rust66_audit` `SOUND`) | E | `P/rust66_audit`, `P/rust66_s66u_fix` (`7e3157789`), `P/lf66b`, NB 3h, 79, 81 | RM-15, RM-35 | S66m, spec66 |
| S66v | Ties | Only deciding comparison Φ < 0 (strict); every cutoff ≤ 2.32 < wall time 2.35741 | P | `P/lf66`, NB 61 | — | J9, J10 |
| S66w | Our own 6+6 cover (not on the route) | Our lflib cover of pivot-2 DOM66 closes only 1.82% (Lemma 5.2) and no Thm 6.1 leaf; `lflib` G bug fixed (outer square) in NB 52 | E | `P/lonefacet_reproof`, NB 43, 52 | RM-13 | — |

## 7. 5+7 (T7509)

| ID | Claim | Precise statement | Label | Where checked | Replay | Depends on |
|---|---|---|---|---|---|---|
| S57a | Records | All 235,696 terminal records (L2: tail 22,848, edge 1,344, body 55,296; L3: high 9,120, outer 47,728, core 99,360) regenerated bit for bit and negative under our exact bound; tightest margin −3.133e-6 (core, a41core_0_1_6) | E | `P/lf57`, NB 66 | RM-17 | J6, J7 |
| S57b | Coverage | Outer L2/L3 coverage exact at set level (item 64); inner coverage set level (item 66: our search trees equal the stored ones, stops partition the index product) | E | `P/lfread2`, `P/lf57`, NB 64, 66 | RM-17, RM-18 | S57a |
| S57c | V1, V1b, V2, V3, V4 | Budgets m ≥ M (58 tables, 29,696 corner tests), a40t = a39d, short third-pivot rows (s39negative, s39univ, s39bands), s39budget (213 leaves, volumes add up), scalar guards | E | `P/lf57` (`cert57.py`), NB 66 | RM-17 | — |
| S57d | V5 trial quadrature | Construction exact (all jump weights > 0); lower bound P (J7, NB 71) | P | `P/lf57`, NB 66 | RM-17 | J7 |
| S57e | V6 integer rounding | Each packed node value ≤ B·w·row(node) for every true weight in [lo, hi] | P | `P/lf57`, NB 66 | — | — |
| S57f | V7 angle tables; V8 L3 long and high budgets; V9 fixed opposite-arm rows; V10 relief rules; V11 L3 length floor | V7: all 2,325,296 stored entries ≤ our exact bound; V8: 4,608 boxes, 1,360 entries, gap ≥ 0; V9: own exact cover (12,605 boxes, right side < 1 strictly); V10: 1,147,400 margin tests strict; V11: cot(3α/2) ≥ .230679 > .215; all controls rejected | P (P + E) | `P/lf57v`, NB 70 | RM-23 | S57a |
| S57g | Receipt 147 (short-tip mark) | 1,676 boxes tile exactly; M 495/495 (5,213,813 leaf checks), arc 570/570 (11,249,478), box/L2/targets/tilt pass (611 boxes); counts equal the archive's `z48Short.log`; the "trap" is moot for our exact code | E | `P/lfread` (`d14scheck`), `P/lfread2` (`rc147`), `P/lfcheck`, NB 59, 64, 67 | RM-14, RM-18, RM-19 | J14 |
| S57h | Lemma Z items for 5+7 | 10e mirrored records (L7), 5+7 axis extended to 2.32, outer-cover exactness | P | `P/lfread2`, `P/lfcheck`, NB 64, 67 | RM-18, RM-19 | J9 |
| S57i | Second pass (i40fast) | Not regenerated; no longer needed for the verdict | A (not used) | `P/lf57`, NB 66 | — | — |
| S57j | 5+7 analytic inputs | Lemma 4.6 (principles.tex:1609-1686; sharp: bent equal-turn chains attain (4.18)/(4.19)); angular envelope and diameter-ball bound (setup.tex:99-116; depth constants exact); case split d₂^S, B₂^L vs .8 exhaustive and closed; thresholds, grid fit and turn counts (L2 ≤ 6, L3 ≤ 5, S2 ≤ 4, S3 ≤ 3); h39domain (253 boxes, gap ≥ .26714) and h40lower (182 boxes, gap ≥ 1.16328) replayed by our own exact code; l26eps57 and l26short bounds. Weak comparisons only | P (P + E) | `P/lf57a`, NB 74 | RM-28 | S57k |
| S57k | 5+7 computer-search domain theorems | **9/9 groups CLOSED with zero caveats:** `c28extra` bit-for-bit cross-OS match Windows `7b73f0943` == GCP Linux `8c2bf4779` (`drv1` `3,623,929`/`1,811,965` `min_gap 6.676237e-8` `csum e6588ce3d7327a20`, `drv2` `3,412,755`/`1,706,378` `min_gap 4.007697e-7` `csum a50e64efe30994a7`) + `c28-ctl` `rc=0` both OSes (`53/53` `SHA256SUMS` OK; `src/` unchanged from Wave 4D `SOUND` `0488de88`); `e28high` 5D (14/14), `e28pos` (1,280), `l26azwide` (2/2), `l26short-a` (4/4), `l26eps57` (8/8), `l26short-b` (8/8), `c28four` (4/4) PASS; 100% of `acos_enc` call sites (`e28angle` `6/6` + 1-bp `e28angle-ctl` + `e28high-short` `4/4` `min_N/M >= 8.00005737`) closed with fixed `acos_enc` in `P/rust57_s57k_linux` (`8/8` audit ctl) | E | `P/rust57_s57k_linux`, `P/lf57a`, NB 74, 81, 82 | RM-39 | spec57 |

## 8. 4+8 (T7077)

The clean-room rebuild (`P/lf48`, NB 72) regenerated the first calculation and the Z part of the second; the A rows below (S48g–S48j) have no agent.

| ID | Claim | Precise statement | Label | Where checked | Replay | Depends on |
|---|---|---|---|---|---|---|
| S48a | Terminal records, first calculation and Z part of the second | 168/168 first-calculation ledgers (754 steps; A44, A46, A47, A48, A49.2/.3, A51.2/.3) and Z43 119/119 stages, Z44 61/61 batches, Z45 175/175 records regenerated bit for bit from the stored row tables; all 561,680 first-calculation records and 14,927 Z boxes have exact bound < 0 (worst −3.42e-6 and −1.096e-6); stop totals equal arms.tex:2349-2357 | E | `P/lf48`, NB 72 | RM-25 | J6, J7, S48b |
| S48b | Row validity (V-analogues for 4+8) | Linear-in-k interpolation of integer moments proved valid (concavity; pointwise check on 24 arms); A-weight rounding proved; BFS = DFS shortcut justified; guards G1–G4 and z43guards weight invariants E; Z45 mode-3 support E (16 uses); the row tables themselves are guarded only by G1–G4 | P | `P/lf48` §§2–4, 9, NB 72 | RM-25 | S48a |
| S48c | Coverage, second calculation | Exact at set level | E | `P/lfread2` (`cover48`), `P/lfcheck`, NB 64, 67 | RM-18, RM-19 | — |
| S48d | Coverage, first calculation | Each job's domain tiled exactly once, with all 8 parity corners, by our recomputed records | E | `P/lf48` §7, NB 72 | RM-25 | S48a |
| S48e | Orbit combinatorics (z48) | Reproduced; our replay equals the committed log | E | `P/lfread2` (`orbit48`), `P/lfcheck`, NB 64, 67 | RM-18, RM-19 | — |
| S48f | Lemma Z items for 4+8 | 10c closure at q·K = 0 (z44angle tails, h43angular and f38inverse direct copies, z40flags strict margins); 10e mirrored L₈ (sign 0, maximum over all 16 sign maps); late51/z41K.c floats only choose λ and t; z41extension replayed through a52pre → z41collect | P | `P/lfread2`, NB 64 | RM-18 | J9 |
| S48g | Cutoffs and domains | Two-cutoff lemma (arms:2301-2320; both cutoffs closed; only strict hypothesis I₀ > H, margins 33.46 / .8466); the device as programmed matches the text; same-side tail v ≥ 18 with derivatives 2.032170 (L2) / 2.026295 (L3); reversed-L8 envelope to 2.03 (breakpoints exact; excesses .84657061 / 1.34201264); other cutoffs 2.32, 2.25, T; analytic domain reduction (arms:1848-2056; 48 finite claims exact, thin strict margins e.g. .779346 < .78); weak comparisons suffice | P (P + E) | `P/lf48d` G1–G6, G9, NB 75 | RM-29 | J10, S48k |
| S48k | 4+8 domain exclusions (numerical) | All `z41*` and `h42*` exclusions CLOSED with zero caveats: `b12fce56` (100/100 Windows trees, `5,304,248` nodes) + `adbf0608` (120/120 GCP Linux dual-mesh oct+cube trees, `6,377,426` nodes, `32/32` paired `H42` arm minima sums `> 0`), audited in `P/rust48_s48k_linux` (Wave 4A 5/5 findings fixed in `adbf0608`, Wave 4C `AUDIT_ADBF0608.md` `6/6` modules `SOUND`, `7/7` audit ctl + Linux spot-replays in `logs_adbf0608/` PASS, `ctl-fail-exit` `rc=1`) | E | `P/rust48_s48k_linux`, `P/lf48d`, NB 75, 81 | RM-38 | spec48 |
| S48h | Terminal records H32/H23/H33 (second calculation; cross-check) | 67/67 ledger files, 270/270 stages regenerated bit for bit; 327,600 corners all strictly < 0 under our exact bound (worst −5.380e-7); hrow totals equal arms.tex a:48scores (Σ stops 99,860,834); set-level coverage, leftover 15 H23 cells go to a51radius. Not needed for the verdict (S48j) | E | `P/lf48b` H1–H4, NB 76 | RM-30 | J6, J7 |
| S48i | 4+8 guards, tables and meridian kernels | Meridian kernels z43radius (L2S2, k_L ≥ 1.165, b_L ≤ .30: z41M 4,299 / z41N 4,461 nodes) and a51radius (7 entries = 97 slots + 15 H23 cells: 37 / 43 nodes, as a52domain.md states) close; our z41M/z41N port equals tmp/z41MN.log 4/4; h44guard and h44guard2 (L3-S2 guards, R8 to 2.03; smallest margin 1.43e-7; the weak final test also passes strict); h43outer (30 L2 tables, min slope 2.032170) and h44outer (42 L3 tables, min slope 2.026295) verify; z44angle.validate 30 tables; controls fail | E | `P/lf48b` C1–C3, Z, NB 76 | RM-30 | S48a |
| S48l | 4+8 meridian semantics and quadrature | (1) Cell → kernel box map: d = b/√(1+b²), a = 1/k, v_L·v_S = 2z − 1; box layout [d_L, a_L, d_S, a_S, γ]. Cell boxes built from the cell data alone contain every hole cell and both kernels close them. (2) Minimal sub-kernel closes all four boxes (`49,185 / 1,425 / 44,713 / 1,303` nodes), violating lem:eight (L12c) with outward rounding. (3) Quadrature is a rigorous lower bound; all three Dirichlet vertex/edge/axis formulas also verified verbatim against read-only `tmp/z43weights.py:142-214` (the archive policy) and `P/lf48s/quad48s.py` (`Q1`–`Q6`, 2,000 cases) in `P/analytic_proofs/analytic_closeout.md` Parts I–II | P (P + E) | `P/lf48s`, `P/lf48s_verify`, `P/analytic_proofs`, NB 78, 81 | RM-33, RM-40 | L12c, J6, S66i, S48b, S48i |
| S48j | 4+8 global assembly | The 561,680 regenerated first-calculation records cover every cell of the reduced domain for k_L ∈ [1, 1.285] (4 pivot pairs × 3 z bands × L8 cases × slope × cotangent cells), except the meridian holes (5,400 cell-slots closed by z43radius, 7 entries / 97 cell-slots by a51radius, S48i); dropping one band uncovers 450 cells. Global union (a52audit re-typed over all 235 ledgers): 14/14 labels equal arms.tex, 63 tilings (lf48b G, data only). So the second calculation (S48h and the Z part of S48a) is a cross-check, not needed for the verdict; the authors' own rule (a52domain.md:87) asks for both replays | E (cell level; meridian holes P + E via S48l) | `P/lf48d` G8, `P/lf48b` G, `P/lf48s`, NB 75, 76, 78 | RM-29, RM-30, RM-33 | S48a, S48d, S48i, S48l |

## 9. Upper bound and Lean

| ID | Claim | Precise statement | Label | Where checked | Replay | Depends on |
|---|---|---|---|---|---|---|
| U1 | Exact 14-facet witness | Paper A's body: every unstable residual strictly positive (least 1.0973511e-3, ratios > 1.0010973), root residual −0.2666; monostable under either contact convention | E | `export/papers/thirteen-faces/verify/witness.py`, `P/f14lean`, NB 56 | RM-21 | — |
| U2 | Lean certificate for UP | `UP.Cert` (feasibility, incidence, simple vertices, convex CCW faces, edge matching, positive fan, exact centroid E·M = 4·S·D·G, root/others residuals) checked by `decide +kernel` for Paper A's witness (UP.Witness14.cert) on [propext, Classical.choice, Quot.sound] | E (Lean) | `P/f14lean`, NB 56 | RM-20 | U1 |
| U3 | Bridge CertBridge | Certificate ⇒ ∃ K, Mono K ∧ facets K = 14. Lean theorem on concrete polytopes: `LeanGeom.certBridge_concrete` and `exists_monostable_14` (no hypotheses), standard axioms (`P/lean_geom`: **14 modules, 138 main theorems** incl. `WeakCenterpiece` 18 & `LowerBound12` 21; frozen Mathlib-only `Spec.lean`/`SpecBridge.lean`/`IntervalCert.lean`/`formalization.yaml`, `8/8` tampers at `362448b0`) | P (Lean) | `P/lean_geom`, independent review, NB 77, 81, 84 | RM-32, RM-40 | U2 |
| U4 | Reshetov body | The published 14-facet body is third-party data; cited only, its coordinates are not bundled in any paper package; not used by the upper bound (U1) | A (cited) | `P/f14lean`, `export/papers/thirteen-faces/verify/F_PATCH.md`, NB 56 | — | — |
| X1 | Lean top theorem (RES route) | `F14.fmin_eq_14 : FMin facets Mono 14` from `Setting` (UP, L12, BR + CEN), `hNT` (NONTHIN → Nonthin, credited) and `hRES` (open); 110 Std + 5 ℝ public theorems (13 modules incl. applied `Variant`/`UpCert`/`UpWitness14`/`UpBridge`), standard axioms, no `sorry`; `x13_iff`, `thin_of_nonthin`, Lemma C″ formalised | P (Lean; conditional) | `P/f14lean`, `P/cpp_lean`, NB 19, 32, 34 | RM-20 | G1 |
| X2 | Lean variant (preprint route) | `fmin_eq_14_of_x13`, `_of_no13`, `_either`; with `variant_up.patch` also `CertBridge` replacing `S.up` | P (Lean; conditional) | `P/f14lean`, `P/consistency`, NB 45, 56 | RM-20, RM-22 | U3 |
| X3 | Informal bridges in Lean | BR (`br_of_mono`), NONTHIN → `Nonthin` (`nonthin_of_body_nonthin`, 123² = 15129), named `Adm13` live two-arm predicate + `adm13_isCentredRows` (`WeakCenterpiece.lean`), and `L12d` padding / `hLow_of_tree12_excluded` (`LowerBound12.lean`) are Lean theorems on concrete polytopes (`P/lean_geom`). Still informal / outside Lean: finite 4,766-tree `F ≤ 12` exclusion (into `hLow`) and 13-node census reduction into `Adm13` (`hTreeCensus`, `hCEN`) and the nonthin input (`hNT`/`hBodyNT`) | A | `P/lean_geom`, `P/f14lean` README, independent review §3, NB 33, 34, 77, 84 | RM-32 | G1 |
| X5 | Lean top theorems on concrete polytopes | `fmin_eq_14_of_x13_concrete`, `fmin_eq_14_of_adm13`, `fmin_eq_14_of_tree12_and_x13`, `fmin_eq_14_concrete`, `fmin_eq_14_body_concrete`: `FMin numFacets Mono 14` for concrete 3-D polytopes, with UP, BR, `adm13_isCentredRows`, `L12d` padding, and frame-only closed-limit lemmas formalized. `P/lean_geom`: **14 modules, 138 main theorems** on `{Classical.choice, Quot.sound, propext}`. Remaining hypotheses: finite `F ≤ 12` & `13`-node census exclusions (`X3`), `hNT`/`hBodyNT`, and `hX13`/`hRES` (`X4`) | P (Lean, conditional) | `P/lean_geom`, independent review §3, NB 77, 81, 84 | RM-32, RM-40 | U3, X3, X4 |
| X4 | **F ≠ 13 is not formalised** | X13 / RES enter Lean as hypotheses (computational `N13` has zero open `A`-rows after NB 83, but Lean formalization of `F ≠ 13` remains open) | A (by construction) | `P/f14lean` | — | N13 |
| R1 | RES route (alternative, open) | "No centred admissible orbit is WITNESS-kind and none is DEGENERATE with a positive-definite witness". Not used by the preprint route | A (open mathematics) | `P/cpp`, `P/f14lean`, NB 31–33, 41 | — | — |

## 10. Sources not in this release

The rows below cite folders that this release does not contain. They are kept as the record of where each check was
made. The last column says what this release has instead ("—" = nothing). "Not included" is about distribution only: it does not change a label.

| Folder | Rows that cite it | In this release instead |
|---|---|---|
| `P/centring_ineq` | L12c | Full proof: `P/l12_proofs/PROOFS.md`, Lemma 2.4 |
| `P/consistency` | G3, G4, L12d, X2 | L12d only: `P/l12_proofs/PROOFS.md`, Lemma 1.2, and `P/lean_geom/LeanGeom/LowerBound12.lean` |
| `P/cpp` | R1 | — (alternative route, not used) |
| `P/cpp_lean` | X1 | Lemma C″: `P/f14lean/F14/Cone.lean` |
| `P/lfread` | J11, J16, S57g, S66a | J16 summary: `P/lfcheck/t4_table.md` |
| `P/lfread2` | J16, S48c, S48e, S48f, S57b, S57g, S57h | Replay logs: `P/lfcheck/logs` (orbits, receipt 147) |
| `P/lonefacet_audit` | C1, J1, J2, J3, J4, J5, J8 | Tree counts: `P/treeledger` |
| `P/lonefacet_reproof` | S66w | In part: the library `lflib.py` with its check, which the record scripts in `P/lf48`, `P/lf48b`, `P/lf57`, `P/lf66`, `P/lf66b`, `P/lfcheck` and `P/nonstrict13_audit` import. The S66w record is not included |
| `P/nsreview` | J9, J10, J12, J13, J14, J15 | In part: `wall_indep.py` and its log, for J9 and J10 |
| `P/optimise` | G3 | — |
| `P/optimise2` | G3 | — |
| `P/replaymore` | C3, C6, T7 | — |
| `P/twosided` | J12 | Statement and proof steps: `P/thm61/PROOF.md`, Theorem 9.1 |
| `P/zcrit` | G2, L12e | The 16 controls: `export/papers/thirteen-faces` (`run.py`) |

Included in part: `P/uplean` (README only; the certificate is in `P/f14lean`), `P/nonstrict13` (the STRICT tables and
wall-time scripts; for Lemma Z see `P/thm61/PROOF.md`, Theorem 9.1), `P/lfcheck` (without `kit`) and `closeout/census` (`f13_unreproduced.tsv` only, so not
`lemmas_facet.py`, C2). Also not included: the noticeboard (NB), REPLAY_MANIFEST.md (RM) and the readers in
`research/f13_final` that C6, T3 and T7 replay. So the arguments and logs for the T5888 and T6597 closures are here (`P/ties5888`, `P/pricing1`, `P/pricing2`, `P/pricing3`), but their readers cannot be rerun from this release.

## Counts

Counted by script from the Label column (first token; "P + E" is counted as P; composites "—" excluded).

| Label | Rows | Count |
|---|---|---|
| E | G2, G3, L12a, L12e, C1, C2, C3, C6, C7, C8, T1, T3, T7, J3, J4, J5, J8, J10, S66a, S66b, S66c, S66d, S66e, S66p, S66p2, S66u, S66w, S57a, S57b, S57c, S57g, S57k, S48a, S48c, S48d, S48e, S48k, S48h, S48i, S48j, U1, U2 | 42 |
| P | G4, L12b, L12c, L12d, C4, C5, T2, T4, T5, T6, T8, J2, J6, J7, J9, J11, J12, J13, J14, J15, J16, S66f, S66g, S66h, S66i, S66j, S66k, S66l, S66m, S66m2, S66n, S66o, S66q, S66r, S66s, S66t, S66v, S57d, S57e, S57f, S57h, S57j, S48b, S48f, S48g, S48l, U3, X1, X2, X5 | 50 |
| A | G1, J1, J17, S57i, U4, X3, X4, R1 | 8 |
| — (composite) | T0, LB, N13, UB | 4 |

Atomic claims: 100 (E 42, P 50, A 8).
Rows are claims at the granularity of this ledger, not equal-weight units. **Open computational `A`-rows across all three live trees (`4+8`, `5+7`, `6+6`): NONE (0).** Closed 20 Dec (NB 81–84): **S66u** (E), **S66p2** (E), **S48k** (E — `4+8` 100% closed), **S57k** (E — `5+7` 100% closed), **S66p** (E — dual independent `6+6` `c27up` closeouts: `P/shared_terminal_axial` `corners.py` + `shear.rs` zero seam gap [RM-41], AND `P/rust66_s66p_tail` `ec4c6f577` + `P/rust66_mixed_audit` `a9b76b17` `SOUND`, `8,179` direct `cov4b`/`tri2` + `13` standalone `tail13.rs` sheared-section exclusions = `8,192/8,192` [RM-37, RM-42]), **S66m2** (P — `P + E via S66p, S66p2`, counted as `P` per counting rule above), L12b (5/5 review fixes verified), C4 (28/28 controls), S48l (`tmp/z43weights.py` read-only check), U3/X5 (`lean_geom` 14 modules / 138 main thms; `8/8` tampers on `362448b0`). Remaining `A`-rows (scope decisions, citations, unused data, Lean scope with `X4` preserved as `A (by construction)` because `F ≠ 13` enters Lean as a hypothesis, or optional alternative route): G1, J1, J17, S57i, U4, X3, X4, R1.
