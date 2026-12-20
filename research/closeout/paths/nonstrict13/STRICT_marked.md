# STRICT_marked: strictness ledger for the marked stage (paper Section 7.3) and the registers appendix

Sources read as text only: `article/synmarked.tex` (B), `article/cover.tex` (A), `reproduction/arguments/marked.tex` (M, line numbers of the full file including preamble), `reproduction/arguments/registers.tex` (C), `reproduction/replay/marked.md` (D). Nothing was executed or copied. Code, data files, `principles.tex`, `ordinary.tex`, `front.tex` and `arms.tex` were not read, so every row marked X or A is a dependency to be confirmed, not a verdict.

Status key. **C**: already non-strict/closed in the text. **I**: closed version is immediate (reason given). **X**: rests on a result outside the files read (confirm there). **A**: the text claims a closed or integer procedure, or leaves the arithmetic unstated; needs a code audit, no new mathematics expected. **N**: needs a new argument, restatement or recomputation.

## 1. Ledger

| ID | Location | Step / lemma | Use of strictness, genericity, perturbation, open sets, floats | Closed version | Status |
|---|---|---|---|---|---|
| A1 | cover.tex:2 | Opening of the reduction | "Strict example", perturbed as in `lem:generic` (unique maximising parents, unique mark). Perturbation of the body. | The marked stage itself asks for no uniqueness (marked.tex:83, 2472), but the selection statement must be rewritten: for the unperturbed body there is a choice of parent for each non-root pole (a maximiser other than the pole itself, which exists exactly when the foot is not interior in the non-strict sense) and a choice of mark among the maximisers of -e.q. Each later exclusion then covers every choice (A2). Principles-side lemmas must be rechecked for uniqueness (A3). | N |
| A2 | cover.tex:42-48 | Quantifier convention for a marked type | "All realisations with these comparisons and this actual mark". | Immediate: a realisation with tied parents or a tied mark has at least one key; excluding every key excludes it. | I |
| A3 | cover.tex:84-92 | Proof of the reduction chain D_77, 16 depth-four marks, D_148, D_295 | Uses `cor:maximum4` and the "strengthened part" of `ord:result` on the perturbed maximum tree. | Not decidable here; those results may use uniqueness or strict inequalities. | X |
| A4 | cover.tex:128-140 | Logical order, example 7509 -> 7461/4, 5208 = 4 x 1302 changes (5131 / 76 / 1) | "Maximum tree", `prop:second` for a changed edge that may lose maximality. | Combinatorics unchanged. `prop:second` (principles 2.3) must hold for a tied or non-strict edge. | X |
| A5 | cover.tex:93-125; registers.tex:300-332 | Table of cardinalities (steps 16 ... 300) | Combinatorial counts, no geometry. | Unchanged provided each earlier stage is re-established. | C |
| B1 | synmarked.tex:9-20 | Shifted weak-step bound q.V <= h_{K_d(p)}(V+eta e) + eta H | Weak steps only. Mark: "equality permits either sign of eta". | Already non-strict. A pole tied with the mark at H only gets eta >= 0; the chosen mark f may take either sign. | C |
| B2 | synmarked.tex:22-44 | Arc product with (cos)_+, positive support U > 0 | "Gap s < pi/2" is a domain condition, not a hypothesis on the body. | Immediate: a gap of pi/2 gives product 0 and the bound is simply not used. | I |
| B3 | synmarked.tex:46-52 | Short placements (35) and 6530/10 "using ordinary comparisons"; reports 1-53, 54-137, 138-147 remove 148, 730, 19 | "Ordinary" is the strict class. | Marked.tex states the same lemmas with "All inequalities permit equality" (335). See M10, M18. | I |
| C1 | registers.tex:82-84 | Start of the finite reduction | "Strictly monostable" and the perturbation of `lem:generic`. | Same as A1. | N |
| C2 | registers.tex:85-89 | Only ordinary comparisons, no planar-graph enumeration | None. | Immediate. | I |
| C3 | registers.tex:152-162 | Logical form of a marked claim | "Given strict comparisons"; "chosen pole cannot be a maximiser opposite e"; maximum tree: q_i.q_p(i) >= q_i.q_j for all j. | Replace "strict" by ">=". A maximiser includes ties, and the maximum inequality is already weak. | I |
| C4 | registers.tex:164-177 | Rules (a), (b): relaxations and slots | "Several poles may share one containing set" for a maximum. | Ties are harmless: upper bounds only. | C |
| C5 | registers.tex:178-184 | Rule (c): forbidding a new parent; two siblings | "At least one sibling has no strict comparison with any member of S". | Becomes "has q_i.q_j < |q_i|^2 for every j in S". Same logic. | I |
| C6 | registers.tex:185-188 | Rule (d): what a forbidden comparison gives | Gains q_i.q_j <= |q_i|^2. | Non-strict exclusion gives q_i.q_j < |q_i|^2, which implies the weak form used everywhere downstream. | I |
| C7 | registers.tex:191-201 | Example 7509: parent of mark 5 from 4 to 3 gives 7461/4 | `prop:second` for the new strict comparison. | Needs `prop:second` for a non-strict comparison and possible ties in maximality. | X |
| C8 | registers.tex:212-298 | Proof of Proposition (reduction to two paths) | 2098 parent edges / 539 returns; 356 changes; `cor:maximum4` (16 marks); `cor:onechange`; differences 135, 22, 238 (sum 395 = 1302 - 907); 88 464 = 39 896 + 47 680 + 888; blocks 148, 730, 19. | Counts are combinatorial. Every cited ordinary or maximum result must hold non-strictly. | X |
| C9 | registers.tex:343-353 | Stored certificates versus regenerated leaves | "A list of totals alone cannot verify a subdivision." | Closed version same. Needs the replay to traverse every leaf. | A |
| C10 | registers.tex:357-403 | Local proof obligation, operations (1)-(3) | (1) bisection "even on the dividing plane if both halves are closed"; (3) contradiction needs a lower bound for I_- strictly above 8 x upper bound for I_+, or a strictly negative upper bound in `eq:score`. | Already the required form: closed boxes, strict margin. | C |
| C11 | registers.tex:405-439 | Coverage by words, prefix-freeness, sum 2^-|w| = 1, strips | "Valid rule on each closed side or explicit proof at the endpoint" (421-424). | Already closed. Half-open strips are the usual failure; the code must follow the stated rule. | A |
| C12 | registers.tex:441-463 | Directed rational arithmetic, floor/ceiling, C division correction, root brackets k^r b <= D^r a < (k+1)^r b | Rounding direction stated. | Already outward and exact. | C |
| C13 | registers.tex:465-472 | Worked example: "needs a strict comparison", machine precision insufficient | Strict margin required, exact arithmetic required. | Matches the programme's requirement. | C |
| C14 | registers.tex:474-487 | Matrix pivots, polynomial sign test with x = (a+bX)/(1+X) | "Strict positivity at the two endpoints must be checked separately." | Closed-interval proof is therefore complete if the endpoint check is done. | C |
| C15 | registers.tex:489-521 | Native kernels; integer cap-intersection certificate Z, ceilings and floors | Floating point "may suggest a, b" only; decision is integer. | Already closed and exact on the stated pair. Actual builds not read. | A |
| C16 | registers.tex:554-584 | "Which versions count" (7486 cap, z53direct, packet 568, a102 whole-box rule) | Superseded estimates; cornerwise decisions replaced by whole boxes. | Whole-box rule is the closed form. Items belong to the front and ordinary stages. | C |
| C17 | registers.tex:599-669 | Verification guide; step ranges 0-65, 66-148, 149-295, 296-300 | No tolerance, hash or timing counts as a geometric inequality. | Unchanged. | C |
| D1 | marked.md:18 | Job classes `site`, `std`, `+zig` | `site` jobs may import NumPy, SciPy, Numba. Whether any decision is floating point is not stated. | Each `site` job must be checked for outward rounding. | A |
| D2 | marked.md:57-67 | Receipt partition 148 / 730 / 19, ten surviving keys | Combinatorial. Ten keys: 5888 (10,193),(11,279); 6597 (10,192),(11,267),(12,298); 7077 (11,239),(12,274); 7509 (11,208),(12,273); 7719 (6,40). | Unchanged. | C |
| D3 | marked.md:71-74 | six-first/six-last/seven-nine; 233 middle commands (205 + 28); 26 Python children; seven native builds | Digest comparison and row comparison of printed integers. | Arithmetic is integer by the text. Cannot be audited from the text. | A |
| D4 | marked.md:74 | Streams 31-00, 31-01, 31-02, 79-00 with 33-10 | Rows on opposite sides of 362 with signed thresholds. | Closed integer comparison. | C |
| D5 | marked.md:78-81 | Last batches: 12485 branch, 138A/138B (19 bands, 14 789 leaves), 141, 143, 145, 7509 programs, trap runs | 24 certificate lines must agree between the main and trap passes. | Same logic. Trap builds help catch integer overflow. | A |
| D6 | marked.md:85-87 | Registry, expected digests, wrapper; three in-memory source replacements | "Agreement cannot prove that the underlying inequalities model every geometric realisation." | Text itself says correctness is by the mathematical argument, not by regression digests. | A |
| D7 | marked.md:91-117 | 14 historical logs (ten `resume_global_*`, four `dec13`/`7719_joint`) read as data | Coverage rows come from earlier runs. Origin of those runs (float or integer) not stated. | The underlying inequalities are recomputed in separate jobs (30-05, others), but the assembly relies on the stored rows. Confirm that every stored row is itself re-derived. | A |
| M01 | marked.tex:80 | Definition of "compares": p.q > |q|^2 | Strict comparison. | Use p.q >= |q|^2. Every consequence used is weak: |q| <= |p| cos(turn) (128), closed diameter ball (323, 1194, 1568, 1897, 2043, 2074, 2130), Gram rows (799-801). | I |
| M02 | marked.tex:83 | Maximising parent attains max over Q of q.v; "No uniqueness is needed" | In the strict case the maximiser is a pole other than q. | Non-strict: max over Q is >= |q_i|^2, attained at q_i itself and possibly also at a parent. Define the parent as a maximiser j != i. It exists iff q_i.q_j >= |q_i|^2 for some j != i, which is the non-strict instability. Tie between parents is allowed. | I |
| M03 | marked.tex:76-78 | f = q_m actual marked pole, H = -e.f | Mark unique after perturbation. | f is any maximiser of -e.q. Depth at most 3 is excluded for every maximiser by H <= G_4(-1) = 1/4 < 1/3, so the chosen one has depth >= 4. See section 3. | I |
| M04 | marked.tex:117-149 | Angular comparison (mar:ang), G_j, F_j, tangents | Each edge shortens by at most the cosine of the turn. Stationary steps allowed. | Already non-strict. | C |
| M05 | marked.tex:151 | H >= 1/3 by -Q/3 contained in Q | Centroid inclusion. | Closed. Source is the paper (not read). | X |
| M06 | marked.tex:153-161 | Shift bound (mar:shift) | eta >= 0 at every pole, any real eta at v = f only. | Ties: a second pole at the same -e.q gets eta >= 0 only. Handled. | C |
| M07 | marked.tex:163-169 | Moment inequality I_- <= 8 I_+ | "Central-section moment inequality of the paper". | Needs confirmation that the paper proof uses only centroid 0 (no genericity, no strictness, any central plane and functional). | X |
| M08 | marked.tex:171-189 | Sector formula (mar:sector), "disjoint open angular sectors may be added" | Open sectors. | Immediate: omitted boundary rays have measure zero and the bound is a lower bound for I_-. | I |
| M09 | marked.tex:190-250 | Predecessor bound (mar:pred) and positive costs; "pivot inequality fails at y > -x/k" | Strict inequality inside a region argument. | The pivot inequality is q.X <= 1 on the closed solid. A violated closed inequality is a contradiction, and on the boundary line the contribution is zero. | I |
| M10 | marked.tex:258-338 | Short placements: set-up, R_2 >= C_2, R_3 >= C_3, bounds on H, r, c | "All inequalities permit equality" (335). p_1 = q_1 allowed (336). b_j = 0 gives Z_j = +infinity with any transverse direction (275-276). L_j = +-1 handedness free (301-302). | Already closed. Parallel and degenerate transverse directions are included. | C |
| M11 | marked.tex:340-383 | Cover of the short test: panels 1-3, 23 data files, residual rectangle by inclusion, disjoint interiors, equal volumes | Closed boxes. Argument that a missing point would give an open set of positive volume (357-359). | Sound for closed boxes provided the volume sum is exact. Code not read. | A |
| M12 | marked.tex:385-392 | Panels (1676, 175, 475 records; 12, 8, 3 files; seven `trap` runs) | Strictly positive sum of the two lower bounds for I_- - 8 I_+; infeasible boxes allowed. | Strict margin on closed boxes. Already the target form. | A |
| M13 | marked.tex:394-404 | Case R_i < C_i: parent of q_i replaced by e; `orbit`, `orbit-check`; 28 + 7 placements; 19 share first point; (7509,5) uses (2923,6) | e.q_i > |q_i|^2 strictly in that case. | Immediate: the cases are R_i >= C_i and R_i < C_i; either way e is a valid non-strict parent. Census steps must be non-strict (X for the ordinary census). | I |
| M14 | marked.tex:407-443 | Sorted-angle product M(theta) | (cos)_+, product stopped at pi/2. Ties between angular distances are included. | Closed. | C |
| M15 | marked.tex:444-502 | Lemma mar:shot: B_n minimum, derivative, monotone mean, affine bound (455) | Optimisation over a closed set; conditions such as 0 < T-a < (n+1)pi/2 and "repeated angle cannot be optimal". | Immediate: the lemma gives a lower bound over all placements, including repeated angles, so it covers ties. | I |
| M16 | marked.tex:504-519 | Reconstruction of earlier rays from a rational terminal ray | Interval evaluation proves sign and position of the start. | Closed. Rounding of the interval evaluation not stated here. | A |
| M17 | marked.tex:520-543 | Integer rotation and `delta` with L_0 = 10^6, D_0 = 10^12; error bounds [-65,-15], [-35,115]; subtract 300 units | Rounding direction stated. | Already outward. Job z49delta. | C |
| M18 | marked.tex:547-583 | Eight-step path: rows m = 2,3,4,5 with closed z ranges; radius test; "zero transverse component passed over or excluded" | R <= G_m(s), R G_{9-m}(-s) >= 1/3; 3 G_4(-.99) < 1 is a constant. | Closed ranges, nothing strict on the body. | C |
| M19 | marked.tex:599-638 | Angular tests, J(p,q), band envelope F_K, 1000 intervals in p, bisection for q | Arithmetic of bisection and envelope not stated. | Closed in principle. | A |
| M20 | marked.tex:639-695 | Principal and shadow tests; spacing .005, .01; inner maximum at .50, .60; lower root of isolating interval for 4t^3 - 3t = V_X | Spacings stated; arithmetic mode of the shadow maxima not stated. | Closed in principle. | A |
| M21 | marked.tex:696-720 | Square-grid tail, loss bands; jobs 14-01, 15-03; strips of width .01 with 1/3 <= R <= 1 "rounded outwards"; bisection until empty or strictly positive moment difference | Strict positive margin on closed nodes, outward rounding. | Target form. Excludes (6530,10). | C |
| M22 | marked.tex:722-735 | Changed-parent trees (extra "strict" comparison q_i -> q_j); cycles "impossible by strict norm increase" | Strict comparison and strict norm increase. | Non-strict p.q >= |q|^2 gives |p||q| >= |q|^2, so |p| >= |q|, with equality only if p = q. Poles are distinct, so |p| > |q| and no cycle. Both original and changed paths remain usable; the changed edge need not maximise. | I |
| M23 | marked.tex:736-746 | 88 464 prohibited comparisons: 39 896 cycles, 47 680 leave the ordinary census, 888 by obstruction | "Leave the ordinary census" means excluded by earlier stages, proved for the strict class. | Combinatorics unchanged; every earlier ordinary exclusion has to be re-established non-strictly (front and ordinary stages). | X |
| M24 | marked.tex:747-781 | Table of the 888 uses: 628 (groups 134, 214, 199, 79, 2), 97, 27, 10, 73, 32, 4, 7, 4, 6; 2512 shortcuts = 2408 + 104; G_4(-1) < 1/3 | 3785 obstruction, 12119 with position five, ten-step tests, 6530 (M18), short five (M10). | Each depends on a lemma that is non-strict here (M10, M18) or ordinary (X). Sum check: 628 + 97 + 27 + 10 + 73 + 32 + 4 + 7 + 4 + 6 = 888. | X |
| M25 | marked.tex:783-789 | "Only after these tests may one write q_i.q_j <= |q_i|^2"; receipt 57 check (12390 against 12407, 372 common rows) | Weak gain from a strict exclusion. | Immediate, see C6. | I |
| M26 | marked.tex:791-806 | Gram positivity; G_{i,pi(i)} >= G_ii, >= G_ij, 3 G_{i,pi(i)} + G_ij >= 0 (uses -q_j/3 in Q) | Weak inequalities. | Already non-strict. | C |
| M27 | marked.tex:807-813 | Height table 10^5 H at least 33822, 33766, 33751, 33718, 33714 | Taken "from the paper". | Closed lower bounds; derivation outside the files. | X |
| M28 | marked.tex:814-832 | Chain bounds G_{d+1}(0), G_{d+1}(-1); split at total angle pi; z49cone rows | Exact algebra. | Immediate. | I |
| M29 | marked.tex:834-856 | First nonpositive projection a_b <= 0; z_k.z_b >= u + delta > 0; D >= 4(a_b^2 + delta); artificial predecessor X | Positivity comes from u = |q_b|^2 > 0, not from strictness. "All these arguments include a_b = 0" (856). | Closed. | I |
| M30 | marked.tex:857-869 | First weights w_ij; "S contains all possible strict parents of q_j"; mass c = min(1, .37 |S minus i|) | Strict parents; w_ij <= .37 from the paper. | Let S contain every k with q_j.q_k >= |q_j|^2 other than those excluded; remaining scores are < G_jj, so the bound by G_jj holds. Needs the non-strict forbidden set (M23) and the .37 bound (X). | I |
| M31 | marked.tex:870-888 | Second weights B_ij, lift (mar:lift), 91 + 12 x 91 = 1183 variables, 26 blocks | Identities from the paper (0 <= B_ij <= 1, sum <= 3). | Closed. Source outside the files. | X |
| M32 | marked.tex:889-903 | Common positions; "if a maximum for row i occurs in positions u,...,v"; total variation bound | Explicit allowance for several maximising positions. | Already tie-tolerant. | C |
| M33 | marked.tex:904-929 | Ranking by top three scores, "equality at ties"; dual certificate (mar:dual): c_0 + sum |c_j| + 3 sum |c_j| < 0 | Strict negative integer margin; no solver status. | Target form. Job z48cones. | C |
| M34 | marked.tex:931-961 | Transverse section: g >= max(|x|, |a_k x + y|)/3 >= 1/9; weighted improvements, convexity | Closed bounds, residual allowance in (mar:dual). | Immediate. | I |
| M35 | marked.tex:963-998 | First 53 receipts: shapes l_0 l_1 l_2 l_3 d_4 | Combinatorial allocation. "Unique depth-ten pole" etc. are tree facts, not genericity. | Unchanged. | I |
| M36 | marked.tex:1000-1019 | Depth-nine pair (12340,12,77), (12341,11,97): exchange checks, ||R||^2 <= 20 b(1-b) delta <= 5 delta | Valid "even when delta = 0". 66 exchange checks. | Closed. | A |
| M37 | marked.tex:1021-1072 | Batch table 00-36, receipts 54-137 | Counts only. | Unchanged. | C |
| M38 | marked.tex:1074-1126 | Batches 00-02; bounds a_2, a_3, a_4; trees 12312, 12416, 12417, 11267, 11284, 11163, 11290, 11306, 12313 (receipt 73); "opposite closed half-space" (1123) | Closed separations. | Already closed. | C |
| M39 | marked.tex:1127-1148 | Pivot conditions (mar:known); switch to position six at z < -.944; a_6 <= 0 against a_6 >= 0 | Case split overlaps at a_6 = 0. "|q_6| <= Rw < 1/3" is a constant inequality. | Immediate: cases overlap, so no point is missed. | I |
| M40 | marked.tex:1150-1166 | Batches 03-10: fifth-cosine splits .900, .925; s <= 0 and 0 <= s <= .02; "includes a fifth pole parallel to e" | Overlapping closed cases. | Already closed. | C |
| M41 | marked.tex:1168-1210 | Fifth-pole tests 81, 87, 89; 5842, 7664, 1989 rows; `a143planes` (451 tangents) | Rotation costs (n - n')_+; "needs no unique depth-nine pole". | Unique/needs-no-unique here are tree statements, not geometric genericity. Closed. | A |
| M42 | marked.tex:1212-1219 | Late-crossing unions for 77 and 81: 15 + 15 = 30 pairs; `mid-77` | Combinatorial. | Unchanged. | C |
| M43 | marked.tex:1221-1240 | 82 (12119, four marks); 83 (11533, cosine .625); 84-86 changes of axis (norm >= .83 or a_2 >= .75; .23 <= a_2 <= .75, norm <= .83) | "A mark does not automatically transfer to the new axis"; the extremum is determined afresh. | Closed. With tied minima after an axis change, only the reverse support 1/3 of a unit pole is used. | I |
| M44 | marked.tex:1242-1247 | Receipt 88: D(e,2), D(q_1,4), D(f,1); H > 17/50 | H > 17/50 is the conclusion of M45 (a contradiction), H <= 27/64 closed. | Used as closed box [17/50, 27/64]. | I |
| M45 | marked.tex:1249-1311 | Height-six iteration: assume H <= M = 17/50, derive H <= .332731575447350 < 1/3, contradiction with H >= 1/3; height five at M = .34657 gives .330967431408980; 512 intervals per quadrant, four rounds of 19 tests (06-03); k, A, b, M parameter conditions | Strict conclusion H > M obtained by contradiction; open slice parameter t > -1/M, 0 < s < 1/M; rational final bounds. | Immediate: the argument starts from the closed H <= M (pole inequality is closed, -e/M in P) and ends in an exact rational < 1/3. Open slices are measure zero. | I |
| M46 | marked.tex:1313-1349 | Batches 11-14 (91-98); exponential bound M(phi) = inf over lambda >= 0; 12 + 27 + 4 cases with two-edge root arm (90, 92, 93) | Analytic bound with (.)_+. | Closed. | I |
| M47 | marked.tex:1351-1380 | 95-102: thresholds .69, .65; 97 deletion; 99 chord correction max(0,(a-b)(q-p))/4; 100 thresholds .60, .68, .76, .99; 101, 105 use M18; 102 both transverse signs | Closed thresholds; both signs of a transverse coordinate tested. | Closed. | I |
| M48 | marked.tex:1382-1413 | Shared loss and interpolation rule; lattice inequality; rounding intercept down, negative slopes up | Direction of rounding stated. | Already outward. | C |
| M49 | marked.tex:1415-1449 | Batches 15-20: 103-111; leaf attachment r(1-beta)/2; split at ||q_1|| = .65; second-derivative bound 30(p+q)||V||/m | Closed. | Immediate. | I |
| M50 | marked.tex:1452-1499 | 109-117; 12314, 12342, 4765 (115 only); 114 tilt V = -n - .07 u, grid .0005; "third cosine exceeds .75" | The ".75" split: bound (1-c)/2 + .07 is decreasing, so c >= .75 gives the same bound. Constants < 1/3. | Immediate. | I |
| M51 | marked.tex:1501-1595 | 118 (4001), 119 (9851, 9938), 120 (4640), 121 (4765, tridiagonal bound), 122 (10642, 11766); R > .43, .55, .478, .503; "completing orthogonally if necessary" (1591); "any completion" (1467) | Strict R > ... are consequences of closed inequalities with constant margins. Parameter conditions A != 0, kappa, B > 0, sigma >= 0. Parallel arms (u_1 = +-u_2) covered by the closed-limit completion. | Immediate. | I |
| M52 | marked.tex:1597-1684 | Extra-leaf discussion and Lemma mar:double | Optimisation lemma; "strict improvement" is inside a minimisation. | Analytic, no geometric strictness. | I |
| M53 | marked.tex:1686-1745 | 123-128; J formula; bands .0035; enlargement 6N^2/(6N^2 - 1); 7507 covers of 32 and 61 intervals | Closed. | Immediate. | I |
| M54 | marked.tex:1747-1802 | Two pivots; (mar:bands) b_L > .53, b_S > .53, F > .311; regions 123 and 27 | Strict ">" are complements of closed regions in the cover (1772-1777 include .53 on both sides). | Immediate: closed cover with overlaps. | I |
| M55 | marked.tex:1804-1876 | Loss integral, (mar:debit), L_C(u); "Both must be beaten strictly" (1833); cot T = -7/25 | Strict margin on each arm. | Target form. | C |
| M56 | marked.tex:1868-1917 | Positive-side cost; 37 bands for 132 (2923, 7498, 7504, 7704) and 134 (7481, 7653, 7716); y.w <= .08 on intervals of .001 | Closed. | Immediate. | I |
| M57 | marked.tex:1919-2038 | Terminal parent with two children; Lemma mar:twoend; rational rectangle fixed point | Optimum unique, 0 < beta_1 < beta_2 < pi/2 is a property of the optimum, not of the body. Exact rational verification. | Closed. | C |
| M58 | marked.tex:2040-2054 | 129 (marked fifth position, diameter ball, boxes 450, 128, 161) | Closed ball. | Immediate. | I |
| M59 | marked.tex:2055-2092 | 136 (7719,5,0); H in (.34, 27/64]; 35-02 to 35-06 (756 and 424 rows); inf after summing | H > .34 from M45. Complementary region "F >= 0 / the rest". | Box [.34, 27/64] is a closed superset. Confirm the complement is F <= 0 (closed). | I |
| M60 | marked.tex:2093-2165 | 133 (7461): disk, D_0 = .022, correction weights | Closed ball, closed bounds. | Immediate. | I |
| M61 | marked.tex:2166-2173 | 137 (7076): 283 = 25 + 66 + 83 + 109 intervals | Closed. | Immediate. | I |
| M62 | marked.tex:2175-2342 | 130, 131, 135, 138, 139: table for 4765, 12485, 3813; 20-00, 82-00 (||q_1|| < 431/500), 34-00, 138A.0; rho = .8; s_7 > .90; sum of three largest reverse projections >= 1; t = (1.85, 3.48, 3.62, 2.16) and 1875726887/1919482704 < 1; 122 350 quadratics, 17 973 boxes; 19 bands, 14 789 leaves; "take the weaker result unless the actual mark has been fixed" (2340) | Strict numeric conclusions; two candidate marks both excluded at s_7 > .90 by D G_4(-.90) < 1/3. | Immediate. Covers both marks, so tied minima at the end of the path are handled. | I |
| M63 | marked.tex:2343-2398 | 5888, marks 6, 7, 10 (receipts 140, 142, 144); 18 bands / 5495 leaves, 20 bands / 5450 leaves; 805 rows; cofactor test | Positive principal minors are a certificate property. Outward endpoints at spacing .001. | Closed. Note: receipt 140 is also attributed to 7077 at 2504 (see section 5). | I |
| M64 | marked.tex:2400-2472 | 141 on 10643: B = 0 would force A = 1; (mar:old) B + 3(A-1)/8 <= .64; 62 rectangles; H' > .34; "irrespective of ties" | A = 1 with B = 0 means the old root equals e', impossible for distinct poles (e'.r >= |r|^2 > 0). | Immediate. Ties explicitly allowed. Excludes five new placements. | I |
| M65 | marked.tex:2474-2515 | 140 on 7077 (8 + 4, k = 5); pivot intervals [-.34,.75], [-.50,.75], [-.50,.975]; L = 12x + ty, t = 2, 3, 4 | Closed. | Immediate. | I |
| M66 | marked.tex:2516-2550 | 143 on 6597 (9 + 3); 13 outer regions; 9627 nodes, margins 5 and 6 | Positive integer margin. | Target form. | I |
| M67 | marked.tex:2551-2636 | 145 on 7077 (k = 6): regions with .13 < s < .60, R > .645; .22 < s <= .75, R > .58; .13 < s <= .75, R > .53; intervals [0,.22], [.22,.40], [.40, infinity); 75 bands in two orders | Mixed strict and non-strict residual region bounds. | Residual regions are complements of closed exclusions, so closing them is harmless if the test boxes are closed (cells in integers). | I |
| M68 | marked.tex:2638-2680 | 146 (7509 long fifth): s ranges, partitions of 139, 249, 1729, 5575 nodes (3-, 3+, 2-, 2+); 147 via M10 | Closed bands, knots 0, 8/20, ..., 1. | Closed. | I |
| M69 | marked.tex:2682-2745 | Final arithmetic: covers include the cutting plane; empty boxes need proof; strictly positive lower margin; directed floors; tables 1998 + 1 800 006; 17 472 profile inputs; F_3, F_4 certificates; 297 jobs; 148 + 730 + 19 = 897, 907 - 897 = 10 | Target form on every point. | Already closed. | C |

## 2. What each step excludes (keys i,m,j: tree, mark, path index)

Source of exact key lists: `tmp/z48scope.json` and `tmp/z48plan.json` (not read). Counts below are from the text.

| Receipts / job | Trees and marks named in the text | Keys removed | Closed-version note |
|---|---|---|---|
| Short five-step test (job `short5`, marked.tex:253-405) | 35 placements in `z48orbit.json`, including (7461,4) and (7509,5); 28 first-layer plus 7 second-layer; receipt 147 | 35 ordinary placements (also feeds receipt 147) | M10, M13 |
| 6530 (jobs 14-01, 15-03; marked.tex:547-720) | (6530,10) and every ordinary eight-step path with a three-edge exterior path and one leaf of q_2 | Ordinary; used in 101, 103-105 and in the 888 prohibitions (6 uses) | M18 to M21 |
| Receipts 1-53 (marked.tex:963-1019) | Depth six: 103 keys (67 + 6 + 10 + 2 + 18); depth seven: 32 (8 + 7 + 8 + 9, crown groups), fifth-position set of 183 keys, (11306,10,89) separately; depth nine: 13, with (12340,12,77), (12341,11,97) | 148 (907 -> 759) | M35, M36 |
| Receipts 54-61 (batch 00) | 9, 6, 1, 2, 5, 1, 1, 1 keys; stem projections | part of 730 | M38 |
| 62-71 (batch 01) | 11267, 11284, 11163, 11290, 11306; seventh/ninth/four-edge tails | part of 730 | M38 |
| 72-77 (batch 02) | 12312, 12416, 12417; 12313 (73); 2, 1, 45, 21, 23, 15 keys | part of 730 | M38 |
| 78-80, 81 (batches 03-04) | Two-edge side branches; 22, 10, 5, 15 keys; 77/81 late crossings | part of 730 | M40, M41, M42 |
| 82-86 (batches 05-07) | 12119 (four marks, positions 7-10), 11533, changes of axis | part of 730 | M43 |
| 87-94 (batches 08-11) | Depth ten (87), height six (88), 89-94 common ancestor and outlet | part of 730 | M41, M44, M46 |
| 95-102 (batches 12-14) | Exterior arm, earlier pole; 99-102 common angle, eight-step path, acute case | part of 730 | M47 |
| 103-111 (batches 15-17) | Prior descendants (103), tall path (104), 6530 (105), extra pole (106-108), forks (109-111; 12314) | part of 730 | M49, M50 |
| 112-121 (batches 18-23) | 12342 (112, 113), 4765 (114, 115, 121), 116-117 stem arms, 118 (4001), 119 (9851, 9938), 120 (4640) | part of 730 | M50, M51 |
| 122-128 (batches 22-29) | 10642 and 11766 (122), seven+four with leaf (123, 124), 125-126 (10463), 127, 128 (7507) | part of 730 | M51, M53 |
| 129-137 (batches 30-36) | 129-130 sibling and penultimate; 131-132 (2923, 7498, 7504, 7704); 133 (7461); 134 (7481, 7653, 7716); 135 (7718,12,186); 136 (7508,11,86), (7507,12,86), (7719,5,0); 137 (7076) | total 54-137: 730 (759 -> 29) | M54 to M61 |
| 138-139 | 4765 (marks 8, 9, 10), 12485 (7, 8, 9, 10), 3813 (6-9) | part of 19 | M62 |
| 140, 142, 144 | 5888 marks 6, 7, 10 (and 7077, k = 5, per marked.tex:2504) | part of 19 | M63, M65 |
| 141 | 10643: five new placements | part of 19 | M64 |
| 143 | 6597, six-step mark (9 + 3) | part of 19 | M66 |
| 145 | 7077, k = 6 | part of 19 | M67 |
| 146 | 7509 long fifth | part of 19 | M68 |
| 147 | 7509, short fifth, via `short5` | part of 19 | M10 |
| Total 138-147 | | 19 (29 -> 10) | |
| Survivors | 5888 (10,193),(11,279); 6597 (10,192),(11,267),(12,298); 7077 (11,239),(12,274); 7509 (11,208),(12,273); 7719 (6,40) | 10 | passed to the arms stage |

## 3. Ties and boundary cases (as asked)

**Several poles attain H = h_Q(-e).** The stage works with one chosen mark f and never uses that f is the unique maximiser.
- Shift bound (marked.tex:153-161, synmarked.tex:15-20): eta >= 0 holds at every pole, any real eta only at f itself. A tied pole is therefore bounded with eta >= 0 only.
- Gram data: a_i >= a_m = -H for all i (805), closed.
- Depth: the depth-three bound H <= G_4(-1) = 1/4 < 1/3 rules out every maximiser at depth at most 3, so tied maximisers cannot hide at small depth.
- Two-arm and changed-axis tests state that the extremum must be found afresh (161, 1239-1240), that arm one need not attain the minimum (1594-1595), that both candidate marks are excluded together (2338-2341), and that the result holds "irrespective of ties" (2472). The ordering of arms by M_i uses M_1 >= M_2 (1587).
- Keys are (tree, mark orbit, path index). A realisation with tied marks or tied parents has at least one key, so excluding all keys suffices. The only change needed is the selection statement (A1, C1).

**Ties between parents.** "No uniqueness is needed" (83); row maxima over several positions are handled (889-903); ranking "allows equality at ties" (908). A changed parent edge is never assumed maximal (733-735, 764-777).

**Pole exactly on a ball boundary (equality p.q = |q|^2).** Every ball used is the closed diameter ball ||2q - p|| <= ||p|| (323-328, 1194, 1568, 1897-1903, 2043-2076, 2102-2142), and the text says "All inequalities permit equality" (335). A pole on the boundary needs no new case. Strict inequality is used only to forbid cycles (M22, handled by distinctness) and to decide which parents lie in S (M30).

**Degenerate directions (parallel or orthogonal rows).** Handled by closed limits already: b_j = 0 with Z_j = +infinity (275-276), L_j = +-1 (301-302), zero transverse component (581), arbitrary completion of a zero transverse direction (1467, 1591, 2090), stationary steps (131, 2498), p_1 = q_1 (336), coinciding classes (311). No use of "simple polytope" or independent triples was found in the five files; planes are spanned by e and an orthonormal completion (194, 1810).

## 4. Where strictness or genericity actually enters (summary)

1. Definition of a comparison (M01) and of the maximising parent (M02). Fix: weak inequality; parent is a maximiser other than the pole.
2. Forbidden comparisons and cycles (M22 to M25, C5, C6): immediate, with the distinct-poles remark.
3. The set S of possible parents in the first-weights row (M30): closed form immediate, but its content comes from the non-strict census.
4. Perturbation and the unique maximum tree and mark (A1, C1): the only items marked N.
5. Everything else is already stated with closed boxes, overlapping case splits, outward or integer arithmetic and a strict margin at the leaf (C10, M21, M33, M55, M69).

## 5. Observations and limits

- Inconsistent receipt attribution: marked.tex:2344 gives receipt 140 to 5888 (position 6) while 2504 says "For 140 on 7077" (marked.md:78 also ties 140, 142, 144 to the 5888 computations). Resolve against `z48scope.json` before relying on Section 2 for 140.
- External results this ledger leans on, none read: `lem:generic` (principles 1.3), `cor:maximum4` (2.2), `prop:second` (2.3), `cor:onechange` (2.4), `eq:shared37` (3.17), `eq:score` (5.3), `sec:four`, `sec:volume` (moment inequality, centroid inclusion, weights .37 and the height table), `fr:result` and `ord:result` (front and ordinary stages), and the whole ordinary census up to step 77.
- No floating-point decision with unstated rounding is asserted in the text of the marked stage; the unstated cases are the arithmetic of bisection, envelopes and maxima (M19, M20, M53) and the `site` jobs (D1). The logs of D7 are stored data of unknown origin.
- Row counts (101 rows in section 1): C 29, I 45, X 10, A 15, N 2.
  - X: A3, A4, C7, C8, M05, M07, M23, M24, M27, M31.
  - A: C9, C11, C15, D1, D3, D5, D6, D7, M11, M12, M16, M19, M20, M36, M41.
  - N: A1, C1 (the same selection-lemma restatement, in two files).
- No row needs new geometry or a new numerical computation on its own account. The N rows are a restatement; X rows are dependencies on other stages; A rows are code audits.
