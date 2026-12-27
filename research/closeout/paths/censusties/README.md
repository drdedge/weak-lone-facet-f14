# censusties: tie audit of the census routes (ledger items M3, M4, M5)

**Question.** Under the convention that a foot on a facet boundary is unstable, every comparison is weak:
a non-root row v has a parent b with a_v.a_b >= |a_v|^2, and the tie a_v.a_b = |a_v|^2 is allowed. The tree ledger
(`../treeledger`) left 11,485 trees UNKNOWN because nobody had checked that the *derivations* behind each
census route survive a tie. This folder does that check for M3 (stage #164, 11,366 trees), M4 (#171/#177/#185, 94 trees) and
M5 (the 20 #192 notes other than T5888/T6597).

Written 18 December 2026.

> **About this note.** A working review, kept as the record of a check. Commit names refer to the development history,
> not to this repository, and the readers under `research/f13_final` are not part of this release. Where the note calls
> something open or taken as stated, the current status is the one in `../publish_ready/CLAIMS_LEDGER.md`.
> This is the first stage of the tie audit. `../replay67` then replayed the 67 trees marked YES-A, `../ties5888` treats T5888 and
> T6597, and `../tiemerge/tie_status_merged.tsv` has the merged result: 12,483 trees YES and the three arms 4+8, 5+7, 6+6,
> which the rows S48, S57 and S66 of the ledger exclude.
Labels: **P** re-derived here; **E** replayed exactly here; **A** taken as stated (text read, not re-derived or not replayed).

## Bottom line

* **No NO and no STRICT-ONLY step.** Nowhere in the shared inputs, the nine #164 families, #171, #177, #185 or the 20 #192 notes
  did I find general position, a perturbation of the body, a strict blocker, or a strict inequality used in the excluding
  direction. Every exclusion ends in a *strict violation of a closed inequality*. The closed inequalities are the half-moment bound
  I_- <= 8 I_+, the three-score sum >= 1, and the 1/3 support of -v/3. Every bound feeding them is closed in the edge data. The
  program states this principle itself: `twelve-cleanroom/PROOF.md:179-181` says "All are weak bounds. A boundary foot supplies a
  weak blocker. Equal scores, a saturated cap or a ratio exactly eight do not refute a body. Only a strict violation after outward
  bounds excludes a case." The same principle is in `outer13/README.md:214-216` ("Weak edge ties and boundaries of neighboring
  boxes are covered").
* **Margins at ties are strictly positive (E).** A fully tied configuration is a point of the closed parameter boxes. The readers
  certify a strictly positive integer surplus, or a ratio > 1, on every closed box. I re-ran the readers read-only with an in-memory
  instrumented copy that records the smallest certified margin (table below). No minimum is 0. The tightest are stem10/check
  (integer surplus 1 on a negative sum of 22,777 units, relative 4.4e-5) and height5-new/fork (ratio 1.0000016). Both are strict,
  outward-rounded certificates over closed boxes, so they survive ties.
* **Counts.** Of the 11,485 UNKNOWN trees:
  * **11,413 move to YES**: all 11,366 of M3 (P for shared inputs, P/A for route extras, E for margins) and the 47 of #171 (E:
    `verify_twelve.py` replayed, minimum integer surplus 23,200,851,610).
  * **67 move to YES-A**: #177 (29), #185 (18) and the 20 #192 notes. The derivation text is audited and weak, and the printed
    surpluses are positive. Their exact certificates were not replayed here (C++/Rust or long runs); see the gaps.
  * **5 stay UNKNOWN**: T5888 and T6597 (`paths/ties5888`, not duplicated) and the three OPEN arms.
  * **None moves to NO.**

* **M4 bookkeeping is correct under weak blockers, ties included (P).** If an alternative blocker b of v satisfies the weak
  comparison, tie included, the switched tree is a legal weak tree of the same body. Its exclusion therefore forces
  a_v.a_b < |a_v|^2 strictly. A tie at the alternative parent falls in the "weak comparison holds" branch, so it is refuted, not
  missed. No whole-tree exclusion uses the 530 (or 5,044 / 3,264) strict rows as a hypothesis; they are necessary restrictions only.

`tie_status.tsv` (12,486 rows; built by `build_tie_status.py` from `../treeledger/ledger.tsv`): YES 12,414 (1,001 old + 11,413),
YES-A 67, UNKNOWN 5.


## 1. Shared inputs (M3, used by all nine #164 families, and by #171-#192 in their own copies)

Paths are under `research/monostable-9-through-13/f11-discovery/` unless stated.

| # | Input | Where | Class | Evidence and proof sketch |
|---|---|---|---|---|
| S1 | Hypotheses of every theorem | `outer13/README.md:5-21` ("Ties are included"), `relay/SHORTCUTS.md:1-8` ("weak blocker"), `span13/README.md:5,16-17`, `focus/pair.md:5-9`, `walk13/README.md:16`, `walk8x/README.md:4`, `switch7/README.md:16`, `deep13/README.md:8`, `stem9x/README.md:5-6`, `stem10/README.md:6`, `twig13/README.md:3`, `axis13/README.md:5-7`, `axis13/arc.md:7` | WEAK-OK | Every theorem is stated for \|v\|^2 <= v.u. None assumes strict blocking, shortest parent or general position. **P**, by reading each statement. |
| S2 | Reduction: monostable body to rooted weak tree | `relay/SHORTCUTS.md:20-28`, `consolidation/preparation/REFERENCE.md:25-29` | WEAK-OK | The foot a_v/\|a_v\|^2 is in the relative interior iff a_w.a_v < \|a_v\|^2 for all w != v, so "unstable" means some weak blocker exists. A blocker is strictly longer: \|v\|^2 <= v.b <= \|v\|\|b\|, and equality throughout forces b = v, which distinct rows exclude. Following any choice of blockers strictly increases norm, so it terminates at the unique interior foot: every selection is a tree. **P**. |
| S3 | -v/3 in conv(rows) (centroid contraction) | `outer13/README.md:36-45` | WEAK-OK | The slack 1-v.X >= 0 has mean 1. Contraction toward a maximizer of value M gives mean >= M/4, so M <= 4, i.e. v.X >= -3 on K, i.e. -v/3 is in the polar, which is conv(rows). Body-only, no edge data. Equality (simplex) is only used as ">= 1/3", in the closed direction. **P**. |
| S4 | Chain caps C_k(D) = cos^k(D/k) | `outer13/README.md:50-60`, `axis13/README.md:27-32`, `audit-path/README.md:47-55` | WEAK-OK | A weak edge gives v.u >= \|v\|^2 > 0, so the edge angle is in [0, pi/2) and \|v\| <= \|u\| cos(angle). Multiply, pad with zero angles, and use concavity of log cos (spherical triangle inequality for the turn). The bound is a closed maximum **attained by a fully tied chain** (equal coplanar turns, each edge saturated). That is harmless because every use compares it with a threshold it misses strictly (S9) or feeds it into a closed-box certificate (S10). **P**. |
| S5 | Norm cap of a depth-two row (1+cos g)/2; "lengths do not increase" | `outer13/README.md:59-60` | WEAK-OK | The C_2 norm bound. Equality at a tie on both edges. **P**. |
| S6 | Strictly longer parent (Cauchy-Schwarz) | `relay/SHORTCUTS.md:24,103-105`, `twelve-cleanroom/PROOF.md:23`, `f13_final/FOUR.md:69-70` | WEAK-OK | As in S2. It holds **with** ties because equality in Cauchy-Schwarz plus a tie forces identical rows. Copies (S11) are the only equal-norm edges, and no proof that receives copies uses strict norm decrease. **P**. |
| S7 | Diameter ("blocker") ball: a child lies in the closed ball with diameter [0, parent] | `span13/README.md:137`, `walk13/README.md:44-46`, `switch7/README.md:56-62`, `focus/pair.md:43-46` (parent (e+v)/2, \|v\|<=1), `axis13/twin.md:21-22` ("closed diameter ball ... by the weak blocker inequality"), `outer13/branch.md:26,52` | WEAK-OK | \|v\|^2 <= v.u iff \|v-u/2\| <= \|u\|/2. A tie puts v on the sphere, and the ball is closed. The "old-root ball" (old root and its leaves scoring <= 0 on -O) is this ball. **P**. (`ball/README.md`, the coupled Ball inequality, is **not** used by any #164 route; grep finds it cited only in `focus/README.md` as background.) |
| S8 | Half-moment (section ratio 8) | `section/README.md:31-90` | WEAK-OK | A body-only inequality with no edge data. It is a closed inequality whose equality case is a simplex times a box (l.84-88). Routes always need a **strict** excess I_- > 8 I_+ (S10), so equality in S8 is never used to exclude. **P** (read; the proof is a gauge/Brunn-Minkowski argument independent of ties). |
| S9 | Axis thresholds (other rows < 1/3 on -r) | `outer13/README.md:151-157`, `triangle.py:69-77` | WEAK-OK | All are strict *numerical* facts with margin, checked as integer asserts: C_4(pi) = 1/4 < 1/3; 3 C_4(pi-.28) < 1 (C_4 = .3248); 3(1+cos 2) < 2; sqrt2 C_7(3pi/4) < 1 (.945); 9 C_7(pi-.93)^2 < 5; tan(.93) < 1.5. A tie can attain a cap but not the threshold, so the contradiction ">= 1/3 needed, < 1/3 available" has positive slack at ties. **P+E** (asserts replayed). |
| S10 | Positive triangle, negative fan, two-radius Brunn-Minkowski | `outer13/README.md:62-133` | WEAK-OK | The positive half lies in the closed triangle H >= 0, z <= 1 (root row), cz+sx <= y (anchor row), with y = 1/n in [1, 3C_k(pi-g)] from S3/S4 (closed). The fan vertices r_d w_d satisfy every row's inequality <= 1, via closed caps, rounded down. BM in dimension 4 interpolates the fourth roots, and the endpoint comparisons are **strict** at both y_0, y_1, so the strict excess holds on the whole closed interval. Closed angle boxes [a,b] cover all g, including the boundaries attained by tied chains. **P**; margins **E** (table §3). |
| S11 | Copies (equality edges) | `relay/SHORTCUTS.md:40-56`, `focus/pair.md:155-161`, `axis13/crown.md:54` | WEAK-OK | Copying a row as its own child adds the edge \|v\|^2 = v.v, the extreme tie (parallel endpoints, no turn, no norm loss). The receiving proofs explicitly admit it: span13 pivot "including when g = 0" (`span13/README.md:45`); walk13 "parallel early anchor with g = 0" (`walk13/README.md:111-113`); switch7 "A parallel pivot ... causes no exception" (`switch7/README.md:108-110`); deep13/ADVANCE "The parallel case is included" (l.24). Coefficients of copies are zero in the squared-slack sums, so the unit caps stay valid. **P**. |
| S12 | Old rows after advancing the root (\|q_perp\| < 2, angle(b,r) < .93, b_z > 0, \|b_perp\| < 1.5 b_z) | `outer13/README.md:158-182` | WEAK-OK | Uses q.r >= 1 from the weak edge r -> q (l.166) and S3. The strict conclusions come from strict numerical margins (S9) or from strict certified tests on closed boxes. They are not assumed. **P**. |
| S13 | Squared-slack weights 0 <= zeta_i <= 1, sum <= 3 (three-score test) | `transfer165/README.md:7,12-19,48-55` | WEAK-OK | Body-only ("does not depend ... on strictness of any blocker", l.7). Used as "top three nonnegative scores sum >= 1". Every route shows "< 1" strictly. **A** for the transport proof; P for its use. |
| S14 | Parent-corner subtraction | `height5-new/FORK.md:85-120`; used by `walk13/README.md:123-152` | WEAK-OK | The edge q -> p gives p_x >= (n - c p_z)/s (closed, l.92). The extra line A z + (n-Ac)x/s <= 1 is derived for every point of the section (l.94-101). The case conditions 0 < A < 1, n > c, A > nc only decide *whether* to subtract. If they fail, nothing is subtracted (safe), and at n = c the removed corner has intercept d = 0. **P**. |

**Equalities attained by tied configurations, checked for zero margin.**

| Where | Closed bound attained at a full tie | What it is compared with | Margin at the tie |
|---|---|---|---|
| `axis13/README.md:44-58` (route axis13/six) | Parent+child pair sum x^2(12x(1-x)-1), sharp "under weak chain inequalities alone. Take four equal coplanar angular steps with saturated ratios" | < 0.746, then 0.746 + 0.254 = 1 | **P/E**: exact maximum 0.7459553 at x = (18+sqrt228)/48. A rational enclosure gives <= 0.7459571 < 0.746, slack 4.3e-5 > 0. Not zero. |
| `f13_final/paths/TRANSFER.md:20` | L_j perspective caps "Equality is possible in the weak-edge relaxation by coplanar equal turns" | strict certified sectional surplus | positive (printed, A) |
| `span13/README.md:130` | Anchor switch "includes equality at the threshold" | both sides use closed angle ranges | not a margin; the union covers equality (P) |
| `deep13/README.md:113` | "The three cases cover ties" | closed case split | P (case split is closed on both sides) |
| `axis13/arc.md:50-52` | Pole g = 0 with d = 1 forces all path rows equal to the root | infeasible: cutoffs c_i < 1 | P |
| `section/README.md:84-88` | Factor 8 attained by simplex x box | readers need strict excess | P |

## 2. Route table (M3: stage #164, 11,366 trees)

Trees by `ours_route` in `../treeledger/ledger.tsv`. The extras are the steps beyond §1, read for strictness.
The margins come from §3.

| Route (ledger tag) | Trees | Extras beyond shared inputs | Class | Notes |
|---|---:|---|---|---|
| two-copies/span13/pivot | 2,666 | Two root copies (S11) + span13 pivot | WEAK-OK | `SHORTCUTS.md:30-38`. g < .26 branch: project both -e/3, -q/3 (`span13:32-45`) "including when g = 0". P. |
| span13/count (+2 copy) | 2,663 | Two groups, F_k tangents, unique-terminal fan, anchor switch, blocker ball | WEAK-OK | `span13/README.md:47-141`. The tangent lines are global upper bounds "including the left endpoint by continuity" (l.69-70). The unique test needs a strict excess "for every binding choice" (l.111-113). P/A. |
| focus/pair | 3,460 | Two depth-two anchors; parent (e+v)/2; cap minimizer; root move once (eight.py) | WEAK-OK | The edge gives 2n - cos(theta) <= v.u (`pair.md:43-46`). The left end -1 < 2n - cos(theta) is automatic since n > 0. "The flat disk has boundary minimizers in case of ties" and the spherical cap is used (l.76-78). Strict negative excess (l.140-143). The T7029 corner theorem is S14. T10156 uses height5-new (`README.md:10` "All ties are included"). P. |
| walk13/count (+51 copy) | 2,163 | Old root ball, n > max(10/17, ...), three tests, parent corner, wedge split on O.e | WEAK-OK | `walk13/README.md:37-152`. The wedge intervals of O.e are closed (l.138-147). "Including when their boundaries touch" (l.152). P. |
| walk8x/count | 50 | Four anchors, original root frame | WEAK-OK | All four axis bounds are strictly below 1/3 (`walk8x/README.md:58`). A. |
| switch7/count (+1 copy), switch7/siblings | 57 + 12 | Two axis changes, B(t), L(t) old-row bounds; sibling allowance | WEAK-OK | "No strict edge or ordering assumption is used" (`switch7/README.md:16`). Uses the diameter ball for old rows (l.56-62) and parallel pivots (l.108-110). P/A. |
| deep13/general (+8 copy), deep13/advance | 142 + 49 | Tilt reversal using the old ancestor; ADVANCE claim sin g/n < 1.15 | WEAK-OK | `deep13/README.md:113` "The three cases cover ties"; `ADVANCE.md:12-25` "the edge gives 0 < n <= cos g", "The parallel case is included". A for the tilt-reversal integrals. |
| stem9x/late | 48 | stem10 crossing (first z_i <= c_i), tridiagonal ancestor balls, chain tangent F_k(t) <= (k-1+t)/k | WEAK-OK | The crossing split is closed/open ("The tests allow equality on both sides of every cut", `audit-path/README.md:47`). Ball: "Blocking gives D_1 <= 0" (`stem10/README.md:105`); equality in the radius needs both subpaths tight (l.109). Tangent: "This includes both endpoints" (l.137). A for the ball algebra. |
| twig13/check, twig13/arc | 30 + 7 | Leaves before the crossing; shared terminal (axis13/arc) | WEAK-OK | Rows before the crossing have z_j > c_j by the first-crossing definition (`twig13/README.md:20-21`). Not a tie assumption. arc.md:179 "All these estimates hold under weak edge comparisons and include ties". A. |
| axis13: crown 9, six 6, early 2, double 1, twin 1 | 19 | Necessary turn (0.746 claim), stopping lemmas, two-sibling sum, twin pricing | WEAK-OK | six: the only sharp-at-tie bound, slack 4.3e-5 (§1 table). double: "sum to strictly less than one" by C_5(pi) < 7/20 (`double.md:18-22`). early: "including ties and parallel directions" (`early.md:44`). crown: copied roots are equality edges (`crown.md:54`). P (six, double), A (rest). |
| **Total** | **11,366** | | **all WEAK-OK** | No STRICT-ONLY, no UNCLEAR. A marks steps I read but did not re-derive line by line. |

Combinatorial route membership is the ledger's (reproduced there for 11,347 + 19).

## 3. Minimum certified margins (E)

The harness `margin_harness.py` (in this folder) reads each repo reader. It instruments the reader's final moment comparison in
memory, including every reader it loads by `runpy.run_path`, and executes the result. Each reader's own asserts still run. It records the smallest margin over **all passing comparisons**, which is a lower bound for the
accepted boxes. No repo file is written. CPython 3.13, `-IBS`, one thread. All runs below exit 0 with the readers' own count
asserts.

| Reader (route) | Comparison | Passing tests | Minimum certified margin |
|---|---|---:|---|
| outer13/triangle.py (shared five tests) | ratio neg/(8 pos) | 382 | 1.000641 |
| span13/pivot.py (two-copies/span13/pivot) | ratio, via triangle | 81 | 1.004092 |
| span13/check.py (span13/count) | integer surplus, focus/pair machinery | 12,436 | 5.7e14 units |
| focus/pair.py (focus/pair) | integer surplus | 19,415 | 3.5e14 units |
| focus/eight.py `check()` (pair, root move) | ratio, via triangle | 285 | 1.001238 |
| height5-new/stage.py (T6482/T10156) | ratio, via triangle | 35 | 1.000658 |
| height5-new/fork.py (T7029 corner) | ratio | 4,184 | **1.0000016** |
| walk13/walk.py (walk13) | ratio | 5,900 | 1.0000057 (triangle part 1.0107) |
| walk8x/direct.py (walk8x) | ratio | 1,721 | 1.0000080 |
| switch7/switch.py | ratio: triangle / direct | 80 / 1,172 | 1.00055 / 1.000026 |
| switch7/siblings.py (+ outer13/branch.py) | ratio: triangle / direct | 463 / 1,172 | 1.000064 / 1.000026 |
| deep13/general.py | ratio: general / ninth / walk / triangle | 37 / 36 / 2,728 / 373 | 1.0032 / 1.0054 / 1.000031 / 1.0000041 |
| deep13/advance.py | ratio: triangle / direct | 14 / 2,047 | 1.00062 / 1.0000080 |
| stem10/check.py (core of stem9x, twig13) | integer surplus | 1,073 | **1** (on a negative sum of 22,777 units: relative 4.4e-5; the next are 3/59,875 and 2/36,506) |
| stem9x/check.py, late.py, angular.py, rootfork.py | stem10 surplus | 378 / 419 / 557 / 635 | 2 / 2 / 11 / 11 |
| twig13/check.py | stem10 surplus | 1,315 | 1 |
| twig13/arc.py | arc surplus / stem10 surplus | 193 / 1,549 | 5.1e19 / 1 |
| axis13/check.py (axis13/six: necessary turn) | ratio | 148 | 1.00028 |
| axis13/arc.py, crown.py, early.py, leaf.py | arc surplus | 454 / 236 / 545 / 139 | 6.2e17 / 6.2e17 / 6.2e17 / 6.7e19 |
| axis13/twin.py, double.py | twin surplus | 678 / 85 | 6.2e17 |
| twelve-cleanroom/verify_twelve.py (#171) | integer surplus (`total > 0`, l.673) | 202,369 | 23,200,851,610 |

The integer readers round negative moments down and positive moments up by one unit per sector (e.g. `stem10/check.py:152-162`),
so a surplus >= 1 is a strict certificate. All boxes are closed and every split keeps both closed children
(`outer13/README.md:233-238`, `twelve-cleanroom/PROOF.md:795`). The minimum-1 stem10 cases are tight in absolute units but not at
a tie: the tie configurations are interior or boundary points of the same closed boxes, and the certificate covers them.
`axis13/six.py` itself only checks constants plus the arc boxes, which are covered above. `focus/union.py` and
`outer13/census.py` need external FRONTIER/GEOMETRY files and are census readers, not geometry.

## 4. M4: stages #171, #177, #185 (94 trees) and the alternative-parent bookkeeping

| Stage | Trees | Text | Class | Replay |
|---|---:|---|---|---|
| #171 `twelve-cleanroom/PROOF.md` | 47 (55: 20, 64: 13, spine: 14) | Weak hypothesis (1) with "Equality in (1) is allowed" (l.9-26). l.179-181 is the principle quoted above. Splits are closed and both children contain the midpoint (l.795). Localization (l.96-104) proves a closed inequality via a strict violation: standard, tie-neutral. | WEAK-OK, P/A | **E**: `verify_twelve.py` re-run (3.13; 73 s), minimum integer surplus 23,200,851,610 over 202,369 passing tests. Its 13-label "bonus 119" list equals the ledger's 47 #171 trees exactly. |
| #177 `programme/{split38,HIGH47,central,other,twins}` | 29 | "Equality in the blocker inequality is included" (`split38/README.md:12`). "Equalities are included" (`other/README.md:11`). "A strict failure excludes the box. The test exploits the actual terminal multiplicity even on a tie" (`central/README.md:82-84`). "the calculation below includes equality" (l.90). Floor/floor+1 rounding (`split38:88`). | WEAK-OK, A/E | **Partly E** (CPython 3.12, `-IBS`, one thread). `programme/replay.py primary` (the F12 3+8, 4+7, 5+6 arm streams the attachments reuse) passes, and its output is identical to `programme/logs/primary.txt`. The central 5+6 minimum scaled margin is 7,584,894,407 / 64e9. `twins/verify.py` (T5887), `split38/verify_extensions.py` (prints T6961, T6595), and `other/verify.py`, `check_angles.py`, `check_shift.py` (incl. T9418, T9195) all pass and reproduce their committed receipts byte for byte. **Not run:** `audit38/audit.py extensions`, `rotation/check38_scope.py`, `rotation/interface47.py` and the C++ fork/lower checks, so I did not confirm that every one of the 29 attachments is covered by a replayed reader. Kept at YES-A. |
| #185 `minimum13/{transfer,siblings}` | 18 | "Each child satisfies the weak relation ... All estimates include equality" (`transfer/README.md:7-8`). "The inequalities are weak even on the last two edges" (`siblings/README.md:8`). Strict excess required (`transfer:74`; `siblings:155-158`). | WEAK-OK, A | Not replayed (replay.sh is multi-hour). |

**Alternative-parent bookkeeping (P).** References: `relay/SHORTCUTS.md:93-110`, `REFERENCE.md:29-33`, `twelve-cleanroom/PROOF.md:826-852`,
`CENSUS.md:47-50`.

1. *Switch rule.* Take b outside the subtree of v, b not the current parent. If a_v.a_b >= |a_v|^2 (**including equality**), then
   re-attaching v to b keeps every edge weak on the **same** body, and the result is acyclic because b is not a descendant. So the
   switched shape J is a weak tree of a centred body with the same root. If J is excluded by a weak-valid proof R, the hypothesis
   is contradicted, hence a_v.a_b < |a_v|^2. A tie is exactly the boundary case of the hypothesis, so it is refuted, not missed
   (`PROOF.md:838` "This also rules out a tie"). The only requirement is that R be tie-valid, which is what §1-§3 establish for the
   #164/#171 routes.
2. *Alternative comparison itself a tie.* Same as 1: a tie is a weak blocker, the switched tree is legal, so it must be excluded.
   No tie-break or preferred blocker is used (`SHORTCUTS.md:16-18`, `PROOF.md:26`).
3. *Descendants omitted.* If b is a proper descendant of v then |b| < |v| (S6), so a_v.a_b <= |a_v||b| < |a_v|^2 strictly, even at
   ties down the chain. Omitting them loses nothing.
4. *Joint failures.* If two switches are each allowed but jointly forbidden, the conclusion is a disjunction (one of the two
   comparisons is strict). That is valid for the same reason.
5. *Use.* The strict rows are **necessary restrictions only**. `PROOF.md:852` says "Restrictions do not constitute further
   whole-tree exclusions"; `SHORTCUTS.md:112-113` says "not additional exclusions of whole shapes"; `CANDIDATE_177.md:66-68` and
   `FOUR.md:83-88` say "These are necessary conditions". `minimum13/census.py:41-53` only regenerates and compares `strict.csv`;
   no #171/#177/#185 route consumes it. So no exclusion depends on a strict reverse inequality, and there is no circularity. The
   #192 notes state "None of these deductions uses a switch forbidden by one of the five new exclusions" (`f13_final/FIVE.md:88-90`).

**Verdict:** correct under weak blockers, including a tie at the alternative comparison. **WEAK-OK (P).**

## 5. M5: the 20 further #192 notes (not T5888/T6597)

Paths are under `research/f13_final/`. Routes are from `README.md:419-440`. All notes inherit weak edges and do not delete a row.
I did not replay them: they need C++17 (`forks/branch.cpp`) and Rust (`paths/walk.rs`, `audit_fork.rs`, `ancestor.rs`), and
Windows paths in the commands. Status YES-A means the text was audited for tie-sensitive steps, the printed margins are positive,
and the certificates are taken as stated.

| Trees | Note | Tie text | Tie-sensitive steps read | Printed minimum margin | Class |
|---|---|---|---|---|---|
| T7504, T7507, T7716, T7704, T7498 | `FIVE.md` | l.7-9 "weak comparisons ... no extra hypothesis on ... strictness, other possible parents" | Leaf in the diameter ball, 0 < n <= (1+cos theta)/2 (l.36-38); closed ranges (l.42); "All boundaries are covered" (l.26) | 550287027/(64e9); 8643897192/1e12; short 2939265953/(64e9) (l.81-84) | WEAK-OK, A |
| T7075 | `turns/T7075.md` | l.5-10 "no ... uniqueness of weak blockers" | reverse triangle cap (l.84-87) | positive (log) | WEAK-OK, A |
| T7718 | `T7718.md` (FIVE.md:7) | inherits FIVE | 20 closed azimuth slices (l.16) | 1120615173/(64e9) (l.31) | WEAK-OK, A |
| T7076 | `turns/T7076.md` | l.5, 10 weak; "Endpoint conventions are closed" (l.25) | 2n = cos g(I) + cos g(J) | positive (log) | WEAK-OK, A |
| T7461 | `forks/T7461.md` | l.5-7 "standard weak blocker inequalities" | three-slot "sum strictly below one" (l.24, 65) | positive (log) | WEAK-OK, A |
| T7508 | `T7508.md` (FIVE.md:7) | inherits FIVE | ratio <= 1 with equality on 5 lambda = 3 gamma (l.33), a closed cap; closed arcs (l.76) | 1174675739/(64e9); 8643897192/1e12 (l.94-95) | WEAK-OK, A |
| T4765, T11362 | `CROSSING.md` | l.3, "Weak equality is allowed throughout" (l.32) | Q_3 >= .630 / < .630 split, closed/open (l.18-21); closed diameter ball (l.42) | positive (logs) | WEAK-OK, A |
| T9561 | `forks/STEM.md` | l.3 "additional weak child" | strict cap activation slack (l.51) | least scaled surplus 820742 (j=6, s=1); bands j=4: **16** at T = 64e9 (l.78-84, 153-156) | WEAK-OK, A |
| T12485 | `T12485.md` | l.4-5 weak | closed Q, n, X boxes (l.36, 91) | "strictly positive final surplus" (l.106) | WEAK-OK, A |
| T11533 | `forks/PAIR.md` | l.3 "two weak edges" | parent (e+w)/2, \|w\| <= 1 (l.26) | "positive surplus" (l.60, 136-137) | WEAK-OK, A |
| T12119, T12342 | `paths/TRUNKS.md` | l.4 weak; l.17 | closed modes (l.35) | minimum scaled surplus 1,891 (k=4) ... (l.172-180) | WEAK-OK, A |
| T10271, T10463, T10643 | `FOUR.md` + `paths/TRANSFER.md` + `construct/TRANSFER.md` | TRANSFER l.4 "weak-edge hypotheses"; l.20 equality attainable by coplanar equal turns | Z >= 1 from the weak edge (l.13-14); X strictly below 1.080/.790/.575, derived (l.32-36) | via #185 arm margins (A) | WEAK-OK, A |
| **20 trees** | | | | | **all WEAK-OK, A** |

`FOUR.md:6` ("must also satisfy the strict directional bound", NONTHIN.md) concerns the four remaining root forks
(T6597, T7077, T7509, T7719), not these 20.

## 6. Remaining gaps (precise)

1. **Replay of the #177, #185 and #192 certificates (67 trees, YES-A).** Done in `../replay67`: all 67 are YES.
2. **A-labelled internals of M3.** For the stem10 tridiagonal ball (`stem10/README.md:88-112`), the deep13 tilt-reversal
   integrals, axis13 arc/twin interval pricing and the span13 unique-terminal binding argument, I read the statements for
   strictness and found none. I did not re-derive the algebra line by line. Their code margins are E (§3). An independent
   re-derivation would upgrade these from A to P. It is a correctness review, not a tie issue.
3. **Not covered here:** T5888 and T6597 (`../ties5888`), and the arms T7077, T7509, T7719 (ledger rows S48, S57, S66).
4. **For any new gate for the weak claim:** it must use z >= 0. Nothing audited here forms a pole comparison.

## Files

| File | What |
|---|---|
| `README.md` | This audit. |
| `tie_status.tsv` | 12,486 rows: tree_id, new_tie_status (YES / YES-A / UNKNOWN), basis. For the ledger to merge. |
| `build_tie_status.py` | Stdlib; rebuilds `tie_status.tsv` from `../treeledger/ledger.tsv`. `python3 -IBS build_tie_status.py`. |
| `margin_harness.py` | The read-only margin harness behind §3: `python3 -IBS margin_harness.py <reader.py> [args]`, run from /tmp. |
| `margins.tsv` | Per reader: comparison kind, number of passing tests, minimum margin (the §3 numbers). |
