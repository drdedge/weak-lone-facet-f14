# T5: ties in the live-arm code

Scope: the 424 code members (.py, .c, .h) that the three live closers read, according to the
archive's read-trace (`../lfread/archive_index_arms.tsv`, 2,184 files; T7719 6+6 139 code files,
T7509 5+7 135, T7077 4+8 150, each counted under the first arm that reads it). Read as data from
`proof-data.zip`.

Our convention: boundary contact is unstable, so links ≥ 1, and a tie (link exactly 1, residual
exactly 0, z = 0) must be **excluded**, not merely skipped. In code terms an exclusion is safe at a
tie when it accepts only on a strict sign of a computed upper bound (score < 0, gain − 8·cost > 0)
over closed cells, so that a tie body, which lies in the closed cell, is covered by the same
record. A weak acceptance (score ≤ 0) would accept a tie as excluded without margin. Hypothesis-side
tests (a bound is valid, a domain holds) should be weak, the closed form.

## Method

1. `t5scan.py` (ours) lists every comparison operator in the 424 members: Python by `ast`
   (parsing, no execution), C by a regex after stripping comments and strings. Output
   `logs/t5_inventory.tsv`, 17,923 rows (location and operator class only, no source text);
   `logs/t5scan.log`. By arm: 6+6 5,216, 5+7 5,875, 4+8 6,832; strict 8,086, weak 5,138,
   equality 4,562, inequality 137.
2. Sign tests against the literal 0 in assert / if / return / filter / conditional context: 4,151.
3. Hand review, locally (source lines not committed), of (a) all 474 weak sign asserts and
   (b) the 439 sign tests whose expression names a score-like quantity (score, peak, worst, best,
   sc, margin, total, bound, slack, w[0], w[1], x[1], …). Everything else in step 2 is a rounding
   direction (`t<0 ? lower : upper`), an index or count bound, or an array-range sanity assert.

## Comparisons that decide an exclusion

All are strict on the computed bound. A tie leaves the record unaccepted (subdivision or
failure), never accepted.

| Arm | Site [sha16] | Test | Kind | At a tie |
|---|---|---|---|---|
| 6+6 | a24main.py:112 [6833cb782da117c8] | `assert g+sc<0` per record | strict | fails (excluded only with margin) |
| 6+6 | a26main.py:107 [1b0b5d1dde5e4501] | `assert g+sc<0` | strict | fails |
| 6+6 | e24quad.py:263 [350e146c34ffcf42] (e26, e27 alike) | `max(r[6])<0` (second integration) | strict | fails |
| 6+6 | a21main.py:192-193 [dc12835eaca40a2e]; a16weights.py:104 [6bf019a74cf8920e] | `r[8]>=0 → failed`; `score<0` | strict | fails |
| 6+6 | a27close.py:53, 59, 65 [c6ee1f5fc69e9c85] | logged ratio `r>sc` (√z ≥ .24 box runs) | strict | fails |
| 6+6, 5+7, 4+8 | c22low.c:129-133, :155 [b2db3a279889053c]; same in c17*, c26four, e23bound, e25third, e28*square, h42D/F, z41N.c:166-170, z41Q | `score=gain-8*cost; if(score>0) return 1` (box closed) | strict | not closed; split or fail |
| 6+6, 5+7, 4+8 | c22low.c:143-144 (`reject`) and the same preliminary rejections in the sibling kernels | `57*h<20*(L+a)`, `l*L>b*W+…` | strict | not rejected |
| 5+7 | a40close.py:39, 43, 69 [f24defe351a208f9] | `w[0]<0`, `peak<0` | strict | fails |
| 5+7 | a41join.py:32, 52, 70 [f0567da66284524c] | `peak<0`, `max(r[0],s[0])<0` | strict | fails |
| 5+7 | a41core.py:68 [9c51e6adfd1c7acb] | `w[1]>=0 → fails` | strict | fails |
| 5+7 | a35check.py:176, 213 [9ad6c81e60c346f6]; a28main.py:113 [9cb31db92b4cc71c]; a29bands.py:106 [c6ffa00f2a78db54]; a30both.py:112 [640791a07952d082]; i40edge.py:49 [8a3c2902a545a1fc]; f37audit.py:135 [5066cd4d8dafdaf1] | `peak>=limit → refine`; `peak<0`, `max(..)<0` | strict | refined, then fails |
| 5+7 | z41K5.py:189, 221 [2b207c754dd7a5c7] | `lower>cost`, `z>limit` | strict | not closed |
| 4+8 | a44group.py:88, 92 [156c202fdca67d38]; a46group.py:95, 99; a47group.py:101, 105; a48high.py:41, 45; a49group.py:96, 100; a49joint.py:97, 101; a51pair.py:125, 129 | `w[1]>=0 → failed`; `all(x[1]<0)` | strict | fails |
| 4+8 | z43close.py:52, z44close.py:51, z45close.py:68 [86b6098f62fd13cf]; z43pack.c:107 [f1f9bfb9c0d5c317]; z43hard.py:16 | `w[0]<0`, `worst[0]<0`, `peak[0]<0`; `peak>=0 → stop` | strict | fails |
| 4+8 | a52audit.py:89 [904703ce38b65b43]; h44all.py:36 [a3fd66547558d3ea]; h44pair.py:32; a43guard.py:45 | `best[0]<0`; `min(margins)>0` | strict | fails |

No deciding comparison is weak. None skips a tie in place of excluding it.

## Weak tests found, and why each is safe

Each is hypothesis-side: it checks that a bound holds in closed form (equality allowed, which is
the right direction under weak links), the sign before squaring an inequality, or a domain
assumption. None accepts a record.

| Site [sha16] | Test | Role |
|---|---|---|
| a37angular.py:141, 144 [15840aa7929fe9cc] | `need(0)<=0 and need(-1)<=0`; `if max(H)<=0: continue` | required angular gain ≤ 0 at the end rows; pairs that need no gain skip the extra test (closed bound) |
| h39replay.py:125-126 [ec63c3ee998d4ba4] | `tau*N-(2-f)>=0`, then the squared inequality | sign condition for squaring A ≥ √B |
| s41replay.py:176 [443597812a0679f1] | `gap>=0` | interpolated stored bound ≥ recomputed cost (validity of an upper bound) |
| h44guard.py:37 [a140ed7183e3a584] | `v>=0 if upper else v<=0` | direction of an outward-rounded root |
| c24replay.py:22 [a630f850fadc9b95] (c25 alike) | `y*(m*m-…)>=0` | endpoint enclosure of a square root |
| z41P.c:248 [7124cb4cd1f9aa24], z41Q.c:258 [08259de86a12452d] | `a.c.h<=0`, `p.b<=0` | domain assumption of the branch (closed) |
| e27second.py:66-80 [6390cebcdf5a6a0f]; a41cone.py:21, 103 [2234b6c002d489af]; h44plan / h44shortplan / a41sharp | `<=0 → return False / return 100,0,0 / return` | a precondition failing at equality returns a failing value (conservative) |
| h43angular.py:297 | `min(vals)==0<max(vals)` | statistics counter of exactly-zero gaps (those rows take the direct-copy path, h43angular.py:262-263) |
| many (e.g. a44group.c:35, 50-56; a42test.c:27, 33; z43core.c:18, 41, 52) | `0<=x`, `x>=0` in range asserts | array and integer-range sanity |

## Tests that assume strict monostability

None found in code. The program inputs are weak by construction:
- tie rows are kept on both sides (a24main.py:41-42, max(R, h) at y = .52);
- exterior and zero-predecessor rows use direct bounds (h43angular.py:262-263, f38inverse.py:244);
- z44angle closes its tails by the multiplier sign `lam*sgn>=0` (z44angle.py:32);
- every wall time lies strictly above its cutoff (Lemma W; the cutoffs ≤ 2.32 are asserted at
  a49group.py:11 and a23weights.py:34).

The only place the argument needs strictness is in the text: the zero-row genericity (arms.tex,
lem:generic). nonstrict13's Lemma Z / W replace it, and items 42, 48 and 53 cover that. This read
covers the code; it does not re-derive any lemma.

Limit of this pass: the hand review covered the 474 + 439 candidates above (the two sets overlap).
The remaining sign tests of step 2 (at least 3,238) were classified by pattern (rounding
direction, index, range) and not read one by one.
`logs/t5_inventory.tsv` lists every site, for a later full pass.
