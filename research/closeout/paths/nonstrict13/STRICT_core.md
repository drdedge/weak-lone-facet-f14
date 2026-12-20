# STRICT_core: strictness and genericity in the core theory (Sections 2-6 and principles.tex)

Scope: K. Jiang, "The Lone Facet Theorem", article Sections 2-6 (`setup.tex`, `four.tex`, `moments.tex`,
`bounds.tex`, `volume.tex`), Section 10 (`conclusion.tex`), Section 11 (`upper.tex`), and the verification
notes `reproduction/arguments/principles.tex` (its Sections 1-5 are the expanded versions of article
Sections 2-6, plus Propositions "third" and "root", Lemmas "envelopes" and "turncost", and the sector rules).
All sources were read as text only, under `%USERPROFILE%\ext\lonefacet\src\`. Nothing was run.

Target: no 13-facet homogeneous convex polyhedron with exactly one facet whose foot lies in its relative
interior. A foot on the boundary of its facet counts as unstable. So the hypothesis is: exactly one residual
`m_i < 0`, and all others `m_i >= 0` (not `> 0`). The body is never perturbed.

## Outcome

* Every lemma and theorem of Sections 2-6 holds for **every** centred polytope, or (Lemma 2.3) for every
  chain of vectors with weak comparisons. None uses the tree, strict monostability or general position,
  except through two removable devices: strict comparisons in the definition of the tree (Section 2), and
  `b_j != 0` (no facet parallel to the chord direction) in Sections 5-6.
* With weak comparisons `q.p >= |q|^2` the comparison graph is still a rooted tree, maximum trees and marks
  exist with ties, and any choice of maximiser works (P2-P4).
* Lemma 2.1 (`lem:generic`) cannot be used: it perturbs the body, and its "foot decisions persist" is false
  for marginal feet. It is also not needed in the core. Each of its conclusions is replaced either by a
  closed statement about the unperturbed body (P3, P5) or by perturbing only the frame vector `K`, followed
  by a closed limit (P8). P8 is a full proof of the parallel-row limit for **any** set of zero rows,
  replacing the paper's sketch in `sec:parallel`.
* Lemma 10.2 (adding a facet) is not needed for our scope (P10).
* One conditional open item: the "activity" bonus of Section 6.3, if it is used in a box where some row can
  have `q_j.K = 0`. See row 54.

Status counts (63 rows): **OK 37, REPLACED 17, DROPPED 8, NEEDS NEW ARGUMENT 1** (conditional on use).
After the replacements no step of Sections 2-6 uses strictness of the body.

Status key. OK: holds as written for every centred polytope (or is already closed). REPLACED: a strict,
generic or open step, replaced by the closed argument cited. DROPPED: not needed for our scope. NNA: needs
a new argument. "Obligation O*n*" is a condition that the Sections 7-9 ledgers must check (list at the end).

Numbering follows the article: Lemma 2.1 `lem:generic`, 2.2 `lem:radial`, 2.3 `lem:cos`; Theorem 3.1
`thm:endpoint`, Corollary 3.2, Proposition 3.3 `prop:second`, Corollary 3.4; Theorem 4.1 `thm:weights`;
(4.5) `eq:needles`, (4.6) `eq:limitw`, (4.7) `eq:top3`, (4.8) `eq:signed`, (4.9) `eq:shared37`; Lemmas
5.1-5.4 `lem:ball`, `lem:eight`, `lem:offset`, `lem:chord`; Theorem 6.1 `thm:coupling`, (6.7) `eq:score`;
Lemmas 6.2-6.4 `lem:transport`, `lem:heightcost`, `lem:records`. "pr:" means `principles.tex`.

## Ledger

| # | Location | What is used | Needed? | Status | Closed replacement / what is missing |
|---|---|---|---|---|---|
| 1 | setup.tex:3-4; pr:72-74 | centroid interior, by strict averaging of a nonconstant functional | yes | OK | a fact about every convex body |
| 2 | setup.tex:11-14; pr:92-102 | residual trichotomy; "strict condition" = second smallest residual > 0 | yes | REPLACED | our hypothesis: exactly one `m_i < 0`, second smallest `>= 0` (P1) |
| 3 | setup.tex:14-16; pr:98-103 | uniqueness of the longest pole drawn from strictness | yes | REPLACED | every longest pole has `m < 0`; only one `m < 0`, so `e` is unique (P1) |
| 4 | setup.tex:18; pr:107 | parent with strict comparison `q.p > |q|^2` | yes | REPLACED | weak comparison `q.p >= |q|^2`; exists since `m_q >= 0` (P2) |
| 5 | setup.tex:19-20; pr:118-120 | "lengths increase strictly" so the graph is a rooted tree | yes | REPLACED | still true with ties: `q.p >= |q|^2`, `p != q` forces `|p| > |q|` (P2) |
| 6 | setup.tex:20-21; pr:122-123 | child in the **open** ball of diameter `[0,p]` | used downstream | REPLACED | closed ball minus 0 (P2) |
| 7 | setup.tex:21-23; pr:108-111, 118 | maximum choices exist | yes | REPLACED | if `m_q = 0`, `h_Q(q) = |q|^2` is attained by some `p != q`; choose it (P3) |
| 8 | setup.tex:23-25; pr:112-114 | mark `f` with `-e.f = h_Q(-e)` | yes | OK | no uniqueness in the definition; any maximiser; `f != e` (P3) |
| 9 | setup.tex:26-29; pr:125-135 | change of parent to `r` with `q.r > |q|^2` | used downstream | REPLACED | weak `q.r >= |q|^2`; an exclusion of the new tree yields the closed `q.r <= |q|^2` (P4) |
| 10 | setup.tex:37-44; pr:147-162 | Lemma 2.1 as a whole ("for a strict example") | no | DROPPED | body perturbation; false for marginal feet (P0). Each conclusion replaced in rows 13-18 |
| 11 | setup.tex:46-55; pr:165-177 | perturb all planes; "All foot decisions persist"; centroids converge by continuity | no | DROPPED | body perturbation, forbidden, and false for `m_i = 0` (README Task 1) |
| 12 | setup.tex:56-67; pr:181-202 | near-identity linear map `A` on the polar (`R` on `e^perp`, shear `I + e u^T`) | no | DROPPED | moves the body to `A^{-T}P`; feet are not affine invariant, so ties `m_i = 0` break either way (P0) |
| 13 | setup.tex:38-39, 52-53; pr:153, 175-177 | simple polytope, independent triples of poles, quadruples of augmented rows | not in core | DROPPED | never used in Sections 2-6. Obligation O1 |
| 14 | pr:154 (and arms.tex:137-138) | transverse parts `p_i != 0` (no axial non-root pole) | to define `v_i`, `D` | REPLACED | Lemma A: an axial non-root pole is `-a e`, `a >= 1/3`, depth `>= 4`; depth-2,3 pivots are never axial (P5). Obligation O2 |
| 15 | setup.tex:53-54; pr:154, 178-179 | `p_i` pairwise independent (so `D` defined) | to define `D` | REPLACED | if `v_L = v_S`, take any unit `D` orthogonal to `e, v_L`: a frame choice; `c = 0` identities hold (P5). Obligation O3 |
| 16 | setup.tex:39-40; pr:155-156, 199-202 | distinct `q_i.q_j`; unique maximum tree and mark | no | REPLACED | any maximiser; all core results use maximality only as `q.p = h_Q(q)` and `-e.f = h_Q(-e)` (P3). Obligation O4 |
| 17 | setup.tex:40-43; pr:157-159 | poles nonorthogonal to `D`, `D - s(e + cY)`, `v_L - s e` (i.e. `b_j != 0` in the test frames) | for Section 6 | REPLACED | perturb only `K` and pass to a closed limit, for any set of zero rows (P8). Obligation O5 |
| 18 | setup.tex:41-42; pr:159-160 | cosines with `e` outside a finite set (pivot thresholds) | no | REPLACED | closed case split: a cosine at a threshold belongs to both closed cases (P5). Obligation O6 |
| 19 | setup.tex:70-71; pr:205-209 | perform the perturbation before choosing the tree; root orthogonal to untilted `D` | no | DROPPED | fix any maximum tree and mark of the unperturbed body; the root row at `tau = 0` is a zero row handled by P8 |
| 20 | setup.tex:74-91; pr:213-230 | Lemma 2.2, `H >= 1/3` | yes | OK | every convex body with centroid 0 |
| 21 | setup.tex:99-116; pr:238-255 | Lemma 2.3 | yes | OK | weak comparisons already; any vectors (P2 remark) |
| 22 | setup.tex:118-127; pr:257-266 | (2.5) and "mark has depth >= 4" | yes | OK | strict numerical margins (`1/4 < 1/3`, `0.34657 < 0.3466`) on weak chains |
| 23 | four.tex:29-191; pr:297-459 | Theorem 3.1 | yes | OK | weak `R_j >= 0`; every centred body; strict conclusion whose negation is closed; closed box; corner margin `10^-6` |
| 24 | four.tex:231-238; pr:499-506 | Corollary 3.2 | yes | OK | holds for every maximum tree with ties (P3) |
| 25 | four.tex:254-352; pr:522-620 | Proposition 3.3 | yes | OK | weak hypotheses; strict numerical margins (`b < 7/20`, `.6638 < u < .9278`, minors) |
| 26 | four.tex:354-363; pr:622-631 | Corollary 3.4 | yes | OK | stated for weak comparisons |
| 27 | four.tex:366-372; pr:633-640 | two-step envelope `U` (closed balls, compact) | yes | OK | closed |
| 28 | moments.tex:17-39; pr:668-694 | Theorem 4.1 identities and mass bounds | yes | OK | every centred polytope; `w < 37/100` from `.36994`, a strict numerical margin |
| 29 | moments.tex:41-56; pr:698-718 | one slack (Brunn-Minkowski, slicing) | yes | OK | every polytope |
| 30 | moments.tex:57-76; pr:720-757 | one facet: limit `tau -> 0` of translated slices | yes | OK | continuity for a fixed body, not genericity |
| 31 | moments.tex:78-101; pr:766-812 | (4.5): bisection, "by compactness", `delta -> 0` | yes | OK | analysis of a fixed body |
| 32 | moments.tex:103-120; pr:814-857 | mixed mass `E(f_i f_k) >= 2/3`; "possible by continuity" | yes | OK | one-dimensional continuity |
| 33 | moments.tex:122-167; pr:861-928 | (4.6), `w_ij < .37`: subsequences, dominated convergence | yes | OK | analysis of a fixed body |
| 34 | moments.tex:171-189; pr:935-953 | (4.7), (4.8) | yes | OK | every polytope |
| 35 | pr:955-984 | (mix), (exception1)-(exception3) | downstream | OK | every polytope |
| 36 | moments.tex:191-203; pr:986-998 | (4.9) with `B` = strict comparisons; "prior reason for excluding every omitted strict comparison" | yes | OK | valid for every polytope; ties may be left out of `B`; the prior reasons must give the closed `q_j.q_k <= |q_j|^2` (P6) |
| 37 | pr:1000-1008 | exclusion of trees with at most two depth-4 poles | downstream | OK | weak chains; `2(.3466) + 1/4 < 1` |
| 38 | pr:1018-1067 | Proposition "third": two strict "<" from the comparisons | downstream | REPLACED | the two lines become "<="; every final margin is strict and numerical (P7) |
| 39 | pr:1075-1164 | Proposition "root" | downstream | OK | comparisons used only weakly; its strict steps are a contradiction hypothesis and a first-arrival definition (P7) |
| 40 | pr:1171-1240 | envelopes `K_m`, Lemma "envelopes", concavity of `C_m`, (az) | downstream | OK | weak diameter-ball comparisons |
| 41 | bounds.tex:19-22; pr:1267-1270 | "no facet plane parallel to the chord direction" | no for Lemma 5.1 | REPLACED | Lemma 5.1 holds without it, by Ball's theorem (P8a); the frame limit of row 43 also works |
| 42 | bounds.tex:24-63; pr:1272-1311 | Lemma 5.1 | yes | OK | every convex body |
| 43 | bounds.tex:65-69; pr:1313-1326 | parallel rows by limits of coordinate systems | as backup | OK | moves the frame only; all conclusions closed |
| 44 | bounds.tex:71-87; pr:1328-1344 | Lemma 5.2 | yes | OK | every centred body, every central plane |
| 45 | bounds.tex:89-115; pr:1346-1377 | Lemma 5.3 (`a > 0` interior), cubic test | yes | OK | `a` is a choice; closed conclusion |
| 46 | bounds.tex:118-158; pr:1387-1427 | Lemma 5.4 with `w > 0`, `L > 0` | yes | OK | `w > 0` and `L > 0` not needed (P9) |
| 47 | bounds.tex:160-182; pr:1429-1580 | inner/outer polygons, (triangle), (physical-chord), (four-points), (33), (49), (wedge), sector rules | yes | OK | open hypotheses (`X, Y, V_0, s, t > 0`, angle in `(0, pi)`, positive denominators) concern auxiliary points and certificate data, not the body; closed extensions in P9 |
| 48 | pr:1609-1691 | Lemma "turncost" (`q_{j-1}.Y > 0`, `0 < theta < pi/j`) | downstream | OK | hypotheses on the query; (turn2) has a closed form valid at `T = 0` (P9) |
| 49 | volume.tex:10-11; pr:1743-1745, 1778 | `b_j != 0` for every row | for Section 6 | REPLACED | P8 |
| 50 | volume.tex:15-58; pr:1777-1852 | width (6.1), body `L`, (row-support), (conemoment), shear, (twoequations) | yes | OK | every centred polytope with no zero row |
| 51 | volume.tex:68-77; pr:1867-1883 | reference and assignment, "choosing either at equality" | yes | OK | ties already allowed |
| 52 | volume.tex:79-101; pr:1743-1764, 1886-1902 | Theorem 6.1 and the positive bound | yes | OK | every centred polytope and frame without zero rows; extended to zero rows by P8. Positivity of `m, b, n_sigma` is certificate data |
| 53 | volume.tex:103-196; pr:1909-2080 | transport, Lemma 6.2, (trial-parts), ordering | yes | OK | every centred polytope |
| 54 | volume.tex:143-146, 338; pr:1978-1986 | activity bonus `l y (H_j - H_i^*)/3` | only if used | **NNA** (conditional) | valid as stated in a frame with no zero row. Not covered by P8, because activity in the limit frame does not imply activity in the perturbed frames, and the shear need not converge. Missing: a proof that the bonus survives the frame limit, or a direct proof of Theorem 6.1 with zero rows as domain constraints. Obligation O10 |
| 55 | volume.tex:198-268; pr:2089-2190 | Lemma 6.3 | yes | OK | planar facts about `L`; "unless both `S` vanish" follows from (twoequations) |
| 56 | volume.tex:270-275; pr:2192-2198 | proof of Theorem 6.1 | yes | OK | |
| 57 | volume.tex:281-293; pr:2210-2244 | Lemma 6.4; component records with strictly negative score | yes | OK | this is requirement (3). The over-general convexity remark is used in one variable only |
| 58 | volume.tex:295-315; pr:2246-2286 | interpolation rules; "one positive value excludes this row as reference" | yes | OK | pointwise; the all-zero case keeps the row on both sides |
| 59 | volume.tex:317-342; pr:2302-2351 | `sec:parallel`: perturb `K` only; in the paper needed only for the root at `tau = 0` | yes | REPLACED | P8: full closed limit for any set of zero rows, passing only the score inequality to the limit. Obligations O5, O7 |
| 60 | conclusion.tex:8-18 | Proposition 10.1: apply Lemma 2.1, recentre, fix the tree and mark; "two strict paths" | yes | REPLACED | no perturbation; normalise `e`, fix any maximum tree and mark; `e.f <= -1/3` from Lemma 2.2. Obligation O8 |
| 61 | conclusion.tex:20-50 | Lemma 10.2 (adding a facet; "every old exterior foot has positive distance") | no | DROPPED | P10 |
| 62 | conclusion.tex:52-57 | main theorem from Lemma 10.2 | no | DROPPED | our programme already has `F_min >= 13` (non-strict) |
| 63 | upper.tex:1-62 | Reshetov's 14 facets, "strict signs" | no | DROPPED | upper bound only; not needed for 13 |

## Answers to the four questions

**(a) Do the core results hold for every centred polytope?** Yes. Lemma 2.2, Theorem 3.1, Proposition 3.3,
Theorem 4.1, (4.5)-(4.8), Lemmas 5.1-5.4, Theorem 6.1 and Lemmas 6.2-6.4 are statements about an arbitrary
centred convex polytope (Theorem 3.1 and Proposition 3.3 are even stated for convex bodies). Lemma 2.3 is a
statement about any finite chain of vectors with weak comparisons. (4.9) needs only a pole `p` with
`q_j.p = h_Q(q_j)`, which every pole has (take `p = q_j` if needed), and a set `B` containing every strict
comparison; it holds for every polytope (P6). None of these uses the tree, the number of facets,
monostability or general position. The only frame condition is `b_j != 0` in Sections 5-6: for Lemma 5.1 it
is not needed at all (P8a), and for Theorem 6.1 it is removed by P8. Propositions "third" and "root" (pr:1018,
1075) use an ordinary tree on at most 13 poles, but only with weak comparisons (P7).

**(b) Is the weak comparison graph a rooted tree, and do maximum trees and marks with ties work?** Yes
(P2, P3). Lengths strictly increase along weak comparisons between distinct poles, so the graph is acyclic
with the unique sink `e`. A maximum comparison exists for every non-root pole, also when `m_q = 0`. Any
maximiser may be chosen for each edge and for the mark. Every core result uses maximality only in the weak
forms `q.p = h_Q(q)` and `-e.f = h_Q(-e)`, which hold for every choice. Changing a parent (P4) still works,
and an exclusion still yields the closed constraint `q.r <= |q|^2`.

**(c) Can `sec:parallel` and every use of Lemma 2.1 be replaced without perturbing the body?** In the core,
yes. Rows 13-18 list each conclusion of Lemma 2.1 with its replacement: dropped (13), a closed statement
about the actual body (14, 16, 18), a frame choice (15), or a perturbation of the frame vector `K` alone
followed by a closed limit (17, P8). P8 handles any set of zero rows, not only the root. It needs the
cutoff condition for each zero row on the ranges used. This can always be arranged by shortening a range,
at the cost of a weaker estimate (obligation O5). The activity bonus is the one Section 6 device that P8
does not cover (row 54). Outside my files I also saw a second body perturbation, a shear for 3+9
(arms.tex:3155-3166, "All prescribed strict comparisons persist"). It must not be used (obligation O9); P8
replaces it.

**(d) Is Lemma 10.2 needed?** No (P10). It serves only to transfer "no 13" to fewer facets, and our
programme already proves `F_min >= 13` for the non-strict definition. Its proof is strict-only in any case.

## Proofs

### P0. Why Lemma 2.1 is unusable, and what it supplied

Lemma 2.1 perturbs the planes, and then applies a near-identity linear map `A` to the polar. Both steps move
the body. The first step needs every exterior foot at positive distance from its closed facet (pr:173-174),
which fails when `m_i = 0`. README Task 1 gives a 14-facet marginal body where 103 of 200 such
perturbations create a second stable facet. The second step replaces `P` by `A^{-T}P`. The centroid stays at
0, but the residual becomes `m_i(A) = max_j (A q_i).(A q_j)/|A q_i|^2 - 1`, which is not invariant. The
shear step is used precisely to break ties `q_i.q_j = q_i.q_k` (setup.tex:64-67). It breaks a tie
`q_i.q_j = |q_i|^2` in the same way, in either direction. So neither step is allowed, and the lemma is
dropped. What it supplied is listed in rows 13-18, and each item is replaced below.

### P1. The root

Every pole of greatest norm has `m < 0`: for `j != i`, `q_i.q_j <= |q_i||q_j| <= |q_i|^2`, with equality in
both only if `q_j = q_i`, and poles are distinct. Our hypothesis is that exactly one residual is negative.
So the longest pole is unique. Call it `e`, normalise `|e| = 1`, and note that `e` is the stable facet. Every
other pole has `m_q >= 0`.

### P2. The weak comparison tree

For a non-root pole `q`, `m_q >= 0` gives a pole `p != q` with `q.p >= |q|^2`. Call it a weak comparison.

*Strict length increase.* `q != 0`, so `q.p >= |q|^2 > 0` and `|q||p| >= q.p >= |q|^2`, hence
`|p| >= |q|`. If `|p| = |q|`, both inequalities are equalities. Cauchy-Schwarz equality with `q.p > 0` gives
`p = lambda q` with `lambda > 0`, and `|p| = |q|` gives `p = q`, a contradiction. So `|p| > |q|`.

*Tree.* Choose one weak parent for each non-root pole. Norms strictly increase along parent edges, so there
is no cycle. Every parent sequence is finite and ends at a pole with no parent, and only `e` has none. So the
graph is a tree rooted at `e`.

*Ball.* `q.p >= |q|^2` is equivalent to `|q - p/2| <= |p|/2`. So the child lies in the closed ball of diameter
`[0, p]`, minus the origin. Every downstream use of the ball (for example the height bound
`(|y| + h(y))/2` in Proposition "third") is a supremum over that ball, which is the same for the open and
the closed ball.

*Lemma 2.3 with weak comparisons* (a check of row 21). If `v.q_d > 0`, then no `q_j` is 0, since `q_j = 0`
forces `q_{j+1} = 0`. Each turning angle lies in `[0, pi/2)` because `q_j.q_{j-1} >= |q_j|^2 > 0`. Each length
ratio is at most the cosine of its turning angle. The rest of the proof (spherical triangle inequality,
concavity of `log cos`) involves no strictness.

### P3. Maximum trees and marks with ties

`h_Q(q) = max(|q|^2, max_{j != q} q.q_j)`. When `m_q >= 0` the second term is at least the first, so
`h_Q(q) = q.p` for some pole `p != q`. That `p` is a weak comparison (`q.p = h_Q(q) >= |q|^2`), so a maximum
tree exists. If `m_q = 0`, `h_Q(q) = |q|^2` is attained both by `q` and by some `p != q`: choose such a `p`.
The mark is any `f` with `-e.f = h_Q(-e) = H`. It is not `e`, since `-e.e = -1 < 0 < 1/3 <= H` (Lemma 2.2).

The core uses maximality only in two weak forms. (M1) An edge `q -> p` is maximum if `q.p = h_Q(q)`: this is
used in Corollaries 3.2 and 3.4, Proposition 3.3 (through `h_Q(y)`) and (4.9). (M2) The mark satisfies
`-e.f = h_Q(-e)`: this is used in Theorem 3.1, Proposition 3.3 and the root-axis propositions. Both hold
for every tie-breaking choice. For example, Corollary 3.2 at depth 4 gives `h_Q(f) = f.q_3`, contrary to
`h_Q(f) > (31/30) f.q_3 > 0`. No core statement uses uniqueness. A body with ties therefore realises at
least one (maximum tree, mark) type, the one we choose, and the reduction must exclude that type using only
(M1), (M2) and weak comparisons (obligation O4). The paper's own logical form (registers.tex:156-158) already
states maximality weakly.

### P4. Changing a parent

Suppose `q.r >= |q|^2` with `r != q` a pole. Replacing the parent of `q` by `r` gives another weak tree: the
norm argument of P2 still excludes cycles. The poles, `Q`, `e` and `f` are unchanged, so the mark and every
maximum edge that is not changed are preserved. If the new marked tree has been excluded, our body cannot
have `q.r >= |q|^2`, so `q.r < |q|^2`. We keep only the closed consequence `q.r <= |q|^2`, which is what
(4.9) and registers.tex rule (d) use. Note: an exclusion that is valid only when the changed edge `q -> r` is
strict still gives `q.r <= |q|^2`. But all its other edges must be weak, because the unchanged edges of our
body may be ties.

### P5. Transverse data without general position

*Lemma A (axial poles).* Let `q != e` be a pole with `p_q = q - (e.q)e = 0`. Then `q = -a e` with
`a >= 1/3`, the cosine of `q` with `e` is `-1`, and the depth of `q` in any weak tree is at least 4.

*Proof.* `q = a e` for some real `a`. Since `P` is bounded, `0` is interior to `Q`. Lemma 2.2 applied at each
point of `P` gives `-P/3 ⊆ P`, so by polarity `-Q/3 ⊆ Q`, and in particular `-e/3 ∈ Q`. For `0 <= a < 1`,
`a e = (1 - a) 0 + a e` with `0` interior, so `a e` is an interior point of `Q`. For `-1/3 < a < 0`,
`a e = (3|a|)(-e/3) + (1 - 3|a|) 0`, also interior. Poles are vertices of `Q`, so `a <= -1/3` or `a >= 1`.
`a >= 1` contradicts the uniqueness of the longest pole (P1). For the depth, take a weak chain
`e = q_0, ..., q_d = q` and `v = -e` in Lemma 2.3. Then `a = (-e.q)_+ <= C_{d+1}(-1) = cos^{d+1}(pi/(d+1))`,
which is `0, 1/8, 1/4` for `d = 1, 2, 3`. All are below `1/3`. QED.

So pivots at depth 2 or 3 always have `p_i != 0`. A depth-4 pivot (the preliminary `L_4` tests of 2+10) can
be axial only if `|L_4| = -e.L_4 ∈ [1/3, 0.34657]`. That case must be covered with an arbitrary unit
transverse direction (obligation O2).

*Coincident transverse directions.* If `v_L = -v_S`, then `D = v_L` and `Y = 0`, which is well defined. If
`v_L = v_S`, then `Y = v_L`, `z = |Y|^2 = 1` and `c = 0`. Choose any unit `D` orthogonal to `e` and `v_L`.
The identities used downstream (`v_L = cD + Y`, `v_S = -cD + Y`, `|D| = 1`, `D ⊥ e`, `Y = s w` with `w ⊥ e, D`)
hold for every such `D`. This is a choice of auxiliary direction, not a change of the body. The downstream
tests must hold for every admissible `D` at the endpoint `z = 1` of their closed `z` range (obligation O3).

*Cosine thresholds.* Where a proof splits into cases by comparing a cosine with a threshold `c_0`, use the
closed cases `cos <= c_0` and `cos >= c_0`. A pole at the threshold is covered twice. This needs only that
each case is proved on a closed range (obligation O6).

### P6. (4.9) with ties

Let `p` be a pole with `G_jp = q_j.p = h_Q(q_j)`. Let `B ⊇ {k != j : q_j.q_k > |q_j|^2}`, and
`c = min(1, .37 |B \ {i}|)`. Dot (4.2) with `q_j`: `-G_ji = 3 sum_k w_ik G_jk`. For `k ∈ B`, `G_jk <= G_jp`.
For `k ∉ B` (including `k = j`), `G_jk <= G_jj`: this is the closed complement of a strict comparison, so
ties may lie outside `B`. The mass `c'` that row `i` places on `B` is at most `c`, since `w_ii = 0` and
`w < .37`. Since `G_jp >= G_jj`, we get `-G_ji <= 3(c' G_jp + (1 - c') G_jj) <= 3(c G_jp + (1 - c) G_jj)`.
This is (4.9). It holds for every polytope; enlarging `B` only weakens it. Before a short list `B` is used
downstream, the prior reason for omitting `k` must yield `q_j.q_k <= |q_j|^2`, which is exactly what P4
produces.

### P7. The root-axis propositions under weak comparisons

*Proposition "third"* (pr:1018-1067). Every chain bound comes from Lemma 2.3 with weak comparisons:
`H <= cos^13(pi/13) ≈ .6815 < 1 - 2 eta`, `R <= cos^12(pi/24) ≈ .902 < .91`, `R - a tan(delta) <= cos^10(delta) < .8835`.
The diameter-ball height bound is closed (P2). The two displayed comparison consequences become
`h(u) + h(v) <= (1/2)(1 + 3t)|u|` and `|u| <= R sqrt(1 - t^2) - a t`. These come from `v.u >= |v|^2` and
`u.y >= |u|^2`, expanded in the `e` and transverse components. Every concluding inequality has a strict
numerical margin: `1 <= .91 + 3 eta` fails; `5(.91 * .867 + eta/2)/4 ≈ .9887 < 1 - eta`; and the final bound is
`< 1 - eta - 1/25000`. So the contradiction survives with "<=" in place of "<". The hypothesis
`h(u) + h(v) >= 1 - eta` comes from (4.7) and is closed.

*Proposition "root"* (pr:1075-1164). Step 1 proves the closed statement `y ∈ Q` by contradiction. The open
condition `M > u` is the negation and needs no strictness of the body. Step 2 needs only nonnegative scalar
products between each starting vector and its displacement. For the first step this is
`y.(z - y) = h_Q(y) - |y|^2 >= 0` because `y ∈ Q`, and for parent steps it is the weak comparison. The
endpoints are distinct poles by P2. The strict `e.v < s` follows from the first-arrival definition. The
final margins are strict and numerical (`u^2 > 9w`, `> 47787/10^9`). So the proposition holds for weak trees.

### P8. Parallel rows by a closed frame limit (replaces `sec:parallel` and Lemma 2.1 (iii))

*P8a. Lemma 5.1 needs no frame condition.* The function `F(Y) = W(A + Y)/W(A)` is concave on its convex
support, hence log-concave, with `F(0) = 1`. By Ball's theorem (Studia Math. 88, 1988, the paper's
reference) the body `{v : 3 int_0^inf t^2 F(tv) dt >= 1} = L_3` is convex for every such `F`. The two
identities follow from polar integration and (5.1). The area ratio uses only concavity along rays. So
Lemma 5.1, and with it Lemmas 5.2 and 5.3, hold for every centred body and every frame. The row
representation `W = (min of affine)_+` is needed only for the support formula in Section 6, which is
treated next.

*P8b. Setting.* Let `P` be a centred polytope with poles `q_j`. Take a basis `(J, K, L)` of `R^3`, with the
chord along `K`, and coordinates `X = xJ + yK + zL`. So row `j` reads `u_j x + b_j y + c_j z <= 1`, with
`u_j = q_j.J`, `b_j = q_j.K` and `c_j = q_j.L`. Let `Z = {j : b_j = 0}` (the zero rows), and call the other
rows nonzero. Since `0` is interior to `Q`, there are poles with `q.K > 0` and with `q.K < 0`, so each end
has a nonzero row. A certificate chooses an axis range `[0, T]`, and a trial (domain `Omega`, cells, cell
orders at each end, and basic mixed rows or the unassigned form, built from **nonzero** rows only), with
`t <= T(1 - l)` on `Omega`. It requires the cutoff, as in (`cutoff-zero`):

  (C) for every `j ∈ Z`: `1 + t u_j >= 0` for `0 <= t <= T`.

(C) together with `t <= T(1 - l)` gives `(1 - l) + t u_j >= 0` on `Omega`. Define `N_sigma^T(a)` as the
integral (6.6) restricted to `[0, T]` and to nonzero rows, and `L_i(a)` as the trial (6.10) with nonzero
rows only, both for a simultaneous assignment `a` of the nonzero rows.

*Claim.* There are a reference `j_i` at each end, minimising `H_j` over the nonzero rows of that end, and a
simultaneous assignment `a` of the nonzero rows, such that for every `m >= M`, `0 < b <= N`,
`0 < n_sigma <= N_sigma^T(a)` and `0 <= l_sigma <= (L_1 + L_2)_+(a, sigma)`, the score (6.7) is `>= 0`.

Since `a` is not known, a contradiction requires a negative score for every assignment, which is the
paper's own rule (volume.tex:92-93; obligation O7).

*Proof.* (1) *Frames.* The set of `K'` with `q_j.K' != 0` for all `j` is the complement of finitely many
planes, so it is dense. Choose `K_n -> K` in it, with `(J, K_n, L)` a basis. `P`, `J` and `L` do not move. In
frame `n` there are no zero rows, so Theorem 6.1 applies. For large `n`, nonzero rows keep their ends and
`H_{j,n} -> H_j`, `d_{j,n} -> d_j`. For `j ∈ Z`, `H_{j,n} = 1/|q_j.K_n| -> inf`. The references, the ends of
the zero rows and the assignments range over finite sets, so pass to a subsequence on which all three are
constant. Since `H_{j,n} -> inf` for `j ∈ Z`, the constant reference is a nonzero row, and in the limit it
minimises `H_j` over the nonzero rows of its end. Let `a` be the constant assignment, restricted to nonzero
rows. This subsequence is fixed once and for all.

(2) *The inequality in frame `n`.* Apply Theorem 6.1 with the true values `m = M_n`, `b = N_n`,
`n_sigma = N_{sigma,n}` and `l_sigma = (L_{1,n} + L_{2,n})_+`. Here `N_{sigma,n}` uses the reference, the
rows assigned to `sigma`, and every zero row of that end on both sides (volume.tex:71 allows "any further
rows"). `L_{i,n}` uses the same trial as at `K`, with the basic mixed minimum taken over all rows of end
`i`, zero rows included. This gives `score(M_n, N_n, N_{sigma,n}, L_n) >= 0`.

(3) *Margin `delta > 0` first.* Assume `1 + t u_j >= delta` on `[0, T]` for all `j ∈ Z`, so that
`(1 - l) + t u_j >= delta (1 - l)` on `Omega`.

 (a) `M_n -> M` and `N_n -> N`. We have `M_n = 12 int int x_+^2 1_P(xJ + yK_n) dx dy`. The integrand
 converges at every `(x, y)` with `xJ + yK` not in `∂P`. The exceptional set is the boundary of a planar
 convex set with `0` in its interior, so it has measure zero, and the supports are uniformly bounded.
 Dominated convergence gives the limit. `N` is the same with `x_-`.

 (b) Axis. For `j ∈ Z` the axis row is `(1 + t u_j)/|q_j.K_n| >= delta/|q_j.K_n|`, which tends to infinity
 uniformly on `[0, T]`. The reference row of the same end stays bounded there, so for large `n` the zero rows
 do not attain the minimum on `[0, T]`. The nonzero rows converge uniformly on `[0, T]`. The integrand is
 nonnegative, so `N_{sigma,n} >= 12 int_0^T (...)_+ dt`, and the right side tends to `N_sigma^T(a)`. Hence
 `liminf N_{sigma,n} >= N_sigma^T(a)`.

 (c) Trials. For `j ∈ Z` the mixed row is `((1 - l) + t u_j)/|q_j.K_n| >= delta (1 - l)/|q_j.K_n|`. The
 reference's basic mixed row is at most `(1 - l)(H_{j_i,n} + |d_{j_i,n}| T)`, because `t <= T(1 - l)`, and its
 coefficient is bounded in `n`. So for large `n` the zero rows do not lower the minimum anywhere on
 `Omega`, including at `l = 1`, where both vanish. The minimum over the nonzero rows (basic, or the unassigned
 form `(1 - l)H_j + d_j t + l(H_j - H_i^*)`) converges uniformly on the bounded set `Omega`. The cells, ranks
 `y_i` and paths `Gamma_i` depend only on `Omega`, `mu` and the chosen orders, which are the same for all
 `n`. Hence `L_{i,n} -> L_i(a)`.

 (d) Passing the score to the limit. The score is nondecreasing in `m` and nonincreasing in `b`, `n_sigma`
 and `l_sigma`, and it is continuous for `m, b, n_sigma > 0`. Given admissible `(m, b, n_sigma, l_sigma)` and
 small `eps > 0`, for large `n` we have `M_n <= m + eps`, `N_n >= b - eps`, `N_{sigma,n} >= n_sigma - eps`
 and `(L_1 + L_2)_{+,n} >= (l_sigma - eps)_+`. So
 `score(m + eps, b - eps, n_sigma - eps, (l_sigma - eps)_+) >= score_n >= 0`. Letting `eps -> 0` gives
 `score(m, b, n_sigma, l_sigma) >= 0`.

(4) *Margin zero.* If only (C) holds, fix `0 < rho < 1`. Use the axis range `[0, rho T]` and the trial
domain `Omega_rho = {(rho t, l) : (t, l) ∈ Omega}`, with the images of the cells and the same orders. If
`u_j < 0`, then `1 + rho t u_j = (1 - rho) + rho (1 + t u_j) >= 1 - rho`, and similarly
`(1 - l) + rho t u_j >= (1 - rho)(1 - l)`. If `u_j >= 0` both bounds are trivial. Also `rho t <= T(1 - l)`. So
step 3 applies with `delta = 1 - rho`, with the same subsequence and hence the same `a`. Every cell mass
scales by `rho^2`, since `d mu = 24 t l dt dl`. So the normalised ranks, the `y_i` and fibre monotonicity
are unchanged. As `rho -> 1`, `N_sigma^{rho T}(a)` increases to `N_sigma^T(a)` by monotone convergence, and
`L_i(Omega_rho) -> L_i(Omega)` by dominated convergence, because the integrand is a finite minimum of
affine functions on a bounded set. The continuity argument of 3(d) gives the claim. QED.

*Comments.* Only the frame vector `K` moves. `P`, `J` and `L` stay fixed, and no feet or comparisons are
involved. Only the final score inequality is passed to the limit. Nothing is claimed about convergence of
the shears, the bodies `L` or `K_sigma`, which answers the README's "uniformity asserted" remark on
Section 6.6. If some `j ∈ Z` violates (C) on a desired range, the zero row truncates the section there. The
certificate must then shorten `T`, or `Omega`, so that (C) holds. This is always possible. The cost is a
weaker estimate, and only the computation can tell whether the boxes still close (obligation O5).

Upper bounds `m >= M` may ignore zero rows, because dropping constraints only enlarges the section. Lower
bounds `b <= N` must be valid for the true section, which inner polygons of points verified in `P` are in
every frame.

*What P8 does not give* (row 54). The activity bonus requires that a row be active on the opposite vertical
ray in the frame where Lemma 6.2 is applied. Activity in the limit frame `K` does not imply activity in the
frames `K_n`, and the shears of the `K_n` need not converge to a shear chosen at `K`. A proof is still
missing. One route: show that the closed inequality `B_opp |s_j - s_{j_i}| >= H_j - H_i^*`, derived at `K`,
holds in the `K_n` up to `o(1)` for some admissible shears. Another: prove Theorem 6.1 directly with the
zero rows treated as domain constraints, which needs tightness of (row-support) on rays ended by a zero row.
Until then the bonus may be used only in boxes where no row can have `q_j.K = 0`.

### P9. Small closed extensions

* Lemma 5.4 with `w = 0`. The case `A < A_0 = 0` is empty, and `s = L + A > 0`, so the proof goes through and
  gives `132 J_- + L^3 (9 - 2L) <= 88`. With `L = 0`: `12 J_- <= 8 J(A) <= 8`. `A = l(0) > 0` holds because `0`
  is interior to the section.
* (four-points), (33), (49) with `X` or `Y` equal to 0. `V_0 = 0` is covered in the paper (pr:1479). If
  `X = -n.x = 0`, replace `x` by `x' = (1 - e) x + e x_0`, with `x_0 ∈ P` and `-n.x_0 > 0`. Such an `x_0`
  exists because `0` is interior. Apply the inequality at `x'` and let `e -> 0`. Both sides are continuous in
  `x'` while `M = max(X, Y) > 0`, and `(33)` needs no division. This moves an auxiliary point, not the body.
* Lemma "turncost". (turn2) is equivalent to `T * (1 - d_j(n_0.n_p - c_j) + (1/2)<W, HW>) <= 1` for `T > 0`.
  It holds trivially at `T = 0`, so a box reaching `q_{j-1}.Y = 0` can use this closed form. (turn1) needs
  `T > 0`.

### P10. Lemma 10.2 is not needed

The programme already proves that no polyhedron with at most 12 facets is monostable in the non-strict
sense. The 14-facet upper bound comes from Reshetov's body, which is strictly and hence non-strictly
monostable. So only "no 13" is required, and Lemma 10.2, which transfers "no 13" downwards, is not needed.
For the record, its proof is strict-only: conclusion.tex:39-41 needs every old exterior foot at positive
distance. A foot on a facet boundary can move inside under the truncation.

## Strictness that remains in the core

None of the body. The strict inequalities that remain fall into three kinds, all compatible with
requirements (1)-(3):

1. Strict numerical margins on closed sets: (2.5); `31 sigma/270 > W`; the corner margin `10^-6` and the
   positive minors in Theorem 3.1 and Proposition 3.3; `.36994 < .37`; the margins of Propositions "third" and
   "root"; and the strictly negative component scores of Lemma 6.4.
2. Strict positivity of certificate data: `m, b, n_sigma > 0`, positive cell masses, `T > 0`, positive
   endpoint denominators in the sector rules, and `a > 0` in Lemma 5.3.
3. Open conditions that negate a closed conclusion inside a proof by contradiction (for example
   `h_Q(f) <= (31/30) f.q_3` negated, or `y ∉ Q`).

## Obligations for the Sections 7-9 ledgers

* **O1** No use of a simple polytope, of independent triples of poles, or of quadruples of augmented rows.
* **O2** A depth-4 pivot (2+10, preliminary `L_4` tests) may be axial, with `-e.L_4 ∈ [1/3, .34657]` and
  arbitrary transverse direction. Depth-2 and depth-3 pivots never are (Lemma A).
* **O3** At `v_L = v_S` (`z = 1`) every test must hold for any unit `D` orthogonal to `e` and `v_L`.
* **O4** Maximality only in the form `q_i.q_{p(i)} >= q_i.q_j`, and mark conditions only as "attains the
  extreme value". For example, in 2+10, "some minimiser of `e.q` is `L_8` or `L_9`".
* **O5** In every two-sided test, each row that can have `q_j.K = 0` on the closed box must satisfy (C) on the
  axis and trial ranges, or the ranges must be shortened. Sign reversals of `q.K` inside a box must be
  covered (the paper's arms.tex:207-208 says so too).
* **O6** Every threshold case split is closed on both sides.
* **O7** The score must be negative for every simultaneous assignment.
* **O8** Proposition 9.1 (`prop:arms`) must be stated and proved with weak comparisons on both arms and
  without general position.
* **O9** Do not use the 3+9 shear of the body (arms.tex:3155-3166). Use P8.
* **O10** Do not use the activity bonus in a box where some row can have `q_j.K = 0`, unless row 54 is
  closed.
