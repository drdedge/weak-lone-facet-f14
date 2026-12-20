# FIX: ordinary-stage items B5 and C4 and the 5+7 mark condition (M57), non-strict case

Setting: the non-strict definition. Exactly one foot lies in the relative interior of its facet. A foot on a facet boundary counts as unstable. A weak arrow q -> p means q.p >= |q|^2 with p != q. Sources were read as text only. Nothing in them was executed or imported. Line numbers refer to: **O** = `reproduction/arguments/ordinary.tex`, **Pr** = `reproduction/arguments/principles.tex`, **Rg** = `reproduction/arguments/registers.tex`, **A** = `reproduction/arguments/arms.tex`, **Cn** = `article/conclusion.tex`, **St** = `article/setup.tex`.

## Verdict

| Item | Where | Verdict | What changes | Check |
|---|---|---|---|---|
| B5 | O:1078-1083, O:1560-1564 | **Closed by a short weak-arrow argument.** The universal claim "a transverse maximiser has a > 0" can fail for weak arrows, because a = 0 is possible. A maximiser with a > 0 always exists, and choosing one restores every later sentence verbatim. | Two sentences are restated. No domain, grid or count changes. Lemma ord:height (bounds 33714 ... 33822) and seven-grid feed steps 94, 95 and 148 unchanged. | Proof below. Exact constants in `fix_c4.py` (C_3(0)^2 = 27/64 < (2H)^2 for H >= 1/3). |
| C4 | O:748-749 (rule), source of c: Pr:1075-1164 | **No change.** Prop prop:root refutes the closed hypothesis H <= c with strict rational margins. Its proof uses only weak edge inequalities. So H > c holds strictly in the weak case, and the rule "remove when the upper bound is <= c" stays valid. The weaker reading "H >= c" never arises. | None. | `fix_c4.py`, exact Fractions. Least margins at B = c: Step 1 margin 1.3409e-6, final Step 3 margin 4.7788e-5. The paper's ">47787/10^9" holds with 9.46e-10 to spare. |
| M57 | Cn:9-17, Rg:212-238 (Table tab:arms), St:74-91 / Pr:213-230 (lem:radial), A:110, A:1277-1278 | **Holds. It uses neither strictness nor uniqueness.** The condition is (mark lies at L_6 or L_7, by the reduction) plus e.f = -H <= -1/3 (lem:radial, closed). Ties in the mark or in the parents do not break it, given one restated selection sentence. | The selection sentence reads "fix any maximum tree and any mark". The condition becomes "some long-arm pole has e.q <= -1/3". | Proof below. Inherits the reduction's own upstream dependencies (D2 and others in STRICT_front_ordinary.md). |

Side finding (C4). c = .337105 sits at the edge of what the Prop root proof can reach. With s = .237983 fixed, the Step 1 inequality fails at B = c + 10^-8. Re-tuning s on a 10^-6 grid reaches only c + 10^-7. So c must not be rounded up anywhere. A uniform margin for strips cannot come from Prop root, but none is needed (see C4).

---

## B5. Transverse maximiser with axial coordinate zero

**Set-up (O:1045-1048).** R = max over q in Q of |q - (q.e)e|. R is attained at a vertex (pole), since the transverse norm is convex. Write a vertex as v = ae + z with z perpendicular to e. A route is the polygonal path from v through its parents to the root e. Every segment lies in Q by convexity.

**Fact 0 (norm growth for weak arrows).** On a segment from q to its parent p, put X(t) = q + t(p - q) for 0 <= t <= 1. Then |X(t)|^2 = |q|^2 + 2t(q.p - |q|^2) + t^2|p - q|^2 >= |q|^2 + t^2|p - q|^2. This is > |q|^2 for t > 0, because p != q. So the norm strictly increases along a route away from its starting vertex. Every parent has strictly larger norm than its child, since |p||q| >= q.p >= |q|^2 with equality only if p = q.

**Lemma B5.** With weak arrows:
1. Every vertex attaining R has a >= 0.
2. Every proper ancestor w of a vertex v attaining R has e.w > e.v.
3. If v = z attains R with a = 0, its parent is p = z + a'e with a' > 0, and p attains R.

Hence there is always a vertex attaining R with a > 0. One reaches it from any maximiser in at most one step up the route.

*Proof.*
1. Suppose a < 0. The route goes from axial level a < 0 to level 1, so it meets level 0 at a point X in Q with X != v. By Fact 0, |X| > |v| = (a^2 + R^2)^(1/2) > R. But e.X = 0, so the transverse norm of X is |X| > R. This contradicts the definition of R. (Only |X| >= |v| is needed here, because a != 0 already gives |v| > R.)
2. Suppose e.w <= e.v = a. We have a < 1, because v != e (R > 0 since Q is full-dimensional). The route from w meets level a at some point X, possibly X = w. By Fact 0 and |w| > |v|, |X| >= |w| > |v|. So |X - (X.e)e|^2 = |X|^2 - a^2 > |v|^2 - a^2 = R^2, a contradiction.
3. The weak arrow gives z.p >= |z|^2 = R^2. Also z.p = z.p_perp <= R |p_perp| <= R^2. So equality holds throughout, and p_perp = z. Hence p = z + a'e with a' != 0, because p != z, and p attains R. By part 1, a' >= 0, so a' > 0.

In the strict case, part 3 is the paper's sentence "z.q_parent > R^2 is impossible". In the weak case, equality is possible, and part 3 replaces that sentence.

**Restated text.**
- O:1078-1083: "Choose a vertex attaining R with axial coordinate a > 0. One exists by Lemma B5: no maximiser has a < 0, and a maximiser with a = 0 has a maximising parent with a > 0. By Lemma B5(2), every subsequent point of its route has axial coordinate > a > 0, so the entire route stays positive."
- O:1560-1564: "Choose a transverse maximiser with positive axial coordinate (Lemma B5). Every proper ancestor has strictly larger axial coordinate (Lemma B5(2))."

**Downstream uses (checked one by one).** Throughout, "the maximiser" means the chosen one, with a > 0.

| Use | Location | Weak version | Status |
|---|---|---|---|
| Route stays positive | O:1083 | Lemma B5(2): ancestors have axial > a > 0. | unchanged |
| Three low vertices are off the route | O:1083-1084 | h_i >= 1 - 2H_1 >= 1 - 2C_6(-1) = 5/32 > 0. These come from eq:top3 (centroid weights, Pr:940-942), which is non-strict. They are strictly negative, so they are not on a positive route. | unchanged |
| Reverse-height iteration | O:1084-1089 | From q.p >= \|q\|^2 one gets w >= v - R^2/(4v), not ">". A vertex is counted only when this lower bound is positive, so its axial coordinate is still < 0 and it is off the route. Even axial coordinate 0 would be off the route, since the route is > a > 0. | unchanged |
| Route length <= 9 | O:1089 | 13 - 3 = 10 vertices, as before. | unchanged |
| Twelve-edge depth bound H^2 <= (R^2 + a^2) C_{13-j}(0)^2 | O:1090-1095 | This is lem:cos (weak, St:99-116) from the maximiser at depth j to the mark, with query -e. It needs only a >= 0, so that the angle to -e is >= pi/2. It is valid for the chosen maximiser at its own depth, and the job ranges over j. | unchanged |
| Trial-level point has transverse norm "greater than LR" | O:1097-1109 | With weak arrows the sum-of-squares inequality is weak, so the conclusion becomes ">= LR". The pole enters only through ord:deficit. Its bracket [1 + Ht - R(1 - at)/\|z\|]_+ is continuous and nondecreasing in \|z\| (since at <= 1), so evaluating at LR is still a lower bound. | unchanged (code should not rely on the open inequality; flag only) |
| (R, a) boxes | O:1105-1108, 1119-1121 | The chosen a lies in (0, 1]. In the strict case the cover already had to contain every a > 0. | unchanged |
| seven-grid, b = 2, 3: maximiser before b | O:1564-1567 | Site b has axial <= 0 < a, so by Lemma B5(2) b is neither the maximiser nor an ancestor of it. Spine sites after b and the branch from site 3 have b as an ancestor. | unchanged |
| seven-grid, b = 5: \|z_4\| >= 2H excludes sites 1 and 2 | O:1567-1569 | The weak arrow f -> q_4 with a_4 > 0 gives \|z_f\|\|z_4\| >= H^2 + \|z_f\|^2 + H a_4 >= 2H\|z_f\|. Then R >= \|z_4\| >= 2H > C_3(0) >= C_2(0). The constants are checked exactly: 27/64 < 4/9 already for H >= 1/3, and with margin 0.0357 at H = .33822. | unchanged |
| Consumers | O:1461 (roles jobs, steps 94, 95, 148), O:1949 (step 148 mixed), seven-grid (step 94, 12119/5) | They consume only the closed bounds 10^5 H >= 33714 ... 33822 and the case list above. | unchanged |

Conclusion: B5 needs the two restated sentences and nothing else. No numerical job has to be rerun for it.

---

## C4. Strip removal at c = 337105/10^6

**What O:748-749 needs.** A strip is removed when its upper bound U for H satisfies U <= c. That is a contradiction if and only if H > c is known. With only H >= c, a strip with U = c exactly would survive.

**Where H > c comes from.** Prop prop:root (Pr:1075-1164) assumes the closed hypothesis H <= B, with B = c, and derives a contradiction. I read its proof for strictness:
- Step 1 uses O = -e/B in P (closed). Its strict "M > u" comes from y not lying in the closed set Q, not from any arrow.
- Step 2 uses "the starting vector has nonnegative scalar product with the displacement" (weak). It also uses distinct poles along a tree, |v|^2 <= e.v (the weak arrow v -> e), and S >= |f|^2 >= 1/9 (nondecreasing norm, plus H >= 1/3).
- Step 3 uses lem:cos, which is weak.

No step uses q.p > |q|^2 strictly, the uniqueness of the mark, or genericity. The remaining inputs are eq:top3 and eq:psimax, which are centroid facts and are listed upstream as D4 in STRICT_front_ordinary.md. So the closed set {H <= c} is refuted with strict margins, and H > c holds in the weak case. The rule at O:748-749 is valid verbatim, and every removed strip closes by the contradiction U <= c < H.

**Exact recheck (`fix_c4.py`, Python Fractions, run with the audit venv).** Notation: u = (B+s)/(1+B), h = u - s, w = 2su - u^2, with C, D, E, F as at Pr:1150-1161.

| Check (B = c, s = 237983/10^6) | Margin |
|---|---|
| P1 Step 1: 27Bu^3 - 64(3B-1) >= 0 | +1.340878e-06 |
| P2 (s - h + 2(1-2B))^2 - 13w > 0, and h < 1 - 2B | +2.30e-01, +1.34e-01 |
| P3 u^2 - 9w > 0 (forces j = 10) | +7.44e-03 |
| P4 0 < 9w < 1, s + w >= 1/9 | +8.22e-01, +1.47e-01 |
| P5 a, b, D, E, F > 0 | least is F = +1.029e-06 |
| P5 final: C + D/(s+w) + E/(s+w)^2 | +4.778795e-05 (paper: > 47787/10^9, true with +9.46e-10) |

All checks pass. Step 1 closes with a positive margin, so it does not even need the strict "M > u".

**Room above c.** Scanning B upward in exact steps of 10^-8 with s fixed, P1 already fails at c + 10^-8. The derivative of the P1 margin in B is about -188. Re-tuning s on a 10^-6 grid closes at B = c + 10^-7 with s = .237988, but fails at c + 5·10^-7: raising s helps P1 and hurts the final Step 3 margin. So Prop root cannot supply a uniform margin above c of more than about 10^-7. This does not matter, because the strip rule only needs H > c, which holds. It does mean c must never be rounded upward.

**Not checkable from the text.** U uses cos^3(arccos(-B)/3) and a square root, so the job must use outward rational enclosures. That is a rounding question (FLT), not a weak-versus-strict one. The strip data were not read, and are not needed for this verdict.

---

## M57. The 5+7 mark condition min_i e.L_i <= -1/3

**Where it is derived.** The arms appendix only assumes it (A:110; A:1277-1278: "The long arm contains a pole with axial component at most -1/3 ... it is L_6 or L_7"). The derivation is in the proof of Prop prop:thirteen (Cn:9-17) and has two ingredients:
1. **Position.** Prop prop:reduction (Rg:212-298) leaves, for tree 7509 (5+7), only the mark labels 11 and 12 (Table tab:arms, Rg:232). With parents (0,1,2,3,4,0,6,7,8,9,10,11) (Rg:191-193), labels 6-12 form the 7-edge arm, so the mark is L_6 or L_7. The same holds for 7077 (4+8), with labels 11 and 12 at depths 7 and 8.
2. **Height.** By lem:radial (Lemma 2.2 of the article, St:74-91; Pr:213-230), H >= 1/3. The proof puts O = -e/H in P and uses e.Z <= 1. This is closed and uses no comparison. Hence e.f = -H <= -1/3, so min_i e.L_i <= e.f <= -1/3.

The 5+7 proof needs only this existential closed condition. No maximality is assumed in the arms appendix (A:119-121). The short arm alone could reach C_6(-1) = 27/64 > 1/3, so the condition cannot be derived from the chains.

**Does it use strictness?** Ingredient 2 does not. Ingredient 1 inherits whatever the reduction needs. The reduction is quantified per chosen pole: "the chosen pole cannot be a maximizer opposite e" (Rg:152-155). That is a statement about *a* maximiser, not the unique one. The marked stage never uses uniqueness of the mark (STRICT_marked.md section 3). The ordinary stages permit ties (STRICT_front_ordinary.md row A6).

**Does it use uniqueness?** Only in the wording of the selection: "Apply Lemma lem:generic ... fix the maximum tree and mark" (Cn:9-12, Rg:82-84). lem:generic (ii) makes "the" well defined. Nothing after the selection uses it.

**Ties: fix.** Replace the selection by: "For each non-root pole choose a maximising parent p != q (one exists exactly when the foot of q is not interior; then q.p = max_{j != q} q.q_j >= |q|^2, a weak arrow). Choose any pole f with -e.f = H as the mark."
- If several poles attain H, the chosen f is one of them. Each exclusion of the reduction is proved for an arbitrary chosen maximiser of -e.q, so the surviving pair (tree, f) is in Table tab:arms. For 7509, f is at L_6 or L_7 with e.f = -H <= -1/3.
- If all tied maximisers lay on the short arm, any choice would give a key 7509/m with m <= 5. Every such key is excluded somewhere in the reduction, because Table tab:arms lists only marks 11 and 12 for 7509. For example, depth <= 3 falls to the depth bound and 7509/5 to receipt 147 via `short5`. So that body is already excluded.
- Tied parents only multiply the admissible maximum trees. The argument applies to whichever tree is fixed, and its two arms consist of weak arrows. That is exactly the weak form of the hypothesis "the two arms consist of strict comparisons" (A:101-102; STRICT_arms57_66.md row C1).

**Weak comparisons.** The condition involves no comparison. The arms are weak arrows, and their consequences (lem:cos, diameter balls) are weak, as recorded in STRICT_arms57_66.md.

**Residual dependencies (not settled here).** The reduction's own upstream items: D2 (support gaps of Thm endpoint and Prop prop:second for tied or weak edges), D3, D4 and the X rows of STRICT_marked.md. If one of these failed, the conclusion "mark at L_6 or L_7" would fail with it, but no new strictness is introduced by M57 itself. Whether `a41close.py` uses the mark beyond the stated closed condition (for example as a strict unique minimiser) cannot be seen from the text. The statement A:110 and the score tables use only the existential form. The analogous condition for 2+10 ("e.q minimised at L_8 or L_9", A:112) must likewise be read as "some minimiser lies at L_8 or L_9". That is outside this note.

---

## Files

- `research/closeout/paths/nonstrict13/fix_c4.py`: exact recheck. Run it with `"%USERPROFILE%\.venvs\lonefacet-audit\Scripts\python.exe" -B research\closeout\paths\nonstrict13\fix_c4.py`. It writes no files and prints the margins quoted above.
