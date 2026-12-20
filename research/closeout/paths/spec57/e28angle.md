# e28angle: the radius theorem on the 5+7 arms (r/G > .77 short, > .67 long) and u_2^S > −.0199

Common machinery: `COMMON_meridian57.md` (§0 notation, §1 supports, §2 outward G_j bounds, §3 axial idea, §5 section lemma and fans, §6.1 first-pole correction idea). This computation is ANGULAR: a crossing pole of the supplying arm A, a box in (θ, r), one section plane; it is the 5+7 analogue of `../spec66/e17prefix.md`. Archive: `tmp/e28angle.md` (theorem, proofs), angle calculation `tmp/e28angle.py` (uses `e17proof.py` for π, sin, cos enclosures), circle calculation `tmp/e28circle.py`; base proof `tmp/e17proof.md`, first-pole text `tmp/c22low.md`. Nothing run; nothing reproduced.

## Claim (one sentence)
For a bounded centred body with unit root e and weak chains L (7 poles) and S (5 poles), q_i = r_i n_i, u_i = e·n_i: on the short arm r_j > .77 G_j(u_j) for j = 2, 3; on the long arm r_j > .67 G_j(u_j) for j = 2, 3, 4; and, if the long arm has a pole with e·q ≤ −1/3 (hypothesis H_L), u_2^S > −.0199 (so cot θ_2^S > −.02 when finite) (tmp/e28angle.md:10-17). No comparison shortcut or maximisation hypothesis is used.

## Where it is used
`e28high` (box ranges: S ratios [.77,1], L ratios [.67,1], B_2^S cosine from −.02, A2 cosine from −.334), `l26azwide`, `l26eps57`, `l26short` (ρ = .77, .67 in R1 of COMMON_moment57), `lf57` k-ranges (lf57a README §4, "k ≤ 1.493 and the −.089 step").

## Three contradictions (one run each; the contrary hypothesis is the negation of one part)

Notation: C_j(α) = cos^j(α/j). "Arm A" is the arm supplying the near-axial support, "arm B" the arm violating the claim. The centring consequence used (tmp/e17proof.md:31): the polar contains −e/3, so for every unit vector n some pole q has q·n ≥ (−e/3)·n; the tilted vector n = −e cosδ − v sinδ (v ⊥ e unit) needs a pole with q·n ≥ cosδ/3.

| test | hypothesis negated | A (n poles) | B | δ | B-support toward a direction at angle φ from e | before-step-j support of B |
|---|---|---|---|---|---|---|
| 1 | S: r_j ≤ .77 G_j(u_j), j ∈ {2,3} | long (n = 7) | short | 0 | .77·C_6(φ) from step j on | C_3(φ) |
| 2 | S: u_2 ≤ −.0199 (uses H_L) | long (n = 7) | short | 0 | C_2(θ_0)·C_4(|φ − θ_0|) from step two, any θ_0 ∈ [π/3, θ_2] (archive: θ_0 = 1.59 in the angle calculation, cos θ_0 = −.0199 in the circle calculation; C_2 C_4(|φ−θ|) decreases past θ = φ/3 so the bound is monotone) | C_2(φ) |
| 3 | L: r_j ≤ .67 G_j(u_j), j ∈ {2,3,4} | short (n = 5) | long | .20 (angle) / (cosδ,sinδ) = (99,20)/101 (circle) | .67·cos⁸((π+δ)/8) if θ_j ≥ δ (j turns to n_j and 8−j to the tilted vector sum to π+δ), .67·C_6(π−δ) if θ_j < δ (distance ≥ π−δ); the tilted vector is v = −e cosδ − w sinδ with w the transverse direction of B's pole j (arbitrary at an axial pole) | C_4(φ) |

Both bounds of each row are < cosδ/3 at φ = π, so the supplying pole is on A. The circle calculation checks the special value cos⁸((π+δ)/8) on the other branch of T_8 with upper cosine .9141 (tmp/e28circle.py: assertion block for mode 2; (π+δ)/8 ≥ π/4... see ambiguities).

**Crossing.** On A choose the first i ≥ 2 with θ_i ≥ α (θ_i = polar angle of q_i^A). Thresholds (table, tmp/e28angle.md:64-68): test 1: n = 7, α = .615 rad (angle calc) / cos α = .81 (circle); test 2: n = 7, α = .635 / cos α = .81; test 3: n = 5, α = .430 / cos α = .90. Scalar side conditions (each strict, all verified in exact arithmetic before the cover; kernel assertion blocks of e28angle.py:90-100, e28circle.py:35-55):
 (S1) 3·C_3(π − δ − α) < cosδ — hence the first pole and poles before the crossing cannot supply the support and i ≤ n − 2 (i ∈ {2,…,5} for n = 7, {2,3} for n = 5);
 (S2) 3·C_{b}(π − δ) < cosδ with b = 2 (test 2), 3 (test 1), 4 (test 3): B's poles before step j;
 (S3) test 1: 3·.77·C_6(π) < 1 [= 3·.77·27/64]; test 3: 3·.67·max(C_8(π+δ), C_6(π−δ)) < cosδ; test 2: cos θ_0 ≥ −.0199 (θ_0 = 1.59 gives cos = −.01920);
 (S4) 3(1 + cos 1.97) < 2 cosδ (justifies θ_2 ≤ 1.97 when i = 2: r ≥ cosδ/3 and r ≤ (1+u)/2).
Then at the crossing (r = r_i, u = cosθ_i, w = sinθ_i > 0):

    cosδ/3 ≤ r ≤ G_i(u)  [and r ≤ cos^i(θ/i)],     3 r C_{n+1−i}((π − δ − θ_i)_+) ≥ cosδ                      (4)

(the second is the support the suffix of A can give toward the tilted vector: n_i·v ≤ −u cosδ + w sinδ, any upper bound of G in that argument is sound), and for i ≥ 3 (previous polar angle < α so θ_i < α + π/2): r ≤ cos(θ_i − α); if (i−1)θ_i ≥ iα the angle calculation sharpens this by the factor C_{i−1}(α) (path bound r ≤ cos^{i−1}(α/(i−1)) cos(θ_i − α), tmp/e17proof.md:42-46). For i = 2: θ_i ≤ 1.97.

## v1 details (from the archive drivers; archive numbers are TARGETS)
* Driver calls (angle calculation): solve(7, 6150, 0, .77) [test 1], solve(7, 6350, 0, 1, low = 15900) [test 2], solve(5, 4300, 2000, .67) [test 3]; α in 10⁻⁴ rad = .615, .635, .430. The crossing index i runs over 2..n−2 (i = 2..5 for n = 7; i = 2, 3 for n = 5); one result line is printed per i.
* Circle calculation: cos α = .81, .81, .90 for tests 1-3; mode 0 = test 1, 1 = test 2, 2 = test 3; U = 10⁷, inverse table K = 16384; domain u ∈ [−1, cos α], r ∈ [cosδ/3, 1], (cosδ, sinδ, d) = (99, 20, 101) for test 3 (δ = 0 for tests 1, 2). Angle calculation domain: θ ∈ [α, max(1.97, α + 1.5709)], r ∈ [cosδ/3, 1], in units 10⁻⁴.
* Scalar assertions, per calculation, own α (all strict): (S1) angle: 3C_3(π − δ − α) < cosδ; circle: 3d·G_3(−c·cos α + w·W) < c·U (c = cosδ numerator). (S2) 3C_b(π − δ) < cosδ with b = 3, 2, 4 for tests 1, 2, 3 (test 3 circle: G_4(−c/d)). (S3) test 1: 3·.77·27/64 < 1; test 2: cos θ_0 ≥ −.0199 at θ_0 = 1.59 (circle: asserted directly); test 3: 3·.67·max(C_8(π + δ), C_6(π − δ)) < cosδ, with cos((π+δ)/8) ≤ .9141 checked on the T_8 branch. (S4) angle: 3(1 + cos 1.97) < 2cosδ; circle: 3(1 − cosδ) < 2cosδ (purpose not explained in the archive; keep as a sanity assertion).
* Ray support: angle calculation: cap = max(root, b·C_{n+1−i}(π − max|θ + t|)) with root = max(C_b(π − |t|), for i ≥ 3: cos(π − |t| − α), test 2: ((1 + cos θ_0)/2)·C_4(π − |t| − θ_0), else p·C_{13−n}(π − |t|)). Circle calculation: base also includes the ball (E − X)/(2E); test 2: ((1 − .0199)/2)·G_4((.0199X + |Y|)/E); for t > 2 add −X·cos α (cos α replaced by 1 if X < 0) + sin α·|Y|. The first-pole B term C_b dominates the ball term C_2 in all tests.
* Positive-side gain: i ≥ 3: Y = (w − cot α (r − u))/r, cot α = cos α/sin α; i = 2: Y = (w + √(1 − (2r − u)²))/(2r).
* Moment attempts: angle calc when h − l < .13 and b − a < .07; circle when h − l ≤ .2 and b − a ≤ .1 (any attempt rule is sound). Split rules: angle calc: if (h − l ≥ 2(b − a) and h − l > 1) or (b − a ≤ 1 and h − l > 1), split θ; elif b − a > 1, split r; else FAIL; LIFO. Circle: if h − l ≥ 2(b − a) split u, else split r.
* All three tests require x ≥ .4y on every ray (slope k ≤ .40). Slopes: angle calc 7..40 hundredths; circle list [20,24,16,28,12,32,8,36,40,6] then 7..39 not divisible by 4.

## Parameter domain (per test, per crossing index i)
Two variables: θ ∈ [α, α + 1.5709] (angle calc; in the circle calc the cosine u ∈ [−1, cosα]) and r ∈ [cosδ/3, 1]. Dimension 2; 4 (n = 7: i = 2..5) + 4 + 2 (n = 5: i = 2,3) = 10 covers in total (3 tests × their crossing indices: test 1: 4, test 2: 4, test 3: 2).

## Exclusions per box (θ ∈ [l,h], r ∈ [a,b]; strict; any one suffices)
1. Radius incompatible: a > upper bound of r at θ = l, i.e. a > cos^i(l/i) [circle calc: a > G_i(u_hi), and a > (1+u_hi)/2 when i = 2]; for i ≥ 3 and (i−1)l ≥ iα additionally a > path bound at l [circle: a > cosα·u_hi + sinα·sin_hi, i.e. r ≤ cos(θ−α)].
2. Axis rule: 3 b C_{n+1−i}(π − h − δ) < cosδ [circle: 3 b G_{n+1−i}(−cosδ·u_lo + sinδ·sin_hi) < cosδ].
3. Moment test (only tried when h − l < .13 and b − a < .07 in the angle calc; any condition is sound): see below. Else bisect: θ if (h−l ≥ 2(b−a) and h−l > 1 unit) or b−a ≤ 1 unit, else r; unsplittable (width 1 unit = 10⁻⁴ resp. 10⁻⁷) and failing ⇒ whole run FAILS.

## Section test (tmp/e28angle.md:86-147; the e17proof (6)-(8) pattern)
Central section frame (e, d) with n_i = u e + w d, form F = X + kY, k > 0 slope, N = 12∫F_-² ≤ 8M = 96∫F_+². Box excluded iff N_low > 8 M_up for some k (archive: k ∈ {.07,…,.40} in hundredths; circle: slopes k ∈ {.20,.24,.16,.28,.12,.32,.08,.36,.40,.06} ∪ {.07…,.39 not divisible by 4}; any).
* **M upper bound.** For k > 0, 1 − k cotθ > 0 (use the largest cotangent over the box): M ≤ (1 + k h_*)⁴ / (k (1 − k cotθ)), h_* = (1 − r cosθ)/(r sinθ) = (1/r − u)/w at the smallest r and the larger endpoint of θ (∂_θ h = (r − cosθ)/(r sin²θ)) (tmp/e17proof.md:62-65). **Correction** (tmp/e28angle.md:97-132, c22low): when r > u remove the triangle (x_0, H(x_0)), (1,H(1)), (1,Y) with H(x) = (1/r − ux)/w, x_0 ≥ max(0,u/r) (rounded up), and Y an upper bound of the predecessor line at x = 1: i = 2: Y = (w + √(1 − (2r−u)²))/(2r) (valid for u < 0 too, since 2r − u > |u| ⇒ √(1−(2r−u)²) < w; requires 2r − u ∈ (0,1]); i ≥ 3: Y = (w − cotα(r − u))/r (predecessor (a,b) with a ≥ cotα|b|, a ≤ 1, r ≤ au + bw; if r > u then b > 0; its upper line (1 − ax)/b ≤ (w − cotα(rx − u))/r). Subtract (1 − x_0)(H(1) − Y)(A² + B² + C² + AB + AC + BC) with A,B,C the three F-values at the vertices (lower bounds, ≥ 0), only when Y < H(1) and the sign conditions hold (programs "certify sign and domain conditions" first). The circle calculation applies it only when its vertices have F ≥ 0 and 2a > ... as the kernel does; if conditions fail, no subtraction.
* **N lower bound.** Rays w(t) = (−cos t, sin t) (angle calc: t = −1.56, −1.52, …, 1.16, step .04, 69 rays, determinant sin(.04) rounded down; circle calc: ((N²−j²), 2Nj)/(N²+j²) with N = 42, j = −43..27, i.e. (−X,Y)/E). Radius of the ray = 1/D(V) with D = max of: (a) early poles: root and first poles of both arms (ball diameter [0,e]): C_2(φ) = (E−X)/(2E) [circle form], and B's poles before step j: C_{b}(φ) (b of the table), each as G/C of φ = π − |t|; (b) for i ≥ 3 the poles 2…i−1 of A, polar angle ≤ α: max(0, cos(φ − α)) ≤ −X·c_α + sinα·|Y| over E (circle, X ≥ 0; replace c_α by 1 when X < 0); (c) B's suffix from the table (e.g. .77·C_6(π − |t|)); test 2: ((1 + cosθ_0)/2)·C_4(π − |t| − θ_0) [circle: ((1−.0199)/2)·G_4((.0199 X + |Y|)/E)]; (d) A's crossing pole and suffix: b·C_{n+1−i}(β(t)), β(t) = max(0, π − max(|l+t|, |h+t|)) [circle: b·G_{n+1−i}(z/E) with z = −X(l_u or h_u) + Y(S or s) the projection upper bound over the box in cosine u and sine]. Radius rounded DOWN, ≤ 1/D; an artificial lower bound D ≥ 1/8 is not needed here. Triangles: det × ρ_{j−1}ρ_j (b_{j−1}² + b_{j−1}b_j + b_j²) with b_j = ρ_j(cos t_j − k sin t_j) ≥ 0 (X − kY form: the kernels assert x ≥ .4y for every ray so that all F-values are ≥ 0 for k ≤ .40).
* Check: archive requires M > 0 (assertion) after correction.

## Expected outcome (tmp/e28angle.md:171-175; archive TARGETS)
| test | angle calc: radius leaves / moment leaves / least N/M | circle calc: radius leaves / moment leaves / least N−8M (10⁻⁷) |
|---|---|---|
| 1 | 237 / 2058 / 8.00004311 | 226 / 2538 / 413 |
| 2 | 227 / 577 / 8.00051574 | 188 / 595 / 5204 |
| 3 | 166 / 277 / 8.00145165 | 132 / 213 / 88766 |
The drivers print one line per crossing index i; whether the md table is the total over i or the last line is NOT settled by the text (open, see Ambiguities 6): the prover should print per-i figures and the total, and compare orders of magnitude only.

## Citations
tmp/e28angle.md:10-17 (claim), 19-84 (crossings, thresholds table), 86-147 (positive/negative integrals), 149-182 (replays and table); tmp/e28angle.py:6-120 (domain, evaluate, solve), :121-127 (the three calls); tmp/e28circle.py:9-22 (inverse table), :35-132 (local, fan, probe, cover), :136-138 (modes); tmp/e17proof.md:19-46, 50-77.

## Ambiguities
RESOLVED (v1): (1) α thresholds: each calculation uses its own (angle: .615, .635, .430 rad; circle cos α: .81, .81, .90) and must satisfy (S1)-(S4) with its own α; a prover may pick any α satisfying (S1) and its crossing logic. (2) Tilt sign: both calculations bound n_i·v ≤ −u cosδ + w sinδ (conservative); use the upper bound. (3) Rays: any fan is sound; circle calc uses j = −43..27, N = 42. (4) (S4) role: θ_2 ≤ 1.97 when i = 2 (e28angle.md:83-84). (5) The special value cos⁸((π+δ)/8): any exact outward evaluation suffices.
OPEN: (6) whether table counts are totals over i (settle by running or by the md author); (7) purpose of the circle's (S4) variant 3(1 − cosδ) < 2cosδ; (8) a prover should not expect equal counts.

## Negative controls (expected FAIL; structural)
1. Raise the short threshold .77 to .90 in test 1 (or .67 to .85 in test 3): cover must FAIL by width.
2. δ = 0 in test 3: (S3) 3·.67·cos⁸(π/8) exceeds cosδ: rejected before the cover.
3. Drop the first-pole correction: more splits, possibly failure; drop the axis rule: failure.
4. α = .30 must violate (S1) (3cos³(.9472) > 1); α = .70 still satisfies it (.968 < 1) but then the later cover must be re-verified.
5. Use k outside (0, 1/cotθ): skipped, not accepted.
6. Accept at N_low = 8M_up: must be treated as not excluded.
