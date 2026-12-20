# COMMON_chord48: the sheared axial-chord section test for the temporary fourth long pivot (h42M, h42N, h42Q, h42R)

Shared by `h42M.md`, `h42N.md`, `h42Q.md`, `h42R.md` and referenced by `h42bridge.md`. Master texts: `tmp/h42chord.md` (L_4 with S_3) and `tmp/h42bridge.md` (L_4 with S_2). Kernels read as text only: `tmp/h42M.c`+`tmp/h42M.py` (primary, L_4+S_3), `tmp/h42N.py` (independent pure-integer replay, L_4+S_3), `tmp/h42Q.c`+`tmp/h42Q.py` (primary, L_4+S_2), `tmp/h42R.py` (independent replay, L_4+S_2). This test is NOT the tilted-meridian test of `COMMON_meridian48.md`: the section plane is spanned by a sheared axis J and the transverse D, the measure is ξ = x + ε y, and the negative moment is obtained from verified chord end-heights at a grid of times. No code is reproduced; all formulas are re-typed in our own words.

## 0. What is refuted and how the box is split

Hypotheses of the box: u_2^L, u_3^L ≥ 2/3 (so L_4 is the long pivot, `h42radius.md`), the short pivot is S_3 (u_2^S ≥ .8; h42M/N) or S_2 (u_2^S < .8; h42Q/R), the long arm supplies support ≥ 1/3 toward −e, centred body. The azimuth s = ½|v_L+v_S| has z = s² ≤ .08 (tmp/z41middle.md final section closes s ≥ .282, `z41ko.md`). Pivot boxes (b = cosine, a = normalised radius a = r/G_i(b)), common to the four runs unless stated:

| side σ | pivot | b | a |
|---|---|---|---|
| +1 (long) | L_4 | [−.197, .666667] | [.80, 1] |
| −1 (short) | S_3 (h42M/N) | [−.20, .80] | [.78, 1] |
| −1 (short) | S_2 (h42Q/R) | [0, .80] | [.78, 1] |

(The kernels assert b ∈ [−.2,.8], a ∈ [.78,1], z ∈ [0,.08] globally; the long box sits inside; `tmp/h42chord.md:"方位和参数"`, `tmp/h42bridge.md:"证明"`.) The z-range [0, .08] is cut into four bands of width .02. In each band the two sides are certified SEPARATELY, each over its OWN box tree in (b, a, z) restricted to the band, with a threshold T_band:

    short side: lower bound of (N_S − 8·M_S) > + T_band   (strict)
    long  side: lower bound of (N_L − 8·M_L) > − T_band   (strict)

Their sum is then strictly positive over the whole box, i.e. N − 8M > 0, contradicting the centring inequality N ≤ 8M of the section (tmp/h42chord.md "质心与负测量值截线"; section lemma tmp/a22separate.md). T_band is any real split (archive values in each item file). The sum of the two reported lowest budgets is the archive TARGET margin.

## 1. Geometry

Orthonormal frame e, D, F. A pivot pole is r·n with, for σ = +1 (long) and σ = −1 (short),

    n = b e + w(σ c D + s F),   w = √(1−b²),  c = √(1−z),  s = √z,
    J = e + β s F,   v = n·J = b + β z w,   d = σ n·D = c w  (> .57 on the domain).

Shear constants: L_4+S_3: β = .85, ε = .24, time end T_end = 2.22; L_4+S_2: β = 1, ε = .25, T_end = 2.28. The section is the central plane through 0 spanned by J and D; points are X = xJ + yD; the measure is ξ = x + εy and the map (x,y) → (ξ,y) has unit Jacobian. With W(ξ) the length of the feasible y-interval:

    N = 12 ∫_0^∞ t² W(−t) dt ≤ 8M = 96 ∫_0^∞ ξ² W(ξ) dξ.

A strict lower bound for N − 8M is obtained as N_L + N_S − 8(M_L + M_S) where the long arm bounds the feasible chord from one side of the axis line and the short arm from the other, and the roles are described in §2-§3. Both are valid for every point of the box, with the pole parameters (b, a, z) of each side ranging over its own box.

## 2. Negative measure: verified chord end-heights at time nodes

Time nodes t_i = i·Δt, i = 0..N_t. Primary kernels: Δt = .06, N_t = 37 (L_4+S_3, T_end = 2.22) resp. 38 (L_4+S_2, T_end = 2.28). Independent replays: N_t = 30 (Δt = .074 resp. .076). Points on the line ξ = −t: X_σ(t,h) = (−t − σεh)J + σ h D, h real (may be negative).

* **Early-pole ball.** All poles before the pivots lie in the ball with diameter [0, 1.335 e] (tmp/h42radius.md). On the line, with x = −t − εy, a point is certified inside this ball's half-space only if 1.335(√((1+.08β²)x² + y²) + x) < 2 (strict), for −B_S ≤ y ≤ B_L with B_L = 1.75 and B_S = min(1.82, 1.14 + t/2); the left side is convex in the strip so checking t = 0, 1.36, T_end suffices (the archive's three-point check; the weights .08 stand for (the maximum of β²z)). The root row holds since x ≤ .25·1.82 < 1.
* **Support test at a point X** (norm bound m ≥ |X|, scalar-product bound p ≥ n·X, radius upper bound r_hi): the pole and its next j−1 successors have support at most r·|X|·G_j(n·X/|X|); the point is infeasible (a violated half-space exists) if r_hi·m·Ĝ_j(min(1, p/m)) > 1; it is "passed" (certified feasible for the arm) when r_hi·m·Ĝ_j(min(1,p/m)) ≤ 1 (the perspective of G_j is increasing in the norm for fixed scalar product, so m, p may be upper bounds). A nonpositive support imposes nothing. Orders: short arm j = 2 (and j = 3 for L_4+S_2), long arm j = 4 and j = 5. Ĝ_2 exact, Ĝ_4(t) = (3m + p + 2·√(2m(m+p)))/8 in homogeneous form (closed form of G_4), Ĝ_3, Ĝ_5 by upper tables at multiples of 1/8192 (as `COMMON_meridian48.md` §3.3; arguments rounded UP, values rounded UP and +1 unit).
* **Verified heights.** For every time node and side, the "height" is the largest value of h in the allowed strip that has been verified by the support test:
  short side (σ = −1): strip [−B_L, B_S]; first verify the end h = −B_L; if it fails, the whole node (hence the leaf) is BAD (leaf not certifiable, split further). If the top B_S verifies, take it; otherwise bisect with 50-unit (5·10⁻⁵) resolution maintaining a verified lower end and take that. Long side (σ = +1): strip [−B_S, B_L], first verify −B_S, same bisection. Any verified height (not the exact maximum) is sound.
  Heights computed: short side base heights S_i with j = 2; target heights for L_4+S_2 additionally with j = 3 (T_i). Long side base heights P_i with j = 4 and target heights H_i with j = 5.
* **Radius upper bounds.** r = a·G_i(b): G_4(b) = (1+√((1+b)/2))²/4 for L_4 and the cubic closed form for S_3 (4g³ − 3g = b, G_3 = (b + 3g)/4); G_2(b) = (1+b)/2 for S_2. Extra caps from the predecessor floors (tmp/h42chord.md "方位和参数", tmp/h42bridge.md "证明"): L_4 (predecessor cosine floor 2/3, h42M/N): if b_hi ≤ .43, r ≤ .88751·(2b + 2.236068 w)/3 [G_3(2/3) ≤ .88751, cos(θ−α) formula]; L_4 with L_3 floor .74 (h42Q/R): if b_hi ≤ .554, r ≤ .912438·(.74b + .672607 w); S_3 (floor .8): if b_hi ≤ .56, r ≤ .9·(.8b + .6w). Replays use the same constants through exact rational assertions.

### 2.1 Weighted-secant lower bound for N
Let ω_i ≥ 0 be the integral weights of 12∫_0^{T_end} t² h(t) dt for the piecewise-linear interpolant through nodes i: ω_i = Σ over the adjacent pieces of Δt·(6t_i² ∓ 4t_iΔt + Δt²) (minus for the rising piece, plus for the falling piece; end nodes have one piece). The long arm's true last row (the eighth pole) is fixed over the box: if its coefficient on D − εJ is nonpositive then the verified end −B_S certifies it for all larger heights and the long-side chord height at node i is V_i = P_i; otherwise the row gives an affine upper bound ℓ(t) on the height with ℓ(t_i) ≥ H_i (the long arm's 5-test height) and V_i = min(P_i, ℓ(t_i)). With L_j the straight line through (t_j, H_j) and (t_{j+1}, H_{j+1}) for j = 0..N_t−1 (extended over all t):

    N_L := Σ ω_i V_i  ≥  min{ Σ ω_i P_i ,  min_j Σ ω_i · min(P_i, L_j(t_i)) }.

(Proved in tmp/h42chord.md "同一末行的加权割线下界": convex combination of the two extreme secants; no monotonicity of slopes needed.) The kernels compute exactly this right-hand side as the long-side N. The short side needs the same secant minimum only in L_4+S_2 (target heights T_i from the j = 3 test, both sides run the secant minimum there: kernel `neg()` of h42Q has no `if(side==1)` guard; h42R uses the same pattern with its third-order table); in L_4+S_3 the short side is N_S := Σ ω_i S_i (no secants). A negative total width is still a correct lower bound (the argument allows opposite-sign ends). Units: N in 10⁻⁶ (primary) or 10⁻⁸ (replays), floor of Σ(·)·Δt/U³ using 128-bit sums.

## 3. Positive measure

M_σ = 12∫ over the chord positive part. Subdivide x ∈ [0,1] into N_x equal segments (N_x = 25 primary, 20 replay). For each node x_k the feasible height h = σ y ≥ 0 is bounded above by

* **Pivot row:** h ≤ (1/r_lo − x v_lo)/d_lo (numerator positive since v ≤ .8 + β·.08 < 1; at the nodes with rounding as in §6),
* **Predecessor row** (optional lower line; defined only if r_lo² > max(0,b_hi)² + z_hi·w_hi²): with a tangent triple (B_p, D_0, C_0) of the predecessor envelope A_{i−1}(t) = √(1+t²)/G_{i−1}(t/√(1+t²)) (convex, A_{i−1}(B_p) > D_0, A'_{i−1}(B_p) > C_0, rational checks in the replay constants): for δ from the list {0, .03, .07, .125, .2, .35, .6, 1, 1.8, 3, 5} (primary; the replay uses {0, .025, .055, .1, .15, .225, .32, .5, .8, 1.3, 2.2, 3.5, 5.5}), set p = (1+δ)/r (rounded up for the numerator choice; (1+δ)/r_hi when the sign of b_hi calls for it), X = p·b − x, R = D_0·δ − B_p·X, W = max(p w_hi − βx, βx − p_low w_lo). If X ≤ C_0 δ, R > 0 and R² > z W² then h_* = p·d − √(R² − zW²) (clamped at ≥ 0) is a valid upper bound of the feasible height at x (tmp/h42chord.md "正测量值的两个上界": the point Y = xJ + σ h_* D violates the predecessor's half-space). The minimum over valid δ is used at each node. Both end values bound the SAME affine line in x (the predecessor row is affine), so connecting the end values is valid.
 Tangent triples: long arm with predecessor L_3 of cosine floor 2/3: (B_p, D_0, C_0) = (.8944, 1.5118, .5093) (L_4+S_3), and (1.100195, 1.629419, .625987) for L_4 with floor .74 (L_4+S_2); short S_3 with predecessor S_2 floor .8: (1.333, 1.8516, .6665) (both pairs).
 **Short side of L_4+S_2 (pivot S_2):** the predecessor row is replaced by the first-pole row: with q_1 the first pole, R = 2q_1 − e has |R| ≤ 1 and R·n ≥ 2r − b ≥ τ := a_lo + (a_lo − 1)·b_hi (a lower bound; need 0 < τ ≤ 1 and τ² + d_lo² > 1). For a node x choose the largest h from a verified list such that, with P ≤ n·Y (P ≥ 0, rounded down) and Q ≥ |Y|² (rounded up) for Y = xJ − hD, the two conditions τP ≥ 2 − x and (τP − 2 + x)² ≥ (1 − τ²)(Q − P²) hold; then q_1·Y ≥ 1 and h bounds the feasible height. The kernel finds the least such h by integer bisection between 0 and pole-height+.1 (returns infeasible-for-correction if the top fails); the replay solves the quadratic.
* **Integral over a segment** [x_k, x_{k+1}] with end heights H_k, H_{k+1} (≥ 0, linear interpolation): long side (σ = +1)

      12∫(x+εh)_+² dh dx  =  (4/ε)·∫ [(x + εH(x))³ − x³] dx = Δx·[ (L+H')(L²+H'²) − (x_k+x_{k+1})(x_k²+x_{k+1}²) ]/ε,

  with L = x_k + εH_k, H' = x_{k+1} + εH_{k+1} (both ≥ 0 since x ≥ 0); the formula uses that ∫ of the cube of an affine function over a segment is Δx(a+b)(a²+b²)/4. Short side (σ = −1): the same with x − εh; the cube of the POSITIVE part: if a and b are the end values of x − εH and both ≥ 0 use the cube formula, if one is negative, the positive-part integral is max³·max/(max − min)-scaled (exactly b⁴/(b−a) per unit in the (a+b)(a²+b²) normalisation); use a LOWER bound for the positive-part integral because M needs an upper bound (the kernel rounds the end values f = x − εh DOWN). Per segment the kernel takes the minimum of the pivot-row value and (when both end heights are valid) the predecessor-row value.
* **Long-side tail x < 0:** only the long arm contributes; exact integral on the region bounded by the pivot row: ε³·H_0⁴/(1 − ε v/d) where H_0 = pivot-row height at x = 0 (=1/(r d)), v and d at their worst ends; the denominator is positive (v < 1, d > .57) — kernel uses the denominator (1 − ε·v_hi/d_lo) with v_hi>0 treated by the sign of the interval; any valid upper bound is sound.
* M_σ values are rounded UP; M_up(box) is computed per side; the identity of §0 sums sides.

## 4. Box trees

For each (band, side) a depth-first tree on the (b, a, z) box: bisect the longest side by weights (b, a, z) = (4, 5, 14) (primary; replays use (4, 6, 12) on (B−b, A−a, Z−z)) at integer midpoints; minimum width `step` = 100 millionths (10⁻⁴; the replays stop splitting when the box score is at most 5000 in 10⁻⁸ units, see `h42N.md`); node limit 900,000 (h42M), the replay's own limit 500,000; leaf kinds: **infeasible** (r_hi < r_lo after the caps), **integral** (budget_σ > ∓ threshold strictly), **unsplittable failure** (run fails). Identity nodes + 1 = 2·(infeasible + integral leaves). The two sides are separate trees (so counts per side).

## 4b. Units, thresholds and the certificate (v1, resolved)
* Unit normalisation: N is the real number 12∫t²W(−t)dt and M the real number 12∫ξ²W(ξ)dξ (so the section test reads N − 8M > 0); the kernels store N − 8M as an integer in 10⁻⁶ units (primary M, Q) or 10⁻⁸ units (replays N, R). "T_band" in the item tables is the real threshold in the same real units (e.g. 37.30 = 37,300,000 kernel units); a printed least budget 37300372 means 37.300372 and exceeds T by 372 µ. Equivalent: thresholds are goal = 37.30 + .85 j for M and N (j = 0..3 = z-band index; the table's 37.30, 38.15, 39.00, 39.85), 35.80 + .43 j for Q, 36.00 + .50 j for R.
* Certificate: for each band, per side, a tree whose every integral leaf has budget strictly above ±T (S side > +T, L side > −T). Only inf_S + inf_L > 0 matters: the margin of a band is minS + minL (least S budget minus T plus least L budget plus T); T may be ANY real in (−inf_L, inf_S). The archive margins (µ): M 373, 293, 1229, 210; Q 6, 322, 209, 1781; N (1e-8) 69967, 69698, 126722, 74723; R (1e-8) 6463, 10737, 16999, 8926. The first-band Q margin of 6 µ is 6e-6 in real units: with kernel integers it is 6 units, so every comparison must be exact on integers (no floats, rounding as in §6).
* Fixed constants (primary): NT = 37 (M) / 38 (Q) time segments of 60000 units (T_end = 2.22 / 2.28), NX = 25 positive-side segments, height grid and tables 1/8192, bisection resolution 50 units (5·10⁻⁵), box weights (4,5,14), step 100 (10⁻⁴), node limit 900,000 (replays: weights from scores (4(B−b), 6(A−a), 12(Z−z)), fail if the best score ≤ 5000 in 10⁻⁸ units, node limit 500,000).
* Strictness: the primary verifies a height with strict "support < 1"; the replay uses ≤. Strict is only conservative. Feasibility of a point (support ≤ 1) may be non-strict because only an upper bound of the feasible set is needed; the DECIDING comparisons (leaf budget vs T, margin > 0) must be strict.
* Short-side first-pole row soundness (h42Q/R `short_height`): with τ = a_lo + (a_lo − 1)·b_hi (need 0 < τ ≤ 1 and τ² + d_lo² > 1), a height h is accepted when val > 0 and val² ≥ (1 − τ²)(Q − P²) hold; the least such h found by bisection (resolution 10) is an upper bound of the feasible height because the accepted inequality is affine in h between the verified height and the pivot cap, and beyond the verified height the pivot row applies. Non-strict inequality is acceptable there for the same reason.
* Ball guard (rational check at t = 0, 1.36, T_end): 400/267 − x > 0 and (400/267 − x)² > y² + x²(1 + β²·.08) (400/267 = 1/.6675 is the 1.335 ball: 2/1.335 rounded); this is the algebraic form of the early-pole ball of §2.
* Search sides: long uses strips y ∈ [−B_S, B_L] with target order j = 5, base j = 4; short in M/N uses j = 2 only (no secants); short in Q/R uses base 2, target 3 with the secant minimum on both sides.

## 5. Check values
Each item file lists the archive's table: per band and side: nodes, infeasible leaves, integral leaves, least budget. The quantity "least budget" is the minimum leaf budget, in 10⁻⁶ (primary) or 10⁻⁸ (replay). Budget sums per band give the stored margins (373, 293, 1229, 210 and 6, 322, 209, 1781 millionths), which are the lf48d data-level confirmations (`../lf48d/README.md` G7).

## 6. Rounding summary
Heights are only verified values (a lower verified end is sound for the chord width). Weights ω_i exact. M, radii, supports, norms: UP. Thresholds, comparisons STRICT. Square roots by integer isqrt and certification by squaring.

## 6b. Negative controls (v1, labelled)
Must FAIL (arithmetic): (M1) the certificate check with a synthetic pair of least budgets minS + minL = 0 exactly must fail (strict). (M2) the ball guard evaluated at x = 400/267 must be rejected (strict). (M3) a short_height call with τ² + d_lo² = 1 exactly must be refused.
Regression guards (not math-forced): shifting a band threshold changes only how the trees split, not the truth of the theorem, so "raise T by more than the margin and expect failure" is NOT a forced failure (the tree may refine); use it only as a guard that the budgets are near those of the table. Other guards: ε = .24 with β = 1 (mismatched shear), long box b up to .8, dropping the predecessor or first-pole rows.

## 7. Ambiguities common to the four items
1. The pole box for S_3 in h42M/N is [−.2,.8] but z41meridian-derived lower limit "u_3^S > −.20" is proved by the turn rule at b = −.2 (tmp/h42chord.md "方位和参数"; tmp/h42N.py constants `S3 axial cosine > −.2`).
2. The thresholds T_band are only mutually consistent per kernel; do not mix primary and replay values.
3. Primary and replay differ in node counts (grid, tables, δ-lists, splitting priority); equality of counts is not expected.
4. Time-grid ends 2.22 / 2.28 are fixed by the strip-and-ball checks at t = 0, 1.36, T_end; the md only states the end values for the checks, the kernels use 37/38 equal steps (N_t·Δt = T_end exactly: 37·60000 = 2.22·10⁶, 38·60000 = 2.28·10⁶).
5. `tmp/h39domain.md` and `tmp/s41domain.md` (support formula; derivative facts for A_{i−1}) were read for the justification; the item files cite them where the kernels rely on them.
