# COMMON_meridian57: the two-pivot section-moment machinery on the 5+7 tree

Shared by `e28angle.md` (its angular variant borrows §2, §3, §6), `e28high.md`, `c28four.md`, `l26azwide.md`, `l26short.md` (upper cutoff and large alignment). It is the 5+7 counterpart of `../spec66/COMMON_meridian.md`; everything that is identical there is referenced, not repeated, and every difference is flagged "DIFF". The three-dimensional tests (volume, inclined plane) are in `COMMON_sections3d57.md`; the scaled 3-D moment test is in `COMMON_moment57.md`. Statement only; no archive code is reproduced. Citations are `member:line` into `proof-data.zip` (members `tmp/…`).

## 0. What a certificate refutes

A **hypothetical body** is a bounded solid {X : q·X ≤ 1} cut out by a unit root e = q_0 and two chains, the long arm L = (q_1^L..q_7^L) and the short arm S = (q_1^S..q_5^S), nonzero poles q_i = r_i n_i (|n_i| = 1, r_i > 0, u_i = e·n_i), with the weak comparisons q_{i-1}·q_i ≥ r_i² (ties allowed; boundary contact is NOT excluded), whose uniform volume centroid is 0. Every theorem in this folder shows that no such body has its parameters in a given closed region. Each leaf of a cover is a contradiction with centring. Hypothesis H_L ("some long pole has e·q ≤ −1/3") is part of the claims of `e28angle`, `e28high` (and is how `lf57` uses them); it is noted per file where it enters the proof (it is used ONLY in the axial test §3 and in the first-crossing arguments).

Normalisations. G_j(u) = cos^j(arccos(u)/j), C_j(α) = cos^j(α/j) (0 ≤ α ≤ π). G_1(u) = u, G_2(u) = (1+u)/2, G_3(u) = z³ with 4z³−3z = u, z ∈ [1/2,1], G_4(u) = (1+√((1+u)/2))²/4 = 3/8 + u/8 + (1/2)√((1+u)/2) (tmp/e28high.md:98, l26eps57.md:91), G_j(T_j(t)) = t^j for t ∈ [cos(π/j),1]. All G_j are increasing and concave on [−1,1]. Normalised radius of the pole of index i: a_i = r_i / G_i(u_i) (≤ 1 for i ≥ 2 by the Jensen/log-cos argument, tmp/e28high.md:20-26; a_{i,j+1} ≤ a_{ij}).

## 1. Chain supports and the early ball (DIFF: arm lengths 7 and 5)

**Suffix order.** For a pivot pole q_i = r n on an arm with n_arm poles put j = n_arm − i + 1. Then every pole q_i,…,q_{n_arm} satisfies q·V ≤ r‖V‖ G_j(n·V/‖V‖) for every V ≠ 0 (spherical triangle inequality, equal turns, concavity of log cos, padded with zero turns; tmp/e28high.md:73, l26azwide.md:14-18). Table:

| pivot | L2 | L3 | L4 | S2 | S3 |
|---|---|---|---|---|---|
| suffix order j | 6 | 5 | 4 | 4 | 3 |
| normalisation of the pivot radius | G_2 | G_3 | G_4 | G_2 | G_3 |

(DIFF with spec66: orders were 5 and 4 for second and third pivots of 6-pole arms.) Collision to watch: L4 and S2 both have order 4 but different normalisation (G_4 vs G_2); the archive tags L4 with a separate identifier (tmp/e28high.md:99-100; e28four.py:50). A prover must carry the normalisation index apart from the order.

**Early poles.** Every pole before the pivot of its arm, and the root, lies in the ball with diameter [0, κe] (a pole of radius r and axial cosine u is in it iff r ≤ κu); its support in direction V is ≤ κ(e·V + ‖V‖)/2. Admissible κ (values the archive proves and uses, each rounded UP):
* both pivots are second poles (S2/L2): κ = 1 (the only earlier pole is the first pole);
* a third pivot whose predecessor second pole has cosine ≥ W_2: κ ≥ (1+W_2)/(2W_2): 1.125 (W_2 = .8, e28high.md:81-84, l26short.md:30), 1.0376 (W_2 = .93, here only through spec66);
* a fourth pivot with third-pole cosine ≥ W: κ ≥ (2+W)/(3W): 1.17 for W = .8 (e28high.md:84-88; (.978)³ < 1.17(.8) checked), 1.131 for W = .86 and 1.175 / 1.1746 for W = .7926 (c28four.md:74-77);
* long third pivot (l26azwide, l26eps57, l26short): 1.301 (second pole cosine ≥ 4/√41, κ ≥ (1+d)/(2d) at that cosine, l26azwide.md:18).
In c28four an extra common term max{G_3(z), κ(1+z)/2} replaces the early term (`c28four.md:34-44`; `COMMON_sections3d57.md` §2).

**Support floor.** Rays of every test use inner radius ρ(V) = 1/max(H(V), 1/8): the "artificial floor" 1/8 on the support (tmp/c27four.md:214-219). Any smaller positive radius is sound; the floor only bounds integers. It does NOT interfere with the axial test (the true support at −e of the early poles is ≤ 1/8).

## 2. Computing upper bounds of G_j (all outward)

Any upper bound is sound; the archive uses two independent ways, a prover may use either (or exact integer arithmetic of its own):
* **tangents**: for h ∈ (cos(π/j),1], D_h = h^{j-1}/U_{j-1}(h), A_h = D_h U_{j-2}(h): G_j(l) ≤ A_h + D_h l on [−1,1]; for the perspective ‖V‖G_j(z/‖V‖) ≤ A_h‖V‖ + D_h z, monotone in both arguments (positive A_h, D_h). Archive tables: slopes rounded down, intercepts up plus one unit. New tangents needed here: G_6 (tmp/l26azwide.md:26-30): for t > √3/2, D = t⁵/(32t⁵−32t³+6t), A = D(16t⁴−12t²+1); G_3: D = 1/(4−1/t²), A = 2tD for 1/2 < t ≤ 1 (tmp/l26short.md:32; c26four.md:189-190: z²(2z+v)/(4z²−1)).
* **inverse Chebyshev**: round the argument UP to a multiple of 1/8192 (or 1/16384, 1/32768 per run), find h ∈ [cos(π/j),1] with T_j(h) ≥ rounded argument by integer bisection (check at the integer level; floating guesses only propose), return h^j rounded UP. For j = 3 the monotone branch starts at 1/2; for j = 4 at cos(π/4); starting integers must be ≥ cos(π/j) (e28high.py:14-18: 500000, 707107, 809017, 866026; e28circle.py:12 uses 7071068, 8090170, 8660255, 9009690 at scale 10⁷).
* **closed forms**: G_2, G_4 as in §0; G_3 by integer solution of 4z³−3z = u with outward rounding of (u+3z)/4 = z³ (tmp/e28high.c box-definition routine: "upper": z rounded up, "lower": rounded down).
For a pivot with normalised radius in [a_lo,a_hi] and cosine in [c_lo,c_hi] the radius interval is [a_lo G_i(c_lo), a_hi G_i(c_hi)] (G_i increasing); the sine interval is [√(1−max(c_lo²,c_hi²)), √(1−m²)], m = max(0, c_lo, −c_hi), upper rounded up.

## 3. Axial test (strict)

Centring gives −D/3 ⊆ D (tmp/e17proof.md:31), hence the polar contains −e/3 and some pole q has −e·q ≥ 1/3. Early poles give ≤ 1/8 toward −e, so the pole is at or after a pivot.
* **long-only variant** (hypothesis H_L; `e28high`, `e28low`): box excluded iff 3·r_hi(A)·G_{j_A}(−u_lo(A)) < 1 for the long-arm pivot A (strict; tmp/e28high.md:74-75; kernel exclusion first line).
* **union variant** (`c28four`, `l26azwide`, `l26short`; no arm is assumed to carry the pole): excluded iff the same inequality fails for BOTH pivots (strict for each).
(The kernels also impose, as an extra exclusion, r_lo > its radius cap, see §4.)

## 4. Radius caps from the predecessor comparison

A pivot of index i ≥ 3 has all earlier cosines from step two on at least some cut W (a stated hypothesis of the run: .8 in `e28high`, .86 / .7926 / .75 in `c28four`/`c28extra`, .8 in `l26short`). Write u, w = √(1−u²) for the pivot cosine and sine. Comparison with the predecessor (cosine t ≥ W, radius ρ_pre(t)) gives the exclusion

    r ≤ max_{W ≤ t ≤ 1} ρ_pre(t) · (u t + w √(1−t²))_+ ,

with ρ_pre(t) = (1+t)/2 for a third pivot (G_2 bound of the predecessor second pole), ρ_pre(t) = (2+t)/3 (tangent at 1 of G_3(t)) for a fourth pivot (tmp/c28four.md:55-62, l22right.md:43-50, l26short.md:20-24), and, as a weaker but simpler variant with ρ_pre ≤ 1, r ≤ W u + √(1−W²) w valid for u < W (tmp/e28high.md:76-78; kernel: strict exclusion r_lo > u_hi·W + w_hi·√(1−W²) rounded up). For the fourth pivot additionally r ≤ G_4(u) ≤ (3+u)/4 and, when the maximum is at t = W (derivative test), r ≤ ((2+W)/3)(Wu + √(1−W²) w)_+ . The right-hand side is evaluated by any valid upper bound (value at t = W under a derivative-sign test; 32 or 48 sub-intervals of t with endpoint rounding; the archive's tangent forms). A box with r_lo > the bound is excluded (strict): r_lo = bound is NOT excluded.

Valid range of the turn argument: for third pivots after a second pole of cosine ≥ W the turn bound needs u ≤ cos(3·arccos(W)/2)-type thresholds: 2u² − 1 < 4W³ − 3W (u ≤ .569 for W = .8, tmp/l26short.md:20-23). Outside that range use the weaker bound r ≤ G_3(u).

Second pivot: r ≤ G_2(u) = (1+u)/2 always (a_2 ≤ 1) and r ≥ (40/57)G_2 (e17prefix), cf. the ranges in each file.

## 5. The pivot-plane test (section moment lemma)

Verbatim `../spec66/COMMON_meridian.md` §3 with these facts: central plane through e and the transverse direction of pivot p; form F = X + tY (t > 0); body ⊆ {X ≤ 1}; pivot p gives Y ≤ (1/r − uX)/w; opposite pivot q (γ = a·b′ < 0) gives the extra cut with P = R f (axial coordinate), B = −R z γ. Lemma (centred body; `../../centring_ineq`): N = 12∫F_-² ≤ 8M = 96∫F_+². A box is excluded when N_low > 8 M_up (strict).

M upper bound (unchanged): with w − t u > 0,

    M ≤ (1+T)(H + 1/t)(1+tH)² − S,   H = (1/r − u)/w,   T = t/(r(w − tu)),

and S the opposite-cut triangle: extent 1 − t/(tP+B), height V = 1/t − (1−P)/B, S = extent · V · (tV)² when γ < 0, tP+B > t, B > 0 (tmp/c17baseline.md:75-92, 189-196; kernel agrees). Lower bounds of P, B, r; upper bounds of H, T. Further subtractions §6.

N lower bound: rays (−X_j, Y_j)/E_j of a fan, radius ρ_j = 1/max(H(V_j), 1/8), triangle contribution det_{j-1,j}·ρ_{j-1}ρ_j(b_{j-1}² + b_{j-1}b_j + b_j²) with b_j = ρ_j (X_j − tY_j)/E_j ≥ 0 (triangle dropped if an endpoint value is negative). Fans: archive's FIRST kind uses the square of half-side D (D = 21 in c28: rays (x,D), x = 0..D−1; (D,y), y = D..−D+1; (x,−D), x = D..−3D/4; the loop on x stops at negative x for inclined planes), SECOND kind uses the rational circle directions ((N²−i²)/(N²+i²), 2Ni/(N²+i²)) with N = 30 and i = 30,…,−45 (e28 meridian), N = 36 (i = 36..−36; spec66), N = 42 (e28angle circle, i = −43..27). Consecutive determinant: exact (square) or rounded DOWN (circle). Slopes t: any positive rationals, one success suffices; archive lists: e28 circle {.25,.19,.31,.12,.37,.06,.44,.53,.65,.03}; c28 {.20,.29,.12,.35,.06,.03,.42,.52}; l22right-style {.18,.24,.12,.32,.07,.42,.15,.27}.

Both arm orders are tried (plane of p with q projected, then plane of q with p projected). Projection of q into the plane of p: pole q = R(f e + z b′) ⇒ in coordinates (X,Y) the row (Rf, Rzγ); the out-of-plane component is ignored in the support (use γ interval endpoints by the sign of the multiplying coordinate: for a ray with y ≥ 0 use the upper endpoint of γ z, y < 0 the lower; archive: p = ⌈γ_hi · (sine bound chosen by sign)⌉, q = ⌊γ_lo · (...)⌋).

## 6. Corrections to M (optional; each only strengthens)

Any of them may be dropped (the box is then simply less likely to close); all are valid only under their stated conditions (otherwise skip).

**6.1 First-pole correction at a second pivot (c22low, tmp/c22low.md; e17prefix.md:15-100).** Pivot n = u e + w v, q = r n, 0 ≤ ... (also u < 0, see e28low.md:36-58), plane transverse unit D with g = v·D > 0 (own plane g = 1; opposite pivot's plane g = −γ and tilt −t). Require r > u, δ = √(1−(2r−u)²) < g w (radical real since 2r ≤ 1+u). The first-pole line satisfies, at x = 1, H_1(1) ≤ Y_* = 2(r−u)/(gw − δ) = (w+δ)/(2r) · (1 + w(1−g)/(gw−δ)) (any of the equal forms; take the minimum of the two rounded forms), and H_1(x) ≤ H_2(x) = (1/r − ux)/(gw) for x ≥ x_*, x_* = (u+η)/(r(1+uη)), η = δ√(1−g²)/(g√(w²−δ²)) (w² − δ² = 4r(r−u)); need η < 1; for the opposite side also x_* ≥ t/(r(gw + tu)) (denominator positive). Then for x_0 ∈ [x_*,1), Y ∈ [Y_*,H_2(1)) the triangle (x_0,H_2(x_0)), (1,H_2(1)), (1,Y) is removed, subtracting

    (1−x_0)(H_2(1) − Y)(A² + B² + C² + AB + AC + BC),  A,B,C = F-values at the three vertices, all required ≥ 0.

Lower bounds of 1−x_0, H_2(1)−Y, A, B, C; upper bounds of x_0, Y. In the kernels the tilt on the opposite side is −t and g = −γ_hi (lower end of −γ). DIFF with spec66 COMMON §5: that file gives the older one-sided variant (bisection on a scalar p); both are valid, node counts differ.

**6.2 Predecessor correction at a third or fourth pivot (e25third.md:17-92).** Pivot q = r(ue + wv), predecessor q′ = a e + σD + z (z ⊥ e, D) with a ≥ B√(σ²+‖z‖²) (B = predecessor cotangent lower bound: 4/3 for cos ≥ .8 (tmp/e28high.md:91-98: B = 1.333333 circle, 1.333 square); B = v/√(1−v²) for cos ≥ v: 1.685 (v = .86), 1.2997 / 1.2998 (v = .7926), 1.1338 (v = .75)). With h = wg, d = w√(1−g²), l = u_+/h: require l < B, J = √(B² − l²), r > u + d/J. Then V_2(x) ≤ (h − √(B²(rx − u)² − d²))/r for x ≥ x_0 = max(0,(u + d/J)/r), in particular at x = 1 with p = B(r−u) > d: Y = (h − √(p² − d²))/r. Triangle (x_0,V_3(x_0)), (1,V_3(1)), (1,Y), V_3(x) = (1/r − ux)/h, removed with the same quadratic-form weight as 6.1; for the opposite side use T = x − ν y and x_0 ≥ ν/(r(h+νu)). Also require V_3(1) > Y and V_3 ≤ 12 on [0,1] (kernel safeguard, any bound makes the function skip). Archive alternative (first calculation): V_2(x) ≤ (h + Bu + d)/r − Bx.

**6.3 Own-meridian slope cut at fourth/third pivots (c26four.md:167-182).** For a pivot whose predecessor has P ≥ B‖Q‖: for r > u the predecessor line is positive-facing, ≤ w/r at x = u/r, slope ≤ −B ⇒ at x = 1 Y = max{0, (w + B u)/r − B} (also for u < 0); remove the triangle (x_0 = max(0,u/r), H(x_0)), (1,H(1)), (1,Y) when Y < H(1); needs B ≥ u/w; identity H(1) − (w+Bu)/r + B = (1 − u/r)(B − u/w). Only in the pivot's own meridian.

## 7. Cover rule

Depth-first bisection of the closed box (each side closed halves sharing the cut face, weights per file, minimum width `step`, node limit); a leaf is: (i) axial/support/radius-cap exclusion, (ii) section/volume contradiction. Failure (unsplittable box or node limit) fails the whole run. Identity nodes + 1 = 2·leaves. Both children must pass.

## 8. Meaning of the check values
As spec66 COMMON_meridian §8: "gap" = least positive lower bound of N − 8M over moment leaves in millionths (rounded to 10⁻⁶): archive values are 1–5 for hardest trees, i.e. stopping at the first success; they are artefacts of the stopping rule, not tightness. Archive node counts come from fixed split orders (weights) and fans and will not be reproduced exactly.

## 9. Common ambiguities
1. Rounding direction of κ: any rounded-up value is sound; constants quoted per file.
2. Which of the two equal forms of Y_* in §6.1 to round; both are upper bounds.
3. The archive's cos ≥ .8 conditions (cut) in kernels are strict/closed on boxes of cosine; use closed boxes, strict inequality in the radius-cap exclusion (a box with r_lo = cap is NOT excluded).
4. Source gaps: tmp/e23bound.md (the 4/5 radius bound) is quoted as a dependency of c26four/c27four only; the section moment lemma is cited from `../continuation/thirteen_tree_pivots/height_four_universal.tex` (absent from the zips); our proof is `../../centring_ineq`.


## v1 review notes (formulas re-checked against the archive; no slips found in §2-§7 formulas)
* G_4(u) = (1 + √((1+u)/2))²/4 exactly (no further square). G_j is concave on [−1,1], so every tangent line is a valid upper bound; tangent at T_j(h): slope D = h^{j−1}/U_{j−1}(h), intercept from A = D·U_{j−2}(h).
* Suffix orders: L2 = 6, L3 = 5, L4 = 4, S2 = 4, S3 = 3. The archive id "7" for L4 only selects the G_4 normalisation in `e28four.c`; it is NOT an order.
* The moment bound M = (1+T)(H + 1/t)(1 + tH)² equals the e28angle form (1 + kH)⁴/(k(1 − ku/w)) because 1 + T = (1 + kH)/(1 − ku/w).
* Every deciding comparison is strict (N_low > 8·M_up; 3·r_hi·G(−u_lo) < 1; r_lo > cap); contact is UNSTABLE.
* Predecessor radius caps: third pivot after a predecessor of cosine t ≥ W: r ≤ max_t ((1+t)/2)(u t + w√(1−t²))_+; derivative test at t = W: (1+2W)·u·√(1−W²) ≤ ((1+2W)W − 1)·w, if true use the endpoint value, else 32/48 subintervals or tangents; fourth pivot: ρ_pre(t) = (2+t)/3 and test (2+2W)... i.e. d = 2; fallback r ≤ (3+u)/4. Weaker simple form: r ≤ W u + √(1−W²) w for u < W.
* Early ball: κ = (1+W)/(2W) for a third pivot, (2+W)/(3W) for a fourth. Archive values: 1.125 (W = .8), 1.131 (CUT .86), 1.175/1.1746 (W = .7926), 1.17 (e28 fourth pivot), 1.301 for a long third pivot with d_2 ≥ 4/√41 (switch on B_2^L ≥ .8). Use the value stated by each file; a larger κ is always sound.
* Strict comparisons in 6.1-6.3: skip a correction (do not apply) whenever a precondition (sign, domain, η < 1, B ≥ u/w, ...) is not strictly met.
* Cover-rule reminders: nodes + 1 = 2·leaves; FAIL on unsplittable box or node limit; "gap" in millionths is a stopping-rule artefact.
