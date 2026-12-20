# l22quarter: universal transverse bound v_2^A·v_2^B < 1/4

Common machinery: `COMMON_meridian.md` (support H(P), section lemma, fans, G_j tangents). This file holds the sections that COMMON points to: §3 (volume test) and §4 (rotated and inclined planes). Archive: `tmp/l22quarter.md` (265f79e1a55e); first calculation `tmp/l22quarter.py` + `l22quarter.c`, second `tmp/l22review.py` + `l22review.c`.

## Claim (one sentence)
For a bounded solid cut by thirteen inequalities q·X ≤ 1 with a common unit root e and two six-step arms satisfying q_i·q_{i−1} ≥ ‖q_i‖² and volume centroid 0, the transverse unit directions of the second poles satisfy v_2^A·v_2^B < 1/4, so s = ½‖v_2^A+v_2^B‖ < √(5/8) (tmp/l22quarter.md:3-8).

## Where it is used
l22right (obtuse-angle theorem, s < 1/√2) and the S66u inputs (`s ≤ .708` ⇒ domain restriction in the 3-D moment tests); c22low/e23bound.

## §1 Parameter domain (cover of the negation γ ≥ b = 1/4)
W = 9/10 (kernel passes 900000 millionths). d_2 ∈ (0, .999) (c17both, c17high); normalised second radius 2r_2/(1+d_2) ∈ [.701754, 1] (e17prefix). Pivot on each arm: second pole if d_2 ≤ W, third if d_2 ≥ W (closed overlap). Pivot orders 2,2; 3,3; 3,2 (arms exchanged if necessary; for 3,3 label arms by increasing pivot axial cosine; negative-axial-pole tests use the UNION of the two possible responsible arms: a box is excluded by the axial test only if BOTH arms fail 3rG_j(−d) ≥ 1, i.e. 3 r_hi G_j(−d_lo) < 1 for both).
Pivots p = r u, q = R v with u = d e + w a, v = f e + z b′, w = √(1−d²), z = √(1−f²), γ = a·b′. Variables (d, f, two lengths, γ): axial cosines in [0,W] at a second pivot and [−1,1] at a third; lengths: normalised second radius ∈ [.701754,1], or actual third radius ∈ [0,1]; γ ∈ [b,1] for 2,2 (and the azimuth-split rules below for third pivots).
Support (1): H(P) = max{κ(e·P+‖P‖)/2, rG_j(u·P/‖P‖)‖P‖, RG_k(v·P/‖P‖)‖P‖}, j = 5 at a second pivot, 4 at a third; κ = 1 (2,2) else (1+W)/(2W) = 19/18 (kernel factors 1.056 first / 1.055556 second). Every earlier pole is in the ball of diameter [0,κe].

## §2 Azimuth limitation before a third pivot
h = upper bound of γ over the box; δ = (arccos h − arccos b)_+. Triangle inequality: the sum over arms of spherical distances between each pivot transverse direction and its own second transverse direction ≥ δ. For a third pivot of axial cosine d with upper bound C ≥ 0 on its transverse dot product with its own second direction:
 r ≤ max_{W≤t≤1} ((1+t)/2)(tU + √(1−t²)·Y), for any U ≥ d, Y ≥ C√(1−d²).   (2)
One third pivot: C = max(0,cos δ). Two third pivots: apply (2) to both with C = 1; also apply (2) to the splits of δ in proportions 1:1, 1:3, 3:1 (Cs = cos of the part, floored at 0); if both respective turn tests fail for some split the box is rejected (text truncated at tmp/l22quarter.md:57: read the line for the exact "fail" wording — see ambiguity 3).
Bounds for the right side of (2): (i) at most max(0,U) + √(1−W²)Y, or √(U²+Y²) for U ≥ 0; (ii) at most WU + √(1−W²)Y if U√(1−W²) ≤ WY; (iii) the full product is bounded by its value at t = W when (1+2W)U√(1−W²) ≤ (2W−1)(1+W)Y; (iv) another bound: (U + 2t_0√(U²+Y²))/(4 − 1/t_0²), t_0 = 39/40. These are first-calculation choices; the second calculation (l22review) instead bounds the right side of (2) using 32 equal intervals in t, rounding numerator factors upward at the appropriate endpoints, allowing a zero bound when the bracket is wholly negative. For two third pivots it additionally finds lower bounds c_1,c_2 ≥ 0 on the required own-arm transverse dot products by testing candidate upper values C in (2) and rejects the box if c_1c_2 − √(1−c_1²)√(1−c_2²) > max(0,cos δ) (the sum of the two allowed angular distances is then strictly < δ). If the actually required angle exceeds π/2, clipping its cosine to 0 is conservative.

## §3 Volume-moment test with two arbitrary pivots
T(P) = (e+p+q)·P. Δ = |det(e,p,q)| = r R w z √(1−γ²) (skipped if the lower bound of Δ is too small to help). Retaining the three inequalities of the root and the two pivots:
 24∫T_+ dV ≤ 81/Δ.   (3)
Reason: the three slacks are nonnegative with sum 3 − T; change of variables to slacks has |Jacobian| Δ; ∫(3−Σx_i)_+ over the positive octant = 3⁴/24.
Negative side: a triangulated polyhedral surface enclosing 0. On each vertex ray P_i pick α_i > 0 with 1/α_i ≥ upper bound of (1) on that ray (outward rounding); the origin and each triangle of scaled points α_iP_i span an inner tetrahedron (disjoint interiors). If m_i ≤ −T(α_iP_i) are lower bounds, then
 24∫T_- dV ≥ Σ_triangles |det(P_i,P_j,P_k)| α_iα_jα_k (m_i+m_j+m_k)_+.   (4)
The three summands of T = e·P + p·P + q·P are bounded above separately, choosing the right radius endpoint for each sign. In a moving orthonormal frame (axial first, a second, b′ with transverse coordinates (γ,√(1−γ²))) the rays: first calculation integer OCTAHEDRON ‖P‖_1 = 4 (66 vertex rays, 128 triangles, each det 4); second calculation integer CUBE ‖P‖_∞ = 2 (98 rays, 192 triangles, each det 2), rounding each... (text truncated at :82). The box is EXCLUDED by the volume test iff (lower bound of (4)) · (lower bound of Δ) > 81, i.e. the lower bound on 24∫T_- exceeds 81/Δ, STRICT. (∫T = 0 by centroid, so ∫T_- = ∫T_+.)

## §4 Two section families (linear form F on a central 2-D section; lemma N = 12∫F_-² ≤ 8M, M = 12∫F_+²)
Inner triangles for N: for points aP, cP′ on consecutive rays with nonnegative lower bounds m, n of −F(aP), −F(cP′), the contribution is ≥ |det(P,P′)|·a·c·(m² + mn + n²) (det in plane coordinates; omitting triangles is safe).
(a) ROTATED plane about the root axis: after the two ordinary pivot planes (COMMON §3, first-pole correction only when its hypotheses hold), take a transverse unit D with projection C on a (perpendicular component toward b′; collinear case either orientation). In the plane Xe + YD the projected pivots are (d, wC) and (f, z[γC + √(1−γ²)√(1−C²)]); the two-plane calculation applies verbatim; the first-pole correction is DISABLED. F = X + tY, m = wC > 0, m > td; M ≤ (1 + t(1/r − d)/m)⁴/[t(1 − td/m)], minus (tP + B − t)_+⁴/[t(tP+B)B³] if the other projected pole is (P,−B), B > 0 and tP+B > t. Both arm orders. Values: first calculation C = .95, .85; second C = .939, .834; slopes t from the list in COMMON §3 (4 tilts for rotated planes).
(b) INCLINED plane using both pivots (s′ = √((1+γ)/2), c′ = √((1−γ)/2), a = c′D + s′E, b′ = −c′D + s′E; requires w, z, c′ > 0; if s′ = 0 either E): coordinates X(e + αE) + YD, F = X. Width in Y at 0 ≤ X ≤ 1 at most ((1−X)J + XK)_+/c′ with J = 1/(rw) + 1/(Rz), K = (1/r − d)/w + (1/R − f)/z − 2αs′; convexity and J > 0 give M ≤ (J + 3K_+)/c′. Inner estimate for N from (1) at points −x(e+αE) + yD, x ≥ 0: norm √((1+α²)x² + y²), two directional projections −x(d + αws′) + ywc′ and −x(f + αzs′) − yzc′. α = .28, .42 (first) and .26, .41 (second).
Every test may be skipped; a box is excluded if ANY of: axial union test; turn tests of §2; volume test (§3); two ordinary planes; rotated planes; inclined planes succeed (STRICT).

## Subdivision
Weights 3 (cosines), 4 (radii), 1 (γ); step 250·10⁻⁶; node limit 3·10⁶; minimum width or node limit ⇒ failure. Output: nodes + 1 = 2·(all leaves).

## Expected outcome (tmp/l22quarter.md:142-149; nodes / other / volume / inclined / other-section / least section gap in millionths)
| run | pivots | nodes | other | volume | inclined | other section | min gap |
|---|---|---:|---:|---:|---:|---:|---:|
| first | 2,2 | 55,905 | 0 | 8,238 | 0 | 19,715 | 53 |
| first | 3,2 | 812,869 | 41,041 | 62,500 | 55,027 | 247,867 | 3 |
| first | 3,3 | 497,533 | 98,719 | 25,482 | 65,801 | 58,765 | 6 |
| second | 2,2 | 56,723 | 0 | 9,426 | 0 | 18,936 | 99 |
| second | 3,2 | 975,519 | 38,778 | 70,820 | 71,801 | 306,361 | 5 |
| second | 3,3 | 130,125 | 23,328 | 8,649 | 13,101 | 19,985 | 35 |
SHA-256 pins for the archive's driver/kernel (first): c191048d… / f65c3643… (see tmp/l22quarter.md end).

## Citations
tmp/l22quarter.md:3-8 (statement), 10-35 (cover and support), 37-63 (azimuth), 65-82 (volume), 84-129 (planes), 131-150 (arithmetic, table); tmp/l22quarter.c box init and mode switch (modes 9/10/12).

## Ambiguities
1. Closed/open at W: closed overlap (second or third pivot at d_2 = W = .9; "either choice is permitted at equality").
2. Rounding of κ = 19/18 up to 1.056 (first; ≥ 1.0555…) vs 1.055556 (second).
3. Text truncated at lines 57, 59, 82, 106, 133 in my reading (long lines): exact "both respective turn tests fail" semantics, the cube/octahedron rounding rule, and the "primary choice" of slopes are in those lines; the prover should re-read those lines before coding.
4. Volume-test skip criterion ("lower bound for Δ too small") is not quantified; any exact rule is fine because the test may be skipped.
5. In the 3,3 case with the union axial test, which arm supplies the T-form pivot plane is unspecified; try both plane orders.
6. Archive kernel excludes in mode 12 boxes with p.a > q.b (pivot cosines impossible by labelling); the md does not mention this ordering rule.

## Negative controls
(1) Use b = 0 (cover γ ∈ [0,1]): expected FAIL (budget or width), since the theorem does not cover γ < 1/4 and nothing is proved at b = 0 (unverified). (2) Volume test with non-strict ">=" differs only at exact 81. (3) Replace the axial union by "either arm fails": unsound; the reference must reject. (4) κ = 1 in 3,2 / 3,3: unsound.
