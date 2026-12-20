# COMMON_sections3d57: volume test and inclined-plane test on two arbitrary pivots (5+7 tree)

Shared by `c28four.md`, `l26azwide.md`, `l26short.md` (upper cutoff, large alignment). These are the tests of `../spec66/l22quarter.md` §3-§4 (archive `tmp/l22right.md` §3-§4, kernel `tmp/l22right.c`) re-used with the 5+7 supports. Read `COMMON_meridian57.md` first (hypotheses, supports H(P), early ball, strictness, rounding). Mathematics only; nothing here is code. Citations `member:line` in `proof-data.zip` (prefix `tmp/`).

## 0. Two pivots in a common frame

The box parameters are those of the five-variable box of the file at hand: axial cosines d (pivot p) and f (pivot q), radius data r and R (actual radii, derived from normalised ratios), and γ = a·b′ ∈ [γ_lo,γ_hi], the dot product of the transverse unit directions a (of p) and b′ (of q). Put w = √(1−d²), z = √(1−f²); p = r(d e + w a), q = R(f e + z b′). Where a sine vanishes the transverse direction is arbitrary (choose it to make γ whatever the box needs; the tests are for fixed γ-interval so no choice is needed in practice). Orthonormal frame (e, a, b̃) with b′ = γ a + √(1−γ²) b̃.

Support bound for any direction P ≠ 0 (all poles, DIFF with spec66: the pivot orders j, k are those of `COMMON_meridian57.md` §1):

    H(P) = max{ κ(e·P + ‖P‖)/2 ,  r‖P‖ G_j(n_p·P/‖P‖) ,  R‖P‖ G_k(n_q·P/‖P‖) }  (and, in c28four, also ‖P‖G_3(e·P/‖P‖)),

with n_p·P = d x + w y, n_q·P = f x + z(γ y + √(1−γ²) ζ) for P = x e + y a + ζ b̃. Every term is bounded UP over the box (cosine/sine/γ endpoints chosen by the sign of the multiplying coordinate; norms rounded up; perspective ‖P‖G(·/‖P‖) by the tangents/inverse tables of `COMMON_meridian57.md` §2). The scale (inner radius) of a ray is ρ(P) = 1/max(H(P), floor), floor = ‖P‖₁/8 for the volume test and ‖V‖_∞/8 for plane tests on a square fan of half-side D (= D/8 on the border, i.e. D·L/8 with L the unit of the coordinates; 1/8 only for unit-circle rays). The radius of a ray is 1/support for ANY vector V (homogeneous), so unnormalised fan vectors are fine (any positive floor is sound: it only makes ρ smaller).

## 1. Volume-moment test (tmp/l22right.md:65-82; spec66 l22quarter §3)

Let T(P) = (e + p + q)·P (the actual unknown poles; the test is a necessary condition for each realisation) and Δ = |det(e,p,q)| = r R w z √(1−γ²) (use a lower bound; the test is skipped if Δ_lo ≤ 0.02 in the archive, any rule is fine).
* Positive side: the three slacks of the root and the two pivots sum to 3 − T and have |Jacobian| Δ ⇒ 24∫T_+ dV ≤ 81/Δ.
* Negative side: choose a triangulated surface around 0 with vertices P_i and triangles of determinant D_Δ; inner tetrahedra 0,α_iP_i,α_jP_j,α_kP_k lie in the body, with α_i = ρ(P_i) (rounded DOWN). With m_i ≤ −T(α_iP_i) (lower bound: −x − (upper bound of p·P_i) − (upper bound of q·P_i), the radius endpoint chosen by the sign of the scalar product): 24∫T_- ≥ Σ_triangles |det(P_i,P_j,P_k)| α_iα_jα_k (m_i + m_j + m_k)_+.
* Accept (strict): (lower bound of 24∫T_-) × Δ_lo > 81. Since ∫T = 0, ∫T_- = ∫T_+.
Archive meshes: octahedron ‖P‖₁ = 5 (102 vertices, 200 triangles, each |det| = 5; first calculation) and cube ‖P‖_∞ = 3 (218 vertices, 432 triangles, |det| = 3; second calculation), with integer vertices. Any triangulated star-shaped surface around 0 is sound.

## 2. Plain two-plane (meridian) test
`COMMON_meridian57.md` §5, both arm orders. The rotated-plane tests of l22right (azimuthal rotation C = .95,.85 / .939,.834) are NOT used anywhere in spec57 (`l26azwide`, `l26short` call the plane test with the first-pole correction switched off; the archive flag `rotate`, tmp/l26azwide.c:27, l26caps85.c:32).

## 3. Inclined plane through both pivots (tmp/l22right.md:108-129; spec66 l22quarter §4(b))

s′ = √((1+γ)/2), c′ = √((1−γ)/2) (orthonormal transverse D, E with a = c′D + s′E, b′ = −c′D + s′E); require w, z, c′ > 0 (lower bounds from the box; else skip). Section plane spanned by e + αE and D, coordinates P = X(e+αE) + Y D, form F = X, α ≥ 0 any rational.
* Positive side: body ⊆ {X ≤ 1}; pivot p: Y ≤ (1/r − X(d + αws′))/(wc′); pivot q: Y ≥ (X(f + αzs′) − 1/R)/(zc′). Width in Y at X ∈ [0,1] is exactly ((1−X)J + XK)/c′, J = 1/(rw) + 1/(Rz), K = (1/r − d)/w + (1/R − f)/z − 2αs′, so

      M = 12∫F_+² ≤ (J + 3K_+)/c′ .

  Rounding: J, K upward (r, R, w, z lower; d, f lower for K), c′ lower.
* Negative side: points −x(e+αE) + yD, x ≥ 0, norm √((1+α²)x² + y²); directional projections −x(d + αws′) + ywc′ (pole p) and −x(f + αzs′) − yzc′ (pole q); early support κ(−x + norm)/2 (and the G_3 term in c28). The area factor of the coordinate change is the same constant on both sides, so the lemma N ≤ 8M applies in the coordinates (X,Y). Inner triangles on consecutive rays of a fan in the half-plane x ≥ 0 (square fan of half-side D = 24 in `e28*` square runs and `l22right`, D = 21 in the c28 first calculation, the loop stops at x < 0), value of −F at the scaled point f_j = x_j ρ_j, contribution det·ρ_{j−1}ρ_j(f_{j−1}² + f_{j−1}f_j + f_j²).
* Accept: N_low > 8 M_up (strict), with M_up optionally reduced by the corrections of `c28four.md` §5 (c28 only).
α values: l22right-style runs use α = .28 when γ_lo ≤ .25 and additionally α = .42 when −.42 ≤ γ_lo ≤ .25 (tmp/l26azwide.c:26); the c28 kernel uses α = (1+γ_lo)·5/11 + .083 and α = .26 when γ_lo ≤ .25 (tmp/c28both.c:418,420). Any α is sound.

## 4. Order of tests in a box (archive)
(1) radius/turn caps (`COMMON_meridian57` §4), (2) axial test (§3, union variant), (3) volume, (4) inclined, (5) plane tests with both orders, (6) split. Exclusion by ANY test; each test may be skipped without loss of soundness.

## 5. Common ambiguities
1. The cutoff Δ_lo for skipping the volume test, the choice of α, the mesh and the fan are free (valid for any); the cover is stable only in the sense that other choices change node counts.
2. In `l26azwide`/`l26short` the archive's "meridian" function of l22right is the inclined test (OUT counters 18..); the md names it "inclined" while the kernel table columns of c28 are labelled the other way round (the column called "Inclined" counts the function named `meridian`; "Meridian" counts the plain-plane check): see `c28four.md`.
3. Whether a source for the section moment lemma exists in the zips: no (`../continuation/thirteen_tree_pivots/height_four_universal.tex` is only referenced).


## v1 additions (checked against the archive kernels)
* Fan per kernel: e28 circle N = 30; e28 square D = 24; c28 first calculation square D = 21; c28 second calculation circle N = 24 (49 rays) with cube mesh Z = 3; l26azwide primary `l22right`-style D = 24; independent `a28angle` circle N = 26 (53 rays, u = 26..−26). Square fan rays: (x, D) for x = 0..D−1; (D, y) for y = D..−D+1; (x, −D) for x = D..−3D/4; the inclined test uses only x ≥ 0.
* c28's early term includes the extra common term ‖P‖·G_3(−x/‖P‖) (order-3 table), as the c28 tests have a third pole before the pivot.
* Volume meshes: octahedron GRID = 5 (102 vertices, 200 triangles, |det| = 5) and cube Z = 3 (218 vertices, 432 triangles, |det| = 3); accept iff gain·det > 81·L², skipped when det < .02.
* The kernels' parameter test "r·u > ratio·L" / "R ≤ ratio·L/u" in c28 is vacuous (cap = 1); the useful companion exclusion is the empty radius range r_lo > R_hi.
* Square-kernel details: step 50; internal box order [cosA, cosB, ratioA, ratioB, γ] (external [cosA, ratioA, cosB, ratioB, γ]); split weights (cos 4, ratio 5, γ 2) vs circle (4, 4 for the cos pair, 5 for ratios); tangent tables 2001 grid points per order. An optional alternative Y bound min(Y, (g·v + δ)/z_0) in 6.1 is sound but not needed.
