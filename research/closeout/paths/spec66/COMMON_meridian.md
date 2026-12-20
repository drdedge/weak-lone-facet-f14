# COMMON_meridian: the two-pivot section-moment test and the volume test behind the R10 dependencies

Shared by `c17angles.md`, `c17both.md`, `c17high.md`, `c18proof.md`, `a17joint.md`, `l22quarter.md` (and, for background, c17baseline, which is NOT in this folder: our own exact kernel for it is `../lf66c/tpk.py`). `e17prefix.md` has its own section test (angular, one arm) and only borrows §3 of this file. Citations: `tmp/c17baseline.md` (c12e2211ed87) is the master text; `tmp/e17proof.md` (89e8deacd86d) for the angular variant. No code is reproduced.

## 0. What the tests refute

A centred two-arm configuration: unit root e = q_0, two arms of six nonzero poles p_1..p_6 and q_1..q_6 (arms A and B), weak comparisons b_i·b_{i−1} ≥ |b_i|² (ties allowed; boundary contact counts as unstable), bounded solid {X: e·X ≤ 1, b·X ≤ 1}, volume centroid 0. Notation: b_i = r_i n_i, n_i = d_i e + √(1−d_i²) v_i; θ_i = ∠(e,n_i); G_j(u) = cos^j(arccos(u)/j) (concave, increasing on [−1,1]); G_j(u) ≥ G_{j−1}(u).
Each computation cover shows: for every point of a closed parameter box (below) a contradiction with centring. A cover is a finite set of closed boxes (leaves) each with a certified exclusion; leaves come from depth-first bisection, so (nodes + 1) = 2·(leaves) for a binary tree (the archive asserts it).

## 1. The five variables of one box

For two pivots (one per arm; pivot of index 2 = second pole, index 3 = third pole):
* d, f: axial cosines of the pivot directions n_p, n_q ∈ [−1,1] (second pivots: restricted per case).
* radii: for a SECOND pivot the normalised radius ρ = 2r/(1+d) ∈ [0,1] (r = ρ(1+d)/2, because r_2 ≤ (1+d)/2 = G_2(d)); for a THIRD pivot the actual radius r ∈ [0,1].
* γ = a·b′ ∈ [−1,1]: scalar product of the transverse unit directions of the two pivots (arbitrary directions when a sine vanishes); w = √(1−d²), z = √(1−f²).
Box order used by the archive kernels: (d, f, ρ_or_r_p, ρ_or_r_q, γ), each an integer-scaled interval (10⁻⁶ units).
Pivot row in the section plane spanned by e and the transverse direction a of p: p = r(d, w) in coordinates (X, Y); q projects to R(f, zγ) (out-of-plane part R z √(1−γ²)).

## 2. Support bound along a ray

For a direction P = (−x, y) in the plane (E = √(x²+y²), X = −x, Y = y), every pole's scalar product with P is at most

    H(P) = max{ (κ/2)(E − x),  r E G_j((−x d + y w)/E),  R E G_k((−x f + y z γ)/E) },

with j = 7 − (pivot index of p) (5 for pivot 2, 4 for pivot 3), k likewise (tmp/c17baseline.md:34-37, 94-100; l22quarter.md:25-34). κ = 1 for two second pivots; otherwise every pole before a third pivot lies in the ball with diameter [0, κ e], κ = (1+a)/(2a) rounded up with a = lower bound of the other second cosine (a = .95: κ = 1.0263 (not used); a = .93: 1.0377 → 1.038 / 193/186 ≈ 1.0376; a = .999: 1.0005 → 1.001; a = .96: 49/48 → in a17joint 49/96·(E − x); W = .9: 19/18 → 1.056 / 1.0556). The chain bound r G_j(n·P/|P|)|P| follows from the spherical triangle inequality and concavity of log cos; the earlier-pole bound from q_1·e ≥ |q_1|² (q_1 in the ball with diameter [0,e]) and r_2/d_2 ≤ (1+d_2)/(2d_2).
Rounding: all pieces rounded UP: use d_lo / d_hi, w_hi / w_lo and γ_lo/γ_hi chosen by the sign of the multiplying coordinate: −x d ≤ −x d_lo (x ≥ 0) or −x d_hi (x < 0); y w ≤ y w_hi (y ≥ 0) or y w_lo (y < 0); for q: y z γ ≤ y·(z γ)_hi with (zγ) bounded over the box by sign of y.
G_j upper bound by tangents: for any h ∈ (cos(π/j), 1], with D_h = h^{j−1}/U_{j−1}(h), A_h = D_h U_{j−2}(h) (U Chebyshev second kind): G_j(l) ≤ A_h + D_h l on [−1,1] (tangent at l_0 = T_j(h) of a concave function), hence E G_j(l/E) ≤ A_h E + D_h l (monotone in both arguments). The archive tabulates h = 1 − i/4096 (i = 0..779 for j = 5; 0..1197 for j = 4), rounds A up and D down at scale 10⁶ and adds a safety unit; the replay inverts T_j on its monotone branch by integers instead (G_j(l) ≤ h^j for any h ∈ [cos(π/j),1] with T_j(h) ≥ l). Any valid upper bound for G_j is sound.

## 3. Section moment lemma and the two integrals

Lemma (centred body; tmp/c17baseline.md:70-73, e17proof.md:52-54; ../../centring_ineq Lemma 5.2): for every central plane section and every linear F = X + tY (t > 0, any orientation), with M = 12∫F_+², N = 12∫F_−² over the section: N ≤ 8M. Excluding a box = finding t with N_low − 8 M_up > 0 STRICTLY.

**M upper bound** (pivot p in its plane, w > 0, w − t d > 0; section ⊆ {X ≤ 1, wY ≤ 1/r − dX} ∩ {F ≥ 0}):

    M ≤ (1 + t(1/r − d)/w)⁴ / ( t (1 − t d/w) ) − f(P,B)/t,
    f(P,B) = (tP + B − t)_+⁴ / ((tP + B) B³)  [opposite cut, only if γ < 0 and tP+B > t],

with P = R f-coordinate (axial coordinate of the other pivot's row), B = −R z γ ≥ 0 (tmp/c17baseline.md:75-92). Equivalent triangle form: (1+T)(h+1/t)(1+th)², h = (1/r − d)/w, T = t/(r(w − td)). f is nondecreasing in P ≤ 1 and in B ≥ 0 ⇒ insert LOWER bounds of P and B. M is increasing in 1/r − d and in d/w ⇒ use r_lo, d_lo for 1/r − d and the correct w for t d/w (w_lo if d_hi ≥ 0, else w_hi). If w − td ≤ 0 (cost infinite) the tilt is unusable.

**N lower bound** (fan of triangles): rays (−x_i, y_i); radius scale m_i ≤ 1/H(P_i); for consecutive rays set b_i = m_i (x_i − t y_i) (≥ 0 needed, else drop the triangle), triangle contribution to N (12∫F², exact):

    |x_i y_{i+1} − y_i x_{i+1}| · m_i m_{i+1} · (b_i² + b_i b_{i+1} + b_{i+1}²).

Rays: archive uses integer rays through the boundary of the square of radius 24: (x,24), x = 0..23; (24,y), y = 24 down to −23; (x,−24), x = 24 down to −18 (115 rays; consecutive determinants ≤ 24); the replay uses the rational circle directions (−(36²−i²)/(36²+i²), 72i/(36²+i²)), i = 36..−36 (73 rays). Triangles whose two endpoint F values are not ≥ 0 are dropped. Any fan with disjoint triangle interiors is sound; radii and nonnegative endpoint values rounded DOWN, determinant exact.
Slopes t tried (any positive rationals; one successful t suffices): primary {.18,.24,.12,.32,.07,.42,.55}, replay {.17,.23,.11,.30,.06,.40,.53}; l22quarter adds .15,.27 (only 4 tilts for rotated planes).

## 4. Axial (negative-ray) test

Centred ⇒ the negative axial ray exits the body by distance ≤ 3 (tmp/e17proof.md:31: −D/3 ⊆ D), so some pole q has −q·e ≥ 1/3. Poles before a pivot have positive axial component (second poles by c17both, first poles automatically), hence the pole lies at or after a pivot: 3 r G_j(−d) ≥ 1 for at least one pivot. A box is excluded if 3·r_hi·G_j(−d_lo) < 1 (STRICT) for the "first arm" (arm labelled to contain that pole; mode tables say which arm) — or, in l22quarter, for BOTH arms. Radius rules for third pivots (turn rules) are separate exclusions listed per computation.

## 5. First-pole correction (c17angles.md:20-68)

Optional strengthening for a SECOND pivot p = r(d, w) with d ≤ threshold (≤ .1 in c17angles/c17both/a17joint, ≤ .85 in c17high/c18proof/l22quarter unrotated tests), r > d, w > 0. Let (P_1, S_1) be the projection of the first pole: (2P_1−1)² + 4S_1² ≤ 1 and d P_1 + w S_1 ≥ r (so r − dP_1 > 0). On max(0,d/r) = x_0 ≤ X ≤ 1, Y ≥ 0 every feasible point has Y ≤ H_1(X) = w(1 − pX)/(r − pd) for any 0 ≤ p ≤ P_1; second-pole line H_2(X) = (1/r − dX)/w. With P_1 ≥ (1 + d z′ − w√(1−z′²))/2, z′ = 2r − d (for z′ > 0; else take 0), set H̄ ≥ H_1(1) (use p = P_1 lower bound) and H̲ ≤ H_2(1) with H̲ > H̄ ≥ 0. Then the triangle (x_0,H_2(x_0)), (1,H_2(1)), (1,H̄) is cut off the positive region and

    M_corrected = M − (1 − x_0)(H̲ − H̄)(A² + B² + C² + AB + BC + CA),  A = t/(rw), B = 1 + tH̲, C = 1 + tH̄.

Needs LOWER bounds of the removed amount ⇒ lower bounds of 1 − x_0, H̲ − H̄, A, B, C (tmp/c17angles.md:57-68). It may be dropped (only loses strength); the replay version replaces the closed form of P_1 by a scalar bisection (trial p ∈ [0,1/2] is a lower bound for P_1 provided max(0,d_hi)p + w_hi√(p(1−p)) < r_lo, tmp/c17angles.md:88-99; c17high.md adds trial p > 1/2 under 4d_hi²p(1−p) ≥ w_hi²(2p−1)²). Not applied to rotated planes. Our own copy of this correction: `../lf66d/tpk.py` (first-pole correction section) — the new prover may reuse the statement, not the archive code.

## 6. Rotated and inclined planes and the volume test (l22quarter only)
See `l22quarter.md` §3-§4.

## 7. Cover rule (archive)

Depth-first bisection: at a failed box split the side maximising weight·width (weights: 3 for each cosine, 4 for each radius parameter, 1 for γ), at the integer midpoint; both closed halves must pass; a side of width ≤ `step` is never split (step = 100·10⁻⁶ = 10⁻⁴ for c17 modes; 250·10⁻⁶ for l22quarter; 75·10⁻⁶ in a17link); a node count above the limit (5·10⁶ for the c17 modes; 10⁶ for c17cert.py; 3·10⁶ l22quarter) or an unsplittable failing box FAILS the whole run (never accepts). Exclusions are counted as `support_or_turn` leaves (axial + radius/turn rules) and `triangle` (moment) leaves.

## 8. Meaning of the check values

* `gap` = least positive lower bound of N − 8M over the moment leaves, in millionths (scaled units of the kernel); archive gaps range from 1 to a few thousand. A new prover's gap depends on its fan and slopes.
* `nodes` = total boxes visited; `support_or_turn` + `triangle` = leaves.
* Counts of two independent archive runs (primary/replay) differ by up to ×1.5; do not expect equality.

## 9. Common ambiguities

1. κ (early-pole ball factor) is rounded up to different decimals in the primary/second kernels; any rounded-up value is sound.
2. Which arm is "first" (carrying the pole with −q·e ≥ 1/3): the mode tables say; where both orders are needed they are separate runs (c17both modes 6/7 vs 8/9; c17high 10/11; a17joint E,L / L,E).
3. Sign conventions for the in-plane coordinates of q (zγ) vs the opposite cut: the kernel calls the test twice per box (plane of p with q projected, then plane of q with p projected).
4. The meaning of "first arm may be chosen either way in a tie" (c17both.md, a17joint.md:28): both runs must pass.
5. The section moment lemma is cited from `../continuation/thirteen_tree_pivots/height_four_universal.tex` which is NOT in the provided zips (only referenced); our repo proof is `../../centring_ineq`.
