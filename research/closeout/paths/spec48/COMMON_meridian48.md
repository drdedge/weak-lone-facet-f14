# COMMON_meridian48: the two-pivot meridian section test, its corrections and the cube/octahedron volume test for the 4+8 tree

Shared by `z41AJ.md`, `h42radius.md`, `z41MN.md`, `z41lower.md`, `z41prefix.md` (only §1-§2 for the angular one-arm variant), and used as the "local return to the meridian" step of `z41ko.md`/`z41extension.md`. It extends `../spec66/COMMON_meridian.md` (read that first: its §0-§3, §5 and §7 apply unchanged unless a difference is flagged below as **[4+8 DIFFERENCE]**). Nothing here is code; all formulas were re-typed in our own words from the archive text and from reading the archive kernels `tmp/z41C.c`, `tmp/z41D.c`, `tmp/z41I.c`, `tmp/z41M.c`, `tmp/z41N.c`, `tmp/z41P.c`, `tmp/z41Q.c`, `tmp/z41G.c`, `tmp/z41H.c` as text. Our own independent port of the circle and square kernels is `../lf48b/m41.py` (OURS; cite for interpretation only, do not treat as ground truth). Labels: SPECIFICATION (P); check values are archive TARGETS, not our results.

## 0. The hypothetical body and what a box excludes

Root e (unit), a long arm L_1..L_8 and a short arm S_1..S_4, every pole q = r n ≠ 0 with weak comparisons q_{i-1}·q_i ≥ |q_i|² (ties allowed, so boundary contact counts as UNSTABLE), bounded solid P = {X : q·X ≤ 1 for e and all 12 poles}, uniform volume centroid 0. Notation: u_i = e·n_i, θ_i = arccos u_i, C_j(θ) = cos^j(θ/j), G_j(u) = C_j(arccos u) (concave, increasing), a_i = r_i/G_i(u_i) (the normalised radius, nonincreasing along an arm), B_i = cot θ_i. Which hypotheses the boxes encode is stated per item; `tmp/z41meridian.md` (z41meridian, 5808 bytes) is the master text: tests are applied to a **pair of chosen poles**, one per arm (the "pivots"), `L_i` and `S_j`.

A box is a product of five closed intervals (u_L, a_L, u_S, a_S, γ), γ = v_L·v_S the dot product of the two unit transverse directions (arbitrary direction when a pole is axial). It is excluded when a finite chain of tests (§3, §4) certifies a contradiction for EVERY point of the box (including the choice of the other poles, which are only constrained through the support envelopes).

## 1. Pole encoding and pivot data

The kernels encode the chosen pole by a small integer j; this is the only thing that fixes the support order and the radius formula:

| j | pole | support order after the pivot (envelope G_k) | radius from (u, a) | predecessor cosine floor (ball diameter factor κ) |
|---|---|---|---|---|
| 3 | S_3 | G_2 | r = a·G_3(u) | .8 (1.125) |
| 4 | S_2 | G_3 | r = a·G_2(u) = a(1+u)/2 | first pole only |
| 5 | L_3 | G_6 | r = a·G_3(u) | .8 (1.125; z41C/D) or 2/3 (1.25; z41I/J, z41M..Q, h42C/D) |
| 6 | L_2 | G_7 | r = a·G_2(u) | first pole only |
| 7 | L_4 | G_5 | r = a·G_4(u), G_4(u) = (1+√((1+u)/2))²/4 | .8 (1.17; z41C/D) or, in z41I/J (L_3 floor 2/3, L_4 preceded by L_3 with floor .8) 1.25, or 2/3 (1.335; z41M..Q, h42C/D) |
| 9 | L_5 | G_4 | r = a·G_5(u) | .8 (1.25) or 2/3 (1.374) |
| 11 | L_6 | G_3 | r = a·G_6(u) | .8 (1.25) or 2/3 (1.374) |

(Sources: tmp/z41meridian.md:4 "L_2,L_3,L_4,S_2,S_3 encoded as 6,5,7,4,3 ↔ G_7,G_6,G_5,G_3,G_2"; the support order is 9−i on the long arm and 5−j on the short arm: z41meridian.md "后段支撑包络阶数改为长支 9−i，短支 5−j"; tmp/z41C.c `value`, `define`; tmp/z41G.c `late` for 9, 11.) In the `h42*`/`z41M..Q` variants "a" for the L_5/L_6 pivots is the plain radius r in [1/3,1] in the square kernels (h42F/h42D) and the normalised length in [1/3,1] in the circle kernels (h42E): both are the same set of bodies because r ≥ 1/3 follows from the positive axial component (tmp/z41long.md:6).

Pivot interval arithmetic (outward): for u ∈ [u_lo,u_hi], s_lo = √(1−max(u_lo²,u_hi²)), s_hi = √(1−m²)+one unit with m = max(0, u_lo, −u_hi) (the smallest |u| on the interval); r_lo and r_hi from the table (a_lo·G_lo, a_hi·G_hi, each G rounded the right way). G_3 is evaluated by the cubic relation 4z³−3z = u on the branch z ∈ [1/2,1] with G_3(u) = (u+3z)/4 (so G_3 upper uses the upper z and G_3 lower the lower z); G_2 exactly; G_4 from the displayed closed form; G_5, G_6, G_7 by upper envelope tables (§3.3).

## 2. The tests that discard a box before any integral

For the LONG pivot `a` and SHORT pivot `b` of the box (`a` = L_i, `b` = S_j in all 4+8 runs):

1. **Axial support:** the long arm must supply support ≥ 1/3 toward −e through a pole at or after its pivot, so a box is excluded if 3·r_hi·G_{9−i}(−u_lo) < 1 (STRICT; i = pivot index; u_lo is the lower end of the cosine interval; uses the long arm only in all 4+8 meridian runs, tmp/z41meridian.md:23 `3 r_i^L G_{9−i}(−u_i^L) ≥ 1`). Spec66 §4's "first arm" rule becomes "the long arm" here.
2. **Radius from the turn rule.** If the predecessor of the pivot has cosine ≥ p (p = cut) then, whenever u < cut, the comparison q_{prev}·q ≥ |q|² gives r ≤ cut·u + √(1−cut²)·√(1−u²) (tmp/z41meridian.md:23 "r ≤ .8u+.6√(1−u²)"; tmp/e25third.md "Closed cover" last paragraph). A box is excluded if r_lo > cut·u_hi + sin_up·s_hi where sin_up ≥ √(1−cut²) is rounded UP (strict). Applied to every pivot with index ≥ 3 (j = 3,5,7,9,11) whose cosine upper end is below `cut`. [4+8 DIFFERENCE] cut is .8 in the z41C/D/G/H runs; in z41I/J it is 2/3 for L_3 and .8 for L_4 and S_3; in the z41M..Q and h42C/D/E/F runs it is 2/3 for L_3, L_4 and L_5 (cut = .666666 in the circle kernel with sine bound .745357, exactly 2/3 with sine bound 2.236068/3 in the square kernel) and stays .8 for S_3 and for L_6 (whose predecessor cosine is ≥ .8, tmp/h42radius.md:11). The kernels hard-code which pivots get which cut (z41I: `da==5` uses `cut`, `da==7` uses .8/.6; z41M: both use `cut`; h42E: `da==9` uses 2/3 with sine .745357, `da==11` uses `cut` = .8).
3. **Lower length cap for non-positive cosines (z41lower only):** see `z41lower.md` (r ≤ (5/6)(2u/3 + √5/3·√(1−u²)) when the cosine is ≤ 0).
4. Optional flags in the kernels (option bits 1/2: r_hi < u_lo discard) are not used in any archived run (opt = 0).

## 3. The section (second moment) test

Same lemma as spec66 §3: for a centred body, every central section and every linear F = X + tY (t > 0) satisfy N := 12∫F_−² ≤ 8·M, M := 12∫F_+². A box is excluded in the plane of pivot p (and then, separately, in the plane of the other pivot, with the roles of `a` and `b` exchanged; the box must be excluded by AT LEAST ONE of the two planes, with a possibly different tilt in each) if for some tilt t from the list

    t ∈ {.25, .19, .31, .12, .37, .06, .44, .53, .65, .03}   (kernel order; any positive rationals are sound, one success suffices)

N_low > 8·M_up STRICTLY. [4+8 DIFFERENCE] the tilt list differs from spec66's; the archive tries them in the order above and skips a tilt if the M bound exceeds 50 (a cap, harmless).

### 3.1 The positive moment M_up (plane of pivot p, other pivot q projected)
Coordinates x along e and y along the unit transverse direction of p. With w = s_lo of p, d = u_hi of p, r = r_lo of p, H = (1/r − u_lo)/w (rounded up, using the sign-correct endpoint; reject if H > 100 or w − t d ≤ 0): triangle bound

    M ≤ (1+U)(H + 1/t)(1+tH)²,   U = t/(r(w − t d)).

Opposite cut (only when γ_hi < 0): the other pivot, projected into this plane, cuts the triangle. Let B_q = (−γ_hi)·s_lo(q)·r_lo(q) (lower bound of the projected transverse coordinate) and P_q = r_q·u_q (lower end; use r_hi when u_lo < 0 else r_lo). If t·P_q + B_q > t and B_q > 0 subtract f/t with f = (tP_q + B_q − t)⁴ / ((tP_q + B_q)·B_q³) (identical to spec66 §3's f(P,B)).

Corrections subtracted from M (each only if its listed hypotheses are certified in integers; omitting a correction is sound and only loses strength; the archive applies them in this order and subtracts all that apply, they cover disjoint triangles by c22low.md/e25third.md):

* **First-pole correction (`saving`), second pivots only (j = 4, 6).** Exactly spec66 §5 / tmp/c22low.md ("Where the first pole already dominates", ineq. (1),(2) and the two-sided triangle formula). In the plane of p itself the projection factor is g = 1 and the tilt is +t; for the OTHER pivot (cutting from the opposite side) the factor is g = −γ (lower end must be > 0) and the tilt is −t. Details of the kernel evaluation (tmp/z41C.c `saving`): with r = r_lo, c = u_hi, w = s_lo, δ = √(1−(2r−c)²) rounded up (require 2r−c ≤ 1, r > c, w·g − δ > 0): Y = (s_hi + δ)/(2r)·[1 + s_hi(1−g)/(wg − δ)]; lo = (1/r_hi − c)/(s_hi·g_hi) must exceed Y and hi = (1/r_lo − u_lo)/(wg) must be ≤ 12; the crossing abscissa x_0 = max(0,(c·m + ℓ)/(r(m + ℓc))) with m = g·√(4r(r−c)), ℓ = δ·√(1−g²) (ℓ = 0 if g = 1; need m > ℓ), and for negative tilt also x_0 ≥ |t|/(r(wg + |t|·u_lo)) (v1 correction: the lower cosine end u_lo, a lower bound of the denominator, not u_hi); require x_0 < 1. Removed amount (1−x_0)(lo − Y)(A²+B²+C²+AB+AC+BC) with A = max(0, x_0 + t·(line height at x_0)), B = 1 + t·(lo or hi, by sign of t), C = 1 + t·Y, all four values rounded DOWN, and the sum returned rounded DOWN.
* **Predecessor correction (`second_gain`), third-and-later pivots only (j = 3,5,7,9,11).** [4+8 NEW relative to spec66.] From tmp/e25third.md eq. (3) (the "independent calculation" version, which is what the kernels implement). The predecessor q_pre = a e + σD + z has cot ≥ B_pre (B_pre = 4/3 if its cosine floor is .8, = .8944 if the floor is 2/3; see §1 and the per-item boxes). With g = projection factor (as above), h = w·g, δ' = s_hi·√(1−g²) (0 if g = 1), l = max(0, u_hi/h) (require l < B_pre), J = √(B_pre² − l²) (require J > 0 and (r − u_hi)·J > δ'), x_0 = max(0,(u_hi + δ'/J)/r), p_1 = B_pre(r − u_hi) (require p_1 > δ'), Y = (s_hi·g_hi − √(p_1² − δ'²))/r (must be > 0 and < lo as before); the triangle (x_0, V_3(x_0)), (1, V_3(1)), (1, Y) is removed with the same six-term T-sum, negative-tilt condition x_0 ≥ |t|/(r(wg+|t|·u_lo)) (v1: u_lo). The kernels' `B_pre` constants: z41C/D/G/H = 1.333333 (cos ≥ .8) for every pivot with index ≥ 3; z41I/J = .8944 for L_3 only (z41I: `a.j==5`), z41M/N/P/Q and h42C-F = .8944 for j ≥ 5 (z41M) or j = 9 (h42E) and 1.333333 for S_3 and L_6 (predecessor cosine ≥ .8). **Soundness rule (v1, replaces the v0 note).** B_pre, cut and κ are not properties of a kernel but of the box hypothesis: given the floor p_pre on the predecessor cosine that the box guarantees, take cut = p_pre, the sine bound rounded UP, B_pre = ⌊p_pre/√(1−p_pre²)⌋ at the working precision (p_pre = 2/3: 2/√5 > .8944; p_pre = .8: 4/3 = 1.333333) and κ = max over earlier poles of r/u (below). Both constant families are sound for their own hypothesis: the .8 constants are unsound only on boxes where the hypothesis guarantees merely 2/3; the 2/3 constants stay sound on floor-.8 boxes but are weaker. The z41wide runs (I/J/L) intentionally mix, soundly: L_4 has floor .8 (u_3 ≥ .8 is part of its hypothesis) while κ = 1.25 comes from L_2 ≥ 2/3. Prover: carry the floor as a per-box parameter, assert the box hypothesis lies inside the floor, and derive the constants. Witness that the mix is unsound otherwise: predecessor cosine .7, r_pre = 1, pole u = .5, r = .95 satisfies q_pre·q ≥ |q|² (.9197 ≥ .9025) yet violates r ≤ .8u + .6√(1−u²) = .9196. Exactly verified constants (rational arithmetic): G_2(.8)/.8 = 1.125; G_3(.8)/.8 < 1.17 (z = .978); (3/2)G_3(2/3) < 1.335 (z = .961, value 1.3313); (3/2)G_4(2/3) < 1.374 (√(5/6) < .913, value 1.3723); G_3(2/3) < .88751; 2/√5 > .8944 ((.8944)²·5 < 4); √5/3 < .745357; 666666·(1/10⁶) < 2/3 and .745357² + .666666² > 1.
* `saving` and `second_gain` are applied to each pivot in both planes: in the plane of `a` the subtractions are saving(a, +t, g=1), saving(b, −t, g=−γ), second_gain(a,+t,g=1), second_gain(b,−t,g=−γ); and symmetrically in the plane of `b`.

M_up = max(the corrected expression, the kernel asserts it is ≥ 0) rounded UP; all subtractions are lower bounds.

### 3.2 The negative moment N_low (fan of triangles)
Rays P_j = (−X_j, Y_j)/E_j in the (axial, transverse) plane, listed in order: X_j = 32² − u², Y_j = 64u, E_j = 32² + u², for u = 32, 31, ..., −48 (81 rays; the first points toward +transverse, the 33rd toward −e, the last has positive axial and negative transverse component). The determinant of consecutive rays is exact. For each ray, the admissible length is ρ_j = 1/max(1/8, support_j) with support = the upper support bound of the whole body in that direction:

    support(P) = max{ (κ/2)(E + P_axial)  [ball with diameter [0, κ e]],
                      r_a^hi · Ĝ_{k_a}(n_a·P),   r_b^hi · Ĝ_{k_b}(n_b·P_projected) }.

Here n_a·P = −X·u(a) + Y·s(a) with the sign-correct interval end; n_b·P uses X and Y·(γ·s(b)) (in-plane component only), choosing the endpoint that maximises; Ĝ_k(z) is an UPPER envelope of G_k at the argument rounded up (scaled by the ray norm, `value(z,E,j)`): table lookup of G_k at multiples of 1/8192 (arguments rounded up to the next multiple, values rounded up and +1 unit) or the algebraic tangent family of spec66 COMMON_meridian §2 for the square kernels; G_k(t) is clamped to t ∈ [−1,1]. κ = ball diameter factor from the table §1: **[4+8 DIFFERENCE]** κ depends on the configuration and cut (z41C/D/G/H: κ = 1.17 if L_4 is present, 1.125 if L_3 or S_3 is present, 1.25 for L_5/L_6 in z41G/H, 1 if both are second poles; z41I/J: 1.25 for L_3/L_4, 1.125 for S_3 with L_2, else 1; z41M/N/P/Q and h42C/D: 1.335 for L_4, 1.25 for L_3, 1.125 for S_3 with L_2, else 1; h42E/F: 1.374 for L_5 and L_6; values are maxima over what is present). The factors come from r/u ≤ (3/2)·G_i(2/3) ≤ 1.25, 1.335, 1.374 for i = 2,3,4 (tmp/h42radius.md "新阈值参数") and G_2(u)/u ≤ 1.125 for u ≥ .8, G_3(u)/u at u = .8 giving 1.17 for L_4 (z41meridian.md:23). Only ONE κ per box (the largest required). Per-kernel constants (v1, verified from the kernel diffs): z41C/D/G/H κ = 1.17 (L_4), 1.125 (L_3/S_3), 1.25 (L_5/L_6 in G/H), B_pre = 1.333333, cut .8. z41I/J: asserted cut = 666666; κ = 1.25 for L_3 and L_4, else 1.125 with S_3 and L_2, else 1; L_3 turn rule cut 2/3 with B_pre .8944; L_4 and S_3 use the hard-coded .8/.6 turn rule with B_pre 1.3333. z41M/N: κ = 1.335 (L_4), 1.25 (L_3), 1.125/1; B_pre .8944 for j ≥ 5; L_4 turn rule cut 2/3; S_3 stays .8. z41P/Q (z41lower): M plus the lower-cosine cap of `z41lower.md` and assertion da = 5. h42C/D: M with κ = (da = 7 ? 1.335 : da = 5 ? 1.25 : db = 3 ? 1.125 : 1). h42E/F: κ = 1.374 for da ≥ 9; B_pre .8944 only for j = 9 (L_6 and S_3 keep 1.3333); L_5 turn rule 2/3 with sine .745357; L_6 turn rule at cut .8. Rays: u = 32..−48, 81 rays; tilts as in §3 in the listed order; a tilt is skipped if M_up > 50·U; ρ = ⌊U²/max(U/8, support)⌋.

Then, with F = x + t y (so −F ≥ 0 region), b_j = ρ_j·(−F(P_j))_+ (round ρ DOWN and the nonnegative values down); skip a triangle if either endpoint has F > 0; contribution |det(P_{j−1},P_j)|·ρ_{j−1}ρ_j(b_{j−1}² + b_{j−1}b_j + b_j²). N_low = Σ contributions rounded DOWN. [Equivalent to spec66 §3 with N = 12∫F_−².] The 4+8 runs add no further rays.

### 3.3 Envelope tables (G_k upper bounds)
Caps recipe (v1, reproducible): K = 8192; for each order j start at h0 ∈ {.5, .707107, .809017, .866026, .900969} (j = 3..7), step h += max(1, (U−h)/(10K)) until K·T_j(h) ≥ m·U^j for the rounded-up argument m/K, and use the value 1 + h^j/U^{j−1} (upper bound, not minimal; G_2 value 1 + (K+m)U/(2K)). Alternatives are sound if they are upper bounds.
k = 2: exact (1+z)/2. k = 3: 4g³−3g = z. k ≥ 4: upper bound from Chebyshev: for any h ∈ (cos(π/k),1] with T_k(h) ≥ z the number h^k is an upper bound of G_k(z); the archive tables use steps 1/8192 and the lower start values cos(π/k) rounded DOWN to the millionth (checked: j = 5: 4h > 1 and (4h−1)² > 5; j = 6: 4h² > 3; j = 7: h > .9 and 8h³−4h²−4h+1 > 0; tmp/z41I.py `caps`). For z = −1 the tables use the exact end values. The square kernels use tangent lines of G_k at T_k(z0) (slope d = z0^{k−1}/U_{k−1}(z0), intercept d·U_{k−2}(z0), slope rounded DOWN, intercept rounded UP + 1 unit), which is the same family as spec66 §2. Any valid upper bound is sound.

## 4. The cube / octahedron first-moment (volume) test (z41I, z41J; kernel `cube`)

Additional exclusion, tried after the section test fails on a box; needs Δ lower bound ≥ .02. With the chosen poles a, b and f(X) = (e + a + b)·X (so f is a first-moment functional), Δ = |det(e,a,b)| = r_a r_b √(1−u_a²)√(1−u_b²)√(1−γ²) (all lower bounds; require Δ_low ≥ .02). Facts (tmp/z41wide.md "体积一阶矩"):

    24∫_P f_+ ≤ 3⁴/Δ,        24∫_P f_− ≥ Σ_triangles |det(d_i,d_j,d_k)| ρ_iρ_jρ_k [−f(d_i) − f(d_j) − f(d_k)]_+   (with f evaluated at the points ρ d),

(simplex bound on the three slacks 1−e·X, 1−a·X, 1−b·X; and inner tetrahedra on a mesh of a cube/octahedron surface). Because ∫_P f = 0, a box is excluded if N1_low · Δ_low > 81 STRICTLY.

* Mesh (circle kernel): cube of half-side 3: each of the 6 faces is cut into 6×6 unit squares, every unit square split along one diagonal into two triangles; every triangle has |det| = 3. Square kernel: octahedron |x|+|y|+|z| = 5 split along integer coordinate lines into unit triangles, |det| = 5.
* Frame: e, v_L, and the third axis with v_S = γ v_L + √(1−γ²) v_3 ; pole a = r_a(u_a e + s_a v_L) (long), b = r_b(u_b e + s_b(γ v_L + √(1−γ²) v_3)). For each mesh vertex d, ρ = 1/max(1/8, support) with support = max(ball, r_a G_k(n_a·d/|d|)|d| , r_b G_k'(n_b·d/|d|)|d|); the scalar products and the norm are bounded UP (per coordinate by sign), G_k is used in its homogeneous form |d|·G_k(t/|d|) (clamp the argument to ≤ 1). The value −f(d) is bounded below per sign.
* [4+8 DIFFERENCE vs spec66] This test does not exist in spec66; the σ in 24∫ is the first moment (factor 1, not the factor 8 of the second-moment test).

## 5. Cover rule (box tree)

As spec66 §7 with these 4+8 parameters: depth-first bisection of the side maximising weight·width with weights (d_L, a_L, d_S, a_S, γ) = (4, 5, 4, 5, 2) (kernels z41C/G/I/M/P), integer midpoints; minimum width `step` = 100·10⁻⁶ = 10⁻⁴ (never split a side of width ≤ step); a node count above `limit` or a failing unsplittable box FAILS the whole run (never accepts). **Closed boxes** with common boundary. Identity checked by the archive for every successful run: nodes + 1 = 2·(non-integral leaves + integral leaves) (non-integral = discarded by §2 or by an empty radius range; integral = excluded by §3 or §4), and, in the z41I-type runs, integral leaves = (section-test leaves counted by tilt index) + (volume leaves); the volume leaves are the 10th/23rd report entries (`report[23]`). Order of exploring children does not matter.

## 6. Rounding rules (what needs which bound)

| quantity | bound | why |
|---|---|---|
| r_lo, a_lo, u_lo, s_lo, g, γ_lo-based dets | DOWN | enter lower bounds of N or Δ or subtracted gains |
| r_hi, u_hi, s_hi, H, hi-heights, support values | UP | M_up, supports, axial test |
| ρ (ray length) | DOWN | inner fan |
| corrections subtracted from M | DOWN | lower bound of the saving |
| T-values in the six-term sum | DOWN (nonnegative) | |
| comparisons | STRICT | ties are unstable |
| square roots | integer isqrt, bound by squaring | no floats in decisions (floats may seed a search) |

## 7. Meaning of check values

For each run the archive reports (nodes, non-integral leaves, integral leaves, least positive gap in millionths of N − 8M restricted to section-test leaves). The gap's smallness (1–10) is a stopping artifact, not tightness. A new implementation with another ray fan or tilt list gets different counts; deviations are not errors but must be explained (spec66 README convention 7).

## 7b. Negative controls (v1, labelled)
Must FAIL (arithmetic witnesses): (M1) tie box N_low = 8·M_up exactly. (M2) axial test tie: r = 1/3, u = −1 gives 3·r·G(1) = 1, which must NOT be excluded (strict). (M3) perturbed constants: B_pre = .8945 breaks 5·B² < 4; cut .8 on a floor-2/3 box fails the witness above; κ = 1.33 below (3/2)G_3(2/3) = 1.3313 breaks the ball bound at the tangent sample. (M4) unit test of the exact polygon moment: |det|(A²+AB+B²) must equal the triangle integral.
Regression guards: widened domains (e.g. L_4 floor .8 → .7, a_L lower .616 → .5, γ range) and tilt-list shuffles are expected to fail but are kernel strength, not math-forced; no full-body counterexample is known.

## 8. Ambiguities / items the prover authors must decide (full list in the README)

1. The kernels are the only exact statement of the sign/direction conventions for `saving` and `second_gain` in the OTHER pivot's plane; the markdown only says "use the same method". The mathematically sound reading is the one here (spec66 §5 sign of τ and g = −γ).
2. For L_5/L_6 (z41G/H, h42E/F) the archive writes "a ∈ [.333333,1]" in the circle kernel and "r ∈ [.333333,1]" in the square kernel (tmp/z41G.py box a = [−U,.8,.333333,U]; tmp/z41long.md:9-11).
3. κ for the S_3 column when L_5/L_6 is the long pivot (1.374 uses the L_4 predecessor bound, the S_3 factor 1.125 is dominated).
4. The ball factor 1.17 (L_4, cut .8) versus 1.335 (L_4, cut 2/3): both are valid for their own hypothesis; do not mix.
5. The cube mesh is "Z = 3" (kernel); the md text says "半边长 3" (half side 3) — consistent.
