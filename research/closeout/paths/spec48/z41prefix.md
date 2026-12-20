# z41prefix: global prefix limits for the 4+8 tree (first-crossing; angle and circle kernels)

Status: SPECIFICATION v1 (label P). Check values are archive TARGETS, not our results. Citations are `member:line` of the archive (`proof-data.zip` members under `tmp/`; `arms:NNNN` is the source `arms.tex`). Sources: `z41prefix.md` (note), `e28angle.md/.py` (first-crossing lemma; basis of spec57 `e28angle`), kernels `z41A.py` (angle), `z41B.py` (circle), `z41E.py`/`z41F.py` (short-third variants, see `z41short.md`), logs `z41A.log`, `z41B.log`; arms:1882-1905. v1 recovered every list and every tuple entry from the kernel text (read as text only).

## 1. Claims (arms:1882-1905)
For a hypothetical body of the 4+8 tree (`COMMON_meridian48.md` §0), a_i = r_i/G_i(u_i):
1. (long radius) a_i^L > .616 for the long poles i = 2,3,4 (a_1 = 1).
2. (short radius) a_i^S > .78 for the short poles i = 2,3.
3. (short two cosine) u_2^S > 0 (negated: u_2^S ≤ 0, which forces θ_0 ≥ 1.5707 for the short pole-2 direction, see run 3).
Each claim is the negation of a hypothesis run as one computer search ("run"). Long chain has 8 poles, short chain 4.

## 2. Mechanism
Notation. One arm A (n poles, n = 4 short or n = 8 long) supplies the "−e" support; the other arm B supplies the poles that are constrained by the heading function. The unit sections are taken along rays v_t (angle kernel) or rays of the circle fan.
* Heading function. Let z be the lateral variable and φ the longitude of the projected L_8 direction. B(z) = G_7(−1)/(−z) when |θ+φ| < π/7 (equivalently z < −cos(π/7) after the chart change), and B(z) = G_6(z) otherwise (checked: both give .48678… at z = −.99 and join continuously). B is nondecreasing in |θ+φ|; take its upper bound at the largest |θ+φ| in the box. Beyond π use B ≤ 1.
* Heading intervals. φ ∈ [−3.1416, 3.1416] is bisected; the projection of a heading interval [L,H] onto ray t is cos(dist(t,[L,H])) when that distance < π/2, else 0. The cap on a pole radius is the combined cap min(full cap, max(short cap, r·B(z)·proj)).
* First-crossing. For the crossing index i = 2..n−2 (i = 2 only for n = 4; i = 2..6 for n = 8), the poles before i are controlled by the nonincreasing a_j, and pole i is the first one that crosses.
* Section test. The one-arm meridian section gives N/M and the deciding comparison is the section lemma N = 12∫F_−² ≤ 8M = 96∫F_+² (centred body), so a leaf is closed when N_low > 8·M_up, strictly (for the angle kernel in the form N/M > 8 after exact rounding).
* Positive moment (both kernels): M ≤ (1+k·H(1))⁴ / (k(1 − k·u/w)) where H(1) = (1/r − u)/w for a pole (u,w) = (cosθ, sinθ) at radius r and tilt slope k. H(1) is quasi-convex in θ (derivative sign = r − cosθ), so its maximum over an interval is attained at an endpoint; use endpoint values.
* Corrections to M: for i = 2 (first pole) the first-pole saving Y = (w+δ′)/(2r), δ′ = √(1−(2r−u)²); for i ≥ 3 the predecessor correction Y = (w − cotα·(r−u))/r. The triangle-moment sum used for N is A²+B²+C²+AB+AC+BC for triangle vertices at the three radii A, B, C along adjacent rays.

## 3. Kernel A (angle), exact lists
Scales: angle grid D = 10⁴ (1e-4 units), G = 10⁸, tilt denominator K = 100.
* Rays: v_t = (−cos t, sin t), t = −1.56 + .04·i for i = 0..68 (integers −15600 … 11600 step 400; 69 rays).
* Tilts: integer hundredths k = 7..40, i.e. slopes .07, .08, …, .40 (the v0 "k = .07…40" was this range in hundredths; it is a full integer list, 34 values). For each box the tilt is chosen per ray by exhaustive max over this list of the certified lower bound; any selection is sound as long as the same k is used for N_low and M_up on that ray.
* Admissibility: K·x ≥ 40·y on every ray (so −F ≥ 0 for all slopes up to .40); this is why rays stop at t = 1.16.
* Outward rounding: trig values are enclosures; the archive uses integer tables; a prover uses Taylor/Machin enclosures (outward).

## 4. Kernel B (circle), exact lists (recommended implementation target, purely algebraic)
Scale U = 10⁷, K = 2¹⁵ (argument rounding unit 1/K).
* Rays: (X,Y,E) = (42²−j², 84j, 42²+j²), j = −43..27 (71 rays); direction (−X, Y)/E.
* Slopes: k = 6..40 hundredths; assert min(100X − 6Y, 100X − 40Y) > 0 on all rays.
* Chebyshev inverse G_n(·): the least z ≥ cos(π/n) with T_n(z) ≥ the argument, then ⌈z^n⌉ at scale U. Arguments are rounded UP to multiples of 1/K. Starting brackets {n=3: .5, 4: .7071068, 5: .8090170, 6: .8660255, 7: .9009690, 8: .9238796, 9: .94}. Special check for n = 9 at the argument cos((π+δ)/9) ≤ .9319.
* Support argument: −cosδ·u + sinδ·s_hi (the larger of the two sign choices, hence sound).
* Heading charts: the heading direction is (−σ(1−p²), 2p)/(1+p²) with σ = ±1 and p ranging over the dyadic halves [−1,0] and [0,1] (four charts), bisected dyadically in p.

## 5. The `solve(n, cut, shift, p, low, j)` tuple (exact semantics)
* n: length of arm A (8 = long, 4 = short).
* cut: α in 1e-4 units (3500 for n=4, 7000 for n=8): the predecessor/cut angle used in the i ≥ 3 correction.
* shift: δ in 1e-4 units (2000 only in the long-radius run, else 0): the angular offset of the opposite-arm direction.
* p: radius-ratio hypothesis for the poles of arm B from index j on (616/1000, 78/100, or 1 in run 3; 0 in the short-third variant of z41E, which uses a different bound, see `z41short.md`).
* low: θ_0 (15707 in run 3, else 0). Asserted: 5·low ≥ 2·31416 and 2·low < D·π.
* j: index on arm B from which the radius hypothesis violates (4 for the long run; 3 for the short-radius run; 2 for run 3). Poles of B before j are bounded by C_j(ψ) = cos^j(ψ/j)· type caps (ψ the angle to the heading) and poles from j on by p·C_{13−n}(ψ): C_9 when n = 4, C_5 when n = 8. In run 3 the bound is C_2 plus ((1+cosθ_0)/2)·C_3(ψ − θ_0).

Runs (archive calls):
1. long radius: solve(4, 3500, 2000, 616/1000, 0, 4).
2. short radius: solve(8, 7000, 0, 78/100) with j = 3.
3. short two cosine: solve(8, 7000, 0, 1, 15707, 2).

## 6. Boxes and the search loop
* For i = 2..n−2 (n=8: i=2..6; n=4: i=2). Initial box (θ, r) = [cut, max(19700, cut+15709)] × [cosδ/3 (scaled), D]; the angular range obeys θ < α + π/2 and for i = 2 θ < 1.97.
* Pre-prune (exclusion of a box): top(i, l, cut)·D < a·G, or 3·C_{n+1−i}(π−δ−θ_hi)·r_hi < cosδ.
* A box is evaluated only when (θ-width) < 1300 and (r-width) < 700 (1e-4 units); otherwise split. Split θ if θ-width ≥ 2·(r-width), else r. Failure if a box cannot be split.
* Heading depth (deep bisection of the heading interval) for n = 8, i = 2: depth 7 / 10 / 13 when (θ-width, r-width) < (300,200) / (100,60) / (12,10).
* Circle kernel: gating (θ-width ≤ U/5, r-width ≤ U/10); heading depth 0/5/8/12 according to m = max(θ-width, 2·r-width) > U/28, > U/80, > U/700, else.
* Heading depth is a heuristic; any depth is sound if the cover of [−π,π] by heading intervals is complete and the cap uses the union over the interval.

## 7. Soundness conditions (what a valid reimplementation must keep)
(i) Every box in the (θ, r) domain is closed by a strict test (N_low > 8M_up) or split; (ii) rays and tilts are fixed lists as in §3/§4 or any lists for which −F ≥ 0 on all rays holds; (iii) all caps use outward rounding; (iv) heading intervals cover [−π, π]; (v) B(z) is evaluated at the maximal |θ+φ| of the box.

## 8. Expected sizes (archive TARGETS)
| negation | angle kernel: integral leaves; min N/M | circle kernel: integral leaves; min N − 8M |
|---|---|---|
| long radius | 47; 8.01713814 | 30; 1.1337284 |
| short radius | 14,842; 8.00000949 | 18,423; .0000567 |
| short two cosine | 13,605; 8.00000577 | 15,850; .0000051 |
Archive per-index hit totals (TARGETS): angle short radius 14352+256+100+80+54 = 14842; angle run 3: 13095+269+107+80+54 = 13605; circle mode 0: 1149+377+101+46+31 hits, 18423 headings; mode 1: 15850 headings; mode 2: 30.

## 9. Negative controls (labelled)
Must FAIL (math-forced):
* (M1) tie box: a leaf with N_low = 8·M_up exactly must be rejected (strictness test).
Regression guards (not math-forced):
* (R0) remove the heading cap (use r instead of r·B·proj) and set p = 1 in run 2: expected to fail, but this is kernel strength, not forced by the mathematics.
* (R1) threshold .616 → .66, .78 → .83: some leaf must fail; (R2) unit test of H(1) quasi-convexity: value at interior points ≤ max of endpoints; (R3) drop strict to ≥ and confirm leaves with margin < 1e-5 exist (run 3 min 5.1e-6).

## 10. Open items for the prover authors
(1) Hard-coded heading-depth schedule is heuristic; (2) the exact cap formulae `top(i,l,cut)` of the pre-prune are in `z41A.py` (read the archive line "top =" for the kernel); implement the generic conservative form: top ≥ max over the box of the arm-A cap, which is monotone in θ and r; (3) the first-pole saving Y is only valid when the first pole direction is the pivot; i = 2 case only.
