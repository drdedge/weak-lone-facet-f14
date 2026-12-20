# COMMON_tilted3d48: the tilted three-dimensional moment test for the 4+8 azimuth theorem (kernels K and O)

Shared by `z41ko.md` and `z41extension.md`, and used for the 4+8 part of `z41MN.md` (s < .5 reduction). Master texts `tmp/z41middle.md` (headed "统一余弦切换与中等方位限制") and `tmp/z41final.md`; kernels read as text: octahedral family `tmp/z41K.py` (+`z41K4.py`, `z41K5.py`, C: `z41K.c`/`z41K2.c`/`z41K3.c` including `l26seven.c`), cube family `tmp/z41O.py` (+`z41O4.py`, `z41O5.py`, C: `z41O.c`/`z41O2.c`/`z41O3.c`), drivers `tmp/z41ko.py`, `tmp/z41kofine.py`, `tmp/z41extension.py`, ledger `tmp/z41collect.py`, rational guard `tmp/z41guard.py`. It is the 4+8 analogue of `../spec66/COMMON_3d_moment.md` and of the 5+7 file `l26eps57` (spec57 if present; the 5+7 master text is `tmp/l26eps57.md`, which this file's formulas reproduce for m = 2,3,4). Statement only; no code. Our own implementation of the meridian fallback is `../lf48b/m41.py` (OURS); the 3-D K/O kernels have NO implementation of ours yet (`../lf48d/README.md` G7).

## 0. What a box certificate proves

Hypothetical body as in COMMON_meridian48 §0, with in addition the pair of pivots (L_i, S_j) of the six configurations below and the alignment s = ½|v_L + v_S| (so γ = v_L·v_S = 2s² − 1) in a closed s-band. A certificate for a (parameter box × arc/slab cell) is a pair (N_low, M_up) with N_low ≤ N = ∫(−T)_+, M = ∫T_+ ≤ M_up and N_low > M_up STRICTLY (∫T = 0 by centring; first moment, factor 1, not 8). The archive reports score = floor(D·N_low/M_up) with D = 10⁹ (K) or 1,024,000,000 (O); D is ONLY a scale unit (the O value 1,024,000,000 is 2¹⁰·10⁶; a printed O minimum "1024000002" is ratio 1.000000002). A leaf is accepted iff N_low > M_up STRICTLY (score ≥ D asserted by the driver after the strict comparison). v0's "acceptance floor 1.024" was a misreading and is withdrawn: the acceptance threshold is ratio > 1 for both K and O.

## 1. Configurations and parameters

Poles are chosen by the first-cosine-below-threshold rule (long: first u_i < 2/3, one of L_2, L_3, L_4; short: first u_i < .8 from the second pole, S_2 or S_3; `tmp/z41middle.md` header). Archive codes m = (chain length) − (pivot index) − 1:

| pivot | code m | pivot ball factor κ for the early poles | cot range (kernel domain) | a_min (r/G_i) | support order of poles pivot..n−2 (G_m) |
|---|---|---|---|---|---|
| S_3 | 0 | 1.125 (S_2 ≤ 1.125 u) | [−.100, 1.334] | .78 | none (pivot is penultimate) |
| S_2 | 1 | 1 | [0, 1.334] | .78 | G_1(t) = t_+ |
| L_4 | 3 | 1.335 | [−.500, .895] | .80 | G_3 |
| L_3 | 4 | 1.25 | [−.500, .895] | .80 | G_4 |
| L_2 | 5 | 1 | [.100, .895] | .78 | G_5 |

Six configurations (L_2,S_2), (L_2,S_3), (L_3,S_2), (L_3,S_3), (L_4,S_2), (L_4,S_3), each in the two orders of "+" and "−" arm (12 codes written 10·m_+ + m_−: 51, 50, 41, 40, 31, 30 and 15, 5, 14, 4, 13, 3). The "+" arm is the one with the smaller A/r: define for a pivot pole q = r(Be + v)/A, B = cot θ, A = √(1+B²) (so the pole is q = r(Be + v)/A); then Q := min(A_+/r_+, A_−/r_−) = A_+/r_+ and A_−/r_− = R·Q with R ≥ 1. (Same convention as spec66 COMMON_3d_moment §1.) Archive domains (tmp/z41middle.md "余切、长度和尺度"; z41final.md; arms:2037-2051): Q ∈ [1.28, 2.565], R ∈ [1, 2.35], arm cotangent ranges as in the table (the kernels use the wider ranges; arms:2037-2051's per-configuration domain table is the archive statement that these boxes finally serve), s ∈ [.282, .5] (and [.316, .5] for the extension).

Facts used (all P; archive derivations): with a_i = r_i/G_i(u_i) ∈ [a_min, 1]:

* H_i(B) := A/G_i(B/A) ≤ A/r ≤ H_i(B)/a_min, i = 2,3,4 (S_2/L_2: H_2 = 2A²/(A+B); i = 3: H_3 closed form via 4z³ − 3z = B/A, H_3 = A/z³ ... (cubic); i = 4: H_4 = 4A·U-th... via G_4). H_i is convex-then-increasing with its minimum at B = tan(π/(2i+2)) of value sec^{i+1}(π/(2i+2)): 1.5396, 1.3725, 1.28 for i = 2,3,4 (tmp/z41middle.md; verified by z41guard.py assertions 27·15396² < 64·10⁸, (1000+414)² < 2·10⁶ < (1000+415)², 5(10⁶−325²)² < 4·10¹² < 5(10⁶−324²)², (1+.324²)⁵ > 1.28²).
* Axial rule for long poles: kQ ≤ 3·A·G_{9−i}(−B/A) (long arm supplies support ≥ 1/3 toward −e).
* Turn-loss lower bounds when the predecessor cosine is ≥ d (d = .8 for S_3: w = .9, B ≤ .65, sine .6; d = 2/3 for L_3: w = 5/6, B ≤ .30, sine .745357; d = 2/3 for L_4: w = .89, B ≤ .47): kQ ≥ (1+B²)/(w(√(1−d²) + dB)); the kernel verifies on a B-interval [a,b] that (1+B²) − h·w(z + dB) ≥ 0 for all B in the interval by evaluating the convex quadratic at its clamped minimiser B* = h·d·w/2, with h := the value at the upper end minus 10⁻⁴; if true, the lower bound max(H_i low, h) is used (tmp/z41middle.md "余切、长度和尺度", `bounds` in z41K.py, `rangeH` in z41O.py).
* Bounds for the dimension numbers: 1.28 ≤ kQ < 3 for all pivots, kQ ≤ 2.565 on the short arm; hence 1.28 ≤ Q ≤ 2.565, 1 ≤ R ≤ 2.35 (3 < 1.28·2.35).

Feasibility of a box: compute Q_lo = max(lower bound of A_+/r_+, (lower bound of A_−/r_−)/R_hi, 1.28), Q_hi = min(2.565, upper bound of A_+/r_+, (upper bound of A_−/r_−)/R_lo); the box is infeasible (counted in the "empty" column) if Q_lo > Q_hi.

## 2. The positive moment

Frame e, D, w orthonormal; v_± = ±cD + s w, c = √(1−s²). Write P = x e + yD + z w and divide coordinates by Q. With tilt parameters ν > 0 and ε ∈ (−1,1) (NOT required nonnegative — [4+8 DIFFERENCE] relative to l26eps57, where ε ≥ 0; the archive gives sign by which arm is "+"):

    T = x + ν(s z + ε c y),   p = ν(1+ε)/2,  q = ν(1−ε)/2,  u = 1 − pB_+ − qB_−.

Slacks 1/Q − x, 1 − B_+x − cy − sz, R − B_−x + cy − sz enter T with coefficients −u, −p, −q. If p, q, u > 0:

    M ≤ (u/Q + p + qR)⁴ / (48·c·s·u·p·q)        (equivalently (u/Q + νh)⁴/(12 c s u ν²(1−ε²)), h = (1+ε)/2 + (1−ε)R/2).

Box version: with Q ∈ [Q_0,Q_1], R ∈ [R_0,R_1], B_σ intervals, u ∈ [u_0,u_1] > 0 (u_0 from the upper cot ends, u_1 from the lower ends), second normalisation ℓ = (u/Q + p + qR)/(u/Q_0 + p + qR_1) ≤ 1 (divide coordinates by ℓ again):

    M_* = max_{x ∈ {u_0,u_1}} (x/Q_0 + p + qR_1)⁴ / (48·min(cs)·x·p·q),     Q·ℓ ≤ Q_* = (u_0 + (p+qR_1)Q_1)/(u_0/Q_0 + p + qR_1),   R/ℓ ≥ R_* = R_0(u_1/Q_0 + p + qR_1)/(u_1/Q_0 + p + qR_0).

Rounding: Q_* UP, R_* DOWN (the archive stores them in thousandths; R_* may be weakened to 2, whichever is smaller, `min(2000, ...)`), min(cs) at an s-endpoint (c·s concave in s), M_* UP (the function is convex in x, max at an end).

Archive recipes for ν and ε (v1, read line by line; any ν > 0, |ε| < 1 with p, q, u > 0 is sound; only the cover size depends). Let Bsum = (a+b+c+d)//2 where a, b, c, d are the four cot ends (B_+lo, B_+hi, B_−lo, B_−hi in the kernel's order) in thousandths, and R the upper end of the R-interval in thousandths.

Kernel K: z = 45 if Bsum ≥ 2310, 48 if ≥ 1900, 51 if ≥ 1400, 55 if ≥ 1040, else 60; then z = min(z, 48 / 51 / 55 / 60) when R ≥ 1550 / 1320 / 1120 / otherwise; ν = z/100. k = 0 if R < 1080, 10 if < 1190, 16 if < 1340, else 24; then, if a ≥ 760 and c ≤ 500 (c the LOWER end of B_−; v0 wrote the upper end, which is wrong), k = max(0, k − 12); then k = min(40, k + 14) if the "+" arm is long (arm code ≥ 3) else k − 14 (the sign of ε therefore depends on the arm); ε = k/100. Retry variants (add, w) ∈ {(6,8), (11,6), (2,14), (−3,−8)}; a variant is skipped if (select + add)·max(b, h) ≥ 99500. Resulting bound: M ≤ ⌈D·(u/Q + νh)⁴ / (12·sc·u·ν²(1−ε²))⌉ with h = (1+ε)/2 + (1−ε)R/2, u = 1 − ν((1+ε)b + (1−ε)d)/2000 (upper cot ends for u_lo, lower ends for u_hi). Q_* and R_* as above with R_* capped at 2000.

Kernel O: ν = r/1000 with r = 450 if Bsum ≥ 2290, 480 if ≥ 1900, 510 if ≥ 1400, 550 if ≥ 1050, else 600, then min with 480 / 510 / 550 / 610 when R-lower k ≥ 1540 / 1310 / 1110 / otherwise. slope (= 1000·ε) = 0 if the R upper < 1080, 90 if < 1190, 160 if < 1330, else 235; if a ≥ 750 and e ≤ 510 (e lower end of B_−): slope = max(0, slope − 125); then slope ± 145 by arm. Retry (du, de) ∈ {(54,97), (112,58), (9,165), (−27,−64)}. p = ν(1000+slope)/2000, q = ν(1000−slope)/2000, bound(x) = D(x/Q + p + qR_hi)⁴ / (48·x·p·q·cs).

Validity conditions that every choice must keep: ν > 0; |ε| < 1; p, q, u > 0 on the whole box; the SAME p, q, u for the positive and the negative side of the test; the arc and slab families cover the circle/interval completely and the Q, R, B boxes tile the domain; boundaries are closed.

Sign conventions (resolved): v_σ = σ c D + s w, w'_σ = −σ s D + c w; the "−" arm tables are the mirror (y ↦ −y) of the "+" arm. ε enters T as ν(s z + ε c y) and may be negative.

## 3. The negative moment (inner tetrahedra, same as spec66 §3)

Rays P_i = integer points of an octahedral surface |P|₁ = n (K; n = 7..11 in the 4+8 runs; every elementary triangle has |det| = n) or cube surface |P|_∞ = n (O; n = 4..7), mesh symmetric under y ↦ −y, triangulation star-shaped around 0 (spec66 §3). For each ray choose ρ_i ≥ 0 DOWN with ρ_i P_i inside the scaled body (below). Then

    N_low = Σ_triangles |det(P_a,P_b,P_c)|·ρ_aρ_bρ_c·[ρ_a(−T(P_a)) + ρ_b(−T(P_b)) + ρ_c(−T(P_c))]_+ / 24   (Jensen at the tetrahedron centroid, as spec66 §3; the same units as M_up above),

with −T(P_i) = −x − ν(s z + ε c y) bounded BELOW: use s_hi when z > 0, s_lo when z < 0 and the sign of ε·y chosen so that the bound is a lower bound; c from [c_lo,c_hi] similarly. Triangles with Σ ≤ 0 are omitted.

Radius ρ(P) = 1 / max(supports) where every support is an UPPER bound of the scaled support of the whole body in direction P (units: coordinates already divided by Q; later multiplied by Q_*):

1. **Root and first poles / early poles.** (x + Z)/2 for the root and both first poles (ball with diameter [0,e]); multiply by Q_* (the root bound scaled by Q·ℓ ≤ Q_*). When a pivot has index ≥ 3: for x > 0 use κ(x+Z)/2 with κ from §1 (κ = max over the arms' pivots), and for x ≤ 0 additionally w(d x + √(1−d²)√(y²+z²))_+ with (d, w) from the arm with the larger κ (L_4: d = 2/3, √(1−d²) = .745357, w = .89; L_3: d = 2/3, w = 5/6; S_3: d = .8, √ = .6, w = .9). The archive's kernel selects ONE branch (L_4 before L_3 before S_3); a sound reading is the maximum over every applicable branch. (For x ≤ 0 the L_3 branch dominates the S_3 branch: the difference is −.329x + .162 √(y²+z²) ≥ 0.)
2. **Poles pivot..n−2 (m ≥ 1).** In units k·Q (arm σ): ≤ A·Z·Ĝ_m((Bx + V)/(AZ)) with V = v_σ·P = σ c y + s z; the scaled support divides by k (R for the "−" arm: multiply that arm's admissible length by R_*). G_m by the tangent upper bounds of spec66 §4 (F_j facts) and, for m = 5, by the tangent family A G_5(l/A) ≤ d_0(aA + l) with a = 8t³ − 4t, d_0 = t⁴/(16t⁴ − 12t² + 1) for any t ∈ (cos(π/5), 1] (t tried from a float guess, verified by integer inequalities); for m = 1, G_1(t) = t_+; for m = 3, 4 the 5+7 formulas of `tmp/l26eps57.md` ("For m = 2,3 ... For m = 4: G_4(l) ≤ (1+t)(l + 1 + 2t)/(8t)"); m = 0 has no such poles.
3. **Penultimate pole (index n−1) and last pole (index n).** The penultimate direction n_{n−1} = cosψ e + sinψ(C v_σ + S w'_σ), w'_σ = −σ s D + c w, C² + S² = 1, ψ ∈ [0,π], is a single unknown per arm shared by all rays of the cover cell; the last pole is q_n = ½|q_{n−1}|(n_{n−1} + h) with |h| ≤ 1 (ball with diameter [0,q_{n−1}]) and h·w ∈ [a,b] a slab (the slab list partitions [−1,1]). With J(P) ≥ 0 an upper bound of h·P over the cell (slab bound: clamp form or dual form of spec66 §5) and W' = w'_σ·P:

        support(q_{n−1}) ≤ 2L_m(0),   support(q_n) ≤ L_m(J),   both ≤ L_m(Z),
        L_m(j) = ½ A Ĝ_m((B cosψ + C sinψ)/A) [ j + x cosψ + (CV + SW') sinψ ]_+ ,

   and for any rational λ > 0:  L_m(J) ≤ (d_0/(8λ)) (J + λ a A + √((x + λB)² + [C(V + λ) + SW']_+²))²  (m = 5, with the (a, d_0) of item 2; for m = 1 with the first factor positive take a = 0, d_0 = 1; for m = 3, 4 use the l26eps57 constants). For m = 0 the pivot IS the penultimate pole (its direction is known: ψ = θ_pivot, no (C,S) unknown): support ≤ max{0, Bx + V, (Bx + V + A·min(J, J'))/2} with J' = √(x² + [CV + SW']_+²)·... (the cube kernel's extra bound `z41O2.c`: h·Y ≤ √(x² + [CV + SW']_+²) for any (C,S)-arc containing the displacement's transverse direction). All these bounds are convex in B ⇒ for a B-interval take the larger of the two end bounds, each computed with its own rational (t, λ) EXCEPT that a multiplier entering a convex envelope must be the same at the two ends (spec66 §5 "endpoint rule").
4. ρ = 1/max{item 1, items 2 and 3 divided by k}, all pieces rounded UP, capped at 10 (the kernels' `min(10·U, …)`).

The cover must hold for every pair (arc_+, slab_+) × (arc_−, slab_−) (independent choices on the two arms) and every ray in the same cell; internal nodes of the arc/slab lists store the pointwise minimum radius over descendants so one test serves all descendants.

## 4. Local return to the meridian (the `projected` step)

When the three-dimensional test fails but the box in (B_+, B_−, R) is small ("b − a + h − m ≤ 200" thousandths, or single B-cells), the archive tries to exclude it by the section test of COMMON_meridian48 applied to the corresponding POINT-of-view box: long pivot code {m=3: L_4 → code 7, m=4: L_3 → code 5, m=5: L_2 → code 6}, short pivot code m + 3 (S_3 → 3, S_2 → 4); cosine range from the cotangent interval: cos ∈ [B_lo/√(1+B_lo²) (rounded down), B_hi/√(1+B_hi²) (rounded up)]; normalised radius a ∈ [max(a_min, H_lo/(kQ)_max), min(1, H_hi/(kQ)_min)] with H_i the lower/upper values of H_i over the B interval and the kQ ranges from Q, R; γ ∈ [2 s_lo² − 1, 2 s_hi² − 1]. The meridian run uses cut = .666666 (so L_3, L_4: predecessor cosine ≥ 2/3), step 100·10⁻⁶ and a node limit of 45. In the K4/K5/O4/O5 versions: (a) the local return is retried with the Q-range bisected up to 4 times (K5: only if max cot width ≤ 9 thousandths); (b) on failure the B-box is bisected up to 9 levels (K4: 9, K5: `tiny` depth 5) with each half passing; (c) "fine(...)" in K5 tries six (ν, ε) variants {(0,0), (5,7), (10,16), (1,13), (−5,−9), (9,1)} on each tiny box before bisecting (depth 8: R if 3·ΔR ≥ 2·max(ΔB), then the wider B). Only the final "pass" lines are evidence; "refine" and "open" lines are not.

Soundness of the return: the meridian run excludes ALL bodies whose pivots satisfy those boxes (it does not depend on (Q,R) except through the a-range), hence it excludes the 3-D box regardless of arcs/slabs.

## 5. Cover and drivers (v1: the full schedules)

Parameters per refinement depth d = 0..4 (n, arc width w, B-step b, R-step r, slab parts g): K: (7,85,90,74,2), (8,65,60,45,2), (9,50,45,33,3), (10,47,30,23,3), (11,35,25,18,4); O: (4,60,90,70,2), (5,45,53,43,2), (5,38,44,36,3), (6,33,34,25,3), (7,26,23,17,4).
* Arcs (S in thousandths, an arc never straddles 0): K: sign +1: width w for a < 200 else 3w; sign −1: width 200; extra knots ±{750, 820, 885, 935, 965, 985, 995, 999} when w ≤ 45. O: for each sign start a at −1000; sign +1 ends/widths (−590, 2w), (0, w), (210, w+3), (1000, 3w); sign −1 width 150 up to 0 and up to 1000.
* Slabs: [−1000, 1000] in steps of 2000//g, except g = 3 gives [−1000, −333, 333, 1000].
* R cuts: mesh(1000, 1780, r)[:−1] + [1780, 1850, 1950, 2070, 2210, 2350].
* B grids: range(low, high, step) + [high] with low {0: −100, 1: 0, 3: −500, 4: −500, 5: 100}, high 895 for m ≥ 3 else 1334.
* Mesh: any star-shaped triangulation symmetric under y ↦ −y (octahedron |P|₁ = n, or cube with n×n squares per face, each triangle det n).
* Weights of the lower bound −T: −1000000x − r·max(sz, tz) − the ε-term, per mesh vertex.
Driver (`z41ko`): s-bands K: (360,391), (391,436), (436,500); O: (360,395), (395,440), (440,500). Base depth 1, or 2 for modes 51/41/50/40 at l = 360; on "refine" escalate to 4. Fine (`z41kofine`): bands (320,360), (300,320), (282,300); base depth 2 for modes 41/50/40/51 else 1; +1 if l < 320; mode 51 at l = 320 uses base 4. Mode order 51, 41, 50, 40, 31, 30, 15, 14, 5, 4, 13, 3. Ledger (`z41collect`) targets: 51: 316, 50: 300, 41: 310, 40: 282, 31: 282, 30: 282 (lower s ends reached); variants {ko: 0, kofinek: 0, kofineo: 2, lastK: 4, lastO: 4, close: 5, extension: 6}.
Local return (v1 details): long code {3: 7, 4: 5, 5: 6}, short code m+3, cut 666666, step 100, limit 45; trigger when (B-width) b − a + h − m ≤ 200 or single cells; box: cos from the cot interval rounded outward, a ∈ [max(.80 or .78, U·p/Qmax), min(U, U·r/Qmin)], γ ∈ [2s²−1, 2t²−1] with thousandths squared in 1e6 units.
Soundness of the schedule: nothing above is mathematically forced; a prover may use any cover satisfying the validity conditions of §2.

## 6. Checks

* `tmp/z41guard.py` (rational guard): for B ∈ thousandths, the enclosures of H_2, H_3, H_4 in both kernels contain the exact values; the ranges `bounds` and `rangeH` satisfy lower ≥ 1.28, upper ≤ 2.565 (codes 0,1) or < 3 (others); the two long lower bounds (a_3^S bound .779346 < .78 at cot −.076; a_3^L bound .799784 < .8 at cot −.313) hold (also used by `z41lower.md`); 3·100 < 128·2.35.
* identity-free: no node count identity is asserted for the moment leaves.

## 6b. Negative controls (v1, labelled)
Must FAIL: (M1) tie cell: N_low = M_up exactly must be rejected. (M2) a cell with p ≤ 0 or u ≤ 0 (e.g. ν too large for the cot range) must be rejected before any bound is formed. (M3) a mesh whose triangulation is not star-shaped (a vertex outside the hull) must be rejected by the det-sign check. Regression guards: shrinking the s-band lower end below the archive floor (282) or widening Q beyond 2.565 are expected to fail but are not math-forced.

## 7. Ambiguities (the prover authors must decide)

1. The (ν, ε) schedule, mesh radii, arc/slab lists and refinement depths are heuristics; the archive only fixes the final PASS ledger. Any valid cover of the same domain is acceptable. (Compare spec66 l23split ambiguity "ν table".)
2. (Resolved) Sign conventions in §2 above.
3. `z41K3.c`'s "middle" (common third following direction for m = 4, 5) is an alternative relaxation of item 3 (a different support family for mode m = 4, 5); the text says (tmp/z41middle.md "共用倒数第二点方向和末次位移") "m = 3,4 use already existing tangent bounds; m = 1, 5 use the unified form". Which kernel (K2/K3) was used for which mode is encoded by the `advanced` flag of `build()` (`z41K.build(advanced)`: K4 default `advanced=True` → K2, K5 default True, the extension uses `advanced`≥ K2) — the ledger rows (variant 0, 2, 4, 5, 6) in z41collect.py name the driver versions; the prover only needs ONE sound family.
4. (Resolved) The scale 1,024,000,000 of O is only a unit; the acceptance rule is ratio > 1 for both families.
5. The source of the 5+7 formulas for m = 3, 4 is `tmp/l26eps57.md`; the 4+8 text refers to it as "已有正切上界".
