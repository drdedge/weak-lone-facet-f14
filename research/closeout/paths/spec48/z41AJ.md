# z41AJ: two-meridian runs z41C–J (long-pole radius/cosine limits, L5/L6 crossing, wide azimuth with volume moment, L4 strengthening)

Status: SPECIFICATION (label P). Archive TARGETS only. Citations member:line. Sources: `z41meridian.md` (runs C, D), `z41long.md` (G, H), `z41wide.md` (I, J and the L4 strengthening "z41L"), kernels `z41C.c/.py`, `z41D.c/.py`, `z41G/H`, `z41I/J`, `z41L` logs; arms:1906-1913 (domain −.334 ≤ d_2^L ≤ .10, a_i^L ∈ [.616,.78]). Shared machinery: `COMMON_meridian48.md` (all of it), and for I, J, L also §4 (cube/octahedron first-moment test). Related spec66 text: `../spec66/COMMON_meridian.md`.

## 1. Claims
Run family C/D (z41meridian.md): given the prefix theorem (z41prefix: u_2^S > 0, a_2^S, a_3^S > .78, a_i^L > .616), any 4+8 body having a long pole with L_j·e ≤ −1/3 satisfies simultaneously
* u_2^L > .10;
* a_2^L > .78;
* u_2^L ≥ .8 ⇒ a_3^L > .78;
* min(u_2^L, u_3^L) ≥ .8 ⇒ a_4^L > .78.
Runs G/H (z41long.md): in the same setting min(u_2^L,u_3^L,u_4^L) < .8; if all three are ≥ .8 then (by a support argument: u_5^L ≥ .8 forces u_6^L < .8, since otherwise the last two poles give support at most G_3(−.8) < 1/3 against −e) one may select L_5 or L_6 with u_i^L ∈ [−1,.8], all earlier cosines from the second pole on ≥ .8, and r_i^L·G_{9−i}(−u_i^L) ≥ 1/3, hence a_i^L ≥ r_i^L ≥ 1/3. The runs G/H exclude this configuration (with S_2 or S_3 selected by u_2^S ≤ .8 or ≥ .8; a_j^S > .78; u_2^S > 0 for S_2). The final inequality used is 4(.68)³ − 3(.68) > −.8 and 3(.68)³ < 1.
Runs I/J (z41wide.md): together with volume first moment, the azimuth γ = v_L·v_S ≥ −1/2 for all six pairings (L_2/L_3/L_4) × (S_2/S_3).
L4 strengthening (z41wide.md §"第四长极点的进一步限制"): for L_4 with S_2 or S_3, γ ≥ −.84, and s² < .08 for the extended range.

## 2. Boxes (closed, 5-D (u_L, a_L, u_S, a_S, γ); u = cosθ, a normalised radius)
Short side (all runs C/D/I/J): S_2 when u_2^S ≤ .8: u_S ∈ [0,.8], a_S ∈ [.78,1]; S_3 when u_2^S ≥ .8: u_S ∈ [−1,1], a_S ∈ [.78,1] (C) — in I/J the S_3 box is u_S ∈ [−1,.8]; γ ∈ [−1,1] (C/D) or [−.5,1] (I, J, G, H); axial points have arbitrary lateral direction.
Long side, run C/D (rows; "earlier poles" = hypotheses on previous long poles):
| row | pole | u | a | earlier poles |
|---|---|---|---|---|
| d2 | L_2 | [−.334,.10] | [.616,1] | none |
| r2 | L_2 | [.10,.8] | [.616,.78] | none |
| r3 | L_3 | [−1,.8] | [.616,.78] | u_2^L ≥ .8 |
| r4 | L_4 | [−1,1] | [.616,.78] | u_2^L, u_3^L ≥ .8 |
(z41meridian.md table §"闭覆盖"). u_2^L ≥ −1/3 follows from r_2^L ≥ 1/3 (positive axial component of the first pole and nonincreasing lengths); r2 need only be checked up to u=.8 since later poles carry the normalised-length lower bound back.
Run G/H boxes: long u ∈ [−1,.8], a ∈ [.333333,1] for L_5 (code 9, support order 4) and L_6 (code 11, order 3); S_2: [0,.8]×[.78,1], S_3: [−1,.8]×[.78,1]; cut .8; predecessor ball diameter 1.25 uniformly (predecessor length ≤ 1, cosine ≥ .8, first point in the unit ball); circle kernel G uses the monotone branch z ≥ cos(π/k) with initial lower bound cos(π/k) truncated to 1e-6 and at u = −1 the pair of bracketing k-th powers; square kernel H takes the length interval [.333333,1] and checks r ≤ G_i(u) by independent tangent tables; its later-table offsets for L_5, L_6 are 24012 and 32016.
Run I/J boxes (z41wide.md): L_2: u ∈ [.10,.666667], a ∈ [.78,1]; L_3: u ∈ [−1,.8], a ∈ [.616,1], predecessor cosine floor 2/3; L_4: u ∈ [−1,.8], a ∈ [.616,1], predecessor floor .8; S_2: [0,.8]×[.78,1] with first-pole correction; S_3: [−1,.8]×[.78,1], predecessor floor .8. Cut: 2/3 for L_3 (κ=1.25) as in I/J (see COMMON_meridian48 §2 table), .8 for L_4 in z41L; ball factors κ per COMMON_meridian48 §2.

## 3. Tests
* Pre-integral tests, section test (tilts, M_up with opposite cut, first-pole, predecessor corrections), turn rule: `COMMON_meridian48.md` §§2–3, with pole codes L_2/L_3/L_4/S_2/S_3 = 6/5/7/4/3 (G_7,G_6,G_5,G_3,G_2) in the circle kernel (z41C.c) and square-kernel codes 2/3/4/2/3 in the square kernel (z41D.c). Support envelope at ray v: max{ b(1+e·v)/2, r_i^L G_{9−i}(n_i^L·v), r_j^S G_{5−j}(n_j^S·v) }, with b = 1 if both selected poles are second poles, b = 1.17 if L_4 is used, else b = 1.125 (κ in later runs).
* Circle kernel C: rays (j² − 32², 64 j)/(32² + j²), 32 ≥ j ≥ −48 (81 rays); G tables stepped 1/8192 rounded up with Chebyshev inverse bounds; G_7 branch beyond cos(π/7) (.900969 > cos(π/7)) via 8z³ − 4z² − 4z + 1 increasing on [.9,1]. Square kernel D: boundary of the square of max coordinate 24 from (0,24) through (−24,24), (−24,−24) to (18,−24); each G_m by independent tangent upper bounds (m ≥ 3: slope d = z^{m−1}/U_{m−1}(z) at z > cos(π/m), intercept d·U_{m−2}(z)).
* Scale: units of 10⁻⁶; leaf deciding quantity 10⁶(N − 8M) strictly positive (integral leaves); infeasible leaves: pre-integral test fails strictly.
* Run G/H add the first-crossing property of L_5/L_6: with a_i ≥ 1/3 the pole must have positive support slack (see COMMON_meridian48 §2).
* Run I/J add the volume test (COMMON_meridian48 §4): cube (circle kernel I) or octahedron (square kernel J) first moment, N1_low·Δ_low > 81, Δ ≥ .02; azimuth γ∈[−.5,1] is cut by the volume/first-moment test where the 2-D meridian test fails (γ ≤ −1/2 is excluded by the section test alone for the dominated portion; see COMMON_meridian48 §4).
* Box tree weights (4,5,4,5,2), step 1e-4, node limit 3,000,000 (C/D), 1.1×10⁶ (M/N).

## 4. Expected sizes (archive TARGETS; entries: nodes, non-integral leaves, integral leaves, min gap in µ-units; I/J add volume leaves)
Run C (circle) / D (square), S_2: d2 48857,9,24420,16 / 51831,10,25906,104; r2 1022903,0,511452,2 / 982155,0,491078,1; r3 208445,16,104207,28 / 220323,18,110144,7; r4 41005,243,20260,74 / 44379,270,21920,25. S_3: d2 6767,111,3273,5024 / 7249,114,3511,1134; r2 24911,258,12198,804 / 37967,342,18642,125; r3 20135,331,9737,3100 / 21833,368,10549,197; r4 12973,998,5489,1605 / 13005,746,5757,1057.
Run G (circle, long L_5,L_6) / H (square): (L_5,S_2) 46513,1322,21935,9 / 43945,2126,19847,648; (L_6,S_2) 5531,520,2246,3829 / 5471,640,2096,1128; (L_5,S_3) 25633,1636,11181,281 / 28283,2549,11593,62; (L_6,S_3) 3989,509,1486,1267 / 4125,579,1484,10727.
Run I (circle + cube) entries nodes, non-integral, integral, volume leaves, min gap: (2,2) 367005,0,183503,19231,3603; (2,3) 244051,2235,119791,13907,60; (3,2) 204659,193,102137,15159,1404; (3,3) 138937,1913,67556,10707,1563; (4,2) 6951,228,3248,1297,3757; (4,3) 6383,406,2786,912,991.
Run J (square + octahedron): (2,2) 450281,0,225141,53119,3002; (2,3) 291823,2841,143071,31881,399; (3,2) 334499,229,167021,53546,672; (3,3) 220099,2730,107320,34433,1456; (4,2) 9427,270,4444,2861,26067; (4,3) 8489,493,3752,2124,236.
L4 strengthening (γ ∈ [−.84,−.5]): circle+cube (4,S_2) 580443,3390,286832,56853,1; (4,S_3) 113341,3556,53115,7405,13; square+octahedron (4,S_2) 1152809,4782,571623,89174,2; (4,S_3) 186003,5226,87776,14785,3.
(Nodes + 1 = 2 × total leaves holds in every row: binary-tree identity, use as a self-check.)

## 4b. Per-run constants (v1; verified from kernel text)
| run | cut | κ | B_pre | notes |
|---|---|---|---|---|
| C/D/G/H | .8 | 1.17 (L_4), 1.125 (L_3, S_3), 1.25 (L_5, L_6 in G/H) | 1.333333 | .8 floor everywhere; hypotheses u_{earlier} ≥ .8 |
| I/J (z41wide) | asserted 666666 | 1.25 (L_3, L_4), 1.125 (S_3 with L_2), else 1 | .8944 for L_3; L_4 and S_3 use hard-coded .8/.6 turn rule and 1.3333 | intentionally mixes floors soundly: L_4 has u_3 ≥ .8 as hypothesis, κ = 1.25 from L_2 ≥ 2/3 |
| L (z41L, γ ∈ [−.84,−.5]) | as I | as I | as I | L_4 box u ∈ [−1,.8], a ∈ [.616,1] |
Rule (replaces the v0 inference that "the h42 versions are the sound ones"): both families are sound for their own hypothesis. The constants are derived from the floor p_pre that the box GUARANTEES for the predecessor cosine: cut = p_pre, sine rounded up, B_pre = ⌊p_pre/√(1−p_pre²)⌋ (2/√5 → .8944, .8 → 4/3), κ = max over earlier poles of r/u. .8 constants on a box that only guarantees 2/3 are unsound (witness in COMMON_meridian48 §3.1); 2/3 constants on a floor-.8 box are sound but weaker. The C/D/G/H runs hypothesise u ≥ .8 for earlier poles, so their .8 constants are sound there. Implement per-box floor parameters and assert hypothesis ⊂ floor.

## 5. Negative controls (v1, labelled)
Must FAIL (arithmetic): (M1) tie leaf N_low = 8M_up. (M2) the unsound mixture witness: floor-2/3 box evaluated with cut .8/B_pre 1.3333: the witness configuration (predecessor cos .7, r_pre = 1, u = .5, r = .95) must NOT be excluded by the turn rule (r ≤ .8u + .6√(1−u²) = .9196 < .95 would wrongly exclude it); the implementation must reject cut .8 for floor 2/3. (M3) B_pre = .8945 breaks 5B² < 4 (assert fires). (M4) axial test tie r = 1/3, u = −1 must not be excluded.
Regression guards: a_L lower bound .616 → .5 in r4; remove first-pole/predecessor corrections in S_3/L_4; γ ∈ [−1,1] in I/J without the volume test.

## 6. Ambiguities
1. (Resolved in v1, see §4b.) Which version of C/D (cut .8, κ 1.125/1.17) vs I/J/h42 versions (cut 2/3, κ 1.25/1.335, B_pre .8944) the prover implements: COMMON_meridian48 §2 settles it; implement the h42 versions where the predecessor cosine floor is only 2/3 (z41wide.md §"前缀限制在新阈值下的适用性" table).
2. Truncated sentences in z41meridian.md §"闭覆盖"/"截面估计" (lines with "…") about the B constants for the square kernel: use the conservative constants of COMMON_meridian48 §3.
3. Whether the I/J S_3 box is [−1,.8] or [−1,1]: use [−1,.8] there (z41wide.md table), [−1,1] in C.
4. Exact scope of "g" runs z41G/H first-crossing statement (arms:1906-1913 says only that L_5/L_6 are excluded); stated here from the z41long.md table.
