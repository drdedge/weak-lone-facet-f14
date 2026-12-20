# h42radius: the 2/3 cutoff implications for normalised long radii

Status: SPECIFICATION (label P). Archive TARGETS only. Sources: `h42radius.md` (note), kernels `h42C`/`h42D` (cases 1–2, circle/square) and `h42E`/`h42F` (case 3), logs of the same names, sealed by `h42seal`/`h42bundle`; arms:1914-1943. Machinery: `COMMON_meridian48.md` (all; §2 gives the 2/3 versions of cut, κ and B_pre; §4 the volume test). Descendants of the z41AJ runs C/D/G/H with the thresholds changed from .8 to 2/3.

## 1. Claim (arms:1914-1925)
Hypothetical 4+8 body with a long pole of axial component ≤ −1/3. With u_i = e·n_i, a_i = r_i/G_i(u_i):
* u_2^L ≥ 2/3 ⇒ a_3^L > .80;
* min(u_2^L, u_3^L) ≥ 2/3 ⇒ a_4^L > .80 and u_4^L < 2/3.
Let i be the first long index ≥ 2 with u_i < 2/3 (so i ∈ {2,3,4}); B_i = u_i/√(1−u_i²) (cotangent). Table of necessary conditions for the selected pole (from the note):
| selected pole | cotangent range | normalised radius | predecessor ball factor κ (long side) |
|---|---|---|---|
| L_2 | (.10, 2/√5) | > .78 | 1 |
| L_3 | (−.315, 2/√5) | > .80 | 1.25 |
| L_4 | (−.20, 2/√5) | > .80 | 1.335 |
(For S_3 the factor is the max of the long-side value and 1.125.) The cotangent lower bounds B_3 > −.315, B_4 > −.20 are NON-computational (§4 below): they are inputs to the boxes, not outputs.

## 2. Cases = boxes (all closed; each paired with both short domains)
Short side: S_2 when u_2^S ≤ .8: u^S ∈ [0,.8]; S_3: u^S ∈ [−1,.8]; a^S ∈ [.78,1]; S_3 predecessor floor .8. γ = v_L·v_S ∈ [−1,1] (axial points: any azimuth).
1. Negate "u_2,u_3 ≥ 2/3 ⇒ a_4 > .8": assume u_2,u_3 ≥ 2/3, a_4 ≤ .8. Box: u_4 ∈ [−1,1], a_4 ∈ [.616,.8] (unconditional prefix bound). Runs C, D (labels (4,S_2), (4,S_3) in the table). Pole selection: L_4.
2. Negate "u_2 ≥ 2/3 ⇒ a_3 > .8": assume u_2 ≥ 2/3, a_3 ≤ .8. If u_3 ≥ 2/3 then a_3 ≥ a_4 > .8 is already contradictory by case 1, so only u_3 ∈ [−1, .666667], a_3 ∈ [.616,.8] (a_i nonincreasing by the angle-triangle inequality and log-cosine concavity). Runs C, D, pole L_3.
3. Negate "u_2,u_3,u_4 ≥ 2/3 ⇒ u_4 < 2/3" (i.e. all of u_2,u_3,u_4 ≥ 2/3): choose L_5 if u_5 ≤ .8, else necessarily u_6 < .8 (if u_6 ≥ .8 the first six poles have positive axial components and poles 7,8 give support at most G_3(−.8) < 1/3 against −e, contradicting the hypothesis; see z41AJ run G/H). The predecessor cosine of L_5 is ≥ 2/3, of L_6 is ≥ .8. u ∈ [−1,.8]; since r_i ≥ 1/3 allow a_i ∈ [.333333,1] (circle, run E) or r_i ∈ [.333333,1] with test r_i ≤ G_i(u_i) (square, run F). Poles L_5, L_6 (codes 9, 11).
All three cases are paired with S_2 and S_3.

## 3. Parameters of the new threshold (the soundness-critical part)
* Ball factors. Since G_j(t)/t decreases on the positive axis: if u_j ≥ 2/3 then r_j/u_j ≤ (3/2)G_j(2/3) ≤ 1.25 (j=2), 1.335 (j=3: use 4(.961)³ − 3(.961) > 2/3 and (3/2)(.961)³ < 1.335), 1.374 (j=4: G_4(t) = (1+√((1+t)/2))²/4, √(5/6) < .913, 3(1.913)²/8 < 1.374). Hence every predecessor lies in the ball of diameter [0, λe] with λ = 1.25, 1.335, 1.374, 1.374 for the selected pole L_3, L_4, L_5, L_6 respectively (L_6: the fifth pole has cosine ≥ .8, r_5 ≤ 1 suffices).
* Predecessor correction (e25third eq. (3)): with predecessor cosine floor 2/3 use B = .8944 < 2/√5 (instead of 1.333333 for floor .8); circle kernel replaces the cut-radius turn rule by r ≤ (2u + √5·√(1−u²))/3 realised with predecessor cosine .666666 and sine upper bound .745357 (for u < .666666: increasing the predecessor cosine only lowers the bound); square kernel with 2/3 and 2.236068/3. S_3 and L_6 keep predecessor cosine .8 and their old correction.
* Cut for pole-opposite test: .666666 (circle) as in `COMMON_meridian48.md` §2.
* Other tests: node pre-screen, fan-of-tilts section moment, both predecessor corrections, integral rescaling and outward end-point rounding as in `COMMON_meridian48.md` §§2,3,6. For C, D also the cube/octahedron volume moment (§4) with the LARGER diameter ball of this section; E, F use no volume moment. All intervals closed; on failure the box may only be split (or the run reported unproved).

## 4. Non-computational lower bounds for the cotangent (derivation to be re-checked by the prover; no search)
Let i ∈ {3,4}, predecessor cosine ≥ 2/3, α = arccos(2/3), θ = arccot b with b = B_i. If θ ≥ π/2 then θ > iα/(i−1) (α < π/3). For 0 ≤ t ≤ α with θ − t < π/2 the function cos^{i−1}(t/(i−1))·cos(θ−t) has logarithmic derivative tan(θ−t) − tan(t/(i−1)) > 0; other t cannot give a positive radius. Taking t = the predecessor polar angle gives a_i ≤ G_{i−1}(2/3)·cos(θ−α)/cos^i(θ/i), with cos(θ−α) = (2b + √5)/(3√(1+b²)); the ratio decreases strictly in θ on the relevant range. Check at b = −.315 (v1: the b = −.20 L_4 check is recorded as the same style of certificate; constants G_3(2/3) < .88751 and (3/2)G_4(2/3) < 1.374 were re-verified in exact rationals): √(1+b²) > 1.0484, b/√(1+b²) > −.301 > 4(.8105)³ − 3(.8105), so (5/6)(2.2361 − .63)/(3·1.0484) < .8·(.8105)³ < .8·G_3(b/√(1+b²)); at b = −.20: √(1+b²) > 1.0198, b/√(1+b²) > −.197, √(.803/2) > .633, so (.961)³(2.2361 − .4)/(3·1.0198) < .8(1.633)²/4 < .8·G_4(b/√(1+b²)). Both contradict a_i > .8 below these cotangents.

## 5. Expected sizes (archive TARGETS; entries nodes, non-integral leaves, integral leaves, min gap, volume leaves)
| selected (long, short) | circle (C / E) | square (D / F) |
|---|---|---|
| 3,2 | 596443,8,298214,5,16965 | 682667,8,341326,3,34515 |
| 3,3 | 19647,440,9384,715,1176 | 23303,536,11116,65,2416 |
| 4,2 | 121713,385,60472,13,4374 | 135525,418,67345,4,8645 |
| 4,3 | 20461,699,9532,18,902 | 24659,825,11505,85,2033 |
| 5,2 | 771567,7024,378760,4 (no volume) | 708733,20824,333543,2 |
| 5,3 | 185321,7164,85497,1 | 296309,17899,130256,20 |
| 6,2 | 5569,523,2262,2250 | 5507,643,2111,9837 |
| 6,3 | 4037,513,1506,1008 | 4155,582,1496,4674 |
(Nodes + 1 = 2·(non-integral + integral + volume) leaves in each row; volume leaves are counted separately only for C/D.)

## 6. Negative controls (v1, labelled)
Must FAIL (arithmetic, verified in exact rationals): (M1) κ = 1.33 for L_4 breaks (3/2)G_3(2/3) = 1.3313 < 1.335 (and κ = 1.31 for L_5/L_6 breaks 1.3723 < 1.374); (M2) the .8-floor constants (cut .8, B_pre 1.333333) on a floor-2/3 box: the witness of COMMON_meridian48 §3.1 must not be excluded; (M3) B_pre = .8945 violates 5B² < 4; (M4) tie leaf.
Regression guards: a_3 ≤ .8 raised to .85 or the L_3 cotangent floor to −.5 (failures expected); case 3 with u up to 1 for L_5; κ = 1.125 passing is NOT a detection (the search may pass; only the rational certificate for κ rejects it).

## 7. Ambiguities
1. Which of cut .666666 vs 2/3 in E/F and the L_6 correction constant: taken from `COMMON_meridian48.md` §2; archive text is in h42radius.md §"新阈值参数" only qualitatively.
2. In case 2 the box for u_3 ends at .666666 (closed) although the hypothesis was < 2/3; closure is harmless.
3. Whether E/F reuse the C/D coordinates (u_L,a_L,u_S,a_S,γ) with a_L replaced by r_L: yes for the square kernel F; for the circle kernel E the box is in a (normalised) with a ∈ [.333333,1].
4. h42seal/h42bundle (source/log hash sealing) is archive infrastructure and not part of the mathematics.
