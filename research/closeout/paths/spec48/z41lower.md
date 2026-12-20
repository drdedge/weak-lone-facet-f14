# z41lower: negative axial cosine of the third long pole (L_3 with S_2/S_3, γ ∈ [−1,−1/2])

Status: SPECIFICATION (label P). Archive TARGETS only. Sources: `z41lower.md`, kernels `z41P.c`/`z41Q.c` (circle+cube / square+octahedron, text only), `z41P.py`/`z41Q.py`, driver `z41lower.py`, `z41lower.log`, `z41guard.py`; arms:2032-2036. Machinery `COMMON_meridian48.md` (§§0–6). Data-level confirmation of the boxes in lf48d: [−.300,−.05] (S_2), [−.300,0] (S_3), transverse [−1,−.5].

## 1. Claim (arms:2032)
Under the selection rule with u_2^L ≥ 2/3 (long pole L_3): if the short pole is S_2 then u_3^L > −.05 (in particular the cotangent b = B_3^L > −.051 on the S_2 side, with u ∈ [−.300,−.05] to be excluded); if S_3 then u_3^L > 0 (b > 0; the box [−.300, 0] is excluded). Together with the non-computational bound u_3^L > −.300 this proves the sign statements used for the L_3 domains of the azimuth theorem (domain table of arms:2037: L3S2 b_L ∈ [−.051,1.101], L3S3 b_L ∈ [0,.90]). The computer part excludes the strip of boxes below, for large azimuth γ ∈ [−1,−.5] only (small azimuth is covered by other items; "该结论不依赖小方位分析").

## 2. Non-computational lower bounds (re-check by exact rationals; the archive's `z41guard.py` does this with integer square roots and cubic-branch bisection)
For u_3^L ≤ 0 put α = arccos(2/3); then θ_3^L ≥ 3α/2 and the predecessor-turn estimate gives r_3^L ≤ (5/6) cos(θ_3^L − α) = (5/6)(2u/3 + (√5/3)√(1−u²)) (monotone: for predecessor polar angle t ≤ α, cos²(t/2) cos(θ−t) is nondecreasing on the positive range). Dividing by G_3(u), the right side decreases in θ_3 (log derivative tan(θ_3/3) − tan(θ_3 − α) < 0). With H_3(b) = √(1+b²)/G_3(b/√(1+b²)): at b = −.313, (5/6)(.745356 + 2b/3) H_3(b)/(1+b²) < .8 (contradiction with a_3^L > .80); hence b > −.313, so u_3^L > −.300. Short side: for S_3 with u_2^S ≥ .8 predecessor: .9(.6 + .8 b_S) H_3(b_S)/(1 + b_S²) < .78 at b_S = −.076, so b_S, u_3^S > −.076. (The guard also checks at b_S = −.100: .9(.6 − .08)·enclosure < .78·1.01; these constants and tests are the domain table's entries.)

## 3. Boxes
(L_3, S_2): u_L ∈ [−.300,−.05], a_L ∈ [.80,1]; u_S ∈ [0,.8], a_S ∈ [.78,1]; γ ∈ [−1,−.5].
(L_3, S_3): u_L ∈ [−.300,0], a_L ∈ [.80,1]; u_S ∈ [−.076,.8], a_S ∈ [.78,1]; γ ∈ [−1,−.5].
Ball factor κ = 1.25 (L_3 predecessors), predecessor cotangent lower bound B_pre = .8944, predecessor cosine floor 2/3. Extra radius cap (kernel prune): r_3^L ≤ (5/6)·Br(u) with bracket Br(u) = (2u + √5 √(1−u²))/3 rounded UP: circle kernel uses (666666 u + 745357 √(1−u²))/10⁶ (u can be negative: use the larger of the end-point values over the interval, monotonicity as in §2), square kernel uses (2u + 2.236068 √(1−u²))/3. If the cap is below the box's a_L-lower radius the leaf is infeasible. Tests: COMMON_meridian48 §§2–4 with cube (circle) or octahedron (square) volume first moment.

## 4. Expected output (archive TARGETS; entries nodes, non-integral, integral, volume leaves, min section gap in 10⁻⁶)
| pair | circle + cube | square + octahedron |
|---|---|---|
| L_3, S_2 | 36751, 818, 17558, 812, 92 | 41915, 979, 19979, 1668, 2 |
| L_3, S_3 | 55969, 1788, 26197, 837, 13 | 113503, 3424, 53328, 1626, 28 |
Guard checks (archive): the five-line guard log (mode, lower, upper, ok) "0 −100 1334 / 1 0 1334 / 3 −500 895 / 4 −500 1101 / 5 100 895": cotangent/domain enclosures in thousandths for codes 0,1,3,4,5 (S_3: [−.100,1.334], S_2: [0,1.334], L_4: [−.5,.895], L_3: [−.5,1.101], L_2: [.1,.895]).

## 5. Negative controls (v1, labelled)
Must FAIL (arithmetic): (M1) guard constants: at cot −.313 the L_3 bound is .799784 < .8, but with cot −.30 (a larger value) the bound exceeds .8, so the assertion for the weaker constant must fail; at cot −.076 the S_3 bound is .779346 < .78 while at cot −.07 it exceeds .78. (M2) the lower-cosine cap must NOT exclude a configuration lying on the cap: a leaf containing u = −.05 with r exactly (5/6)(2u/3 + (√5/3)√(1−u²)) rounded down must stay unexcluded by the cap alone. (M3) tie leaf.
Regression guards: widen u_L to [−.300,.1]; remove the turn-rule cap; accept ≥ (no min gap is 0, so no change).

## 6. Ambiguities
1. The archive text defines the b lower bounds via the guard; the guard's exact numbers must be re-derived by the prover.
2. Whether the circle-kernel constant .745357 (rounded UP) replaces √5/3 = .745356…: yes, rounded up, as the bound is on an upper limit of r.
3. The text does not repeat the 1.25/.8944 choice for S_3's predecessor ball (floor .8): use COMMON_meridian48 §2 values (1.125 for S_3).
