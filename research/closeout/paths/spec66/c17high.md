# c17high: every second pole stays away from the positive axis

Common machinery: `COMMON_meridian.md`. Archive: `tmp/c17high.md` (ee9e4085bacd); primary `tmp/c17high.py` (kernel `c17high.c`), replay `tmp/c17highreplay.py` (kernel `c17highreview.c`). Prerequisites: c17both (lower bound u > 0), c17angles first-pole correction.

## Claim (one sentence)
For each of the two second poles, 0 < e·b_2/‖b_2‖ < .999 (the lower inequality is c17both; this note proves the upper one) (tmp/c17high.md:3-10).

## Where it is used
c18proof, l22quarter (each d_2 ∈ (0,.999) so second transverse directions are non-degenerate), e23bound/c22low.

## Parameter domain
Negation: one arm J has second cosine u ≥ .999 (third pivot on J; the radius of the third pole r ∈ [0,1] actual, its cosine v ∈ [−1,1]). The other arm is M (u ∈ [0,.93], as in the text and kernel init) with second pivot, normalised length ρ ∈ [0,1], or H (u ∈ [.93,1], third pivot). Arm containing a pole of axial component ≤ −1/3 is first.

| mode | arms (first,second) | box |
|---|---|---|
| 10 | J, M | J: third pivot (v_J ∈ [−1,1], r_J ∈ [0,1]); M: u ∈ [0,.93], ρ ∈ [0,1]; γ ∈ [−1,1] |
| 11 | M, J | same, arm order exchanged |
| 12 | J, H | both third pivots; H: v ∈ [−1,1], r ∈ [0,1] |
| 13 | H, J | order exchanged |

Radius/turn rule for a third pivot with lower bound a on its arm's second cosine: if v < a then r ≤ a v + √(1−a²)√(1−v²); a = .999 on J (rounded: √(1−a²) ≤ .04472 primary, .044711 replay), a = .93 on H (coefficient .36760 primary, .367560 replay). Early-pole factor κ ≥ (1+a)/(2a) over the two arms: 1.001 (replay 1.00051) if there is only J, 1.038 (replay 1.0377) when H is present (modes 12, 13). Only one factor κ per box, the larger required. M arm: ρ normalised by G_2(u) on the full [0,1].
First-pole correction (COMMON §5) on M boxes with u_hi ≤ .85 whenever its hypotheses hold (r > u, w > 0). Replay only: scalar-bisection trial p > 1/2 is permitted when 4u_hi²p(1−p) ≥ w_hi²(2p−1)² (concavity of u_hi p + w_hi √(p(1−p)) on [0,p]).

## Tests and strictness
Axial test on the first arm; rule r ≤ ... exclusion if r_lo > right side (strict); moment test N_low − 8M_up > 0 strictly in either pivot plane; the replay uses the circular rational fan and Chebyshev integer inversion (§3 of COMMON), the primary the square fan.

## Subdivision
COMMON §7: step 100·10⁻⁶, node limit 5·10⁶ (`c17high.py` arguments cap/step/limit/mode). Failure on step/limit.

## Expected outcome (tmp/c17high.md table; nodes / support-or-turn / triangle / least gap millionths)
| mode | primary | replay |
|---|---|---|
| 10 J,M | 2,012,153 / 186,635 / 819,442 / 2 | 2,571,647 / 208,107 / 1,077,717 / 1 |
| 11 M,J | 2,631,597 / 162,523 / 1,153,276 / 2 | 3,168,819 / 187,028 / 1,397,382 / 1 |
| 12 J,H | 85,473 / 18,603 / 24,134 / 157 | 88,491 / 19,422 / 24,824 / 93 |
| 13 H,J | 78,445 / 15,392 / 23,831 / 157 | 81,551 / 16,506 / 24,270 / 46 |
Identity nodes + 1 = 2·(support-or-turn + triangle).

## Citations
tmp/c17high.md:3-10, 12-18 (cases), 20-37 (rule and roundings), 39-53 (correction and scalar trial), 55-… (commands, table); tmp/c17high.c box tables and factor selection (1001 / 1038, line ≈97).

## Ambiguities
1. Box table confirmed from the kernel's init boxes (modes 10/11: J cosine [−1,1], M cosine [0,.93]; 12/13: both cosines [−1,1]; all radii [0,1], γ [−1,1]). Closed lower end u = 0 although c17both gives u > 0: harmless superset. In mode 12 the radius rule uses coefficient pairs (.999,.04472) for J and (.93,.3676) for H; mode 13 the reverse; the rule is applied when the arm's cosine upper bound is below the threshold.
2. Why the minimal gap is 1–2 millionths: a rounding artefact of stopping at width 10⁻⁴, not tightness.
3. κ for modes 12/13 uses H's a = .93 (1.038) even though J's own factor would be 1.001: larger is taken (text: "larger required factor over the two arms").
4. The replay's rounded coefficients differ from the primary's; either set is a valid outward rounding of the exact one (.04472 ≥ √(1−.999²) = .0447102...).
5. The J arm's third-pivot radius lower bound is not used.

## Negative controls
(1) Replace .999 by .99 with the same boxes: statement is then stronger-hypothesis-weaker; cover is expected to close more easily, not a control; use instead .9999 (J ≥ .9999): expected failure or huge node count (unverified). (2) κ = 1 for modes 12/13 must be flagged unsound. (3) Remove the axial test: failure. (4) Non-strict comparisons: no change except at exact ties.
