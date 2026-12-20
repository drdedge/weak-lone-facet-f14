# e17prefix: radius bounds at the first four steps of either arm

Common machinery: `COMMON_meridian.md` §3-§4 for the moment/fan idea (this computation is ANGULAR: one section, one pivot, a box in (θ,r)). Archive: `tmp/e17prefix.md` (eb4c32d44871), base proof `tmp/e17proof.md` (89e8deacd86d, the case J = 2 with δ = .033), drivers `tmp/e17prefix.py` (imports e17proof.py), independent `tmp/e17prefix_review.py` (imports e17review.py). No log file exists in the archive; the md table is the only check.

## Claim (one sentence)
On EACH arm of a centred two-arm configuration (weak comparisons, six poles per arm), cos^j(θ_j/j)/r_j < 57/40 for j = 1,2,3 and < 143/100 for j = 4 (θ_j = ∠(u_j, e), q_j = r_j u_j); the same upper bounds hold for λ_j = ∏_{h≤j} cos(θ_h − θ_{h−1})/r_j, θ_0 = 0 (tmp/e17prefix.md:3-11). Equivalently r_j > (40/57)·cos^j(θ_j/j) (j ≤ 3), r_4 > (100/143)·cos⁴(θ_4/4).

## Where it is used
* Normalised second radius ρ = 2r_2/(1+d_2) > 40/57 = .701754…: c18proof, l22quarter (domain ρ ∈ [.701754,1]); e23bound reduction; l23split (Q k ≤ 57/40·H, rounded 1.4251); c26four/c27four and e25third ("prefix bound" r_3 > (40/57) G_3, i.e. 57 r_3 ≥ 20(1+d_3) via G_3 ≥ G_2); a17status/a22status (ρ_j > 40/57 for j=1,2,3, ρ_4 > 100/143).
* R10 dependency list of lf66c ("e17prefix, c17high, c17both, c17angles, c18proof, a17joint, l22quarter" — statements read only).

## Domain and structure of the proof (per (J, prefix threshold p, shift δ))
Two triples (J, p, δ) = (3, 57/40, .033) and (4, 143/100, .030). Suppose the bound with right-hand side p FAILS at step j ≤ J on arm B. Put θ = θ_j, choose a unit transverse v (arbitrary at a polar pole), u_j = e cosθ + v sinθ. For every unit w and l ≥ j: q_l^B·w ≤ (cos^j(θ/j)/p)·C_{7−j}(∠(u_j,w)) ≤ C_7(∠(e,w))/p, with C_n(α) = cos^n(α/n) for 0 ≤ α ≤ π (tmp/e17prefix.md:18-24).
Tilt direction n = −e cosδ − v sinδ. For θ ≥ δ the combined turns sum to π+δ ⇒ bound cos⁷((π+δ)/7)/p; for θ < δ the last turn ≥ π−δ ⇒ C_6(π−δ)/p. Every B predecessor has depth ≤ J−1 with support ≤ C_J(π−δ). Verified assertions (exact rational arithmetic):
 (a) 3·C_J(π−δ) < cosδ;  (b) 3·max{C_6(π−δ), cos⁷((π+δ)/7)} < p cosδ  [and, from the base proof, 3·C_3(π−α−δ) < cosδ with α = .55].
Hence a pole of A supplies support ≥ cosδ/3 (centring: −D/3 ⊆ D). Let i = first step on A with θ_i ≥ α = .55 rad; i ≤ 4. With θ = θ_i, r = r_i on A:
 (4) α ≤ θ < α+π/2, 1/3 ≤ r ≤ 1, 3 r C_{7−i}(π−θ−δ) ≥ cosδ;
 (5) for i > 1 and θ ≥ iα/(i−1): r ≤ cos^{i−1}(α/(i−1))·cos(θ−α)  (path bound, tmp/e17proof.md:42-46); in general r ≤ cos^i(θ/i).
Section test in the plane with frame (e, d), u_i = e cosθ + d sinθ, T = x + k y (k > 0; slope called k in the archive):
 (6) M ≤ (1 + k h)⁴ / (k (1 − k cotθ)),  h = (1 − r cosθ)/(r sinθ), needing 1 − k cotθ > 0;
 (7) for ray w(t) = (−cos t, sin t) and a θ-interval [L,H], β(t) = max(0, π − max(|L+t|, |H+t|)):
     D(t) = max{ C_{max(J,i)}(π−|t|),  C_7(π−|t|)/p,  b·C_{7−i}(β(t)) }  (b = upper bound of r on the box)
   — **the ONLY change with respect to the base proof (where the first term is C_{max(2,i)}) is max(J,i)**: B may now have up to three predecessors (tmp/e17prefix.md:30-36);
 (8) for consecutive rays t_j, t_{j+1} with certified radii ρ_j ≤ 1/D(t_j): V_j = ρ_j(cos t_j − k sin t_j) (use only when both ≥ 0), contribution to N: ρ_jρ_{j+1} sin(t_{j+1}−t_j)(V_j² + V_jV_{j+1} + V_{j+1}²).
N = 12∫_{T≤0}T², M = 12∫_{T≥0}T² (section moment lemma: N ≤ 8M). Box excluded iff N_low/M_up > 8 strictly for some k, or the radius/axis rules (4)/(5) are infeasible on the box.

Parameters of the archive:
| item | primary (e17proof/e17prefix.py) | review (e17review/e17prefix_review.py) |
|---|---|---|
| box | (θ, r) ∈ [0.55, 2.13] × [0.333, 1] bisected | (θ, 1/r) ∈ [0.55, 2.125] × [1, 3] subdivided into quarters |
| ray angles t | −1.56, −1.52, …, 1.16 (step .04) | t = j/32, −50 ≤ j ≤ 37 |
| tilt k | .07 … .40 in hundredths | in units of 1/200 |
| π enclosure | Machin series enclosure (alternating arctan series); trig by Taylor with denominator 10⁸, outward | half-angle identities, denominators 10⁹; radical-free trig bounds |
| bisection rule (primary) | split θ if width ≥ 2·(r-width) and > 1 or if r-width ≤ 1; else split r; moment test attempted only when θ-width ≤ .099 and r-width ≤ .055; a box with θ-width ≤ .001 and r-width ≤ .001 that still fails raises | — |
The radius test ("rejected by radius") is: axis rule 3·C_{7−i}(π − θ_hi − δ)·r_hi < cosδ, or r_lo exceeds the path bound at θ_lo. h upper bound in (6) uses r_lo and the larger of the two endpoint h-values in θ (∂_θ h = (r − cosθ)/(r sin²θ)); cotθ upper bound uses θ_lo. Radii and nonnegative endpoint values in (8) rounded DOWN.

## Inequality, strictness
N_low / M_up > 8 strictly (primary: ratio·10⁸ > 8·10⁸ on integers). Boundary contact (weak comparisons) is already in the hypotheses; ties excluded by strict ratio and strict assertions (a),(b).

## Expected outcome (check values; tmp/e17prefix.md:47-52; totals over the four first-crossing steps i = 1..4)
| J | calculation | boxes rejected by radius | boxes rejected by moments | smallest lower bound of N/M |
|---:|---|---:|---:|---:|
| 3 | primary (radius) | 205 | 332 | 8.00084130 |
| 3 | review (inverse radius) | 293 | 362 | 8.000081403 |
| 4 | primary | 259 | 489 | 8.00143426 |
| 4 | review | 354 | 577 | 8.000035629 |
Base case J=2 (tmp/e17proof.md:90-95, per step i = 1..4; radius boxes / moment boxes / least N/M — first run, then second): i=1: 34/81/8.00178396 and 58/111/8.004658866; i=2: 83/130/8.00178371, 120/148/8.000078683; i=3: 48/79/8.01010581, 66/67/8.004529815; i=4: 39/37/8.02090840, 45/28/8.090165744. (These counts are tied to the archive's bisection; a new box rule will differ.) All least ratios are barely above 8 for the same reason as COMMON_3d_moment §8 (a leaf is accepted once it passes).

## Citations
tmp/e17prefix.md:3-11 (claim), :13-36 (adjustments), :38-54 (computations); tmp/e17proof.md:5-9 (statement), :11-31 (support bound (2),(3), δ, centring), :33-46 (first crossing (4),(5)), :48-77 ((6)-(8)), :79-97 (exact computations, table); tmp/e17proof.py:1-135 (domain constants α = CUT = .55, SHIFT, P); tmp/e17prefix.py:7-37.

## Ambiguities
1. The md says the second calculation uses "quarter subdivisions"; the exact stopping widths of the review run are in e17review.py (not read in detail).
2. For λ_j (product-of-turns version) only the statement "by concavity of log cos on the interval of possible signed polar turns" is given.
3. The claim for j = 1: numerator positive because the first comparison forces θ_1 < π/2; for j=1 the bound reduces to cosθ_1/r_1 < 57/40.
4. Which of the two bounds (57/40 for j ≤ 3; 143/100 for j = 4) applies when J=4 also contains j ≤ 3 steps: the run with J=4 proves failure at any step j ≤ 4 against p = 143/100, so combined with the J=3 run (p = 57/40, δ = .033) gives the stated pair. Both runs must pass.
5. The numerical constants δ = .033/.030, α = .55, box [.55,2.13]×[.333,1] are as in the code; the text states only "(J,p,δ) = (3,57/40,0.033),(4,143/100,0.030)".
6. Row labels "Radius"/"Inverse radius" in the table = primary/review runs.

## Negative controls
(1) p = 1.5 instead of 57/40 with J = 3 (claim becomes stronger-than-true? the hypothesis "bound fails" becomes more permissive): expected FAIL of assertions (b) or of some box; unverified. (2) Restore the base-proof first term C_{max(2,i)} for J = 3: the cover must FAIL (it would be unsound, B has three predecessors); expected, not verified. (3) δ = .2 with (J,p) = (3,57/40): assertion (b) must FAIL (3·cos⁷((π+.2)/7) = 1.4143 ≥ 1.425·cos .2 = 1.3966; checked numerically; at the archive values δ=.033 the margin is only 1.4242 − 1.4228 = .0014 for J=3 and 1.4294 − 1.4249 = .0045 for J=4, so (b) is the binding assertion). (4) Dropping rays with t > 0: N_low shrinks; cover should fail at some i.
