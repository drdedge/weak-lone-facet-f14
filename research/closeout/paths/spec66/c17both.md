# c17both: both second poles have positive axial projection

Common machinery: `COMMON_meridian.md`. Archive: `tmp/c17both.md` (b2efa45c15f0), primary `tmp/c17both.py` (kernel square fan `c17both.c`, prefix f8106c317642), replay `tmp/c17bothreplay.py` (kernel rational circular fan `c17bothreview.c`); prerequisite: mode 2 of c17angles (`c17more.py 2`, `c17angreplay.py 2`).

## Claim (one sentence)
For centred two-arm six-step configurations with weak comparisons, e·p_2 > 0 and e·q_2 > 0 (a second polar angle equal to π/2, or larger, is excluded); transverse vectors, later angles, radii and facet incidences unrestricted (tmp/c17both.md:3-10).

## Where it is used
c17high (lower bound), a17joint (positivity step), l22quarter/c18proof (each d_2 > 0), c22low (strengthened later to d_2 > .1), e23bound; a27full chain Step 1 via c22low.

## Parameter domain
Negation: some arm L has u ≤ 0. Both arms ≤ 1/10 excluded by c17angles mode 2, so the other arm has u > 1/10: M (u ∈ [.1,.93], second pivot) or H (u ∈ [.93,1], third pivot). First arm = the one with a pole of axial component ≤ −1/3 (centred asymmetry).

| mode | arms (first, second) | box (closed; variables (u_p, u_q, ρ/r_p, ρ/r_q, γ)) |
|---|---|---|
| 6 | L, M | u_p ∈ [−1,0], ρ_p ∈ [0,1]; u_q ∈ [.1,.93], ρ_q ∈ [0,1]; γ ∈ [−1,1]; both second pivots (G_5) |
| 7 | M, L | u_p ∈ [.1,.93], ρ_p ∈ [0,1]; u_q ∈ [−1,0], ρ_q ∈ [0,1]; γ ∈ [−1,1] |
| 8 | H, L | p third pivot: u_p ∈ [−1,1], r_p ∈ [0,1] actual; q second: u_q ∈ [−1,0], ρ_q ∈ [0,1]; γ ∈ [−1,1] |
| 9 | L, H | p second: u_p ∈ [−1,0], ρ_p ∈ [0,1]; q third: u_q ∈ [−1,1], r_q ∈ [0,1]; γ ∈ [−1,1] |

H third-pivot rule: for u < .93, r ≤ .93 u + .3676 √(1−u²) (primary program uses .368: .3676² > 1 − .93²); exclude when r_lo exceeds it at the box. Early-pole ball on H: |b_2|/u ≤ (1+u)/(2u) ≤ 193/186 < 1.0377 < 1.038; early term (E−x)/2 multiplied by 1.038 (modes 8,9; 1.0377 in the replay), applied in both planes. For modes 6,7 κ = 1. No earlier pole on H can supply the negative axial component, so the axial test is on the pivot of the first arm (3 r G_j(−u) < 1 ⇒ exclude). First-pole correction (§5 of COMMON) for L arms (u_hi ≤ .1); slopes and fan as COMMON §3.
Note: for H the third pole's cosine u ranges over [−1,1] and the axial test uses G_4.

## Tests and strictness
Axial / radius rule / N_low − 8M_up > 0 strictly for some slope in either plane (p-plane then q-plane). Arm order fixed by the mode (both (L,M),(M,L) and (H,L),(L,H) occur because the arm with the axial negative pole matters).

## Subdivision
As COMMON §7; driver arguments `f(0,100,5000000,mode)` — cap parameter 0 means the L arm's cosine is capped at 0 (tmp/c17both.py:16; kernel init tables), step 100·10⁻⁶, node limit 5·10⁶.

## Expected outcome (tmp/c17both.md:65-70; least gap in millionths)
| mode | arms | primary nodes | support-or-turn | triangle | least gap | replay nodes | support-or-turn | triangle | least gap |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | L, M | 54,959 | 867 | 26,613 | 11 | 69,227 | 858 | 33,756 | 22 |
| 7 | M, L | 402,175 | 630 | 200,458 | 11 | 665,403 | 1,165 | 331,537 | 22 |
| 8 | H, L | 80,051 | 19,137 | 20,889 | 3,689 | 81,035 | 19,542 | 20,976 | 2,973 |
| 9 | L, H | 7,817 | 594 | 3,315 | 5,109 | 8,281 | 669 | 3,472 | 3,403 |
(nodes + 1 = 2 · (support-or-turn + triangle) in every row.)

## Citations
tmp/c17both.md:3-10 (claim), :12-44 (cases, H factors, radius rule), :46-74 (commands and table); tmp/c17both.c (init tables: modes 6-9, rule .930/.368, factor 1.038 for modes ≥ 8).

## Ambiguities
1. The text writes "[0.1, 0.93]" for M and "[0.93, 1]" for H: both closed; H uses the third pivot for the whole [.93,1] while the box for H's THIRD pole cosine is [−1,1].
2. The prerequisite c17angles mode 2 (both ≤ .1) is a separate run (counted in c17angles.md); this spec only needs it as input.
3. "The primary program uses the slightly weaker factor 0.368": the exact .3676 constant is licensed by .3676² > 1 − .93² (check: .13513 > .1351).
4. First-pole correction: applies to the L arm in modes 6-9 with u_hi ≤ 0 ≤ .1; the archive's kernel checks p.b ≤ .1 so it also fires for any second-pivot arm with u_hi ≤ .1.
5. Does mode 8/9 use κ = 1.038 for the L-arm plane? Yes (global factor in the kernel); sound but weaker.

## Negative controls
(1) Raise the L cap from 0 to .2 (L arm u ≤ .2): the claim is then "u > .2" which is a different (stronger) statement; expected FAIL by budget/width. (2) Use rule .3676 → .45 for H: weakens exclusions; cover should fail. (3) Remove the axial test: cover must fail (the negation has no other constraint). (4) κ = 1 for modes 8,9: unsound for the H arm's early poles — a unit test must show M_up/N_low misordered on a box where (1+u)/(2u) > 1 matters. (5) strict vs weak: replace > by ≥ on gaps: results identical unless a gap is 0.
