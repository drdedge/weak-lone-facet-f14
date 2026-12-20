# c17angles: one arm with u > 1/10 and ‖b_2‖/G_2(u) > .833334

Common machinery: `COMMON_meridian.md` (all of it, including the first-pole correction §5). Archive: `tmp/c17angles.md` (b22cfe05ab91); primary driver `tmp/c17more.py` (kernel `c17angles.c`, f18f15588fe38 prefix 18f15588fe38), replay `tmp/c17angreplay.py` (kernel `c17angreview.c`); baseline `tmp/c17baseline.md` (c12e2211ed87; its modes 0/1 are done in `../lf66c/c17base.py`).

## Claim (one sentence)
For two centred six-step arms from a unit root with weak comparisons, ONE AND THE SAME arm satisfies u = e·b_2/|b_2| > 1/10 and |b_2|/G_2(u) > 833334/10⁶ (> 5/6); consequences λ_2 < 6/5 and cos(2θ_1 − θ_2) > .833334 − .166666 cosθ_2 (tmp/c17angles.md:3-18).

## Where it is used
a17joint (case "neither arm has u ≥ .96", tmp/a17joint.md:18-19); c17both (mode 2 excludes both arms with u ≤ .1, tmp/c17both.md:12-14); c22low (compares with its own threshold), c18proof/l22quarter indirectly; a27full chain Step 1 (c17baseline-family). Statement-only dependency of lf66c R10.

## Parameter domain (closed boxes; the cover is exhaustive for the NEGATION of the claim)
Negation: each arm is **L** (u ≤ 1/10, normalised length ρ = |b_2|/G_2(u) ≤ 1, the latter automatic from comparisons) or **H** (u > 1/10 and ρ ≤ .833334 =: d_0). HH is excluded by the baseline (c17baseline modes 0,1). The arm with a pole of axial component ≤ −1/3 is called first ("p"; the other "q"). Variables: (u_p, u_q, ρ_p or r_p, ρ_q, γ) with the radius parametrisation of COMMON §1 (second pivot: ρ = 2r/(1+u); third pivot: actual r).

| mode | arms (first, second) | first pivot index | box (closed) |
|---|---|---|---|
| 2 | L, L | 2 | u_p, u_q ∈ [−1, .1]; ρ_p, ρ_q ∈ [0,1]; γ ∈ [−1,1] |
| 3 | L, H | 2 | u_p ∈ [−1,.1], ρ_p ∈ [0,1]; u_q ∈ [.1,1], ρ_q ∈ [0, .833334]; γ ∈ [−1,1] |
| 4 | H, L | 2 | u_p ∈ [.1, .95], ρ_p ∈ [0, .833334]; u_q ∈ [−1, .1], ρ_q ∈ [0,1]; γ ∈ [−1,1] |
| 5 | H, L | 3 (H arm has second cosine ≥ .95) | p third pivot: u_p ∈ [−1,1] (cosine of the third pole), r_p ∈ [0, .833334] ACTUAL radius; q second pivot: u_q ∈ [−1,.1], ρ_q ∈ [0,1]; γ ∈ [−1,1] |

Extra rules: mode 5 radius/turn rule: for u_p < .95, r_p ≤ d_0 (.95 u_p + .313 √(1−u_p²)) (primary; replay uses .3123) — exclude a box if r_lo·… > this at the box (strict); earlier poles of the H arm lie in the diameter ball [0,e] (κ = 1: |p_2| ≤ d_0 < .95 and (1+u)/(2u) ≤ 1.0263 with ρ ≤ d_0, tmp/c17baseline.md:41-52). Pivot functions: G_5 at pivot index 2, G_4 at index 3; early-pole term (E − x)/2, κ = 1.

## Functions, tests, strictness
COMMON §2 (support H(P)), §3 (M with opposite cut, N fan; slopes t of the primary/replay lists), §4 (axial test on the FIRST arm p only: exclude if 3·r_hi·G_j(−u_lo) < 1), §5 (first-pole correction, applied to arms with u_hi ≤ .1 i.e. the L arm(s); NOT for the H arm in modes 3-5 since u > .1 there), both pivot planes (p with q projected, then q with p projected). Exclusion of a box requires: axial test, or radius rule, or N_low − 8 M_up > 0 STRICTLY for some slope in some plane. Sanity inside the claim: λ_2 < 6/5 and the cos inequality follow from comparisons (2‖b_2‖ ≤ 2cosθ_1 cos(θ_2−θ_1), cosθ_1cos(θ_2−θ_1) ≤ G_2(cosθ_2)).

## Subdivision
Depth-first bisection, widest weighted side (cosines 3, radii 4, γ 1), integer midpoints, step 100·10⁻⁶ (10⁻⁴), node limit 5·10⁶ (tmp/c17more.py:16: arguments 833334 100 5000000 mode). Failure = hitting step or node limit.

## Expected outcome (tmp/c17angles.md:116-123; gaps = least positive lower bound of N − 8M in millionths)
| mode | arms | first pivot | primary nodes | primary least gap | replay nodes | replay least gap |
|---|---|---:|---:|---:|---:|---:|
| 2 | L, L | 2 | 14,531 | 1,139 | 13,821 | 552 |
| 3 | L, H | 2 | 65,525 | 65 | 62,719 | 92 |
| 4 | H, L | 2 | 153,659 | 142 | 250,127 | 65 |
| 5 | H, L | 3 | 6,443 | 3,876 | 5,829 | 5,390 |
Every run asserts nodes + 1 = 2·(support_or_turn leaves + triangle leaves) (c17angles driver prints `info` vector). The counts depend on the fan, tilt list and bisection order of the archive.

## Citations
tmp/c17angles.md:3-18 (claim), :20-68 (first-pole correction), :70-99 (P bound, scalar bisection), :101-136 (exhaustion, table); tmp/c17baseline.md:11-27, 28-58, 60-115 (two tests), 117-157 (arithmetic), 169-216 (replay); tmp/c17angles.c (box tables only, no code reproduced).

## Ambiguities
1. L/H split point .1 appears as the closed boundary of both L (u ≤ .1) and H (u ≥ .1): boxes share the face u = .1, closed cover.
2. In mode 4 the H arm's cosine is capped at .95 (second pivot) while mode 5 handles H with second cosine ≥ .95 through the THIRD pivot; the third pole's own cosine ranges over [−1,1], its radius over [0,.833334]. The text says "the first arm has second axial cosine at least 0.95" without saying what the second arm's box is (L, from the kernel).
3. The "first arm = arm containing a pole with axial component ≤ −1/3" is applied only to p; modes 3 and 4 (L,H / H,L) both appear, mode 2 once (symmetric), mode 5 only with H first. The text does not list (L first, H with u ≥ .95): that case is contained in mode 3 with a second pivot on H for all u ∈ [.1,1] (G_5 table, no third pivot needed for a first-arm L).
4. Which tilt list/fan the replay uses: only listed in c17baseline's replay section.
5. Arbitrary transverse direction at zero transverse part: the section plane is then arbitrary; the kernel ignores it (γ ∈ [−1,1]).

## Negative controls
(1) Raise the H cap from .833334 to 1.0 in mode 3/4: this removes the hypothesis ρ ≤ d_0, so the cover contains the baseline's open case; expected failure by node budget (as lf66c's c17base control; unverified here). (2) γ confined to [0,1] only: still passes (smaller box) — not a control; instead use γ ∈ [−1,1] with the opposite cut removed (f = 0): expected failure. (3) Drop the first-pole correction in modes 2-4: unknown whether the cover still closes (archive uses it; ../lf66d suggests it is needed for c22low-type boxes); report the result either way. (4) Axial test with 3·r·G(−u) ≤ 1 (non-strict) must not change decisions except at exact ties.
