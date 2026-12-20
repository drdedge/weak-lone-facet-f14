# c18proof: transverse separation of the second poles, γ < 7/10

Common machinery: `COMMON_meridian.md`. Archive: `tmp/c18proof.md` (2f9d7aea8b55), `tmp/c18proof.py` + `c18proof.c` (primary), `tmp/c18replay.py` (replay). Superseded for the final result by l22quarter (γ < 1/4), but its numbers are check values for the same machinery.

## Claim (one sentence)
For two arms A, B the transverse unit directions v_2^A, v_2^B of the second poles satisfy γ = v_2^A·v_2^B < 7/10, hence s = ½‖v_2^A + v_2^B‖ < √(17/20) (tmp/c18proof.md:3-19).

## Where it is used
Earlier step toward l22quarter; part of the history behind l22right (obtuse-angle theorem, s ≤ .708) via l22quarter (γ < 1/4 ⟹ s < √(5/8) ≈ .79 is used in the other direction; see ambiguity 2).

## Parameter domain
Negation: γ ≥ b = .7. W = .93: arm uses the second pivot if 0 ≤ d_2 ≤ W, the third pivot if W ≤ d_2 ≤ 1 (closed overlap). Second-pivot length parameter 2r_2/(1+d_2) ∈ [.701754, 1] (e17prefix). Third pivot: axial cosine u ∈ [−1,1], actual radius r ∈ [0,1], plus constraint 57r ≥ 20(1+u) (r > (40/57)G_3(u), G_3(u) ≥ G_2(u) = (1+u)/2). First arm = arm containing a pole with axial component ≤ −1/3.

| mode | pivots (first,second) | extras |
|---|---|---|
| 9 | 2,2 | γ ∈ [b,1]; both second cosines ∈ [0,W] |
| 10 | 3,2 | the third-pivot arm first; γ ∈ [b,1] |
| 11 | 2,3 | order exchanged |
| 12 | 3,3 | label arms by increasing pivot cosine |
(the numbering follows the archive; modes 9–12.)
κ = 1 for 2,2; else (1+W)/(2W) rounded up to 1.038 (primary) / 1.0377 (replay).

## Joint azimuth and radius tests (tmp/c18proof.md:48-…)
Let h be an upper endpoint of γ over the box; k = number of third pivots. For at least one third-pivot arm v_3·v_2 ≤ C where C = 1 if h ≥ b-case… precisely C = cos((arccos h − arccos b)_+/k) (so C = 1 when h ≥ b... i.e. whenever arccos h ≤ arccos b). Then radius rule: r ≤ max over t ∈ [W,1] of ((1+t)/2)(tU + √(1−t²)·Y) with U ≥ u, Y ≥ C√(1−u²) (a restatement: the third pole is within the spherical cap of the second). The primary kernel evaluates the bracket by elementary derivative bounds; the replay uses 32 equal subintervals of [W,1] with outward rounding. Exclude box if r_lo > that bound (strict). First-pole correction on second pivots with u_hi ≤ .85. Axial test on first arm with early term κ(E−x)/2; moment tests per COMMON §3 in both pivot planes.

## Tests and strictness
Strict everywhere (N_low − 8M_up > 0; r_lo > bound; 3 r G(−u) < 1).

## Subdivision
COMMON §7 with step 100·10⁻⁶ unless the archive table row says otherwise (check `c18proof.py` arguments), weights 3/4/1.

## Expected outcome (tmp/c18proof.md table: nodes / other (support-or-turn) / moment / least gap)
| mode | primary | replay |
|---|---|---|
| 9 (2,2) | 40,497 / 110 / 20,139 / 1,267 | 65,885 / 186 / 32,757 / 1,511 |
| 10 | 1,348,151 / 155,109 / 518,967 / 6 | 1,317,779 / 137,319 / 521,571 / 1 |
| 11 | 1,622,387 / 133,969 / 677,225 / 6 | 1,718,467 / 116,186 / 743,048 / 1 |
| 12 | 298,053 / 53,924 / 95,103 / 76 | 294,943 / 57,181 / 90,291 / 33 |

## Citations
tmp/c18proof.md:3-19, 21-46 (pivot reduction), 48-… (azimuth/radius), table at the end; tmp/c18replay.py header (32 intervals).

## Ambiguities
1. Archive mode numbering 9–12 reuses numbers of c17both modes 9: the tables are different programs.
2. Direction of the final deduction (γ < b ⟹ s < √(1−... )): s² = (1+γ)/2, so γ < 7/10 ⟹ s < √(17/20); consistent with the paper's s < 1/√2 only after l22quarter (γ<1/4 gives s² < 5/8).
3. "C = 1 for h ≥ b" wording: with k pivots the allowed own-arm azimuth deviation is (arccos h − arccos b)_+/k; for h < b the box is empty by γ ≥ b and is not generated.
4. The "57r ≥ 20(1+u)" constraint is a hypothesis from e17prefix (r > 40/57 G_3), not independent.
5. Exact step and node limit in the archive command for this mode are not stated in the md.

## Negative controls
(1) b = .75 or .8 raises the problem's tilt: should close; b = .6: expected fail (unverified). (2) Remove the radius lower bound 57r ≥ 20(1+u): failure expected. (3) κ = 1 for modes 10–12: unsound; reject.
