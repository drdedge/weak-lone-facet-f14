# a17joint: a joint restriction (0.1 < u < 0.96, ρ > 0.833334) on the same arm

Common machinery: `COMMON_meridian.md`. Archive: `tmp/a17joint.md` (23e3511bded4); drivers `tmp/a17near.py`, `tmp/a17link.py`, `tmp/a17linkcheck.py` (primary) and their replay counterparts using rational unit-circle directions and Chebyshev inversion.

## Claim (one sentence)
With u = e·q_2/‖q_2‖ and ρ = 2‖q_2‖/(1+u) ∈ (0,1], at least one arm satisfies BOTH 0.1 < u < 0.96 and ρ > 0.833334; there its transverse second length exceeds 343/1500 (tmp/a17joint.md:10-14).

## Where it is used
c22low (history), the a17 chain; the transverse-length floor is used by later compactness steps in the 6+6 route.

## Parameter domain
By c17both both u > 0. If neither arm has u ≥ .96, the claim is c17angles. Otherwise an arm E has u ≥ .96. E: early poles and root in ball of diameter [0,(49/48)e]; third pivot cosine v ∈ [−1,1], radius r ∈ [0,1], with rule r ≤ .96 v + .28 √(1−v²) for v < .96 (empty if RHS ≤ 0).

| pair | E arm | other arm | extras |
|---|---|---|---|
| E,E (`a17near`) | third pivot | third pivot | u, v ∈ [−1,1], radii [0,1], γ ∈ [−1,1], cap .96; order four (G_4) both |
| E,L / L,E (`a17link`) | third | L: u ∈ [0,.1], ρ ≤ 1, second pivot (G_5, length ρ(1+u)/2) | cap 1e6 (no cap), step 75 |
| E,H / H,E | third | H: u ∈ [.1,.96], ρ ≤ .833334 | factor 1.021 / 1.020834 for the early-pole ball |
Early term for E arm: 49(E−x)/96 (κ = 49/48). First-pole correction only on a second pivot with u_hi ≤ .1 (L). Order of arms: either may be first for the axial test (they differ only by labelling); both orders are tabulated.

## Tests and strictness
Exactly as COMMON: axial (3 r G(−u) < 1), rule r ≤ .96v+.28√(1−v²) (strict exclusion r_lo > RHS_hi), moment N_low − 8 M_up > 0 strictly, outward rounding.

## Subdivision
COMMON §7; step 75·10⁻⁶ in the link kernels, 100·10⁻⁶ in `a17near` (check header); node limits not stated.

## Expected outcome (tmp/a17joint.md:49-55: nodes / support-or-turn / moment / gap | replay same)
| pair | primary | replay |
|---|---|---|
| E,E | 484,319 / 90,578 / 151,582 / 18 | 502,535 / 96,389 / 154,879 / 1 |
| E,L | 16,435 / 2,908 / 5,310 / 566 | 17,621 / 2,984 / 5,827 / 63 |
| L,E | 12,747 / 382 / 5,992 / 566 | 14,905 / 446 / 7,007 / 63 |
| E,H | 129,981 / 21,510 / 43,481 / 513 | 137,161 / 22,046 / 46,535 / 42 |
| H,E | 226,743 / 8,012 / 105,360 / 404 | 297,599 / 10,055 / 138,745 / 13 |
nodes + 1 = 2·leaves each.

## Citations
tmp/a17joint.md:3-14, 16-28 (E arm), 30-37 (mixed cases), 39-57 (checks and table).

## Ambiguities
1. The mixed claim says L: 0 ≤ u ≤ .1, ρ ≤ 1 and H: .1 ≤ u ≤ .96, ρ ≤ .833334; boundary u = .1 in both (closed cover); u = .96 excluded from H by the negation of "u < .96", but E has u ≥ .96 closed.
2. The "cap" arguments (.96, 1e6, .833334) are kernel parameters limiting the other arm's radius; E,E has a cap on the second E arm's normalised length? The md says only "cap .96" — ambiguous whether it caps radii or cosines; the spec above reads it as the u-cap .96 of the opposite hypothesis in a17near.
3. E,H/H,E factor 1.021 vs 1.020834: (1+.96)/(2·.96) = 1.0208333…, outward rounded; either is sound.
4. Node limits and E,E step are not in the md.
5. The final sentence of the md: the arm obeying (1) need not carry the axial minimum.

## Negative controls
(1) Raise the E threshold to .9 (E: u ≥ .9) with the same rule coefficients .96/.28: unsound (coefficients tied to .96); a rule must reject. (2) Take ρ cap .9 for H: expected failure. (3) Non-strict gap: only exact ties differ.
