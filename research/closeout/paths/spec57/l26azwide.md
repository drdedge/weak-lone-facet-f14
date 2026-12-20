# l26azwide: s < .5 (short S2 with long L2 or L3)

Common: `COMMON_meridian57.md`, `COMMON_sections3d57.md` (volume, inclined, fans), `COMMON_moment57.md` (only for the independent cube run). Archive (text only): `tmp/l26azwide.md`, `l26azwide.c`, `l26azwide.py`, `l22right.c` (kernel base), `l26cover.md`; independent `a28angle.py`/`.c`, `a27angle.md`. Archive figures are TARGETS.

## Claim and convention (resolved)
s = ½‖v_S + v_L‖ = √((1+γ)/2) for the unit transverse directions with γ = v_S·v_L. So s < .5 ⇔ γ < −.5, s < .28 ⇔ γ < −527/625 = −.8432, and s ∈ [.28, .5] ⇔ γ ∈ [−.8432, −.5] (`l26cover.md`; v_±·v_∓ = 2s² − 1 in COMMON_moment57). This file covers the NEGATION of "s < .5": γ ∈ [−.5, 1] (cap −500000 in units 10⁻⁶).

## Box (5 variables; internal [S2 cos, long cos, S2 ratio, long ratio, γ])
Common: S2 cos [−.020, .802], ratio [.77, 1]; γ ∈ [−.5, 1].
* Mode 32 (long L3): long cos [−.400, .863], ratio [.67, 1]. Mode 34 (long L2): long cos [.079, .625], ratio [.67, 1]. Internal codes: 3 = S2, 4 = L2, 2 = L3.
Orders and tables: S2 off 4002 (order 4); L3 off 0 (order 5), radius via the third-pivot G_3 normalisation × ratio; L2 off 8004 (order-6 tangent table, for t > √3/2, table rounding: intercept up, slope down by one unit). κ = 1.301 for L3, 1 for S2 and L2. L3 extra cap (mode 32, long cos upper ≤ .21): R ≤ 1.6247·(.62469|.62470·u + (√(1−u²) + 1)·.78087)/2 (take the weaker of the two constants).

## Tests in order (strict; any success excludes)
1. Empty radius range (r_lo > R_hi after caps).
2. Union axial test (excluded only if both arms fail).
3. Volume `solid` (octahedron GRID = 5).
4. When γ_lo ≤ .25: inclined test α = .28, then α = .42 if γ_lo ≥ −.42.
5. Plain check with rotate = 1 (first-pole correction off), 4 tilts {.18, .24, .12, .32}, both pivot orders, D = 24 square fan.
Weights cos 3, ratio 4, γ 1; step 120; node limit 5·10⁶; LIFO right then left; FAIL on unsplittable or node limit; nodes + 1 = 2·leaves.

## Independent run (`a28angle`)
Own box order [long cos, long ratio, short cos, short ratio, γ], weights {4, 3, 4, 3, 2}, step 100, node limit 5·10⁶. Only the cube mesh (Z = 3) and the plain compare in both orders (no axial test, no L3 cap, no first-pole correction, no opposite-cut), circle fan N = 26 (53 rays, u = 26..−26), tilts {.17, .23, .11, .30, .06, .40, .53}; orders from 7 + 1 − mode (L3 → 5, L2 → 6, short → 4); κ 1.301 for L3.

## TARGETS (nodes / other / moment / least margin millionths)
primary L2 8531/0/4266/5937; L3 28953/121/14356/2412 (the primary asserts out[2] = sum of out[18..27]); independent L2 5793/0/2897/44520; L3 722165/0/361083/86 (nodes + 1 = 2·leaves in all).

## Ambiguities
Resolved: (1) s ↔ γ (above). (2) The independent run omits the L3 cap and the other extras (confirmed from `a28angle`).
Open: (3) L3 requires θ₂ ≤ arctan(5/4); the proof is in `a27angle.md`, not specified here; (4) the origin of the constants .62469/.62470/.78087/1.6247 is the L2 anchor angle; any outward bound of the cap is sound.

## Negative controls (expected FAIL)
(1) cap −.5 → 0: claim false near γ = 0; (2) swap L2/L3 orders: unsound; (3) drop inclined: more splits; (4) S2 ratio floor .77 → .70; (5) κ for L3 = 1: must be rejected (unsound).
