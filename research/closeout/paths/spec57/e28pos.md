# e28pos: positive-moment budgets on the narrow 7+5 chart (supporting chart; NOT one of the six S57k closures)

Status: dependency specification. `e28pos` supplies an upper bound `upper(z, b, lo, hi)` for the positive section integral on a narrow chart; the narrow-chart theorem (`a28domain.md`, the `a28*`/`a29*`/`a30*` drivers, outside S57k) and `e28replay.py --with-positive` consume it. None of the six theorem files here needs it. It is specified so that a prover that wishes to cover the narrow chart has a stable interface. Archive: `tmp/e28pos.md` (derivation), `e28pos.py` (generator), `e28posreview.py` (independent replay), `e28pos.json` (the data), `e28pilot.py` (pilot). Archive numbers are TARGETS.

## Claim (interface)
Chart: long-arm tangent parameter b ∈ [.570, .572] or [.656, .658] (stored B_0 = 1000b ∈ {570, 656}, interval width .002); z = s² ∈ [0, .08] in steps of .002 (Z = 1000z, interval [Z, Z+2]); k = G_2(b/g)/r with g = √(1 + b²), k ∈ [1, 1.285]. For each (Z, B_0, k-interval) the data gives a number m, affine in k, such that

    12·∫_0^1 x²·Y(x) dx ≤ 10⁻⁷ · m(k)

where Y(x) is the chart's upper support line described below and m(k) = (1−t)·m_0 + t·m_1 for 1000k = (1−t)·k_0 + t·k_1. The consumer subtracts m(k) (units 10⁻⁷) from its negative-moment budget (the 12∫F_-² of COMMON_meridian57 §5) in the narrow chart.

## Data layout
k knots (thousandths): 1000, 1001, 1002, 1004, 1006, 1009, 1013, 1018, 1025, 1035, 1050, 1070, 1095, 1125, 1165, 1215, 1285 (16 intervals). 40 z-values × 2 b-values × 16 k-intervals = 1280 affine records [Z, B_0, k_0, k_1, m_0, m_1, rows]; each record's rows are 8 sub-intervals [k_a, k_b, ρ, a] in units 10⁻¹². Archive TARGETS: 9,681 cap subintervals and 559 direct subintervals in total. (A direct subinterval is one with ρ ≥ 1: no cap correction.)

## Construction of Y for one cell (own words)
Constants: g = √(1+b²); c = √(1−z) (z = s²); the section direction J = e + βs·w with β = 3/5; P = 2g²/(g+b); q_2 = B/(kP), where B is the interval's own scale.
1. Plain line. For x ≤ ρ the support line is Y = (kP − (b + βz)·x)/c.
2. Cap (ρ < 1). Let p = 2q_1 − e (‖p‖ ≤ 1) and p·n ≥ τ = (1 + b/g)/k − b/g; require τ·v − √((1−τ²)(1−v²)) > β√z with v = c/g (strict; otherwise the sub-interval is not usable and must be split). Then the share over [ρ, 1] is 4(1−ρ³)·Y(f), f = 3(1−ρ⁴)/(4(1−ρ³)), and the cap coefficient A = ρ³(4kP − 3ρ(b + βz))/c.
3. Rear bound. h = a·k·c − √(V² − U² − z·W²) with V = a(ḡ + b − bk) + f − 2, U = f − a·k·b, W = a·k − β·f, requiring V > 0 and V² > U² + z·W² (strict). ḡ = (chord value of g over the b-interval) − (.002)²/8, an outward lower bound of g.
4. Error terms: the interval's variation in (b, k) is absorbed by ak(.002)²/(32(1−z_max)^{3/2}) (the md's form; the generator uses a simpler denominator 28 instead of 32(1−z_max)^{3/2}, which is weaker-or-equal; either is acceptable if outward).
5. Interpolation: the total is separately convex in b and in k, so it is evaluated at all corners of the sub-box and linearly interpolated (an upper bound by convexity).
6. Each ρ is chosen per sub-interval; the 8 sub-intervals per record cover the k-interval; the final m is the sum of the plain part and cap parts, rounded UP in units 10⁻⁷.

## Replay (what the independent checker does)
`e28posreview.py` recomputes every record from the constants above, in exact rational arithmetic where possible, and asserts: (i) the 8 sub-intervals tile [k_0, k_1]; (ii) each cap precondition holds strictly; (iii) the stored m_0, m_1 are ≥ the recomputed values. A prover should reproduce (iii) with outward rounding.

## Ambiguities
1. Exact value of the interval's scale B in q_2 = B/(kP): the md writes "B"; the generator's variable is the interval upper end of the b-chord; any valid outward bound is sound.
2. The error-term denominator: 32(1−z_max)^{3/2} vs 28 (see above).
3. How ρ is selected per sub-interval is the generator's search; any ρ that satisfies the strict preconditions is sound.
4. `a28domain.md` (the consumer theorem: b_L ∈ [.656,.658], b_S ∈ [.570,.572], s < .28, J = e + .6sw) is written in Chinese in the archive; not part of S57k.

## Negative controls
(1) raise any stored m by nothing (equal) and shrink by 1 unit: the replay must flag the recomputed m larger; (2) set z above .08: out of domain, reject; (3) use ρ with V² = U² + z·W²: the strict precondition must fail; (4) swap the two b-intervals' data: the consumer's controls must flag.
