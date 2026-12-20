# l26short: d_3^S < .85 (given d_2^S ≥ .8) and s < .28 for the S3 choice

Common: `COMMON_meridian57.md`, `COMMON_sections3d57.md` (upper cutoff, large alignment), `COMMON_moment57.md` (middle alignment). Archive (text only): `tmp/l26short.md`, `l26caps85.c/.py`, `l26less.c/.py`, `l26revcaps.*`, `l26revless.*`, `l26sfix.py` + `l26tail.c`, `l26auditshort.*`, `l26guardshort.py`; combined `l26cover.md`. Archive figures are TARGETS.

## Claim
d₂^S ≥ .8 ⇒ −.089 < d₃^S < .85 (so −.09 < B₃^S < 1.62), and s < .28 for the S3 choice; with s ↔ γ as in `l26azwide.md` (s < .28 ⇔ γ < −527/625).

## Analytic lower cutoff −.089 (no search)
For d ≤ .569: r₃ ≤ .9(.8d + .6√(1−d²)) (since 2(.569)² − 1 < 4(.8)³ − 3(.8)); the ratio to G_3(d) is maximised at d = −.089 (its logarithmic derivative tan(θ₃/3) − tan(θ₃ − α) < 0, α = arccos .8); with √(1 − .089²) < .99604 and G_3(−.089) > .85079³ the ratio is < .77, contradicting the floor. Verify in exact arithmetic.

## Kernel structure (`l26caps85.c`, `l26less.c`; both include `l22right.c`; rotate = 1, so no first-pole correction)
Tables: table(5) at 0, table(4) at 4002, six() at 8004 (L2), three() at 12006 (S3). p = S3 (off 12006, order 3), radius = G_3 normalisation × ratio; cap: when p.cos upper ≤ .56, R ≤ 1.8·(.8u + (√(1−u²) + 1)·.6)/2 (= .9(.8u + .6w)). q = L3 (mode 32: off 0, order 5) or L2 (mode 34: off 8004, order 6). Tests in order: empty radius range; union axial; volume (octahedron); inclined α = .28 (and α = .42 if γ_lo ≥ −.42) when γ_lo ≤ .25; plain check rotate = 1, tilts {.18, .24, .12, .32}, both orders. Weights cos 3, ratio 4, γ 1; step 120; node limit 5·10⁶; nodes + 1 = 2·leaves.

**A. Upper cutoff d₃^S ∈ [.85, 1]** (`l26caps85`; independent `l26revcaps`): S3 cos [.85, 1], ratio [.77, 1]; q cos L3 [−.4, .793] or L2 [.079, .8], ratio [.67, 1]; γ [−1, 1]; κ = 1.125 for both modes. L3 cap (caps85): for q.cos ≤ .569, R ≤ 1.8·(.8u + .6w)/2.
**B. Large alignment** (`l26less`; independent `l26revless`): γ ∈ [−.5, 1]; S3 cos [−.09, .85]; L3 cos [−.4, .793], L2 cos [.079, .625]; κ = 1.301 for L3 (mode 32), 1.125 for L2. L3 cap (less): for q.cos ≤ .21, the azwide formula (.62469|.62470, .78087, 1.6247).
**κ resolved:** caps85 uses 1.125 because its long switch is on the cosine (d₂^L ≥ .8 ⇒ (1+d)/(2d) ≤ 1.125); `less` uses 1.301 for L3 because its switch is B₂^L ≥ .8, i.e. d₂ ≥ 4/√41. Middle alignment additionally applies P = max(P, 1.125·(xU + Z)) for all arms. Follow each step's own value.

**C. Middle alignment** (`l26sfix.py` + `l26tail.c` `shortarm` for kind 1 = S3; independent `l26auditshort.py`): moment test of COMMON_moment57. Modes 12, 21, 14, 41 (codes 1 = S3, 2 = L3, 4 = L2). s-bands (s_lo, s_hi, n, width, b, j; as the l26eps57 tuple): (280,290,11,32,40,4), (290,295,10,34,50,4), (295,307,10,34,50,4), (307,325,10,36,50,4), (325,349,9,43,50,3), (349,380,9,52,75,3), (380,440,8,60,90,2), (440,500,8,75,100,2); independent: s 280, 290, 293, 306, 326, 361, 420, 500; Q 1370, 1810, 2260, 2800. Q-bands (1370,1850), (1850,2300), (2300,2800). B-grids: kind 1 (S3): [−90, −50] + range(0, 500, b) + range(500, 1600, max(100, b)) + [1600, 1620]; kind 4 (L2): [80] + range(100, 500, max(50, b)) + range(500, 800, b) + [800]; kind 2 (L3): −440..−200 step max(50,b), −200..0 step b, 0..400 step b, 400..1300 step max(75,b), then 1300; same R-knots as l26eps57; B may range to 2500 (assertion −500..2500). Kind 1 bounds (b ≤ 670): lower A/r ≥ 2(1 + w²)/(1.8(.6 + .8w)) − 10⁻⁵ with w clamped to [a, min(500, b)]/1000; upper r ≤ (100/77)·max(r, t). Q ≤ 2.8, R ∈ [1, 2.8]. m = 1 for S3 (L_1 relaxation, COMMON_moment57 v1 note). ν rate adds z = 35 for target ≥ 3000 and z = 40 for ≥ 2570. No discard rule (unlike l26eps57). The early support also takes max with 1.125(x + Z)/2.

## TARGETS
Upper cutoff (nodes/other/moment, gap): first L2 236479/0/118240 (18); L3 174147/5742/81332 (4); independent L2 226475/0/113238 (30); L3 130551/3748/61528 (25).
Large alignment: first L2 5627/59/2755 (17752); L3 11513/193/5564 (699); independent L2 3901/0/1951 (22412); L3 8215/2/4106 (11372).
Middle (moment leaves/other/least floor): first, S = 1e9: 12: 120735/18489/1000002182; 21: 191997/49273/1000000303; 14: 20197/575/1000010341; 41: 36553/2862/1000000475. Independent, S = 1.024e9: 12: 109249/18152/1024001111; 21: 174939/39780/1024000351; 14: 18052/820/1024002656; 41: 35380/2455/1024002962. Totals 369,482 + 337,620 boxes (lf57a). Gap units millionths.

## Ambiguities
Resolved: (1) κ for L3; (2) band-tuple columns (as l26eps57); (3) mode digit ↔ arm (1 = S3, 2 = L3, 4 = L2); (4) analytic −.089 step re-derived above.
Open: (5) `l26revcaps`, `l26revless`, `l26auditshort.*`, `l26guardshort.py` not read in detail; (6) the exact L_1 bisection depth (10 steps in the archive) is free if outward.

## Negative controls (expected FAIL)
(1) upper cutoff .85 → .80: false claim; (2) lower cutoff −.089 → −.15: the analytic inequality fails; (3) s limit .28 → .30 in middle: FAIL; (4) drop the L_1 relaxation: more splits; (5) Q ≤ 3.2; (6) κ = 1 for L3: unsound, must be rejected.
