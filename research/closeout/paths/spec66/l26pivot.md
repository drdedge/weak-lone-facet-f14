# l26pivot: chosen pivots of type 2/3 with moderate transverse alignment, s ∈ [.24,.50]

Common machinery: `COMMON_3d_moment.md`. Archive: `tmp/l26pivot.md` (b3d15aa34955); drivers `tmp/l26pivot.py` (octahedral, kernel `l26pivot.c`), `tmp/l26second.py` (cube, kernel `l26second.c`), guard `tmp/l26guard.py`; logs `tmp/l26pivot_main.log` (62fff0b5cf42), `tmp/l26second_main.log` (d43884cb9cde). Dependencies named in the text: e23bound (second-radius theorem), e25third (third-radius theorem).

## Claim (one sentence)
For two weak comparison arms with common unit root and centred bounded solid, let each arm's pivot be either type 2 (its second pole, .10 ≤ cot θ_2 ≤ 1.40) or type 3 (its third pole, provided θ_2 ≤ arctan(5/7), i.e. cot θ_2 ≥ 1.4, and −.02 ≤ cot θ_3 ≤ 1.30); if the types are (3,2), (2,3) or (3,3), then s = ½|v_+ + v_−| of the two CHOSEN pivots' transverse unit directions is NOT in [.24, .50] (tmp/l26pivot.md:3-12).

## Where it is used
S66u; R10 row "l26pivot"; tmp/a27full.md:52-66 Step 3 ("[.24,.50]: 保留第五极点方位和第六极点位移的共同约束 (l26pivot), 八面体 l26pivot.py 与立方体 l26second.py"); lf66b domain cover Step 3 (types 23, 32, 33; [.50,1] is a27angle/l26angle, not in this spec). Pairs of type (2,2) are covered by l23split/l24broad/l26region (s of the second poles).

## Parameter domain (closed)
| variable | range |
|---|---|
| s | [.24, .50] (note: this s belongs to the chosen pivots, differs in general from the s of the second poles) |
| pivot type i_σ | 2 or 3; arms ordered by increasing A/r (value Q for "+", RQ for "−", R ≥ 1); BOTH orders (2,3),(3,2) occur, plus (3,3) with independent B's |
| B_σ = cot θ_{i_σ} | type 2: [.10, 1.40]; type 3: [−.02, 1.30] (B may be negative) |
| A_σ, d_σ | A = √(1+B²), d = B/A |
| Q | [1.37, 2.4] (type 2 min H = 8/(3√3) > 1.5396; type 3 min H_3 = 24 − 16√2 ≈ 1.37258 at B = √2 − 1) |
| R | [1, 1.76] |
| radius | H_i(B) ≤ Q k_σ ≤ (5/4)H_i(B_σ) (tmp/l26pivot.md:16-19), H_i(B) = A/G_i(d), G_j(d) = cos^j(arccos(d)/j) |
| H_2(B) | 2(1+B²)/(√(1+B²)+B) |
| H_3(B) | A/t³ with t ∈ [1/2, 1] solving 4t³ − 3t = d |
| ln-derivative | H_i′/H_i = (B − tan(θ_i/i))/(1+B²); minimum at B = 1/√3 (i=2, value 8/(3√3)) and B = √2 − 1 (i=3, value 24 − 16√2) |

Extra lower bound for type 3 (θ_3 ≥ 3θ_*/2, θ_* = arctan(5/7), d_* = cosθ_* = 7/√74, z_* = sinθ_* = 5/√74): r_3 ≤ max_{0≤t≤θ_*} cos²(t/2)cos(θ_3 − t) = ½(1+d_*)cos(θ_3 − θ_*), hence
  k Q ≥ L(B) = 2(1+B²)/((1+d_*)(z_* + B d_*)),  valid when B ≤ .715 (then d < .59 suffices; for d<0 the angle condition is immediate, otherwise compare 2d²−1 with 4d_*³ − 3d_*) (tmp/l26pivot.md:22-31).
Certified lower bound h of L(B) on an interval: minimise 2(1+B²) − h(1+.81374)(.58124 + .0000002 + .81374 B) (convex quadratic) at the stationary point clamped to the interval, using d_* ∈ (.81373, .81374) (loss ≤ .02·.00001 for negative B); second program: L only for B ≤ .70, endpoint bounds with rounded signs unless the interval contains the unique minimiser d_*/(1+z_*) ∈ (.514,.515), then L ≥ 4/((1+d_*)(1+z_*)) (tmp/l26pivot.md:33-37). Otherwise use H_3's monotonicity: H_3 decreases up to √2−1 and increases after; interval lower bound = value at the endpoint on the correct side, or 24 − 16√2 (≥ 1.3725, asserted (24·10⁴ − 13725)² > 2·(16·10⁴)²) if the interval contains √2−1 (tmp/l26pivot.py:13-27).

## Functions
* Scaled coordinates, M_up, T = x + ν s z, N_low: COMMON §2-§3 (with c = √(1−s²), v_σ = σ c D + s w, same convention).
* Root and first poles AND the second pole of a type-3 arm: the early poles lie in the ball with diameter [0, 1.115 e] (for type 3: r_2/cosθ_2 ≤ (1+d_*)/(2d_*) < 1.115); support ≤ 1.115·Q_hi (x+Z)/2.
* For the chosen pivot of index i, m = 5 − i: kQ q_j·P ≤ A Z G_m((Bx+V)/(AZ)), i ≤ j ≤ 4. m = 3 ⇒ F_3 (old estimate); m = 2 ⇒ (AZ + Bx + V)/2 (also bounds the pivot itself).
* Poles 5, 6: u_5 = cosψ e + sinψ (C v_σ + S(−σ s D + c w)), q_6 = ½|q_5|(u_5 + h), |h| ≤ 1, slab on h·w; L_m(j) = A G_m((B cosψ + C sinψ)/A)·[j + x cosψ + (CV + SW) sinψ]_+/2; kQ q_5·P ≤ 2L_m(0), kQ q_6·P ≤ L_m(J), both ≤ L_m(Z). For m = 3 use the relaxation of COMMON §5; for m = 2: L_2(j) ≤ ( j + pA + √((x+pB)² + [C(V+p) + SW]_+²) )² / (16 p) (any rational p > 0; tmp/l26pivot.md:71-75). A = √(1+B²) is convex in B so all m = 2 supports are convex in B; for m = 3 by the three-turn identity (tmp/l26pivot.md:76: start from the common exact bound max(2L_m(0), L_m(min(J,Z))), convex in B ⇒ endpoints suffice even with different rational multipliers).
* Inner tetrahedra N_low as COMMON §3 (r_j = chosen ray radii).

## Inequality
N_low > M_up STRICTLY on every box × (arc, slab)^+ × (arc, slab)^−; M_up with u = 1 − ν(B_++B_−)/2 > 0 (B may be negative; require u>0 anyway).
Infeasible box test: Q_lo (max of: lower bound of kQ for the + arm over its B-interval; lower bound of kQ for the − arm over its interval divided by R_hi; band lower) > band upper, or Q_lo > upper bound (5/4)·max-endpoint H_+; or R_lo·Q_lo > (5/4)·max-endpoint H_− (tmp/l26pivot.md:52, py:83-92).

## Subdivision (archive)
Per type order (mode 23, 33, 32) and per Q-band (octahedral: [1.37,1.85],[1.85,2.1],[2.1,2.4]; cube: [1.37,1.83],[1.83,2.07],[2.07,2.4]) and per s-band, R-intervals from the knot list 1000,1010,1022,1035,1050,1065,1080,1095,1110,1125,1140,1155,1170,1185,1200,1215,1230,1250,1270,1290,1310,1335,1360,1390,1420,1460,1500,1560,1630,1700,1760. B-grid (thousandths): type 2: 100..1000 step max(50,b), 1000..1400 step b, then 1400; type 3: −20, 0..400 step b, 400..1300 step max(50,b), then 1300. s-bands (octahedral) (s_lo,s_hi,n,width,b,slabs): (240,245,12,30,25,4), (245,252,12,32,25,4), (252,260,11,34,50,4), (260,280,10,38,50,3), (280,310,9,44,50,2), (310,340,9,52,80,2), (340,420,8,56,100,2), (420,500,8,70,100,2). Cube bands (s_lo,s_hi,n,width,b-grid): (240,246,6,18,25), (246,255,6,20,25), (255,270,6,22,43), (270,299,5,25,43), (299,351,5,30,43), (351,425,4,38,82), (425,500,4,44,82) with slab lists {−1,−.51,−.16,.21,1}(four) or {−1,0,1} (two), ν ∈ {.45,.48,.505,.525,.55,.585,.61} by B-sum (tmp/l26pivot.py:134-161; l26second.py:118-150). Same stack scheme as COMMON §7 (B-interval bisection until grid spacing, then arc/slab descent).
Guard (tmp/l26guard.py): outward rounding of the integer inversion of 4t³−3t = d is checked at EVERY B = j/1000, −20 ≤ j ≤ 1300 (upper integer v = h+1 satisfies z = 4v³−3vU² with z(A_0 + 1_{z<0}) ≥ bU³, U = 10⁶, b = BU, A_0 = ⌊√(U²+b²)⌋; lower integer the reverse). A prover with exact interval arithmetic does not need it; it must still enclose G_3 and H_3 outward at every B knot.

## Expected outcome (check values; counts are boxes accepted / infeasible / least ratio floor)
| ordered types (+,−) | octahedral (scale 10⁹) | cube (scale 1.024·10⁹) |
|---|---|---|
| 2,3 | 311,446 / 31,728 / 1,000,000,101 | 252,859 / 36,271 / 1,024,000,366 |
| 3,3 | 100,082 / 7,280 / 1,000,002,058 | 83,853 / 7,732 / 1,024,002,649 |
| 3,2 | 1,029,749 / 25,246 / 1,000,000,102 | 843,764 / 19,394 / 1,024,000,007 |

(tmp/l26pivot.md:99-106; the logs' `summary` lines.) Per band:

Octahedral (`l26pivot_main.log`, `result` lines):

| types (+,-) | s-band | Q-band | boxes | infeasible | least floor(1e9 N/M) |
|---|---|---|---:|---:|---:|
| 2,3 | [240,245] | [1370,1850] | 96530 | 8068 | 1000001310 |
| 2,3 | [240,245] | [1850,2100] | 13057 | 1574 | 1000000391 |
| 2,3 | [240,245] | [2100,2400] | 156 | 143 | 1000439393 |
| 2,3 | [245,252] | [1370,1850] | 64126 | 5446 | 1000000310 |
| 2,3 | [245,252] | [1850,2100] | 6913 | 1019 | 1000009826 |
| 2,3 | [245,252] | [2100,2400] | 144 | 110 | 1000953744 |
| 2,3 | [252,260] | [1370,1850] | 50552 | 4663 | 1000000771 |
| 2,3 | [252,260] | [1850,2100] | 6578 | 917 | 1000017145 |
| 2,3 | [252,260] | [2100,2400] | 146 | 78 | 1000346834 |
| 2,3 | [260,280] | [1370,1850] | 38067 | 3974 | 1000000101 |
| 2,3 | [260,280] | [1850,2100] | 5014 | 722 | 1000005976 |
| 2,3 | [260,280] | [2100,2400] | 133 | 67 | 1001213703 |
| 2,3 | [280,310] | [1370,1850] | 15128 | 2128 | 1000002328 |
| 2,3 | [280,310] | [1850,2100] | 2026 | 417 | 1000066745 |
| 2,3 | [280,310] | [2100,2400] | 79 | 57 | 1000424056 |
| 2,3 | [310,340] | [1370,1850] | 6462 | 975 | 1000000182 |
| 2,3 | [310,340] | [1850,2100] | 1104 | 193 | 1000035494 |
| 2,3 | [310,340] | [2100,2400] | 34 | 66 | 1000208549 |
| 2,3 | [340,420] | [1370,1850] | 3577 | 682 | 1000017302 |
| 2,3 | [340,420] | [1850,2100] | 535 | 105 | 1000056743 |
| 2,3 | [340,420] | [2100,2400] | 28 | 62 | 1019367224 |
| 2,3 | [420,500] | [1370,1850] | 906 | 196 | 1000599037 |
| 2,3 | [420,500] | [1850,2100] | 143 | 36 | 1000070077 |
| 2,3 | [420,500] | [2100,2400] | 8 | 30 | 1036834040 |
| 3,3 | [240,245] | [1370,1850] | 29744 | 1788 | 1000002058 |
| 3,3 | [240,245] | [1850,2100] | 394 | 161 | 1000606233 |
| 3,3 | [240,245] | [2100,2400] | 16 | 49 | 1002943215 |
| 3,3 | [245,252] | [1370,1850] | 23741 | 1385 | 1000003882 |
| 3,3 | [245,252] | [1850,2100] | 344 | 141 | 1000049091 |
| 3,3 | [245,252] | [2100,2400] | 16 | 49 | 1004321735 |
| 3,3 | [252,260] | [1370,1850] | 19521 | 1387 | 1000004081 |
| 3,3 | [252,260] | [1850,2100] | 255 | 86 | 1000725275 |
| 3,3 | [252,260] | [2100,2400] | 12 | 38 | 1056791437 |
| 3,3 | [260,280] | [1370,1850] | 11895 | 845 | 1000008055 |
| 3,3 | [260,280] | [1850,2100] | 292 | 47 | 1000130181 |
| 3,3 | [260,280] | [2100,2400] | 19 | 34 | 1004809790 |
| 3,3 | [280,310] | [1370,1850] | 7758 | 582 | 1000013295 |
| 3,3 | [280,310] | [1850,2100] | 203 | 34 | 1000250600 |
| 3,3 | [280,310] | [2100,2400] | 12 | 34 | 1013945507 |
| 3,3 | [310,340] | [1370,1850] | 3148 | 260 | 1000026771 |
| 3,3 | [310,340] | [1850,2100] | 82 | 34 | 1004434161 |
| 3,3 | [310,340] | [2100,2400] | 12 | 34 | 1148033725 |
| 3,3 | [340,420] | [1370,1850] | 1961 | 163 | 1000114985 |
| 3,3 | [340,420] | [1850,2100] | 75 | 31 | 1004682835 |
| 3,3 | [340,420] | [2100,2400] | 12 | 30 | 1033478544 |
| 3,3 | [420,500] | [1370,1850] | 538 | 26 | 1000458170 |
| 3,3 | [420,500] | [1850,2100] | 28 | 16 | 1033018200 |
| 3,3 | [420,500] | [2100,2400] | 4 | 26 | 1116162642 |
| 3,2 | [240,245] | [1370,1850] | 377904 | 4990 | 1000000102 |
| 3,2 | [240,245] | [1850,2100] | 15008 | 975 | 1000002342 |
| 3,2 | [240,245] | [2100,2400] | 259 | 266 | 1000283938 |
| 3,2 | [245,252] | [1370,1850] | 227639 | 3233 | 1000000476 |
| 3,2 | [245,252] | [1850,2100] | 8322 | 695 | 1000007550 |
| 3,2 | [245,252] | [2100,2400] | 247 | 209 | 1000653830 |
| 3,2 | [252,260] | [1370,1850] | 175856 | 5120 | 1000000214 |
| 3,2 | [252,260] | [1850,2100] | 6770 | 777 | 1000019107 |
| 3,2 | [252,260] | [2100,2400] | 238 | 177 | 1000989785 |
| 3,2 | [260,280] | [1370,1850] | 132111 | 4109 | 1000000795 |
| 3,2 | [260,280] | [1850,2100] | 5416 | 615 | 1000023585 |
| 3,2 | [260,280] | [2100,2400] | 210 | 150 | 1000081502 |
| 3,2 | [280,310] | [1370,1850] | 45412 | 1790 | 1000002634 |
| 3,2 | [280,310] | [1850,2100] | 2126 | 335 | 1000029236 |
| 3,2 | [280,310] | [2100,2400] | 124 | 126 | 1000126252 |
| 3,2 | [310,340] | [1370,1850] | 18525 | 586 | 1000000965 |
| 3,2 | [310,340] | [1850,2100] | 1215 | 230 | 1000492704 |
| 3,2 | [310,340] | [2100,2400] | 78 | 92 | 1000009178 |
| 3,2 | [340,420] | [1370,1850] | 9253 | 496 | 1000006285 |
| 3,2 | [340,420] | [1850,2100] | 711 | 108 | 1000073660 |
| 3,2 | [340,420] | [2100,2400] | 69 | 70 | 1004687121 |
| 3,2 | [420,500] | [1370,1850] | 2097 | 53 | 1000002850 |
| 3,2 | [420,500] | [1850,2100] | 142 | 13 | 1000099893 |
| 3,2 | [420,500] | [2100,2400] | 17 | 31 | 1009384896 |


Cube (`l26second_main.log`, `band result` lines):

| types | s-band | Q-band | boxes | infeasible | least floor(1.024e9 N/M) |
|---|---|---|---:|---:|---:|
| 3,2 | [240,246] | from 1370 | 395498 | 7111 | 1024000007 |
| 3,2 | [246,255] | from 1370 | 231644 | 4287 | 1024000024 |
| 3,2 | [255,270] | from 1370 | 100509 | 1798 | 1024002198 |
| 3,2 | [270,299] | from 1370 | 65201 | 1309 | 1024001129 |
| 3,2 | [299,351] | from 1370 | 15155 | 397 | 1024017673 |
| 3,2 | [351,425] | from 1370 | 3424 | 128 | 1024100850 |
| 3,2 | [425,500] | from 1370 | 898 | 13 | 1024224770 |
| 3,2 | [240,246] | from 1830 | 13926 | 1213 | 1024002952 |
| 3,2 | [246,255] | from 1830 | 8551 | 971 | 1024015868 |
| 3,2 | [255,270] | from 1830 | 3839 | 587 | 1024035134 |
| 3,2 | [270,299] | from 1830 | 2813 | 505 | 1024056757 |
| 3,2 | [299,351] | from 1830 | 784 | 121 | 1024157133 |
| 3,2 | [351,425] | from 1830 | 215 | 23 | 1024001237 |
| 3,2 | [425,500] | from 1830 | 83 | 4 | 1024658963 |
| 3,2 | [240,246] | from 2070 | 340 | 261 | 1024068190 |
| 3,2 | [246,255] | from 2070 | 293 | 229 | 1024776127 |
| 3,2 | [255,270] | from 2070 | 253 | 189 | 1024022841 |
| 3,2 | [270,299] | from 2070 | 207 | 152 | 1024689623 |
| 3,2 | [299,351] | from 2070 | 80 | 60 | 1024904392 |
| 3,2 | [351,425] | from 2070 | 35 | 21 | 1035489101 |
| 3,2 | [425,500] | from 2070 | 16 | 15 | 1042431125 |
| 2,3 | [240,246] | from 1370 | 96106 | 11714 | 1024001009 |
| 2,3 | [246,255] | from 1370 | 62196 | 8494 | 1024002800 |
| 2,3 | [255,270] | from 1370 | 31264 | 5279 | 1024000366 |
| 2,3 | [270,299] | from 1370 | 22239 | 3473 | 1024006932 |
| 2,3 | [299,351] | from 1370 | 5339 | 866 | 1024002813 |
| 2,3 | [351,425] | from 1370 | 1229 | 238 | 1024033389 |
| 2,3 | [425,500] | from 1370 | 465 | 149 | 1025369393 |
| 2,3 | [240,246] | from 1830 | 15423 | 2266 | 1024001923 |
| 2,3 | [246,255] | from 1830 | 9157 | 1523 | 1024002546 |
| 2,3 | [255,270] | from 1830 | 4466 | 891 | 1024014884 |
| 2,3 | [270,299] | from 1830 | 2881 | 587 | 1024033929 |
| 2,3 | [299,351] | from 1830 | 719 | 144 | 1024063725 |
| 2,3 | [351,425] | from 1830 | 202 | 48 | 1025328699 |
| 2,3 | [425,500] | from 1830 | 82 | 15 | 1042757132 |
| 2,3 | [240,246] | from 2070 | 326 | 167 | 1024279384 |
| 2,3 | [246,255] | from 2070 | 272 | 142 | 1024030073 |
| 2,3 | [255,270] | from 2070 | 223 | 113 | 1024079776 |
| 2,3 | [270,299] | from 2070 | 170 | 90 | 1026193854 |
| 2,3 | [299,351] | from 2070 | 59 | 41 | 1027902189 |
| 2,3 | [351,425] | from 2070 | 29 | 18 | 1027890536 |
| 2,3 | [425,500] | from 2070 | 12 | 13 | 1042431125 |
| 3,3 | [240,246] | from 1370 | 29023 | 2342 | 1024002649 |
| 3,3 | [246,255] | from 1370 | 21704 | 1863 | 1024003416 |
| 3,3 | [255,270] | from 1370 | 15372 | 1386 | 1024008974 |
| 3,3 | [270,299] | from 1370 | 11493 | 1086 | 1024012192 |
| 3,3 | [299,351] | from 1370 | 3378 | 293 | 1024005240 |
| 3,3 | [351,425] | from 1370 | 899 | 60 | 1024019350 |
| 3,3 | [425,500] | from 1370 | 257 | 17 | 1024586980 |
| 3,3 | [240,246] | from 1830 | 458 | 106 | 1024388601 |
| 3,3 | [246,255] | from 1830 | 388 | 95 | 1024460425 |
| 3,3 | [255,270] | from 1830 | 315 | 87 | 1024422601 |
| 3,3 | [270,299] | from 1830 | 269 | 68 | 1024321101 |
| 3,3 | [299,351] | from 1830 | 92 | 23 | 1026221028 |
| 3,3 | [351,425] | from 1830 | 34 | 11 | 1026959319 |
| 3,3 | [425,500] | from 1830 | 17 | 7 | 1026689770 |
| 3,3 | [240,246] | from 2070 | 36 | 66 | 1052941428 |
| 3,3 | [246,255] | from 2070 | 36 | 66 | 1077238933 |
| 3,3 | [255,270] | from 2070 | 36 | 60 | 1037722553 |
| 3,3 | [270,299] | from 2070 | 24 | 54 | 1026138360 |
| 3,3 | [299,351] | from 2070 | 12 | 24 | 1109307426 |
| 3,3 | [351,425] | from 2070 | 8 | 11 | 1032264868 |
| 3,3 | [425,500] | from 2070 | 2 | 7 | 1087354394 |


## Citations
tmp/l26pivot.md:3-12 (claim), :14-44 (scale, prefix constraint, guards), :46-83 (moment inequality, supports), :85-108 (computations, counts); tmp/l26pivot.py:13-27 (bounds), :28-131 (band), :134-161 (run); tmp/l26second.py:3-26 (vertex, rangeH), :28-116, :118-150; tmp/a27full.md:52-66; src:article/synarms.tex:105-106.

## Ambiguities
1. s here is recomputed from the chosen pivots (tmp/a27full.md:54-58), so the domain of (B_+,B_−) is the pivot cotangent, not b_2; for type 3 the arm also needs θ_2 ≤ arctan(5/7) and b_3 ∈ [−.02,1.30] (input from c26four/c27four and a26turn; R10 "A").
2. "Ordering the arms by A/r requires both orders 2,3 and 3,2 and a single equal-type test with independently variable cotangents": for (3,3) the + arm is whichever has smaller A/r; the box covers B_+, B_− independently so both assignments are included.
3. The type-3 radius bound k Q ≤ (5/4) H_3 depends on e25third (r_3 > .8 G_3), an A-labelled R10 item; for type 2 on e23bound.
4. L(B) formula "valid when B ≤ .715": the bound is used only on intervals with upper end ≤ .715 (octahedral) or ≤ .70 (cube).
5. The root/first-pole factor 1.115 for type-2 arms is not needed mathematically (diameter ball) but the archive applies 1.115 uniformly in this computation; using 1 on type-2 arms is sound and stronger.
6. The comparison of s-band edge s = .50 with a27angle's [.50, 1] and s = .24 with a24/a26 records: closed on both sides.

## Negative controls
(1) Replace k Q ≤ (5/4)H_i by ≤ 1.6·H_i: expected failure/budget; (2) type 3 with B range [−.2, 1.3]: the claim of the archive does not cover b_3 < −.017 hypothesis (tmp/a27full.md:44-50: b_3 = −.017 is the sharp end) — expected failure not asserted; (3) omit the 1.115 factor on a type-3 arm: unsound (early poles of a type-3 arm are not in the unit diameter ball) — a prover unit test must show N_low computed with factor 1 exceeds the correct N_low on some ray; (4) swap which arm's radius is multiplied by R_lo (see COMMON §4); (5) strictness: acceptance test with equality must reject.
