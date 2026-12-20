# l26region: second cotangents up to 1.40 (square [1.2,1.4]² and both mixed rectangles), s ∈ [.24,.708]

Common machinery: `COMMON_3d_moment.md`. Archive: `tmp/l26region.md` (5c9cf6c7d0f7), `tmp/l24next.md` (c1baf947ccd8, multiplier derivation), drivers `tmp/l26region.py`, `tmp/l26mixed.py` (+ kernel `l26four.c`), independent `tmp/l26review.py` (+ `l26review.c`, `l26audit.py`), logs `tmp/l26region.log` (9319e8870477), `tmp/l26mixed.log` (bf4cd00cf77a), `tmp/l26checked.log` (7610d2c50117), `tmp/l26primary.log`. Companion: `tmp/l26audit.py` checks mirror symmetry and disjoint ray triangles (not in scope).

## Claim (one sentence)
No hypothetical body with both second cotangents B_σ ≤ 1.40 (and ≥ .10 by c22low) has s ≥ .24 (given s ≤ .708 by l22right); the new calculations cover the square [1.2,1.4]² and both orders of the mixed rectangle [.1,1.2]×[1.2,1.4], the remaining cases ([.1,1.2]² ) being l23split + l24broad (tmp/l26region.md:3-5).

## Where it is used
S66u; R10 row "l26region (mixed and square)"; tmp/a27full.md:38 ("其余情形由两个矩形覆盖…两种排列均包含在计算中"). For b_2 ≤ 1.4 the chain then needs only s ≤ .24 records (a24/a26).

## Parameter domain (closed)
| variable | range |
|---|---|
| s | [.24, .708] (s-bands below) |
| square run | B_+, B_− ∈ [1.2, 1.4] |
| mixed run | (B_+,B_−) ∈ [.1,1.2]×[1.2,1.4] AND [1.2,1.4]×[.1,1.2] (both orders, two separate box lists) |
| Q | square [1.5, 2.3]; mixed [1.5, 2.3]; Q-bands [1.5, 1.958], [1.958, 2.3] (review run: 1.5, 1.95, 2.3) |
| R | square 1 ≤ R ≤ 1.40 (independent run may keep 1.55); mixed 1 ≤ R ≤ 1.55 |
| constraints | H(B_σ) ≤ Q k_σ ≤ (5/4)H(B_σ); min_σ Q k_σ/H(B_σ) < 6/5 (tmp/l26region.md:9-13) |
| extra unknowns per arm | fourth-pole slab a ≤ kQ q_4·w ≤ b; fifth-azimuth arc (C,S_5); sixth-displacement slab on h·w; all independent on the two arms |
| ν | .42 on the square, .46 on both mixed rectangles (one ν per run; same ν for M and N) |

Asserted inputs (tmp/l26region.py:107-109, l26mixed.py:3-5): with top = max(H(1.2),H(1.4)), bottom = min H over [1.2,1.4]: bottom > 1.5, (6/5)·top < 2.3 (so Q ≤ 2.3), (5/4)·top < 1.4·bottom (square R ≤ 1.4); mixed: top = max(H(.1),H(1.4)), bottom = min over [.1,1.4], (5/4)·top < 1.55·bottom; 2·708² > 10⁶. A box is infeasible if Q_lo > band top or 4·R_lo·Q_lo > 5·max(up H over the − interval) (py:55).

## Functions (new relative to l23split)
All of COMMON §1-§5, with the fifth/sixth-pole bounds REPLACED by the following (tmp/l26region.md:22-70, l24next.md). Notation: P = x e + y d + z w, Z = |P|, V = v·P, W = w′·P, w′ = −σ s d + c w, u_5 = cosψ e + sinψ(C v + S_5 w′), A = √(1+B²), t ∈ (1/2,1], D = 4 − 1/t², p > 0, λ ∈ ℝ.
* S(Y) = A|Y| F_3((Be+v)·Y/(A|Y|)), S(0)=0 (convex in Y and in B). χ(λ) = max(λa, λb).
* Pole 4: kQ q_4·Y ≤ S(Y − λw) + χ(λ) for every real λ (the slab [a,b] for kQ q_4·w; [−2,2] covers all cases since |q_4| ≤ |q_2| and A < 1.8). Use Y = P. Poles 2, 3: (AZ + Bx + V)/2 (or exact for 2). Intersect (take min of) the bounds with different λ, including λ = 0 (the old bound S(P)).
* Fifth radius: kQ|q_5| ≤ kQ q_4·u_5, hence with r_0 = 2tAλ, G = tA(2+λ²) − λ s + Dχ(λ):
  kQ|q_5| ≤ [ G + B cosψ + (C − r_0 (sC + c S_5)) sinψ ] / D   (tmp/l26region.md:46-58; rounding A upward is sound because 2 + λ² − 2λ sinψ(sC+cS_5) > 0).
* Poles 5, 6 along P: with Y_0 = C[V + p(1 − r_0 s)] + S_5[W − p r_0 c],
  L(J) = [J + pG + √((x+pB)² + [Y_0]_+²)]_+² / (8 p D),  kQ q_6·P ≤ L(J(P)),  kQ q_5·P ≤ 2L(0),  and both ≤ L(Z) (tmp/l26region.md:60-68). J(P) = slab bound for h·P as in COMMON §5.
  λ = 0, d = 1 recovers l23split.
* Endpoint rule in B: S(Y − λw) + χ(λ) is convex in B for fixed λ, so evaluate both endpoints with the SAME λ (multipliers must NOT differ between the two endpoints inside one min — tmp/l26region.md:70, l24next.md:43); t and p may differ. Combine different-λ bounds only after the endpoint maximum has been taken.
* Multiplier proposals (heuristic only): for normalised Y, Z′ = |Y−λw|, l = (Be+v)·(Y−λw)/(AZ′), t = cos(arccos(l)/3); derivative of S(Y−λw)+χ(λ) = [2tA(λ − Y·w)/Z′ − s]/(4 − 1/t²) + (b if λ > 0, a if λ < 0) (tmp/l24next.md:45-50). Validity never depends on the proposal.

## Inequality, strictness
N_low > M_up strictly per (box × (proj-cell,arc,sixth-slab)^+ × (proj-cell,arc,sixth-slab)^−); all pairs; M_up as COMMON §2 with ν as above.

## Subdivision / covering (archive)
B boxes are a FIXED grid (no bisection of B): square: cells [1200+jd, 1200+(j+1)d]² for d from the s-band row (50 or 100 or 200 in thousandths); mixed: product(A,B) ∪ product(B,A) with A = cells of width 100 on [100,1200], B = cells of width d on [1200,1400] (tmp/l26region.py:112-114, l26mixed.py:10-13). For each Q-band and R-interval (R knots: square 1000,1009,1020,1032,1048,1066,1088,1114,1144,1180,1220,1270,1330,1400; mixed 1000…1114 (first 8 of these) then 1140,1165,1190,1215,1240,1270,1300,1335,1370,1410,1450,1500,1550) a stack over the lists (proj-cell × arc × sixth-slab) of each arm descends (halving the arm list with the larger remaining index range) until N_low > M_up; failure at singleton pair raises. s-bands (thousandths) with (n = octahedron radius, azimuth width, fourth-component cell list `proj`, sixth slabs, d):
(240,249,11,34,q5,slab6,50), (249,262,11,36,q5,slab6,50), (262,285,11,36,q3,slab6,50), (285,340,10,40,q3,slab4,50), (340,420,9,45,{−2,2},slab4,100), (420,580,8,55,{−2,2},{−1,0,1},100), (580,708,8,75,{−2,2},{−1,1},200),
with q5 = −2000,−350,−50,150,380,2000; q3 = −2000,−180,220,2000; slab6 = −1000,−650,−400,−130,120,430,1000; slab4 = −1000,−500,−200,100,1000 (units 10⁻³).
Review run (different ray grid, rational arc charts, split points 1000Q = 1500,1950,2300; 1000s = 240,248,261,285,335,420,565,708; scale 1,024,000,000) uses the same mathematics; its categories are `0` = square, `1` = both mixed orders (tmp/l26region.md:85-92).

## Expected outcome (check values)
Archive table (tmp/l26region.md:87-92):

| run | accepted moment nodes | scale | least floor |
|---|---:|---:|---:|
| square (l26region.log) | 2,130,066 | 10⁹ | 1,000,000,016 |
| both mixed orders (l26mixed.log) | 4,569,341 | 10⁹ | 1,000,000,011 |
| review square (l26checked.log, category 0) | 3,000,861 | 1.024·10⁹ | 1,024,000,044 |
| review mixed (l26checked.log, category 1) | 5,920,550 | 1.024·10⁹ | 1,024,000,003 |

Per s-band, square (l26region.log):

| s-band (x1000) | least floor(1e9 N/M) | terminal moment nodes |
|---|---:|---:|
| [240,249] | 1000000016 | 1081235 |
| [249,262] | 1000000051 | 690823 |
| [262,285] | 1000000104 | 233150 |
| [285,340] | 1000000127 | 119900 |
| [340,420] | 1000002179 | 4041 |
| [420,580] | 1000009380 | 894 |
| [580,708] | 1030394639 | 23 |
| total | | 2130066 |


Per s-band, mixed (l26mixed.log):

| s-band (x1000) | least floor(1e9 N/M) | terminal moment nodes |
|---|---:|---:|
| [240,249] | 1000000039 | 2346363 |
| [249,262] | 1000000011 | 1477364 |
| [262,285] | 1000000019 | 483419 |
| [285,340] | 1000000068 | 245828 |
| [340,420] | 1000003621 | 13253 |
| [420,580] | 1000097958 | 2631 |
| [580,708] | 1077421644 | 483 |
| total | | 4569341 |


Review run (l26checked.log):

| category | s-band (x1000) | least floor(1.024e9 N/M) | leaves |
|---|---|---:|---:|
| square | [240,248] | 1024000044 | 1609997 |
| square | [248,261] | 1024000069 | 966562 |
| square | [261,285] | 1024000628 | 308379 |
| square | [285,335] | 1024000048 | 112414 |
| square | [335,420] | 1024007592 | 2934 |
| square | [420,565] | 1024065629 | 547 |
| square | [565,708] | 1052584777 | 28 |
| mixed | [240,248] | 1024000005 | 3202587 |
| mixed | [248,261] | 1024000043 | 1889020 |
| mixed | [261,285] | 1024000003 | 593142 |
| mixed | [285,335] | 1024000096 | 225621 |
| mixed | [335,420] | 1024024280 | 8171 |
| mixed | [420,565] | 1024029085 | 1507 |
| mixed | [565,708] | 1085697343 | 502 |


The first, superseded `l26review.log` is NOT to be used (tmp/l26region.md:85: order of operations corrected; "Use only l26checked.log").

## Citations
tmp/l26region.md:3-5, 9-13, 15-20, 22-70, 72-94; tmp/l24next.md:5-56; tmp/l26region.py:4-98 (region), 100-118 (run), tmp/l26mixed.py; l26audit.py (symmetry, ray-triangle disjointness, both orders occur, repeats 24 numerical groups, compares with l24broad.txt).

## Ambiguities
1. Is the square's R ≤ 1.40 derived or just asserted? Text: "On the square H ≥ H(1.2) gives the sharper R ≤ 1.40, although the independent calculation may retain 1.55" — the derivation is (5/4)·max H(1.2..1.4)/min H.
2. "Multiply subsequent supports by k within each arm" (l26region.md:30) — see COMMON §9 item 1.
3. The slab for q_4 uses the interval [−2,2] split into cells; the text allows any partition; within a cell the multiplier λ is chosen per use.
4. The mixed run's other-arm cotangent [.1,1.2] is subdivided into 100-wide cells only; the R10 inputs (e23bound mode 2 for B ≤ 1.2 and the 5/4 bound for B up to 1.4) are A-labelled.
5. Whether R knots beyond 1.40 are needed in the square run (text: independent calc may retain 1.55) — sound either way.
6. The "pole 6 / sixth displacement slab" and "fifth azimuth arc" lists are per arm; the fourth-component slab cell and arc and sixth slab are three independent coordinates of the arm list (full product, tmp/l26region.md:83).

## Negative controls
(1) Use different λ at the two B-endpoints inside one min (the forbidden combination): the prover must reject by construction (type-level), or an explicit test where a deliberately inconsistent λ makes the endpoint-bound non-convex; (2) drop the fourth-component slab (λ = 0 always) on the square: expected to FAIL (this is the reason the slab was introduced; not verified); (3) ν = 0.75 with B_+ = B_− = 1.4 gives u = −.05 < 0: must be rejected; (4) enlarge B to 1.6 (not asserted by the archive); (5) strictness as in l23split.
