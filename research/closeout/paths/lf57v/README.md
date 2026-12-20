# lf57v: the five row-validity certificates of lf57 that were still on trust (V7–V11)

This folder checks the five certificates V7–V11 that `../lf57/README.md` §4 still lists as **A** (assumed). Each
claim is re-derived on paper and every stored entry is re-checked exactly, using our own code (`Fraction`s, integer
square roots and bisections). The archive was read only as data:
- members are read straight from the zips with `zipfile`;
- JSON is parsed as data;
- the archive's programs were read as text, as a specification. None of them was imported, compiled or run.

Citations take the form `member:line [first 16 hex digits of SHA-256]`. The members are in
`proof-data.zip` under `tmp/`, or in `Lone_Facet_sources.zip`.

## Verdicts

| Item | Certificate | Verdict | Evidence (logs in `logs/`) |
|---|---|---|---|
| V7 | Angular row tables. L2: `a39d` (58 tables, direct) and `a40t` (58, conditional). L3: `h40m` (46) and `h40high` (20). | **P+E** | 2,325,296 stored entries all ≤ our exact bound (a39d 44,064; a40t 1,139,840; h40m 1,124,296; h40high 17,096). The pivot rows (I, x, R), tails, top planes and flags were checked too. The archive totals are reproduced (below). Negative controls: 11/11 rejected. Float soundness sampling passes, and its control is rejected. |
| V8 | L3 positive budgets: `a41q` (46), `a41r` (26), and the `h40high` `bud` rows (20). | **P+E** | All 4,608 boxes of a41q/a41r and all 1,360 h40high entries hold (gap ≥ 0). Box counts, mode counts and the count of δ > 0 equal `h41control.md:47-48`. Negative control (budgets −0.1 %): 72/72 and 20/20 tables rejected. |
| V9 | Fixed opposite-arm (guard) rows. L2: P = 1.99+.28t, Q = 1.85+.50t, W = 2.16+.10t, the S7 polyline. L3: L = 1.65+.42t, S = 1.45+.55t, S6 = 1.73+.21t, the REVERSE polyline (7 lines). Short S3: the (1.65, 0) row and its reverse 1.99+.28t. | **P+E** | 26 guard nodes, 12,605 exact boxes, every right side < 1 (strict). The prefix (root, first poles, long second pole) and the S2 checks are strict. Polyline chords equal the stored lines. Negative control (Y scaled so the float maximum is 1.02): 26/26 rejected. |
| V10 | Relief rules. Flag/switch margin h > H+3 with length rounding; cap 3.8e7 at i = 14 (L2 and L3); head rows .7/.8/.9 and the top row (L3); h40high L7 rows. | **P+E** | 1,147,400 margin tests plus 20,160 capped tests, all strict. Least margins: 13 (L2), 214 (h40m), 3,925 (h40high). The L2 count of 492,336 equals `z40angle.md:42`. Negative controls (ties at the least margin, cap too low): 7/7 rejected. |
| V11 | L3 low-length floor (`h41mdomain.md:20-28`), with indices 9, 8, 6, 4, 3, 1. | **P+E** | The floor is re-derived. cot(3α/2) ≥ .230679 > .215 exactly. For every one of the six intervals, K[idx] ≤ f(b₁), and idx is the last such index (equal to the archive's). Negative control (idx+1): 6/6 fail. |

No entry failed, so no lf57 family needed a rerun (no P-WITH-FIX) and there is no GAP.

**What these verdicts rest on (inputs outside V7–V11, unchanged):**
- the comparison-chain lemma (principles.tex Lemma 4.6, eqs. (4.19)–(4.20));
- the angular envelope / diameter-ball step bound (`article/setup.tex:99`);
- the 5+7 domain reductions that fix the hypothesis B₂ ≥ .8, the b-ranges and the turn counts j of each arm (`l26cover.md`, `h39domain.md`, `h40lower.md`).

The step from these row tables to box-level scores is the record-level step (lf57 V5/V6), outside this item.

## Replay

Run everything from `/tmp` with threads = 1, one heavy job at a time. Set `ZIP=…/proof-data.zip`, and
`P=research/closeout/paths/lf57v` given as an absolute path. Each log ends in `rc=`.

```
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; cd /tmp
python3 -IB $P/v7.py $ZIP a39d    > $P/logs/v7_a39d.log    2>&1; echo rc=$? >> $P/logs/v7_a39d.log      #  ~90 s
python3 -IB $P/v7.py $ZIP a40t    > $P/logs/v7_a40t.log    2>&1; echo rc=$? >> $P/logs/v7_a40t.log      # ~420 s
python3 -IB $P/v7.py $ZIP h40m    > $P/logs/v7_h40m.log    2>&1; echo rc=$? >> $P/logs/v7_h40m.log      # ~340 s
python3 -IB $P/v7.py $ZIP h40high > $P/logs/v7_h40high.log 2>&1; echo rc=$? >> $P/logs/v7_h40high.log   #  ~40 s
L=$P/logs/v7_neg.log; : > $L; for s in "a39d 0 1" "a39d 0 300" "a39d 30 700" "a40t 0 1" "a40t 0 5000" "a40t 57 11000" \
  "h40m 0 1" "h40m 0 9000" "h40m 45 20000" "h40high 0 1" "h40high 19 800"; do set -- $s; \
  echo "== v7.py ZIP $1 --only $2 --neg $3" >> $L; python3 -IB $P/v7.py $ZIP $1 --only $2 --neg $3 >> $L 2>&1; echo rc=$? >> $L; done
python3 -IB $P/deriv7.py 3000 7       > $P/logs/deriv7.log     2>&1; echo rc=$? >> $P/logs/deriv7.log
python3 -IB $P/deriv7.py 3000 7 --neg > $P/logs/deriv7_neg.log 2>&1; echo rc=$? >> $P/logs/deriv7_neg.log
python3 -IB $P/v8.py $ZIP a41        > $P/logs/v8_a41.log      2>&1; echo rc=$? >> $P/logs/v8_a41.log      # ~55 s
python3 -IB $P/v8.py $ZIP high       > $P/logs/v8_high.log     2>&1; echo rc=$? >> $P/logs/v8_high.log
python3 -IB $P/v8.py $ZIP a41 --neg  > $P/logs/v8_a41_neg.log  2>&1; echo rc=$? >> $P/logs/v8_a41_neg.log
python3 -IB $P/v8.py $ZIP high --neg > $P/logs/v8_high_neg.log 2>&1; echo rc=$? >> $P/logs/v8_high_neg.log
python3 -IB $P/v9.py       > $P/logs/v9.log     2>&1; echo rc=$? >> $P/logs/v9.log                         # ~3 min
python3 -IB $P/v9.py --neg > $P/logs/v9_neg.log 2>&1; echo rc=$? >> $P/logs/v9_neg.log
(time python3 -IB $P/v10.py $ZIP; echo rc=$?) > $P/logs/v10.log 2>&1
(python3 -IB $P/v10.py $ZIP --neg; echo rc=$?) > $P/logs/v10_neg.log 2>&1
(python3 -IB $P/v11.py $ZIP; echo rc=$?) > $P/logs/v11.log 2>&1
(python3 -IB $P/v11.py $ZIP --neg; echo rc=$?) > $P/logs/v11_neg.log 2>&1
cd $P && sha256sum -c SHA256SUMS
```

## Files

- `ang.py`: the exact library.
  - Enclosures: `sqrt_iv`, and `u3_iv`, an integer bisection of 4u³ − 3u = b/g with an exact sign test.
  - A third-order Taylor `Jet` and `centred` forms, with the monotone endpoint hull wherever the derivative enclosure excludes 0.
  - `Box`: the 21 products (radial × tilt), corner values, and the b/z interpolation penalties.
  - `Plane`: the coefficient form of the slope inequality.
  - The parameter-choice rules (axis, turn, multiplier) as given in the specifications. These are choices only; validity never depends on them.
- `v7.py`: the V7 driver, for the families a39d, a40t, h40m and h40high. `--only i,j` selects tables. `--neg K` raises the K-th checked entry to floor(N·bound)+1.
- `deriv7.py`: float evidence for V7.
  - (1) The coefficient encoding against the vector formula.
  - (2) Soundness of the bound on random and near-extremal comparison chains.
  - `--neg` raises the bounds by 0.2 %, and the tight classes must then be violated.
- `v8.py`: the V8 driver for a41q/a41r (box plans, modes 1–4) and the h40high budgets.
- `v9.py`: the V9 guard rows (own inverse-Chebyshev cover), prefix checks and polyline checks.
- `v10.py`: the V10 relief rules.
- `v11.py`: the V11 length floor.
- `logs/`: one log per command above.
- `SHA256SUMS`: hashes of every file in this folder.

## V7: angular row tables

**Claim.** Each stored row entry is in millionths, per angular corner c of the (b, z) box. It is a valid lower bound,
over the whole box, for the length-normalised intercept I/k of the target pole on its slope interval. This holds for
the four families:
- L2 second pivot: a39d (direct), a40t (conditional, with predecessor rectangles);
- L3 third pivot: h40m (b ∈ [−.14, .8]) and h40high (b ∈ [.8, 1.7]).

**Inequality.** This is principles.tex Lemma 4.6 (`reproduction/arguments/principles.tex:1609-1686` [d755717067d706e5],
eqs. (4.19)/(4.20)), specialised in `reproduction/arguments/arms.tex:1211-1217` [4ad5da2d023ddf38] (a:slopeformula):

  I/k ≥ B(v)/(g_X r) · [1 + hA_j/B_j − (hQ^{j/2}/B_j) n·M₀ + P₀(λ₀ R₀·V − λ₀²|V|²/2)]

with:
- B(v) = Y(1 − εv) − Zv/a;
- Y = A_j + X B_j and Z = X A_j − B_j, where A_j + iB_j = (1+ih)^j and g_X² = 1 + X²;
- M₀ = (Y D + Z J/a)/(g_X Q^{j/2});
- P₀ = hB_j/(B_m B₂), with m = j − 2;
- λ₀ = λ/Q^{m/2};
- V = J + uK, with K = D − εJ.

We re-derived it, including P₀ = H and the three multiplier coefficients λh/B_m, λ/(2g_X Q^m) and L = B_jλ²/(4B_mQ^m).
- The radius factor is r = (1 + b/g)/2 for the L2 pivot (C₂) and r = u³ = C₃(b/g) for the L3 pivot (h41mdomain.md:5-12 [73b82339b7e494cd]).
- The inequality is affine in v and concave in the predecessor slope u. So a rectangle of (source, target) nodes is covered by its four corners with one multiplier λ, and a direct interval by its two ends.
- In (b, z) each coefficient is a combination of the 21 products of (1, U, U²) or (1/u³, 1/(gu³), b/(gu³)) with (1, z, a, 1/a, 1/a², c, c/a).
- Interpolation between the box corners costs at most (sup f_bb⁺ Δb² + sup f_zz⁺ Δz²)/8, because f'' ≤ C gives f ≥ chord − C d²/8.
- We enclose f_bb and f_zz with third-order jets over 16 pieces, together with the endpoint hull where f''' has a fixed sign.

**Other row parts checked.**
- The pivot rows: intercept I ≤ the lower bound, reference R ≥ the upper bound, and slope x ≤ the lower bound, each over the box, of (kH + (b+βz)t)/(c − ε(b+βz)).
  - H = 2(1+b²)(g−b) for L2 and g/u³ for L3.
  - The slope x may be negative when b < 0 (seen in h40m_−140_−80).
- The low tails, lo = 1/(r|K|).
- The high tails: the derivative exceeds 2.32 and the last node is ≤ the direct bound.
- The top plane [12, 18] at v = 14.286, with slope > 2.14.
- The flags: every flagged node and both its neighbours exceed the reference by more than 3, strictly (see V10).

**Results (exact).**
- a39d: 58 tables, 44,064 entries. Least slack 5.1e-6 millionths, at a39d_180_280_40_80_0 base 2. Least flag 13, which equals z40angle.md:42 [2db35e25099a4251]. Least top slope 2,144,185, which equals a40domain.md:47 [c4dd98b2d0f80b49].
- a40t: 58 tables, 1,139,840 entries, 5,370 intervals. 66,528 rectangles, of which 774 pass direct and 65,754 conditional; this equals z40angle.md:50.
- h40m: 46 tables, 1,124,296 entries, 4,814 intervals, 66,010 rectangles. Least flag 214 and least slope 2,144,399; these equal h41mdomain.md:83.
  - Our direct/conditional split, 1,380 / 64,630, differs from the archive's 1,235 / 64,775. We try the direct bound first on every rectangle, and any valid bound suffices, so this is not a soundness issue.
- h40high: 20 tables, 17,096 entries. Least top slope 2,327,268, which equals h40domain.md:95 [c44982b3260ba690].
- Smallest margins against the bound: 5.1e-6 (a39d), 3.5e-6 (a40t), 0.27 (h40m) and 5.0 (h40high), in millionths. The stored tables sit this close to the bound. Our first, naive interval jets were too loose by up to 3 millionths, which is why `ang.centred` with the monotone endpoint rule exists.
- `deriv7` (3,000 samples, seed 7):
  - encoding difference 3.3e-14;
  - least relative gaps on near-extremal chains: 1.1e-4 / 4.8e-5 (direct, L2 / L3) and 1.8e-3 / 7.6e-4 (conditional);
  - the +0.2 % control is violated in all four tight classes.

**Ties.** Entry ≤ bound is weak, which is allowed for a lower bound. Flags (> ref + 3), tail derivatives (> 2.32)
and top slopes (> 2.14) are strict.

## V8: L3 positive budgets

**Claim.** For every b, z, k in a box, with Y = xJ + hD on the long side and X = x + εh:

  12 ∫_S X₊² ≤ M(b, z, k)/10⁷

where M is the bilinear (b, k) interpolation of the stored table at a z-end (`arms.tex:1368-1637`).

**Derivation (re-derived).**
- The section is cut into x-segments, each with a height bound h₊(x). The moment of a segment is ∫(4/ε)((x+εh₊)³ − x³) dx. This is convex and increasing in h, so the product law and Jensen over the corners of the box apply. We integrate it exactly with Simpson's rule, which is exact for cubics.
- The tail x < 0 contributes ε³A⁴/(1−εd), with A = kH/c and d = (b+βz)/c.
- Modes:
  - mode 3: the pivot alone, h ≤ (kH − x(b+βz))/c;
  - mode 1: test (i) through L1, with U = p(b+vg₊) − x and R = 4λV₋ − pg₊/(2v) − U − 2;
  - mode 2: test (ii) through L2 and the C₃ tangent, with R = ((λV₋−1)(4−v⁻²) − U)/(2v) and v > 1/2;
  - mode 4: the third test (b₂ ≥ .8), with p = k(1+δ)/V₋, U ≤ .3069δ, R = 1.57644δ − .8U and V₋/k > √(b₊²+z), plus the b-correction ((V₁−V₀)(h₁−h₀))₊/(4 min V).
  - In all modes h₊ = pc − √(R² − U² − z(p−βx)²), and R and the radicand must be positive (asserted).
  - The tangent P(t) ≥ 1.57644 + .3069(t − .8) is checked exactly at .8, using convexity of P.
- Further terms:
  - the z allowance βx(Δz)²/(8c_min³);
  - V₋ = V − Δb²/12, because V'' ≤ 2/3;
  - the pole test pc > H_p.
- h40high: with E = max(0, β(4−z₀) − 3(kH_lo − b)) Δz²/(32 c_min⁵) (arms.tex (a:curv)), U = εA and V = 1 + ε(A − d + E), the bound is ((U+V)(U²+V²) − 1)/ε + U³A/(1−εd).

**Results.**
- a41q: 46 tables, 2,944 boxes. Segments by mode: 1,880 / 3,797 / 3,405 / 2,092. Least gap 3,342,104e-15 (archive 3,341,719e-15).
- a41r: 26 tables, 1,664 boxes. Segments by mode: 1,157 / 565 / 1,653 / 3,226, with 2,755 cases δ > 0. Least gap 14,257,109e-15 (archive 14,256,834e-15).
- These counts equal `h41control.md:47-48` [a75df7ebb339d70e]. The least gaps agree to within 4e-13; the difference comes from the precision of the square roots.
- h40high: 1,360 entries, least gap 3.0e-7. The budgets are the bound rounded up by about 3 units of 10⁻⁷.

**Ties.** Budgets are weak (gap ≥ 0). Every positivity condition is strict.

## V9: guard rows

**Claim and derivation.**
- Steps of the pivot chain shrink radii by the cosine of the step angle.
- Let k = G_n(b/g)/|q_n| ≥ 1 at the source pivot, and let the target q be at most j−1 steps away. By the spherical triangle inequality and the log-concavity of cos:

  k q·Y ≤ G_n(b/g) m G_j(−q₀/(g m)),  q₀ = hc + p(b+βz),  m² = h² + (1+β²z)p²

  (`s40cross.md:54-63` [5cb992d59447b737], `s40domain.md:67-71` [07cf63cfd4c05a8d]; re-derived in the header of `v9.py`).
- It is enough that the right side is < 1.
- Each q·Y is affine along a row, so checking the nodes covers the row.
- The L3 extra lines are used scaled by λ ≤ k_L, and mixed integrals by (1−ℓ) ≤ 1. Neither scaling can raise q·Y to 1.

**Our exact cover.**
- ρ = G_n at b_hi; G₃ is computed by exact bisection.
- v is the least 2⁻⁴⁰-grid point above a rational v₀ > cos(π/j) with T_j(v) ≥ x_hi. Then G_j ≤ v^j, because T_j is increasing on [cos(π/j), 1].
- A box passes if ρ m₁ v^j < 1 (strict); otherwise it is bisected.

**Rows covered** (parameters in z39angle.py:49-66 [53dcbb52919958f1], a39inverse.py:45-62 [2fb68d2b7aad6b46],
s40cross.py:15-62 [afbedc0278b49972], s40inverse.py:9-12 [438a238d9d0f7444]):

| Row | n | j | b range |
|---|---|---|---|
| L2 P (long) | 2 | 4 | [.08, 1.334] |
| L2 Q, W (short) | 2 | 4, 5 | [.1, .8] |
| L2 S7 nodes | 2 | 6 | [.1, .8] |
| L3 L | 2 | 4 | [.08, 1.334] |
| L3 S6 | 3 | 4 | [−.14, 1.70] |
| L3 REVERSE (8 nodes) | 3 | 5 | [−.14, 1.70] |
| S3 reverse 1.99+.28t (s40domain.md:71) | 3 | 3 | [−.09, 1.62] |

For the S3 reverse row we use G₃ in place of the restricted W ≤ gG₃, which is conservative.

**Prefix checks (re-derived, exact).**
- Root: p > −1.
- First poles: h² + β²zp² < 4(1+p), from the diameter ball.
- Long second pole: radius ≤ (1+d)/2, and support ≤ (1+d)/2·(√(1−d²) m − dp). This is decreasing for d ≥ .62469 < 4/√41, because p ≥ −εm and 1 − d − 2d² + 3ε < 0. The values at d = .62469 are .988, .971, .416 and .664.
- The L3 L row lies below the L2 P guard.
- The short (1.65, 0) row (s40domain.md:94-98):
  - root and S1 on both lines;
  - S2 at t = 0: (1+d)/2 · h(n√(1−d²) ± εd) at d = .8 gives .9742 (same side) and .9744 (reverse);
  - this expression decreases in d, because its doubled derivative is at most −1.8n + 3ε < 0;
  - it decreases in t, because .8 − β√.08 > 0 and (1 + .28ε)(.8 − β√.08) > .28.
- The polylines: the chords of S7 are the 5 lines of a39inverse, and the chords of REVERSE are the 7 lines of s40inverse (`LAST`). Slopes are strictly decreasing, so the lower envelope is the polyline.
- The lf57 constants are the same rows:
  - `rec3.LROW`, `SROW`, `S6ROW` and `REVERSE`;
  - `lib57.REV` and the fixed rows (1650000, 0), (1850000, 500000) and (2160000, 100000);
  - the stored `fixed` fields: a40t long [P], a40t short [Q, W], h40m and h40high [L].

**Results.**
- All 26 nodes pass, using 12,605 boxes.
- The largest float right side is .99910, at the REVERSE node t = 2.14. The archive's own inverse used 6,658 boxes.

**Ties.** Every comparison is strict.

## V10: relief rules

**Rule.** An entry h may receive the unassigned deduction only if it cannot be the reference row, i.e. h > H + 3
(s40domain.md:106, h41mdomain.md:68-74).
- A flag opens the rule on both adjacent slope segments. So both ends of every segment with an enabled end must clear the margin, for every predecessor row and every corner. Bilinear interpolation keeps the strict inequality across the box, since entries are lower bounds and H is an upper bound.
- The margin covers multiplying back by k ∈ K: floor(hk/1000) − ceil(Hk/1000) > 0 is checked for every k.
- Capping an entry (min(h, 3.8e7)) only lowers a lower bound, so it stays valid. It needs only that the capped value still exceeds H + 3.
- In L3, the head rows with slope ≤ −.7 (exactly −.7, −.8 and −.9) and the top row are assigned end rows, and get the same margin (h41control.py:138-167 [b38fb8602617c7bc]).
- In L2, the head rows at i = −1 are forced (always-kept) rows, so they need no margin (`lib57.rows`).

**Results.**
- L2 a40t: 492,336 tests (this equals z40angle.md:42), least margin 13, at a40t_980_1080_0_40_0 X node 7. Shared fields a39d = a40t hold. Capped i = 14 entries: 6,912, all strict.
- L3 h40m: 646,644 tests, least 214. Capped entries: 13,248. k · least ≥ 4000 for every k.
- h40high: 8,420 tests, least 3,925.
- h40domain.md:95 records that the archive's C kernel used a guard of 3.4; our least margin, 13, exceeds it too.

## V11: L3 length floor

**Derivation** (h40lower.md:9-20 [37655920d8e97999], h41mdomain.md:20-28).
- Let θ = arccot b and α = arctan(5/4). B₂ ≥ .8 means the second pivot's polar angle t is in [0, α].
- Then |L₃| ≤ cos²(t/2) cos(θ−t). This is increasing in t while t < 2θ/3, so it is ≤ cos²(α/2) cos(θ−α) once θ > 3α/2.
- Hence k = u³/|L₃| ≥ 82 V(b)/((√41 + 4)(5 + 4b)) =: f(b). This uses cos θ = b/g, sin θ = 1/g, cos α = 4/√41 and sin α = 5/√41.
- f increases in θ when θ > 3α/2, so it decreases in b, and the floor on an interval is f(b₁).
- θ > 3α/2 holds because b₁ ≤ .215 < cot(3α/2), and cot(3α/2) ≥ .2306790759 exactly (via tan(α/2) = (√41 − 4)/5).

**Results.** The archive's indices are exactly the last admissible ones:

| Interval | f(b₁) ≥ | Index | K |
|---|---|---|---|
| 0 | 1.046510 | 9 | 1035 |
| 1 | 1.028752 | 8 | 1025 |
| 2 | 1.015805 | 6 | 1013 |
| 3 | 1.008245 | 4 | 1006 |
| 4 | 1.004082 | 3 | 1004 |
| 5 | 1.001434 | 1 | 1001 |

The weak K[idx] ≤ f is enough, since k ≥ f.

## Not covered here

- The upstream lemmas and domain reductions listed under the verdict table. They are paper-level inputs shared with all of lf57.
- The record-level use of these rows (lf57 V5/V6).
