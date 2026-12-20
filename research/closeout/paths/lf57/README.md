# lf57: clean-room regeneration of the 5+7 (T7509) terminal records

Scope: every terminal score record of the Lone Facet archive for the 5+7 tree T7509 that
`a40close.py` and `a41close.py` join. These are the L2 pivot (second long pole) families `a39out`, `a40edge` and `a40c`, and the
L3 pivot (third long pole) families `h40out`, `h41out` and `a41core`. In total there are 235,696 records. Boundary contact
counts as unstable (links ≥ 1, ties excluded).

The archive was treated as untrusted data. Members were read straight out of `proof-data.zip`
with `zipfile`, and JSON was parsed as data. Nothing from the archive was executed, imported,
compiled or built. The archive's programs were read as text only, as a specification, and the
algorithms were re-typed by hand. Every script here is ours. Each was run as `python3 -IB SCRIPT ...` from
`/tmp`, one CPU-heavy job at a time, with `OMP/OPENBLAS/MKL_NUM_THREADS=1`. Citations take the
form `member:line [first 16 hex of SHA-256]`, with members under `tmp/` in proof-data.zip.

Labels: **E** = exact computation by our own code (integers, Fractions, or outward-rounded fixed
point); **P** = derived here; **A** = taken from the archive or the paper without re-derivation.

## Verdicts

| # | Item | Verdict | Label |
|---|---|---|---|
| 1 | How the records are generated | **Determined.** Every record is reproducible from stored row tables (`a39d`, `a40t`, `h40m`, `h40high`), stored budgets (`a41q`, `a41r`, inside the tables), constants in the drivers, and trial weights that are *computed*, not stored (`f37weights.pair`; ours: `w57.py`). Kernel: `f37audit.c` `moment` + `bound`. See §1. | E (by reproduction) |
| 2a | L2 tail records `a39out` (reverse, head, tail) | **22,848 / 22,848 reproduced bit for bit** (all 9 integers). **All negative** with our exact bound. Largest: −5.5236e-2. | E |
| 2b | L2 edge records `a40edge` (long second pivot × short third pivot) | **1,344 / 1,344** bit for bit. **All negative**. Largest: −1.1812e-1. | E |
| 2c | L2 body records `a40c` | **55,296 / 55,296** bit for bit (including the refinement level). **All negative**. Largest: −3.3604e-5 at `a40c_0_1_11` (L 600, parity 1; S 580, parity 1), where stored s = −331e-7. | E |
| 2d | L3 high records `h40out` (head, body, flip) | **9,120 / 9,120** bit for bit. **All negative**. Largest: −1.2705e-1. | E |
| 2e | L3 outer records `h41out` (low, mid, neg, tail) | **47,728 / 47,728** bit for bit. **All negative**. Largest: −4.8240e-4 at `h41out_40_17_6` (L3 [200, 230], parity 2; short 11, parity 0), where stored s = −4816e-7. | E |
| 2f | L3 body records `a41core` | **99,360 / 99,360** bit for bit (including the mode and level fields). **All negative**. Largest: −3.1327e-6 at `a41core_0_1_6` (L3 [290, 320], parity 3; S 630, parity 3; refined mode, level 0), where stored s = −23e-7. | E |
| 2g | Any record with exact bound ≥ 0 | **none** among the 235,696 records regenerated | E |
| 3a | Inner coverage (inside each record), set level | **Upgraded to set level.** For every record, our regenerated search tree is identical to the archive's (stops g and count c reproduced). Its stops are a partition of the full index product {17 k} × {17 k'} × rows × rows, by the binary split construction, and we assert the count. The rows are exactly the product (column × y node × x node) of the stored table grids; we assert this per table and integration. | E (cell meaning of a table row: A) |
| 3b | Record key sets | For every family, the regenerated key set equals the stored key set. Together with lfread2's set-level outer cover, the outer and inner levels are now set level. | E |
| 3c | Second-pass ledgers (`i39outer`, `i40edge`, `i40_*`, `i41_*`, `h41inverse`) | **Not upgraded, and no longer needed.** They come from an independent second kernel (`i40fast.c`) and store only counts and peaks. Our regeneration of the first pass covers the same cells at set level with our own code, so the verdict does not rest on them. | — |
| 4 | Row-validity certificates the records use (analogues of lf66 R1–R9) | Budgets of the 58 L2 second-pivot tables: **pass** (exact replay). Short third-pivot rows and their budget: **pass** (exact replay). Trial quadrature: lower bound P, construction E. Angular row tables, L3 budgets, high budgets, opposite-arm rows and the length floor: **A**. Table in §4. | mixed |
| 5 | Ties | Every deciding comparison is strict: each record needs exact Φ_hi < 0. Assignment of a row needs intercept > reference (strict, asserted). Table flags need height > pole + 3. Certificate gaps are > 0. Budget inequalities are weak (≤), which is allowed for a bound. | P |
| 6 | 4+8 (T7077) feasibility | Feasible with the same method. Tables and budgets are stored; the weights (`a44weights`) and two kernels (`a44group.c`, `z43core.c`) must be re-typed. The first calculation can be checked only at batch level (count, peak and total per step), because no per-record data are stored. Estimate: 3–5 working days and 10–30 CPU hours. §6. | — |

**Bottom line.** All 235,696 5+7 terminal records were regenerated from the archive's stored inputs by our own code
(weights, row assembly, integer quadrature, grouped search). All were reproduced bit for bit, and every
one has an exact upper bound Φ_hi < 0. Among the L2 records the closest is a40c (L2 body) at −3.36e-5, and
the closest record overall is a41core (L3 body) at −3.13e-6 (stored −23e-7). The validity of the inputs the records consume is partly checked (the L2 budgets and the short third-pivot rows, E). The rest
(angular row tables, L3 budgets, opposite rows, length floor) remains A.

## 1. How the 5+7 records are generated

| Family | Records (files) | Driver (spec) | Long arm input | Short arm input | Weights |
|---|---|---|---|---|---|
| L2 tail `a39out_{z}_{i+2}_{j}` | 22,848 (14) | a39outer.py [e4cb0db8] | `a39d` tables, one x node (`small`) | `a39d` tables; i = −2 adds the reverse lines `rev`·K[j] | `scheme(i,j,n)`: mid 2 / .7 / 12, cut min(2.32, 2.14·K[j]) |
| L2 edge `a40edge` | 1,344 (1) | a40edge.py [f5fc993a] | `a39d` (`small`) | reverse pieces `s39bands.pair3` | `scheme(i,j,5)` |
| L2 body `a40c_{z}_{p}_{i+1}` | 55,296 (64) | a40core.py [d80d43c9], a40probe.py [f02cc208] | `a40t` tables (`t_for`: head rows from a39d at i = −1; terminal heights capped at 3.8e7 at i = 14) | `a40t`; reverse pieces `pair3` | `a39scan.weights(i,n)`, mid = (V_i + V_{i+1})/2 |
| L3 high `h40out_{mode}_{z}` | 9,120 (6) | h40outer.py [9857d1b2] | `h40high` tables (budget inside) | `a39d` short (fixed rows S, S6), `pair3` | mode: (2, 2.14), (.8, 2.32), (2.5, 2.32) |
| L3 outer `h41out_{z}_{i+2}_{j}` | 47,728 (14) | h41outer.py [7a490ce8] | `h40m` tables, grouped x; budget `a41q` | as h40out; i = −2 adds s40cross reverse lines·K[j] | `weights(i,j,n,head)` |
| L3 body `a41core_{z}_{p}_{i}` | 99,360 (60) | a41core.py [9c51e6ad] | `h40m` tables; budget `a41r` (40 ≤ l ≤ 440) or `a41q`; k floor for r ≤ .200 | `a40t` (fixed S, S6), `pair3` (fixed S, S6, (1.65, 0)) | `a39scan.weights(i,n)`; coarse pass, then refined for the failures |

Common machinery (all re-implemented in `lib57.py`):

- **Rows** (a39scan.py `rows` [340db89e]). Per table and parity c:
  - fixed rows (opposite-arm rows);
  - forced rows (pole and base rows, scaled by k);
  - one generic row per (column, y node, x node), made of three triples (height, slope, assignable flag): the early pole (x), the late pole (y, x), and on the long arm the terminal row (column, y).
- **Moment** (f37audit.c:26-74 [cc8add25]). For every scale k ∈ K (17 nodes), side s ∈ {0, 1} and mix ∈ {axial, mixed}, sum over the quadrature nodes of the minimum of the valid rows at the node. The four sign maps m say, for the two poles, whether a flagged row is dropped (axial) or replaced by its reference form (mixed). The sum is floored to 10⁻⁷ units, giving 16 columns per row.
- **Search** (f37audit.c:116-178). There is one segment tree over the rows of each arm. A node's columns are the minima of its rows, which are lower bounds of every member. For each of the 17 × 17 pairs (k, k') a node pair is scored by the integer Theorem 6.1 bound G((b/m)^{1/3}) + Σ_σ F(n_σ/m, l_σ/m). Here m = m_L(k) + m_S(k') are the budgets; b = the smallest side-0 axial column; n_σ, l_σ = the side-σ axial and mixed columns of the sign maps; ratios are floored on a 1/32768 grid. The maximum is taken over the 16 sign-map pairs. A pair stops when its score is below `stop` or both nodes are single rows; otherwise the larger node is split.
- **Stored record** `q = (s, a, b, j, k, m, n, g, c)`: s is the maximum over stops; a, b are the start rows of the argmax node pair; j, k the argmax scales; m, n the argmax sign maps; g the number of stops; c = 289·r·s.
- **Levels.** a40core and a41core first try group minima: level 0 is the minimum over all rows, level 1 the minimum over x, level 2 all rows. The record keeps the first level whose maximum is < 0. a41core also starts with a coarse table (x merged into the base rows) and refines only the failing pairs (mode 1).
- **Weights** (f37weights.py [d91519f1]). Floats choose rational trial lines only: 6 long × 4 short single-arm lines plus the cutting row. Then everything is exact:
  - cells, rank orders and cumulative masses;
  - rank weights (s^{3/2} − r^{3/2})/(s − r) and a terminal weight, both enclosed at 10⁻³⁷;
  - (n+2)-lattice fans with the vertex rule, 29-piece jump-edge rules and a 104-piece axial rule;
  - packing (⌊lo·B⌋, ⌊t·lo·B⌋, ⌈t·hi·B⌉, ⌈ℓ·hi·B⌉), B = 10¹⁰.

  These are not stored. Ours (`w57.py`) reproduce them, which the bit-for-bit match of all 9 integers of every record checks.

What is stored, and so what we could take as input:
- the row tables `a39d_*` (58), `a40t_*` (58), `h40m_*` (46) and `h40high_*` (20);
- the budgets in those tables, and `a41q_*` (46) and `a41r_*` (26);
- the archive's own budget certificates: the a39d logs, `s39budget.json`, and the spans in a41q/a41r;
- the short third-pivot tangent certificates `s39negative.json`, `s39univ.json` and `s39bands.json`.

The reverse pieces `pair3` are built from constants in s39bands.py, s39univ.py and s39budget.py.

## 2. Regeneration and exact scores

`rec57.py` (L2) and `rec3.py` (L3) rebuild every record and compare all 9 integers, plus the level and mode fields, with the stored record.
`summ57.py` collects the results. The per-record outputs are in `logs/rec_*.jsonl.gz` and `logs/records57.tsv.gz` (gzip; `zcat` to read), and the summaries in
`logs/summ57.log`.

**Our exact bound (E).** At every stop node of the regenerated search we evaluate the lflib pieces
(`../lonefacet_reproof/lflib.py`: F_hi, G_hi with the square, root_lo) at *lower* bounds of the
ratios: the node's column minima, divided by the budget sum, floored to the 1/32768 grid and capped at 16. We sum
them in fixed point 2⁻⁴⁰, rounded up, and take the maximum over the 16 sign-map pairs. F and G are
nonincreasing in every argument, so this bounds the Theorem 6.1 score of every member of the node
pair. The record's exact bound is the maximum over its stops, and we require it to be < 0. The
archive's own integer bound (fx, fy, fee) is reproduced separately, only for the fidelity check.

| Family | Records | Bit for bit | Exact Φ_hi < 0 | Largest exact Φ_hi | Stored s there | exact − s/10⁷ |
|---|---:|---:|---:|---|---:|---|
| a39out (L2 tail) | 22,848 | 22,848 | 22,848 | −5.52364e-2 (tail, z 0, L 325, S 530) | −552356 | [−1.31e-6, −1.27e-7] |
| a40edge (L2 edge) | 1,344 | 1,344 | 1,344 | −1.18124e-1 | −1181234 | [−1.24e-6, −1.71e-7] |
| a40c (L2 body) | 55,296 | 55,296 | 55,296 | −3.36044e-5 (z 0, p 1, i 10, L 600, S 580) | −331 | [−1.38e-6, −1.07e-7] |
| h40out (L3 high) | 9,120 | 9,120 | 9,120 | −1.27054e-1 (body, z 0, t .80) | −1270530 | [−1.30e-6, −1.48e-7] |
| h41out (L3 outer) | 47,728 | 47,728 | 47,728 | −4.82398e-4 (tail, z 40, j 6, L3 200) | −4816 | [−1.37e-6, −1.19e-7] |
| a41core (L3 body) | 99,360 | 99,360 | 99,360 | −3.13267e-6 (z 0, p 1, i 6, L3 290, S 630) | −23 | [−1.39e-6, −1.10e-7] |

Our exact bound is always slightly below the archive's integer bound, by 1e-7 to 1.4e-6. No record has Φ_hi ≥ 0, so there is nothing to
report in full.

**Fidelity and speed.** The search is implemented twice: `lib57.bound` is the plain recursion and
`lib57.bound_fast` vectorises all 289 walks breadth first. bound_fast recovers the depth-first first-maximum rule from
the path bits. `fastcheck.py` (`logs/fastcheck.log`) shows that both give identical records and exact bounds,
including a 5.7·10⁸-pair level-2 comparison. a39out was run with the plain search and everything else with the
fast one. A first version of bound_fast packed (k, k', path) into one 64-bit key that overflowed. The
fidelity check caught it on a40edge: 936 records had a wrong argmax k at ties of the clipped k range. It was fixed and
a40edge re-run (1,344/1,344). a40c was restarted from scratch after the fix; only the job a40c_0_0_06,
computed with the plain search, was kept.

## 3. Coverage

- **Outer, set level.** lfread2 (`../lfread2/cover57.py`) showed that the stored keys of every family tile the
  parameter grids exactly. `summ57.py` checks that the regenerated key set of every family equals the
  stored key set, with no duplicates (E).
- **Inner, set level (new).** Inside a record, the archive keeps only c = 289·r·s and the number of stops. We rebuild
  the full search tree; the stops (g) and count (c) are reproduced exactly in every record. The stops
  partition {0..16}² × [0, r) × [0, s) because every split is into two disjoint halves (asserted:
  count = 289·r·s). Every row index is exactly one (column, y node, x node) of the stored table;
  `lib57.structure` asserts that the row list is the product of the early, late and end triples.
  What a table node means as a cell of the angular domain (closed intervals between knots) is
  the table builder's (A, §4).
- **L3 low-length floor.** h41out drops (L3 interval, length band) pairs below the predecessor-angle
  floor, h41mdomain.md:20-28 [73b82339]. a41core starts the k range at the same floor for r ≤ .200. Our `kfloor`
  reproduces the archive's indices exactly: 9, 8, 6, 4, 3, 1 for the first six intervals, as in lfread2. The inequality itself is A.
  lfread2 found that the unpruned second integral (h41inverse) covers those bands at count level.
- **Second pass.** These records were not regenerated (they use a different kernel, i40fast.c). They now matter only as
  the archive's own redundancy.

## 4. Row-validity certificates (analogues of lf66 R1–R9)

`cert57.py`, `logs/cert57.log`; negative controls in `logs/cert57_neg.log`.

| Item | What it bounds | Label | Check (ours) | Result |
|---|---|---|---|---|
| V1 | L2 second-pivot positive budgets m ≥ M (the `bud` rows of all 58 a39d/a40t tables), from the trilinear certificates in the a39d logs | E (exact replay of every corner inequality); P/A for the geometry (f38pos.md [4019e3f0]) | `cert57.py` B2 (re-typed from f39check.py [69c20613]) | pass: 58 tables, 29,696 interpolated corner tests, 3,417 capped subintervals, smallest slack 0.015 (table units) |
| V1b | a40t (record tables) = a39d (certificate tables) on id, bud, x, y, pole, early, base, fixed | E | `cert57.py` B2x | pass, 58 tables |
| V2 | short third-pivot rows of the reverse pieces: YS and the two reverse lines (s39negative.json), G2 (s39univ.json), OUTER (s39bands.json), all by tangent certificates | E (exact gap > 0 on every leaf); meaning A | `cert57.py` S3a | pass: s39negative 52 rows / 209 leaves (smallest gap 4.92e-5); s39univ 48 / 271 (2.76e-6); s39bands 48 / 117 (5.89e-5) |
| V3 | short third-pivot positive budget M(z, k) on b ∈ [−.09, 1.62], z ∈ [0, .08], k ∈ [1, 1.285] (s39budget.json) | E | `cert57.py` S3b | pass: 213 leaves; their volumes add up to the domain volume (38,988,000 in thousandths³); smallest gap 1.12e-5 |
| V4 | scalar guards of the short third pivot (s39negative.guards, s39bands.checkcap, s39univ.ref) | E | `cert57.py` S3c | pass |
| V5 | trial quadrature (weights, nodes, packing) | construction E (`w57.py`: every jump weight > 0 and the mass audit asserted); lower bound P (below); trial inequality A | `w57.py` | pass (all records reproduced) |
| V6 | integer moment rounding | P | — | each packed node value ≤ B·w·row(node) for every true weight w ∈ [lo, hi], because h > 0, c ≥ 0 and the t column is chosen by the sign of d; the floor of the sum is a lower bound |
| V7 | angular row tables: early, late and terminal pole heights and flags in a39d/a40t (Angle.tables, a39charts.py [ac845cca]), h40m (h40mid.py [1ef0f266]), h40high (h40high.py [3ebf6dd7]) | A | not re-derived (the archive's replays s40replay, z39angle, z40angle, z40flags, h40review/h40mreview were not re-implemented) | — |
| V8 | L3 long budgets a41q/a41r (a41cone.py `exact` [2234b6c0], a41sharp.py [67609a95]); h40high direct budgets | A | not re-run | — |
| V9 | fixed opposite-arm rows: L, S, S6 (s40cross.py [afbedc02]), (1.65, 0), and the reverse lines rev (a39opposite S7, scaled by K[j]) and s40cross REVERSE | A | not re-run | — |
| V10 | terminal relief rules: cap 3.8e7 at i = 14 with height > pole + 3; head rows .7/.8/.9 | A (the asserts are replayed: E) | `lib57.t_for`, `rec3.integrate_outer` | asserts pass |
| V11 | L3 length floor (h41mdomain.md:28) | A | indices reproduced | — |

**Why the quadrature is a lower bound (P, given the trial inequality, A).** This is the same structure as lf66 R12.
- The row minimum is concave.
- On each lattice triangle the vertex rule h(x_p + Σx) integrates 24t × (affine) exactly, because ∫ x λ_i = |T|(x_i + Σx)/12.
- The 29-piece edge rule 4·step·(q(u) + 2q(mid)) integrates 24·q·(affine) exactly for every quadratic q. We checked the basis q = 1, t and the general form.
- The 104-piece axial rule 2h(x² + 2·mid²) integrates 12x² × (affine) exactly. We checked the basis; the rule asserts Σ = 4·end³.
- All weights are positive, and every jump weight is asserted > 0.
- So the quadrature of the linear interpolant, which lies below the concave minimum, is at most the trial functional.

## 5. Ties

- A record is accepted only if our exact bound is < 0 (strict).
- The archive's stop rule (`best < stop`) and leaf rule only steer the search. Validity rests on every stop, and every stop is bounded.
- A row may be dropped or replaced on one side only if it is flagged, and a flag is admitted only when its intercept is strictly above the reference (asserted in our moment: `v[2] == 1 ⇒ v[0] > ref`).
- Table flags need height > pole height + 3 (strict, with margin; asserts replayed). Tangent certificates need gap > 0.
- Budget certificates are inequalities M ≤ m (weak), which is allowed for an upper bound.
- The geometric inputs use weak comparisons q·p ≥ |q|² (f38pos.md:21), matching our convention that boundary contact is unstable.
- Ratios are floored, and caps at 16 only lower u, v and a, so they move F and G up.

## 6. Feasibility for 4+8 (T7077)

Stored:
- angular tables `a43_*` (75 files, 7.2 MB) and `h44_*` (42, 7.2 MB), with positive budgets in the field `positive`;
- `z44_*` tables (30, 2.8 MB) for the second calculation;
- `h43angular`/`h44angular`/`h44s3` data.

Not stored:
- per-record results of the first calculation: a44/a46/a47 bulk ledgers keep only [i, j, spec, [count, max, total]] per step;
- the trial weights (`a44weights.pair`, its own module, different from f37weights).

Kernels: `a44group.c` (`block`, a grouped moment over x/z strides, plus `bound`) and, for the second calculation,
`z43core.c` (select mask 65535) and `a35score.c`. a44group.py also interpolates integer moments linearly in k between
computed nodes (`moment`, lines 57-59); this is a validity question (concavity in k) that must be derived.

Effort estimate:
- re-type a44weights (about 1 day, like w57);
- the block kernel, vectorised (1 day);
- the drivers a44/a46/a47/a49/a51 and h44 (1–2 days);
- z43core and z44/z45 (1 day).

Compute is 10–30 CPU hours. Fidelity can be checked
- at batch level (count, max and total per step) for the first calculation,
- per record (peak scores) for the Z43/Z44/Z45 ledgers.

First steps:
1. Read a43batch.py, a44weights.py and a44group.c as spec, and re-type a44weights. Check it by reproducing one a44_bulk step's (count, max, total).
2. Re-implement `block` and the k-interpolation, and prove (or replace) the interpolation step.
3. Run the bulk ledgers, then z43core for the second calculation.

## Negative controls

| Checker | Control | Result |
|---|---|---|
| B2 (f39check budgets) | every budget entry lowered by 1 (`cert57.py --neg`) | 58/58 tables rejected (`logs/cert57_neg.log`) |
| S3a (row certificates) | each row's value raised by 0.05 | 44/52 rows rejected; the 8 that still pass have margin > 0.05 (printed in the log) |
| S3b (s39budget) | M lowered by 1 % | rejected |
| regeneration, n | body (0,1,10) with n+1 (`--neg-n --limit 40`) | 40 records, 0 bit-for-bit matches (`logs/neg_body_n.jsonl`) |
| regeneration, n | outer (40,15,6) with n+1 | 40 records, 0 matches (`logs/neg_outer_n.jsonl`) |
| exact score, m | body (0,1,10), m ×2 (`--neg-m 1000`) | 40/40 records exact ≥ 0, max +3.31, 0 matches |
| exact score, m | tail, m ×2 | 40/40 exact ≥ 0, max +3.46 |
| exact score, m | core (0,1,6), m ×2 | 40/40 exact ≥ 0, max +2.85 |
| exact score, m | high (body,0), m ×2 | 8/8 exact ≥ 0, max +3.58 (stopped by hand after 14 min; partial) |
| bound_fast vs bound | stop raised to −200000 | 1 of 9 control cases changes its stop count (5425 vs 2302); 8 are unchanged because their best is already far below the stop. Main test: 19 cases, 0 differences (`logs/fastcheck.log`) |

## Files

- `w57.py`: our trial partitions and node weights.
- `lib57.py`: tables, rows, moment, the two searches, the integer and exact score tables.
- `rec57.py` (L2: tail, edge, body) and `rec3.py` (L3: high, outer, core): regeneration drivers, with options `--neg-m`, `--neg-n`, `--limit` and `--slow`.
- `summ57.py`: summary and per-record TSV.
- `fastcheck.py`: equivalence of the two searches.
- `cert57.py`: certificates V1–V4.
- `logs/`: every run quoted above.
- `SHA256SUMS`: hashes of all of the above.

Reproduce from `/tmp`, with `LF57_CACHE=<scratch dir>` for our own F/G tables (6 × 4 MB `.npy`, rebuilt in about 40 s if absent):

    python3 -IB rec57.py proof-data.zip ../lonefacet_reproof logs/rec_body.jsonl body

Timings on one shared core: tail 25 min (plain search), edge 1 min, body 1.7 h, high 3 min, outer 6 min, core 52 min.
