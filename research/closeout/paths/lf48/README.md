# lf48: clean-room regeneration of the 4+8 (T7077) moment proofs

We check K. Jiang's Lone Facet Theorem for the live 13-facet trees with our own code. This
folder repeats for the **4+8** tree (T7077) what `../lf57/` did for 5+7. We rebuilt every stored
ledger of the first calculation (A44, A46, A47, A48, A49.2, A49.3, A51.2, A51.3). We also
rebuilt the Z43, Z44 and Z45 ledgers of the second calculation. Each is rebuilt from the stored
row tables and compared bit for bit with the archive. Every accepted record is then re-scored
with our own exact bound.

Conventions are the same as lf57:
- Boundary contact counts as **unstable**, so a record passes only if its bound is strictly
  below 0.
- The score is `../lonefacet_reproof/lflib.py`: `F_hi`, and `G_hi` with the outer square.
- Mirroring is the maximum over all 16 sign maps. L8 is fixed at sign 0, and `select == 65535`
  is asserted on every second-calculation record.

## Verdict

| part | what | regenerated bit for bit | records | our exact bound | coverage |
|---|---|---|---|---|---|
| A44 | `a44_bulk_*` (12 ledgers, 142 steps) | **all equal** | 46 904 | all < 0, max −1.066e−5 | E, set level |
| A46 | `a46_bulk_*` (12, 51 steps) | **all equal** | 35 664 | all < 0, max −7.78e−6 | E, set level |
| A47 | `a47_bulk_*` (6, 156 steps) | **all equal** | 37 088 | all < 0, max −6.59e−6 | E, set level |
| A48 | `a48high_*` (18, 26 steps) | **all equal** | 20 880 | all < 0, max −9.47e−6 | E, set level |
| A49.2/.3 | `a49u_2_*`, `a49_3_*` (114, 166 steps) | **all equal** | 169 200 | all < 0, max −3.42e−6 | E, set level |
| A51.2/.3 | `a51_{2,3}_*` (6, 213 steps) | **all equal** | 251 944 | all < 0, max −2.013e−4 | E, set level |
| **first calculation** | 168 ledgers, 754 steps | **754/754 steps, 168/168 ledgers** | **561 680** | **all < 0** (worst −3.42e−6) | E |
| Z43 | `z43run/parts/fine/exact/hard` (z = 0, 40, 80; 119 stages replayed, 106 with n > 0) | **all equal** | 3 142 boxes, 25 136 corners | all < 0, max −1.234e−6 | 43 750 integral cells E; 1 250 meridian cells A |
| Z44 | `z44bulk_*`, `z44last` (12 (z, phase) reports, 61 batches) | **all equal** | 5 146 boxes, 41 168 corners | all < 0, max −4.276e−6 | 52 782 integral cells E; 3 018 section cells A |
| Z45 | `z45bulk/fine/hard` against `z45close_*` (12 (z, m), 175 records) | **all equal** | 6 639 boxes, 53 112 corners | all < 0, max −1.096e−6 | 8 280 integral cells E; 720 section cells A |
| **second calculation, Z part** | 355 records | **355/355** | 14 927 boxes | **all < 0** (worst −1.096e−6) | E (integral cells) |
| H32 / H23 / H33 | `h44sweep/outside/vertical/reverse/duet/twin/finish` | **not done** (see §11) | — | — | — |

The per-family stop totals and stored maxima equal the paper's table, `arms.tex` lines
2349–2356 [4ad5da2d023ddf38] (sources zip, `reproduction/arguments/arms.tex`). Those totals
are A44 77 521 289 / −97, A46 11 495 075 / −73, A47 20 681 506 / −59, A48 12 072 172 / −88,
A49.2 24 606 020 / −31, A49.3 38 249 980 / −1369, A51.2 49 936 113 / −2007 and
A51.3 22 888 800 / −2 379 441. The second-calculation totals are compared in §8.

**No record has an exact bound ≥ 0.** Of the 561 680 first-calculation records,
561 680 score below 0. The same holds for every second-calculation record listed above.

Labels used below:
- **E**: replayed here, exactly.
- **P**: partly replayed, or checked by a pointwise test and not a proof.
- **A**: taken from the archive without replay.

## 1. How the records and ledgers are generated, and what is stored

The archive stores, and we read as JSON data:
- the row tables `a43_*` (75 charts: `pole`, `base`, `early`, `late`, `term`, `gx`, `gy`, `gv`,
  and `positive` = the budgets M);
- `z44_*` (30 terminal tables on the low grid W);
- `h44_*` (A47 long tables);
- `h43outer_*` and `h44outer_*` (outer zones, R8 guard rows, `top`, `slope`);
- `h44s3_*` (A51 short tables);
- all ledgers (`a44_bulk_*`, `a46_bulk_*`, `a47_bulk_*`, `a48high_*`, `a49*_*`, `a51_*`,
  `z43run/parts/fine/exact/hard_*`, `z44bulk_*`, `z44last`, `z45bulk/fine/hard/close_*`).

**Nothing else is stored.** The trial weights, the moments, the trees, the search, the scores
and every step record are recomputed.

**First calculation (A-ledgers).**
1. Trial weights come from `a44weights.pair` [fd926c1758d387a6]. Variants are `h44wall` (A48
   top) [454e6fe1fd696da8] and `a49weights` (A49/A51; tag T adds a wall) [73c2e43bdcf5b8d2].
   Its pieces are `a16small` polycut/cub, `a16weights` ints/pieces, `a29` fixed, and the 2^−100
   root enclosures. Our re-typed version is `w48.py`.
2. Integer moments come from `a44group.c` `block` [d130c812091249c8]. The `a46group.c` variant
   [89a5419b43428cfe] keeps zero-gap terminals when sign = 1 and axial. Ours is
   `lib48.block`, vectorised, with exact 32-bit hi/lo sums.
3. Moments are interpolated in k between the computed scale nodes (`a44group.py:57-59`
   [156c202fdca67d38]). See §2.
4. The search is `a44group.c` `bound`/`walk`. It stops when `best <= out[0]` (running maximum
   over the 289 (k,k′) walks), when `best < stop = -2000`, or when both nodes are single rows.
   The score is `a39scan.score` [340db89e898f180a].
5. `hit` evaluates mode 0 (merged minimum row) first, and mode 1 (full rows) when mode 0 is ≥ 0.
   More than 16 000 rows are split into 9 000-row parts. `hits` returns
   `[count, max, total = Σ stops]`.
6. Drivers: `a44run` [fb3df98a96cfb6b8], `a46run` [6926e113922b9167],
   `a47run`/`a47group` [c349a25857b06cb4]/[84bd2fb016e62498], `a48run`/`a48high`
   [36c1e77da70c3117]/[3f78e11ddf66a250], `a49group`/`a49joint` [ad781e7802d1ad3e]/[6887e90444002ad5],
   and `a51run`/`a51pair` [c2ece67f79eabd1d]/[dfc0a36b588e3ea8]. Ours are `rec48.py` and
   `rec48x.py`.

**Second calculation (Z43/Z44/Z45).**
1. Weights: `z43weights.generate` [9d1e22a7502e40cc] (rational clipping, cell masses, fibre
   order, jumps, lattice and edge quadrature), re-typed in `z48.generate`. Every plan we use
   also passes the `z43guards.audited` invariants [5e3b0b4cbdb13fae] (`z48.audited`). Z45 adds
   a vertical wall: `z45weights.vertical`/`planes` [e307ceac652333e4], in `z48c.py`.
2. Moments: `z43pack.c` `pack` [f1f9bfb9c0d5c317]. The value is
   `h·w0 + d·w[d<0?2:1] + g·w3`, the add/alt rules are those of `z43core.c` [8813c908e69623fe],
   each term is shifted `>>14`, and the sum is ×16384 then floored /1e9.
   - Z44 uses `lowpack` [2fc9486a0604fd70]: only positive-gap terminal groups are skipped on
     the sign-1 own axis.
   - Z45 uses `calculate` [97ef3c8f3fb1d1f0]: short terminals have unscaled heights and gap
     `h − ⌈K·H/1000⌉`.
   - The k-interpolation is as in `z43pack.py:68-70` [c79f90c514fd2b17].
3. Trees and search: `plant`/`tree` (heap minima, padded to a power of 2), then `judge`, a stack
   DFS. Children 2i and 2i+1 are pushed, so 2i+1 is visited first. A pair stops when its bound
   is < 0 or both nodes are leaves. The search returns at the first stop with peak ≥ 0. Strict
   `>` keeps the first maximum.
4. Scoring: `grading` with `select`, and `a35score.c` `score`/`correction` [ebacd55f9f63bd94]
   (V = 1e7, Q = 8192).
5. Ledgers:
   - `z43batch` grouping/stage [b3542fca3d67bb8f]: 8 parity corners per box; a record is
     `[spec, select, n, [stats, max(used), Σstops]]`.
   - `z43close.Ledger` [9c700e3acd3b7710] walks z43run → parts → fine → exact → hard
     (`z43hard.test` [603ad86c9e6ec76b]).
   - Z44: `z44box.fields` [1beb5d7a04d9416a], `z44bulk` [340ade5fdb64e418] and
     `z44close.report` [32738709fbfbd9bc].
   - Z45: `z45pack.step` [97ef3c8f3fb1d1f0], `z45bulk.recipe` [a7733d0c36f1932c], `z45fine`
     [7bfca418daa47eb6], `z45hard` [734f52e8d43df227] and `z45close.sweepall`
     [86b6098f62fd13cf].
   - Ours are `z48.py`, `z48b.py` and `z48c.py`.

## 2. Validity of the k-interpolation (both calculations)

At a fixed slope k, every row value is affine in k:
- heights and gaps are scaled by k/1000;
- fixed rows are constant;
- the A44 rawcap gap is `h − k·ref`;
- the Z45 short gap is `h − k·H/1000`.

Every structural choice is independent of k:
- `d<0` picks the weight column;
- `g == 0` holds iff the unscaled g is 0;
- a positive gap at both end knots stays positive in between.

A pointwise minimum of affine functions is concave. A sum of concave functions with fixed
nonnegative weights (followed by a monotone floor) is bounded below by the concave true
functional. The kernel's node values are ≤ the true values, because every rounding is a floor
on a nonnegative quantity times a nonnegative weight (see §3). So the floored linear
interpolation `(out[a](K_b−K_j) + out[b](K_j−K_a)) // (K_b−K_a)` is ≤ the chord of the true
concave function, which is ≤ the true value at K_j. **The interpolation is valid** (E, proof).

Pointwise check (P): `z48interp.py` compares the interpolated Z43 moments of 24 arms with a
rigorous **upper** value of the true moment at every slope (heights rounded up, no shift,
ceiling division). Every arm satisfies interpolated ≤ upper (`logs/z43interp.log`).

The obvious comparison with directly computed floored values fails by up to about 400 units.
This is expected: the floored direct value is not an upper bound, and its rounding slack is
larger. Negative control: replacing each intermediate value by the next knot's value exceeds
the upper value on every one of the 24 arms.

## 3. Rounding of the trial weights (first calculation)

Facts used: H ≥ G ≥ 0, 0 ≤ ℓ ≤ 1, `w0 = ⌊lo·S⌋`, `w3 = ⌈ℓ·hi·S⌉`, and w ∈ [lo, hi].

Own rows:
- if `w0 ≥ w3`, then `h'(w0−w3) ≤ H(w0−w3) ≤ B·w·H(1−ℓ)`;
- otherwise the computed value is ≤ 0 ≤ the true value.

Alternative rows, with `f = h'−g'` (and `h' > g'` implies `H−G ≥ 0`):
- the case `w0 ≥ w3` is bounded by `B[H·lo − (H−G)ℓ·hi]`;
- the case `w0 < w3` is bounded by `g'w0 ≤ B·w·G`.

The cases f = 0 and cap54 are immediate. `clip` splits a weight soundly: lower columns are
floored and the upper column is rounded up.

For the second calculation, the archive's own invariant (`z43guards.check`: column sums within
`2·len+1` of the exact rational moments) is re-run on every plan we use, so it is E. The
lattice/edge quadrature as a *lower bound of the transport integral* is the archive's
construction (`z43integral.md` [3da28c27a4ba3480]), which we did not re-derive (A).

## 4. Search: breadth-first = depth-first

**First calculation.** The plain BFS (no running maximum) and the a44 DFS stop at the same
nodes when the plain maximum is < stop: no node ever reaches `best <= out[0]` before
`best < stop`. So the trees, stop counts and argmax coincide. If the plain maximum is ≥ 0, the
DFS maximum is also ≥ 0, because scores are monotone under refinement; we then report
'bfs-fail'. When the maximum lies in [stop, 0), the exact DFS (`lib48.bound_dfs`) is run: 84
records across all families. That every step's stop total matches the archive (754/754)
confirms this.

**Second calculation.** The stop rule has no running state, so the BFS tree is the DFS tree.
The first-maximum rule (right child first) is recovered from 40-bit path keys. Depth is
asserted < 40, and the l·17+r prefix sits above bit 40, inside 2^49. A nonnegative stop ends
the search, as `judge` does; only the sign matters there. A greedy probe follows the child of
larger bound while the bound is ≥ 0. If it reaches a leaf with bound ≥ 0, that leaf is a stop
of the kernel's tree with bound ≥ 0, so the kernel's result is ≥ 0. This only speeds up
rejections. The probe does not change any accepted record (all records equal).

## 5. Our exact bound (E)

At every stop of the regenerated tree, at the node minima, we evaluate:
- `EX ≥ 2^40 (3 + 2u^{−1/3})` for `u ≥ v/32768`;
- `EY ≤ 2^40 l^{2/3}`;
- `EG ≥ 2^40 G(a)`, with lflib `F_hi`, `G_hi` with the square, and `root_lo`;
- ratios floored to 1/32768 and capped at 16 (the lib57 tables);
- the maximum over the 16 sign maps (`select = 65535`).

Monotonicity (EX decreasing, EY increasing, EG decreasing in its ratio) makes the stop's value
≥ the value of every leaf pair it covers. In the second calculation:
- a node pair the kernel grades 1e9 (`a+b < m`, x ≤ 0 or y ≤ 0) gets +∞;
- so does a ratio below 1/32768.

The a35score tables (Q = 8192) are **not** used for our bound.

## 6. Ties and mirroring

Every deciding comparison is strict, or weak only where a tie is allowed:
- acceptance needs bound < 0 (kernel and ours);
- Z stops need `bound < 0`, so a node with bound 0 is split;
- `a+b ≥ m` with equality is allowed: the correction's ratio is ≥ 1 by its assertion;
- x, y must be > 0;
- the A-search's weak `best <= out[0]` only prunes below an already found maximum, and its
  argmax matches the archive bit for bit.

Mirroring: the first calculation fixes L8 at sign 0 and takes the maximum over all 16 sign
maps at each stop. The second calculation asserts `select == 65535` on every record.

## 7. Coverage at set level

- **First calculation** (`summ48.py`): each job's accepted cells (long key, short key, slope
  index) tile the job's domain minus its residual exactly once. Every accepted pair carries all
  8 parity corners (u ≡ v mod 2) with exact bound < 0. Our residuals equal the stored residuals.
  For A44–A49 each job's full domain is re-derived and has no holes. For A51 the domain is not
  re-derived, because its holes are the stored meridian cells; there we check exactly-once
  coverage and the 8 corners only.
- **Second calculation**: we re-assert the archive's own coverage identities with our recomputed
  records:
  - Z43 `cover == {−1,9,12,14} × 25 × 10 × 15` (15 000 cells per z);
  - Z44 `(i,j,v)` over 10 × 15 × 31 (4 650 per (z, phase));
  - Z45 `PHASES × 10 × 15` (750 per (z, m)).

  Each integral cell maps to the exact bound of the record that covers it. Cells excluded by the
  *meridian/section* argument instead of an integral are counted separately; they are A here
  (see §10).
- **Not done:** the global union over all families (`a52audit`).

## 8. Second calculation details

- **Z43** (`z48.py`). The whole `z43close.Ledger` walk is replayed for z = 0, 40 and 80. For
  each z it goes base(1) → base(12) → base(14) → base(9) and base(−1) → parts → fine → exact,
  then the single `z43hard_3_5_6` record. Each of the 119 stages is recomputed. That includes
  the 13 stages with n = 0, which `z43close` also replays. Each stage is compared with the stored
  `[spec, select, n, [stats, max(used), Σstops]]`. All 119 are equal, so every lexicographic
  `max(used)` row is equal too, including its argmax position and tags. Our residuals equal the
  stored residuals.

  Coverage `{−1,9,12,14}×25×10×15` holds for each z: 43 750 cells by integral and 1 250 small
  boxes by the meridian argument. Σstops over the accepted steps is 55 811 373 and the stored
  maximum is −1, as in `arms.tex:2349`. Our exact bound is < 0 for every one of the 3 142 boxes
  (8 corners each). The worst is −1.234e−6 at z = 0.
- **Z44** (`z48b.py`). Same kernel, but `lowpack` and `z44_` terminal tables on the low grid
  W (32 slopes −0.65 … 2.25). `z44close.report` is replayed for the 12 (z, phase) pairs, plus
  the `z44last` tail for (0, −1). As in `z44close`, stages with n = 0 are not replayed. All 61
  batches are equal. The totals are 5 146 boxes, 41 168 corners and 6 886 798 stops, with
  52 782 + 3 018 = 55 800 cells. These are exactly the numbers in `z44energy.md:37`
  [807029e774b0b3ca]. The exact bound is < 0 everywhere; the worst is −4.276e−6.
- **Z45** (`z48c.py`). This covers the vertical-wall weights, the `h43outer` top rows for mode 4,
  the R8 rows and the (t, h) support rows for mode 3, and the short-side gap `h − ⌈K·H/1000⌉`.
  The `z45close.sweepall` replay of all 175 records is equal to `z45close_{z}_{m}.json`. The
  totals are 6 639 boxes and 10 024 432 stops, with a stored maximum of −1, as in
  `arms.tex:2351`. The exact bound is < 0 everywhere; the worst is −1.096e−6.

  The mode-3 `checkmode` needs `z45support.prove(BL[i], BL[i+1], (t, h)) < 1` for every box
  used. It is used for 16 (t, h, i) combinations, including (2030, 1200) on all ten long boxes
  for the l ≥ 9 bands. We replay all 16 with `cert48.check` (G3's code). All pass, with smallest
  margin 3.60e−4, and are listed in the `support` field of each `z45.jsonl` summary line.
- **Speed and the search shortcut.** The kernel returns at its first nonnegative stop. We return
  as soon as a level of the BFS has one, and also after the greedy probe of §4. Only rejections
  are affected. Without these, rejected turns cost minutes, because the BFS explores their whole
  tree. With them, Z43 took 76 min for the three z values, Z44 about 12 min and Z45 about 26 min,
  one core each.

## 9. Row-validity certificates (`cert48.py`)

| id | archive check | what we replay | label |
|---|---|---|---|
| G1 | `a43guard` [9377ca5332089450] | front checks: j=3 L, j=5 S[1:], j=6 R7, j=7 R8 with `h43outer` R8; smallest R8 margin 3.16e−4 | E |
| G2 | `a49joint` walls | wall guard proof, margin 1.51e−4 | E |
| G3 | `a49other` / `z45support` PAIRS on BLIST [1b3f5773a3828c88] | the r ≥ 3 support for all 10 long boxes (also the Z45 mode-3 `checkmode`) | E |
| G4 | `a50guard` [59a47f48f810e7ba] | front and leaf, bound 0.295 / 0.422 < 1 | E |
| — | `z43guards.audited` | weight-sum invariants of every plan used in Z43/Z44/Z45 | E |
| — | `z44angle.validate` (30 `z44_` tables, rational multipliers through `h43angular.Review`) | not replayed | A |
| — | `z43radius` / `z41M` / `z41N` (meridian/section exclusions) | not replayed | A |
| — | stored row tables `a43_*`, `h44_*`, `h44s3_*`, `h43outer_*`, `h44outer_*` as lower bounds of the true transport integrands | guards G1–G4 only | P |

## 10. Negative controls

Every checker is made to fail on purpose:

| checker | perturbation | outcome | log |
|---|---|---|---|
| A regeneration | quadrature order n+1 (`rec48.py --neg-n`) | a44_bulk_0_14 and 0_12 ledgers **not equal** | `logs/neg_a44_n.jsonl` |
| A exact bound | budgets ×101/100 for our bound only (`--neg-em 101/100`) | kernel ledger still equal; **695 of 3 600 records ≥ 0**, max +0.0604 (pointwise failure) | `logs/neg_a44_em.jsonl` |
| Z regeneration | n+1 (`z48.py --neg-n --one`) | first Z43 stage **not equal** (93 vs 90 boxes) | `logs/z43neg.jsonl` |
| Z exact bound | budgets ×101/100 for our bound only (`--neg-em`) | stage equal; **47 boxes ≥ 0**, max +0.060 | `logs/z43neg.jsonl` |
| Z budgets | kernel budgets ×99/100 (`--neg-m 99/100`) | stage not equal (98 vs 90 boxes) | `logs/z43neg.jsonl` |
| interpolation | next-knot value | exceeds the upper value on 24/24 arms | `logs/z43interp.log` |
| G1/G2 | rows lowered 3% | FAIL | `logs/cert48_neg.log` |
| G3 | heights raised 3% | FAIL | `logs/cert48_neg.log` |
| G4 | front constant shrunk 3% | FAIL | `logs/cert48_neg.log` |

## 12. Replay

Run everything from `/tmp`, one CPU job at a time, with `OMP/OPENBLAS/MKL_NUM_THREADS=1` and
`LF57_CACHE=<scratch>/cache` (our own `.npy` table cache, created on first use). The settings
are:

```
PY="python -BEs -I"                      # with numpy
ZIP=<proof-data.zip>; P=research/closeout/paths
```

The commands that produced each log:

```
$PY $P/lf48/rec48.py  $ZIP $P/lonefacet_reproof a44.jsonl a44 0,14 0,12 0,9 0,0 40,14 40,12 40,9 40,0 80,14 80,12 80,9 80,0,0
$PY $P/lf48/rec48x.py $ZIP $P/lonefacet_reproof a48.jsonl a48 0 40 80
$PY $P/lf48/rec48.py  $ZIP $P/lonefacet_reproof a46.jsonl a46 0,14 0,12 0,9 0,0 40,14 40,12 40,9 40,0 80,14 80,12 80,9 80,0
$PY $P/lf48/rec48.py  $ZIP $P/lonefacet_reproof a47.jsonl a47 0,12 0,0 40,12 40,0 80,12 80,0
$PY $P/lf48/rec48x.py $ZIP $P/lonefacet_reproof a49.jsonl a49 3,0 3,40 3,80 2,0 2,40 2,80
$PY $P/lf48/rec48x.py $ZIP $P/lonefacet_reproof a51.jsonl a51 2,0 2,40 2,80 3,0 3,40 3,80
python3 -IB $P/lf48/summ48.py $ZIP RUNDIR first_records.tsv.gz      # -> logs/summ48.log
$PY $P/lf48/z48.py  $ZIP $P/lonefacet_reproof z43.jsonl 0 40 80
$PY $P/lf48/z48b.py $ZIP $P/lonefacet_reproof z44.jsonl 0,-1 0,9 0,12 0,14 40,-1 40,9 40,12 40,14 80,-1 80,9 80,12 80,14
$PY $P/lf48/z48c.py $ZIP $P/lonefacet_reproof z45.jsonl 0,0 0,1 0,3 0,4 40,0 40,1 40,3 40,4 80,0 80,1 80,3 80,4
$PY $P/lf48/cert48.py           # and --neg
$PY $P/lf48/z48interp.py $P/lf48 $ZIP
# negative controls
$PY $P/lf48/rec48.py $ZIP $P/lonefacet_reproof neg_a44_n.jsonl  a44 0,14 0,12 --neg-n
$PY $P/lf48/rec48.py $ZIP $P/lonefacet_reproof neg_a44_em.jsonl a44 0,9 --neg-em 101/100
$PY $P/lf48/z48.py   $ZIP $P/lonefacet_reproof z43neg.jsonl 0 --one --neg-n
$PY $P/lf48/z48.py   $ZIP $P/lonefacet_reproof z43neg.jsonl 0 --one --neg-m 99/100
$PY $P/lf48/z48.py   $ZIP $P/lonefacet_reproof z43neg.jsonl 0 --one --neg-em 101/100
```

The `.recs.jsonl` per-record files of the A runs are folded into
`logs/first_records.tsv.gz`. It has one line per record: family, job, test, long and short key,
corner, kernel mode, kernel score, stops, and our exact bound (2^−40 fixed point and float).

## Files

- Libraries: `w48.py` (weights), `lib48.py` (tables, block, moment, search, exact bound).
- First-calculation drivers: `rec48.py`, `rec48x.py`; summary `summ48.py`.
- Second-calculation drivers: `z48.py` (Z43 and the shared kernel), `z48b.py` (Z44), `z48c.py`
  (Z45); interpolation check `z48interp.py`.
- Certificates: `cert48.py`.
- `logs/` and `SHA256SUMS`.

Nothing from the archive was executed, imported or compiled. Members were read with `zipfile`;
programs were read as text only.
