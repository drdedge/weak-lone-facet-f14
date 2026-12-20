# lf48b: clean-room replay of the 4+8 (T7077) meridian holes, L3 guards, tail tables and H ledgers

Scope: K. Jiang, *The Lone Facet Theorem* (Zenodo 10.5281/zenodo.25196536), 4+8 tree T7077,
`arms.tex` §"Four and eight" and table `a:48scores` (arms.tex:2343-2389). The work covers:
- the inputs that lf48d (audit record item 75) left as A for the **first** calculation: the meridian
  holes, the L3-S2 opposite-side guards and the L2/L3 tail tables;
- the second-calculation **H32/H23/H33** ledgers (now a cross-check);
- `z44angle.validate`;
- the global a52audit assembly.

The archive was treated as untrusted data.
- `proof-data.zip` (SHA-256 1896f8d1…dd063d) was verified by every script before use.
- Members were read with `zipfile` only, and JSON was parsed as data.
- Nothing from the archive was executed, imported, compiled or built. Its programs (`.py`, `.c`)
  were read as text, as a specification, and re-typed by hand. Every script here is ours.
- Scripts ran from `/tmp` as `python3 -IB` (standard library) or as the numpy venv
  `python -BEs -I`, with `OMP/OPENBLAS/MKL_NUM_THREADS=1` and at most 2 jobs at a time.

Conventions:
- Boundary contact counts as **unstable**. A record passes only if our exact bound is **strictly**
  < 0. Ties are checked explicitly (§1.4).
- Mirroring is the maximum over the 16 sign maps (select = 65535).
- Labels: **E** = recomputed exactly by our code and compared (or asserted); **P** = proof-checked
  (re-derived by hand) or pointwise-tested; **A** = taken as stated.

## Verdicts

Rows are in the historical priority order (first-calculation critical path first).

| # | Item | Verdict | Label | Key numbers |
|---|---|---|---|---|
| C1a | **z43radius** meridian exclusion (L2S2, `k_L ≥ 1.165`, `b_L ≤ .30`; 5,400 first-calculation cell-slots per lf48d G8; also the Z43 plan) | **pass**: our port of z41M + z41N closes the plan box (300,1165,0) | kernels **E**; cells ⊂ box **P**; meaning of the box coordinates **A** | z41M 4,299 nodes (r23 = 1), z41N 4,461 nodes |
| C1b | **a51radius** meridian exclusion (L2S3, 7 A51 entries = **97 cell-slots**, plus the 15 H23 cells beyond K[14]) | **pass**: closes in **37** (z41M) and **43** (z41N) nodes, the numbers stated in `a52domain.md` | kernels **E**; holes ⊂ box **E** (`assemble48`); box coordinates **A** | — |
| C1c | z43radius plans (200,1095,0), (400,1165,0) used by Z44/Z45 (second calculation) | **pass** | E | z41M 6,785 / 43,747 nodes; z41N 7,065 / 48,773 |
| C1d | Port cross-check against the archive's own z41MN log (`tmp/z41MN.log`) | **4/4 equal** (cap db 4, 3; square db 3, 2: node counts and r23 / out19) | E | — |
| C2 | **h44guard + h44guard2**: L3-S2 opposite-side guards (front ball, S[1:] j=4 to 2.32, R7 j=5 to 2.25, **R8 j=6 to 2.03**) | **pass**, both independent proofs | **E** | P1: 5 + 506 + 2,033 boxes, smallest margin 1.43e−7 (R8); P2: 5 + 392 + 1,804 boxes; P2 also passes with the weak `≥` made strict |
| C3a | **h43outer.verify**: 30 L2 tail tables (head, low entry, mid, top at v = 18, slope) | **pass** | **E** | min slope 2.032170, min (row − ref) 0.017087 |
| C3b | **h44outer.verify**: 42 L3 tail tables (Review44 re-typed) | **pass** | **E** | min slope **2.026295** (lf48d's thin margin; claim is ≥ 2.026295), min (row − ref) 0.076169 |
| H1 | H32 head/mid/high/rev, H23 (+ `h44finish`), H33: regenerate every stored ledger | **67/67 files, 270/270 stages bit-for-bit equal** | **E** | 327,600 parity corners |
| H2 | Our exact bound (lflib F_hi/G_hi with the outer square) on every accepted corner | **all < 0**; 0 nonneg | **E** | worst −5.380e−7 (`h44outside_40_3`, stage 0) |
| H3 | `a52audit.hrow` totals vs arms.tex `a:48scores` | **6/6 labels equal** (stops and max) | E | Σ stops 99,860,834 |
| H4 | Coverage at set level (each key's residual chain, the `h44finish` hand-over and the meridian remainder) | **pass**; 15 H23 cells left to a51radius (C1b) | E | — |
| Z | `z44angle.validate`: 30 rational terminal angle tables of Z44 | **pass** (all assertions); h43angular.Review on 6 stored charts equals `tmp/h43angular.log` 6/6 | E (no stored count log for z44angle; counts recorded) | totals [22, 908, 930, 117, 33363, 22526] |
| G | Global assembly (data only): a52audit.audit re-typed for all 14 labels, plus tilings | **pass**: 14/14 labels equal arms.tex; every zone's length bands partition K[0..16] and v-segments partition [0,25]; grids match the a52domain.md domain table | E (data) | 235 raw ledgers, 63 tilings |
| Q | Quadrature as a lower bound of the transport integral (`z43integral.md`, `a43domain.md`) | **not done** | — | — |

**Bottom line.**
- **First calculation.** With lf48d, the first calculation now rests on these E pieces: the two
  meridian hole sets (C1a, C1b), the L3-S2 guards up to 2.03 (C2) and the L2/L3 tail tables (C3).
  The meaning of the meridian box coordinates stays A: these are the paper's variables
  `d, a, v_L·v_S`.
- **Second calculation.** The H ledgers are reproduced bit for bit and every corner has an exact
  bound < 0.
- **No GAP was found.**

## 1. Item details

### 1.1 Meridian holes (C1): `m41.py`

`m41.py` ports z41M.c/z41M.py `caps` (class M41) and z41N.c/z41N.py `table` (class N41):
- It keeps C semantics: truncating `/` (`cdiv`), floor/ceil helpers, and an assert on every int64
  cast (the archive builds with `-ftrapv`).
- Floats only seed integer searches that are then corrected exactly.
- The z41N table nodes are checked exactly: `T_j(z) ≥ x` and `z ≤ 1`, using Chebyshev polynomials
  in Fractions.

The drivers (`z43radius.bound/check` and `a51radius.check`) are re-typed, including the success
identities: z41M needs `r0 + 1 = 2(r1 + r2)` and `r2 = Σ r[4:14] + r23`; z41N needs
`out0 + 1 = 2(out1 + out2)`.

Which cells use which box:
- **First calculation, L2S2.** The (2,2) first-calculation ledgers carry 120 instead of 150 cells
  for K[14..16]. `assemble48` checks that the 30 missing cells per z are exactly `BL[i+1] ≤ .30`
  (i = 0, 1). With lf48d's count this gives 5,400 slots.
- **Monotonicity.** `bound(h,k,z)` takes `c ≥ h/√(1+h²)` (the upper end of `d = b/√(1+b²)`, which
  is increasing in b) and `a ≥ 1000/k` (the upper end of `1/k`). Both are asserted exactly. So a
  cell with `b_L ≤ h` and `k_L ≥ k` lies in the box, for any z, since `2z − 1 ≥ −1` (P).
- **a51radius.** The 7 A51 entries all have K[14..16] and long cell [.10,.20] (asserted by
  `assemble48`, as `a51run` asserts). Their short cells start at .10/.20/.30. They make up
  97 slots (19 at z = 40; 3 × 19 + 3 × 7 at z = 80; listed in `logs/assemble.log`). The 15 H23 cells are long index 0 =
  [.10,.20] at K[14..16]. All 22 lie in `.10 ≤ b_L ≤ .20`, `k_L ≥ 1.165`, the box of arms.tex:2373.
  - Its short coordinate `d_3^S ∈ [−.076, .80]` contains the cells: the largest short cotangent is
    .6, and .6/√1.36 < .8.
  - Its lower `.10 ≤ d_2^L` comes from "the initial meridian test", which is lf48d G7 (A).

Negative controls (`m41.py --neg`, all FAIL as required):
- z43-form box widened to `b_L ≤ .40`, `k_L ≥ 1.000`. z41M finds an open box after 1,540 nodes;
  z41N finds one after 9,045 nodes.
- a51-form box widened the same way. Neither kernel closes within a 300,000-node budget; the real
  box closes in 37/43 nodes.
- A z41N table node lowered by 5e−5 is caught by the exact Chebyshev check.

Observation, not a control. Widening the last coordinate pair (`v_L·v_S`) to [−1, 1], or `d_2^L`
down to 0, or `d_3^S` down to −1, still closes in both kernels, as does `b_L ≤ .895` at
`k_L ≥ 1.165` in the a51 form. So these kernels do not need those bounds on the tested boxes
(`logs/m41_explore.log`). The exclusion is driven by `a_L` (the length).

### 1.2 L3-S2 guards (C2): `guard44.py`

This is a hand re-typing of `h44guard.py` (P1) and `h44guard2.py` (P2), in Fractions.
- **Chebyshev bracket.** Every G_j bisection starts at or beyond cos(π/j). This is asserted:
  `2l² > 1` for j=4, `(4l−1)² > 5` for j=5, `4l² > 3` for j=6, and `2l = Q` for j=3. T_j is
  increasing there, so the returned value is an upper bound of cos^j(arccos(x)/j).
- **Strictness.** P1 accepts only bound < 1. P2's last test is a weak `k·m ≥ min(p,m)`; with
  `--strict` (`>`) the counts are unchanged (5, 392, 1804).
- **No stored log** of h44guard exists in the archive to compare counts with.

Negative controls (all FAIL):
- R8 rows raised by .05;
- the R8 envelope taken to 2.10 instead of 2.03;
- the S[1:] row raised by .05;
- the front constant 8/5 → 3/2.

### 1.3 Tail tables (C3): `outer48.py`, `review44.py`, `ang48.py`

- **L2 (`h43outer.verify`).** We use our re-typing of `h43angular.Review` (mesh with cut = 0;
  plane).
- **L3 (`h44outer.verify`).** We re-typed `h44angular.Review44` (`__init__`, pivot, plane-direct)
  together with `h40mreview` (cube with signed b, radial, basis, height) and `h40review` (10⁻²⁰
  roots, tilt, prod, add) in `review44.py`. The conditional plane is not needed by verify and
  raises if called.
- **Poles.** Every table's pole equals its source chart's pole (`a43_*`, `h44_*`).

Negative controls for both: on key (800,850,0,40,1), +3% on one mid claim, on the top claim, on
the slope, or on the low entry. All 4 FAIL for L2 and all 4 for L3.

### 1.4 H32/H23/H33 ledgers (H1–H4): `h48.py`, `run48b.py`, `summ48b.py`, `w48b.py`

**Kernel.** One kernel serves all seven families and finish: `h44mini.c grouped` moments plus
`h44screen.c bound`, with stop = 0, re-typed in numpy int64. Accumulation is exact (hi/lo split,
floored /1e9 as in C). The first-maximum rule is recovered from 40-bit path keys.

**Family configurations.** Each was traced through the archive's import chains (h44all, sweep,
outside, vertical, reverse, duet, twin, finish; h44batch cutoffs; plan variants). Details are in
`h48.py` FAMS and `run48b.py`.

**Weights.** `w48b.py` is a **copy of `../lf48/w48.py`, changed**: it adds the kind `'choice'`
(`h44choice`, with its `tags[7]` end wall and z-dependent target). The diff is limited to that
addition. lf48 files are not modified.

**Per-file results.**
- Every stage's 13-field record equals the stored record. That includes `max(used)` (score, x, b,
  mode, out1..8), Σ stops, and the residual cell list.
- Every accepted corner gets our exact bound (lib57 tables EX/EY/EG at the stop-node minima, max
  over 16 sign maps). It must be strictly < 0. The count of nonneg corners is 0.

| label | ledgers | records | cells | Σ stops (ours = arms) | max (ours = arms) |
|---|---|---|---|---|---|
| H32.head | outside −2, −3 | 21 | 2,520 | 7,659,858 | −1 |
| H32.mid | sweep | 22 | 3,780 | 11,229,996 | −1 |
| H32.high | vertical | 15 | 3,150 | 7,744,452 | −9 |
| H32.rev | reverse 0,1,2 | 33 | 6,930 | 16,270,120 | −5 |
| H23 | duet + finish | 90 | 11,700 | 27,200,968 | −75 |
| H33 | twin | 78 | 12,870 | 29,755,440 | −814,693 |

**Ties.** The stored kernel maximum is ≤ −1 everywhere (an integer < 0). Our exact maxima are
≤ −5.38e−7 < 0. No comparison that decides an exclusion is weak.

**Coverage (`summ48b`, the re-typed `a52audit.hrow`).** It runs on the stored ledgers, which are
proved equal to ours. For each key, the residual of stage k is the domain of stage k+1. The chain
ends empty, except for the three H23 duet keys (12,16,i,i), i ∈ {−2,−3,−5}. Their x = 0 residual
is finished for K[12..14] by `h44finish` (also regenerated) and left to a51radius for K[14..16]:
15 cells, listed in `logs/summ48b.log`.

**Negative controls** (all FAIL):
- `run48b --neg-n`: quadrature order +1 makes the stage unequal.
- `--neg-m 99/100`: kernel budgets ×.99 make it unequal.
- `--neg-em 101/100` on sweep 0,0,12: the kernel record stays equal, but the exact bound turns
  nonneg on 290 corners (max +0.061). The exact scorer is not vacuous.
- `summ48b --neg-drop`: a missing last stage leaves an uncovered key.
- `summ48b --neg-cell`: one cell left uncertified is detected.

### 1.5 z44angle (Z): `ang48.py`

This is an exact rational re-typing of `h43angular` (`sqrtbox`, `cplx`, basis/upper/lower,
`Review`: second, height, certified, plane, dual_bound, mesh, run) and `z44angle.validate`. The
propose branches are omitted.
- All 30 z44_ tables pass.
- `--charts`: `Review.run` on the 6 charts listed in `tmp/h43angular.log` reproduces its 9 counters
  exactly, 6/6.
- `--neg` (all FAIL): every terminal claim ×1.03; one claim ×1.03; one gap +1e6; the plan's dual x
  +0.02.

### 1.6 Global assembly (G): `assemble48.py`

This is `a52audit.audit` re-typed (bulk, short, other, hrow, hside) over all 235 raw ledgers of
both calculations' A and H labels. The A44–A51 and H totals all equal `a:48scores`. On top of it:
- Each last-row zone's length bands partition K[0..16], and inside each band the v segments
  partition [0,25] (63 tilings).
- The grids match the a52domain.md domain table: (3,2) long [−.051,1.101] × short [0,1.334],
  210 cells; (2,3) [.10,.895] × [−.076,1.334], 150; (3,3) [0,.9] × [−.076,1.334], 165; (2,2) long
  [.10,.895], 150.
- The meridian set has 7 + 15 holes, 97 A51 slots.

Negative controls (FAIL): one A49.3 record dropped; one A51 hole moved to a long cell starting at 0.

What `assemble48` does **not** show:
- that the zone list (L8 cases) exhausts the geometry. That is lf48d G4/G6 (P).
- the (2,2) short grid and Z43–Z45 coverage. Those are lf48's.

## 3. Replay

Set up once (paths as used here):

    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
    W=<scratch>/lf48b_work                          # mkdir -p $W/run
    export LF57_CACHE=$W/cache
    Z=<archive dir>/proof-data.zip
    L=research/closeout/paths/lonefacet_reproof   # lflib (absolute path in practice)
    P=<repo>/research/closeout/paths/lf48b
    PY="<numpy venv>/bin/python -BEs -I"
    cd /tmp

| log | command |
|---|---|
| (tables) | `$PY $P/mktab48b.py $LF57_CACHE` (lib57's own table builder, once) |
| `logs/run/<fam>.<arg>.jsonl/.out` (67) | `$PY $P/run48b.py $Z $L $W/run/<fam>.<arg>.jsonl <fam> <arg>` for: sweep 0,12,16 / 0,0,12 (and z = 40, 80); outside z,−2 / z,−3; vertical z; reverse z,0/1/2; duet z,i and twin z,i for i = 0..−6; finish all (`W=... PY=... Z=... full48b.sh a` and `... b` do exactly this, resumably) |
| `logs/summ48b.log` | `$PY $P/summ48b.py $Z $W/run` |
| `logs/summ48b_neg_drop.log`, `_neg_cell.log` | same with `--neg-drop` / `--neg-cell` |
| `logs/neg_n.*`, `neg_m.*`, `neg_em.*` | `$PY $P/run48b.py $Z $L neg_n.jsonl vertical 0 --stages 1 --neg-n`; `... vertical 0 --stages 1 --neg-m 99/100`; `... sweep 0,0,12 --stages 1 --neg-em 101/100` |
| `logs/ang48.jsonl/.out` | `python3 -IB $P/ang48.py $Z ang.jsonl` |
| `logs/ang48_charts.*`, `ang48_neg.*` | same with `--charts` / `--neg` |
| `logs/m41.jsonl/.out` | `python3 -IB $P/m41.py m41.jsonl` (≈ 5 min) |
| `logs/m41_neg.jsonl/.out` | `python3 -IB $P/m41.py m41_neg.jsonl --neg` (≈ 25 min) |
| `logs/m41_explore.log` | `python3 -IB $P/explore41a.py`, `explore41b.py`, `explore41c.py` (exploratory boxes with the m41 classes; observation only; explore41c was stopped after its first box) |
| `logs/guard44.log`, `guard44_strict.log` | `python3 -IB $P/guard44.py [--strict]` |
| `logs/guard44_neg_{rows,T,S,front}.log` | `python3 -IB $P/guard44.py --neg rows|T|S|front` |
| `logs/outer43.*`, `outer43_neg.*` | `python3 -IB $P/outer48.py $Z outer43.jsonl [--neg]` |
| `logs/outer44.*`, `outer44_neg.*` | `python3 -IB $P/outer48.py $Z outer44.jsonl --l3 [--neg]` |
| `logs/assemble.log`, `assemble_neg_{drop,wide}.log` | `$PY $P/assemble48.py $Z [--neg-drop|--neg-wide]` |

Run times (this machine): item H Σ per-job time ≈ 20 min (wall time under 2 h on 2 lanes, including
loading); m41 5 min; m41 --neg 25 min; ang48 32 s; guard44 1 s; outer48 1 s; assemble48 8 s.

## 4. Files

- `h48.py`: H-family kernel, configurations, exact bound.
- `run48b.py`: per-family drivers (re-typed batches).
- `summ48b.py`: hrow totals and coverage.
- `w48b.py`: weights; a copy of lf48 `w48.py` with `'choice'` added.
- `m41.py`: z41M/z41N port plus the z43radius/a51radius drivers.
- `guard44.py`: h44guard / h44guard2.
- `ang48.py`: h43angular Review plus z44angle.validate.
- `review44.py`: h44angular Review44 for verify.
- `outer48.py`: h43outer / h44outer verify.
- `assemble48.py`: a52audit audit plus tilings.
- `explore41{a,b,c}.py`: exploratory boxes for §1.1; `mktab48b.py`: builds the lib57 table cache; `full48b.sh`: the two resumable H lanes.
- `logs/`: all of the above; `SHA256SUMS`.

Libraries reused unchanged by import: `../lf57/lib57.py` and `../lonefacet_reproof/lflib.py`.
