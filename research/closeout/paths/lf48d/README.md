# lf48d: proof check of the 4+8 cutoffs and domains (CLAIMS_LEDGER S48g)

Scope: K. Jiang, *The Lone Facet Theorem* (Zenodo 10.5281/zenodo.25196536), 4+8 tree T7077,
`arms.tex` §"Four and eight" (arms:1848-2392), the cutoff rule `pr:2278-2287`, and the archive
notes `a52domain.md`, `a43domain.md`, `h43angular.md`, `h44short.md`, `z44energy.md`, `z41final.md`.
Sources were read as data only:
- `Lone_Facet_sources.zip` (SHA-256 fe3381ae1d89…);
- `proof-data.zip` (1896f8d1…, verified).

Nothing from the archives was executed, imported or compiled. The H32/H23/H33 ledgers, angle
tables and meridian exclusions belong to `lf48b` and S48i and are not repeated here. The full
write-up is **PROOF.md**.

Labels: **E** replayed exactly here; **P** proof-checked; **A** taken as stated.

## Verdicts

| # | Item (text) | Verdict | Label | Where |
|---|---|---|---|---|
| G1 | Two-cutoff lemma: assigned row valid for `t ≤ A(1−ℓ)`, unassigned for `t ≤ A`; sign one may run to `min(A, T(1−ℓ))` and omit the row from its axis; the correction comes from sign zero (arms:2301-2320) | **P-WITH-FIX** (wording F1) | P; identities E | PROOF §1; `tail48` T1 |
| G2 | The device as programmed: `a49group/a49joint/a51pair.weights` and `a49weights.plan` polygons, A48 `h44wall` | **P** (code read as text) | P | PROOF §2 |
| G3 | Same-side tail `v ≥ 18`: "direct derivative bound 2.03 / 2.026, intercept at 18" (arms:2255-2258) | **P** (inputs A) | derivative and gap data E; scaling E; table certification A (S48i) | PROOF §3; T3, T4 |
| G4 | Reversed L8: envelope rows to time 2.03, intersections, convex combination, tails, terminal ray (2.03, 1.20), zones `v ≤ 1 / [1,3] / ≥ 3`, a49joint walls, excess .846570 / 1.342012 (arms:2261-2297) | **P** | geometry E; L2 envelope validity E (lf48 G1); L3 envelope (`h44guard`) A | PROOF §4; T2, T5 |
| G5 | Other cutoffs: 2.32, L7 2.25, `T = min(2.32, ⌊2250κ⌋/1000)`, left tails (arms:2214-2216, 2232; a43domain.md) | **P** | scaling E; derivative values A (tables) | PROOF §5; T3 |
| G6 | Domain reduction, analytic steps (prefix, two-meridian ends, 2/3 balls, `C_3(−.8)`, temporary fourth pivot ranges, return to L3, domain table, `k ∈ [1, 1.285]`, S3 length start) (arms:1848-2056) | **P** | 48 finite claims E (`dom48`) | PROOF §6 |
| G7 | Domain reduction, computer exclusions: z41prefix/short, two-meridian runs, z41MN, azimuth theorem (s < .316/.300/.316/.282), z41extension, z41lower, h42M/h42Q, h42N/h42R, h42radius/bridge | **A** | stored outputs agree with the text, E at data level (`logs48`) | README §G7 |
| G8 | The records cover what the reduction leaves (first calculation, at cell level) | **E**, modulo the meridian holes (S48i) | E | PROOF §7; `cover48` |
| G9 | Ties and strictness | **P** (wording F3) | P | PROOF §8 |

**No GAP found.** No step fails, and every finite numerical claim we tested holds exactly. The thin
margins are:
- `a_3^S` bound .779346 < .78 at cot −.076;
- `a_3^L` bound .799784 < .80 at cot −.313;
- `a_4^L` bound .797856 < .8 at cot −.20;
- min L3 tail derivative 2.026295 ≥ 2.026.

**Proposed ledger change:** S48g A → **P**. The analytic glue and the cutoff devices are proved,
the finite constants are E, and the coverage is E. The computer exclusions G7 stay A. They are
not part of the cutoff logic; we suggest a new row (see "What remains").

Fixes (wording only; nothing changes in any record):
- **F1** (arms:2301-2320): state the sign-zero trial domain `t ≤ min(A,T)(1−ℓ)` and `0 ≤ ℓ ≤ 1`.
  State that `A` is normalized and the physical cutoff is `⌊1000·A·κ⌋/1000` with `κ = K[l] ≤ k_L`
  (nsreview §1.9(1) asked for this).
- **F2** (arms:2257): the programs use the certified per-table derivative (≥ 2.032170 for L2,
  ≥ 2.026295 for L3; A48 also uses 2.14 where the table allows). The text's 2.03 / 2.026 are the
  minima.
- **F3** (arms:99-102): the 4+8 argument needs only weak comparisons (as `a52domain.md` states),
  so "strict comparisons" can be dropped. This matters for the ties-as-unstable convention.

## G1–G6 in brief

- **G1.** Two exact identities (proved on {0,1,2}⁹ in T1) show that each difference is a sum of
  products of factors that are nonnegative under the hypotheses. Both cutoffs are closed. The
  only strict hypothesis is `I_0 > H`; it makes L8 a non-reference row, so a global reflection
  can put it on sign zero and the sign-one axis may omit it. Four negative controls fail as they
  should.
- **G2.** Sign zero uses `cut = T = small`. Sign one uses `cut = large` with the wall `t ≤ small`.
  The sign-one axis runs to `large` without the positive-gap L8 row; the sign-zero all-row axis
  runs to `small`. `small·10⁶ ≤ end·K[l]` is asserted.
- **G3.** The direct bound is affine in `v` at fixed `(b, z)`, so `I/k ≥ top + slope·(v−18)` for
  `v ≥ 18`. Over 30 L2 and 42 L3 boxes, min slope is 2.032170 / 2.026295 and min `top − ref` is
  33.46 / 33.74 (exact, from the stored JSON). All 20 880 A48 records satisfy
  `cap·K[l] ≥ 1000t`.
- **G4.** The breakpoints are 1/2, 1, 3/2, 9/5, 39/20, 2 (L2) and 1/2, 25/24, 26/15, 37/20,
  39/20, 2 (L3). The last row hits (2.03, 1.20). Between slopes the interpolated row bounds the
  true row for all `t`. Only the `v ≥ 8` ray needs the cutoff 2.03κ, which is §1 with `v_0 = 8`.
  Our exact `3.54 − 1.285·max ref` is 0.84657061 (S2) and 1.34201264 (S3), the paper's numbers.
- **G5.** The single-cutoff rule (pr:2278-2287 (iii)) gives the 2.32 / 2.25 rules. `T` reaches 2.32
  from node 1.035, and `2.25·1.095 > 2.32`. Left tail: `I/k ≥ 1/(R_2|K|)`. Zero-row walls are
  above every cutoff (J10, E).
- **G6.** See the table in PROOF §6: thirteen steps, each re-derived, with 48 interval checks and
  three negative controls.

## G7: the computer exclusions (A)

These parts of "why the rest is excluded" are numerical meridian, section-ratio or two-sided tests
in C/Python kernels. They are not re-implemented here:

| test | excludes | where |
|---|---|---|
| `z41prefix`, `z41short` | prefix bounds | arms:1882-1905 |
| two-meridian runs (z41A–J) | `−.334 ≤ d_2^L ≤ .10`; `a_i^L ∈ [.616, .78]` | arms:1906-1913 |
| `h42radius`/`h42bridge` | the 2/3 cutoff implications | arms:1914-1943 |
| `z41MN` and the K/O azimuth theorem (`z41final.md`) | `s ≥` .316/.300/.316/.282 | — |
| `z41extension` | `.316 ≤ s ≤ .5` for `2/3 ≤ d_3^L < .74` | — |
| `z41lower` | negative `d_3^L` | — |
| `h42M`/`h42Q` | the temporary fourth pivot `L_4` | — |

Data-level checks (`logs48`, 10/10):
- the stored `h42M`/`h42Q` logs reproduce the paper's sums of lower bounds: 373, 293, 1229, 210
  and 6, 322, 209, 1781, all > 0;
- `z41lower`'s boxes are `[−.300, −.05]` (S2) and `[−.300, 0]` (S3), with transverse `[−1, −.5]`;
- `z41extension`'s pass segments tile `s ∈ [.316, .5]` for both kernels and both scale orders.

lfread item 11 and S48f (P) read `z41extension` and `z41K5`.

## G8: coverage

From lf48's 561 680 regenerated records, every cell of the reduced domain is covered for
`k_L ∈ [1, 1.285]`. A cell is (4 pivot pairs) × (3 z bands) × (L8 case: low/head/mid, main,
top, rev0, rev1, rev2) × (slope cell) × (b_L cell) × (b_S cell). The exceptions are the two
meridian hole sets:
- 5 400 cell-slots with `k_L ≥ 1.165`, `b_L ≤ .30` (L2S2, `z43radius`);
- 7 archive entries (97 cell-slots) with `k_L ≥ 1.165`, `b_L ∈ [.10, .20]` (L2S3, `a51radius`),
  "seven trial boxes" as in arms:2371.

Short lengths are covered inside every record: all 17 nodes, or from the S3 start node proved in
G6/D12. Negative control: dropping one A49.2 length band uncovers 450 cells.

**Consequence for S48h/S48j.** The first calculation, with the two meridian supplements (S48i),
already covers the whole reduced 4+8 domain. The text treats the two calculations as independent
(arms:2328-2343; `a52domain.md` "A 组和另一组使用各自的积分计算、分组和覆盖程序"). So the
second calculation (Z43–Z45 and H32/H23/H33, S48h) is a redundant cross-check and is **not needed
for the verdict**. S48j can be relabelled E for the first calculation at the cell level. This is
the historical assessment: it changes no record.

## Replay

One core, from `/tmp`, `OMP/OPENBLAS/MKL_NUM_THREADS=1`. Stdlib only, with `python3 -IB`.

```
ZIP=<proof-data.zip>; P=research/closeout/paths
python3 -IB $P/lf48d/tail48.py  $ZIP $P/lf48 --neg   > logs/tail48.log      # 49 checks, 3 s
python3 -IB $P/lf48d/dom48.py   --neg                > logs/dom48.log       # 48 checks, about 4 min
python3 -IB $P/lf48d/cover48.py $ZIP $P/lf48         > logs/cover48.log     # 11 checks, about 30 s
python3 -IB $P/lf48d/cover48.py $ZIP $P/lf48 --neg   > logs/cover48_neg.log # negative control: 2 FAIL expected
python3 -IB $P/lf48d/logs48.py  $ZIP                 > logs/logs48.log      # 10 checks
```

`cover48` and `tail48` T4 read lf48's `logs/first_records.tsv.gz` (SHA-256 206c89a8…). Results:
- `tail48` 49/49;
- `dom48` 48/48;
- `cover48` 11/11;
- `logs48` 10/10;
- `cover48 --neg` fails 2 checks, as intended.

## Files

`tail48.py`, `dom48.py`, `cover48.py`, `logs48.py`, `PROOF.md`, `logs/`, `SHA256SUMS`.
