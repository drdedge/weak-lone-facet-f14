# tiemerge: the merged census tie ledger

This table supports claim C8.

**Result: 12,486 trees, 12,483 YES, 3 LIVE, 0 NO** (`tie_status_merged.tsv`,
SHA-256 `92289ea8b423daded31f90b93f0f32403c05eaf92532f57bb22be236655be09c`).

| source | trees | basis |
|---|---|---|
| `../censusties/tie_status.tsv` (YES rows) | 12,414 | unchanged; basis column copied |
| `../replay67/tie_status_update.tsv` | 67 | the YES-A trees, replayed to YES (audit record item 55); reader and margin copied |
| `../ties5888` | 2 | T5888 (2+10) and T6597 (3+9), excluded at ties (item 51) |
| live arms | 3 | T7077 (4+8), T7509 (5+7), T7719 (6+6): status LIVE, closed (or not) by the preprint route (`nonstrict13` + the Lone Facet records), not by the census |

"YES" means: excluded under the weak convention (boundary contact unstable, links ≥ 1, a residual tie unstable).

The inputs are not edited; this file supersedes them as the census ledger. `merge.py` asserts every
count before it writes: 12,486 distinct trees; exactly 67 YES-A, each matched by one YES row of the
update; exactly the five UNKNOWN trees {5888, 6597, 7077, 7509, 7719}; output 12,483 YES + 3 LIVE.
Any other input makes it stop without writing.

## Reproduction

The historical input tables used by merge.py are outside this distribution. The merged table and its checksum are provided for inspection.
