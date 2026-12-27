# replay67: replay of the 67 YES-A trees

Written 19 December 2026. Everything ran from a clean copy of the development tree under `/tmp/r67`.

> **About this note.** A working review, kept as the record of a check. Commit names refer to the development history,
> not to this repository, and the readers under `research/f13_final` are not part of this release. Where the note calls
> something open or taken as stated, the current status is the one in `../publish_ready/CLAIMS_LEDGER.md`.

Labels: **E** = replayed here and matched; **P** = read here.

## Bottom line

* **All 67 trees move from YES-A to YES** (`tie_status_update.tsv`): #177 29/29, #185 18/18, #192 20/20.
  No tree is REPLAY-FAILED. No tree is NOT-COVERED by a reader.
* Every reader that has a committed transcript reproduced it **byte for byte** (or, where the transcript holds timings, identically
  apart from the timing numbers). All 161 #192 jobs, the 19 #177 readers, the 13 #185 reader groups and the C++/Rust builds exited 0.
* **No reader needs its comparison changed for ties (E/P).** Every exclusion ends in a strict integer inequality after outward
  rounding, evaluated on closed boxes that share their split points. Smallest printed or recorded surpluses are all positive integers
  (§6). The smallest are exactly 1 unit, in the T11533 and T12119/T12342 readers; 1 is a strict pass, but it is the tightest
  place in the whole 67-tree set.
* Residual caveats (§7), none of which changes a status: (a) no #177 4+7 reader prints the tree ids, so that attribution rests on
  the programme's prose, checked here against the ledger; (b) 32 of the 161 #192 jobs (19 `signed.py` bands, 8 `bend*.py`, and five others) have no byte transcript
  committed, only PASS lines, so for them "matched" means exit 0 plus the reader's own `assert surplus>0`.

## 1. Mapping: tree to reader (`tree_reader_map.tsv`, `attach_map.py`)

IDs `P01..P20` (stage #177), `M01..M13` (#185) and `J000..J160` (#192, rows of `replay_results.tsv`) are used below.
`attach_map.py` (stdlib; reads `programme/ledger.json`) prints, for the 22 trees of the 3+8, 4+7 and 5+6 rows, the attachment label
and the depth of the extra leaf, and confirms that the covered label sets equal the ledger's `programme_exclusions[13]` lists.

### #177 (29 trees; `consolidation/CANDIDATE_177.md`, `programme/README.md`)

| Trees | Route | Readers that exclude them (all replayed) |
|---|---|---|
| 2551, 6426, 6530, 6569, 6586, 6592, 6843 | 3+8 main profile, attachments 0,1,4,5,6,7,8 | `replay.py primary` (split38/verify.py, low/separate.py, smallnorm) P01; `replay.py audit` (audit38/audit.py main) P02; `audit38/audit.py main` P05; `check38_scope.py` P07; `check38_replay.py` P08; templates P06 |
| 6961, 6595 | 3+8 attachments 2 and 9 | `split38/verify_extensions.py` P03 (prints "Excluded F13 6961 / 6595"); `audit38/audit.py extensions` P04; P07, P08, P06 |
| 2743, 7010, 7049, 7066, 7072, 7269, 7413 | 4+7, attachments 0,1,2,5,6,7,8 | `replay.py primary` (split38/proof47.py, low, smallnorm) P01; `replay.py audit` (audit38/audit47.py) P02, P10; `interface47.py` P09 |
| 2923, 7481, 7653 | 5+6 plus free depth two, attachments 0,1,6 | `replay.py primary` (central/verify.py, general/verify.py) P01; `replay.py audit` (central/audit.py, dp-audit/replay.py 5) P02, P19; `audit38/check56.py` P11 (prints `5+6 plus free depth two [(12,2923),(13,2923),(13,7481),(13,7653)]`) |
| 5455, 5717, 5821, 5860, 5877 | other height-nine, axial | `other/verify.py` P12; `rotation/check9.py` P15 (names all nine) |
| 4622, 4709, 9418 | other, angular | P12, `other/check_angles.py` P13, P15 |
| 9195 | other, advance | P12, `other/check_shift.py` P14, P15 |
| 5887 | terminal siblings | `twins/verify.py` P16, `twins/audit.py` P17 |

All 29 are checked against `ledger.py` / `audit_ledger.py` (P18: label sets, strict-row counts 2,511 + 376 + 377).
`rotation/run_forks.sh`, `run_lower.sh` and `fork_check.py`, `lower_check.py` (the "C++ fork/lower checks") were also run and match
(§3). Per `CANDIDATE_177.md` ("Additional inherited steps") and `rotation/README.md` they serve the 15-facet rotational claim and the T7719
chain, and none of the 29 per-tree exclusions in the programme table cites them (P).

### #185 (18 trees; `minimum13/CURRENT.md` "Whole trees credited here", `minimum13/replay.sh`)

| Tree(s) | Reader group (replay.sh group) |
|---|---|
| 3813 | M03 `transfer/early_replay` (pivots) |
| 6254 | M04 `transfer/verify` + `audit` + `mutations` (pivots) |
| 4399 | M05 `transfer/verify4399` + `audit4399` + `mutation4399` (pivots) |
| 6596 | M01 `siblings/verify` (tip1), M02 `siblings/independent 2 4 5 short 3` (tip2) |
| 4764, 9560 | M12 `siblings/height10/{replay,check,mutations}` + `siblings/scope` (paths) |
| 5522 / 4443 | M06 `three/check` / M07 `three/check4443` (pivots) |
| 5566, 5602, 9239, 9275 | M08 `three/{tall,read_low,audit_low,test_low}` (pivots) |
| 5763, 12199 / 12163 | M09 `more/check_high` + `more/check_low 542 32 33` (class 4 / class 3) (pivots) |
| 11721 | M10 `more/reuse` (pivots) |
| 4001 | M11 `transfer/rotate/{ends,check 2,one primary 3,one audit 3,mutation 2,mutation 3}` (rotate) + M10 |
| 9994 | M13 `siblings/next10/{replay,independent,mutations}` (paths) |

The groups `research`, `sibling-region` and `ledger` of `replay.sh` do not exclude any of the 18 and were not run.

### #192 (20 trees; note readers listed in each note's Replay block and `README.md` "Replay and continuation")

| Note | Trees | Jobs in `replay_results.tsv` |
|---|---|---|
| `FIVE.md` | 7504, 7507, 7716, 7704, 7498 | J000-J013: forks/low, low_audit, fringe pen, audit_fringe pen, programme/central verify+audit (pin 185), forks+paths controls, `walk.py` 6 3 / 6 4 / 5 3, `audit_fork.py` ×3 |
| `turns/T7075.md` | 7075 | `turns/replay7075.py` (runs exterior low/short/high, audit low/high, small primary/audit) |
| `T7718.md` | 7718 | fringe any, audit_fringe full, `ring.py 56`, `lifting/audit_ring`, `sections/ring_audit`, `receipts.py 5 --replay`, `paths/receipts.py 5 --replay` + FIVE low/fringe |
| `turns/T7076.md` | 7076 | exterior short/high, small_terminal 7076, `replay7076.py`, `forks/expanded.py` ×3, `paths/audit_47.py` ×3 |
| `forks/T7461.md` | 7461 | `quota.py` ×8, `high47`, `small_terminal 7461`, `low7461`, `quota_audit`, `check7461` ×3, `inherited` |
| `T7508.md` | 7508 | `short.py` ×3, `joint.py`, `lifting/strong`, `lifting/ordinary`, `construct/review7508`, `receipts.py 6 --replay`, `paths/receipts.py 6 --replay` + low/fringe |
| `CROSSING.md` | 4765, 11362 | `signed.py` 19 modes, `signed.py stem 2 4/5`, `construct/late 650`, `construct/stem 2`; linked notes: `paths/chart.py` ×3, `physical_control`, `cover`, `scan`, `narrow`, `prices_anchor` ×4, `pair_anchor`, `reach 4/5`, `late_direct`, `audit_47` ×4, `switch3` ×3 (T11362) |
| `forks/STEM.md` | 9561 (and 11362) | `stem_direct 1/2`, `stem_repair 2 4/5`, `first_menu 4/5`, `construct/stem_one 4/5`, `construct/stem 1`, `boundaries check`, `earlier 4/5`, `switch3` |
| `T12485.md` | 12485 | `paths/shift`, `shift_late`, `opposition`, `bend.py`, `bend_menu` ×7, `paths/sixth`, `forks/shifted`, `shifted_six`, `sixth_check` + the CROSSING readers (the note says "replay CROSSING first") |
| `forks/PAIR.md` | 11533 | `stem_side`, `stem_pair 5 10 9 8 7 6`, `pair_menu 4/5`, `construct/side`, `branch_check`, `construct/fork3` + `switch3` (depth-three test) |
| `paths/TRUNKS.md` | 12119, 12342 | `paths/trunk`, `trunk_early`, `common_stem 10 9 5 6 7 8`; `construct/TRUNK.md`: `make_lower`, `trunk 7 [extra]`, `stages` ×4, `low_trunk`, `later34`, `speed` ×2 |
| `FOUR.md`, `paths/TRANSFER.md`, `construct/TRANSFER.md` | 10271, 10463, 10643 | pin-185 `programme/replay.py primary`, `replay.py audit`, `rounding.py`; `extension.py`; `paths/axis_walk`, `transfer`, `transfer_inputs`; `construct/tilt` ×2, `pivot`, `compensate` |

The exact per-tree job lists are in `tie_status_update.tsv` (column `reader`; `J###` = row of `replay_results.tsv`) and
`tree_reader_map.tsv`. Jobs are deduplicated: a job listed under several notes ran once. 161 distinct jobs in total.

## 2. Build and replay log

* Clean copy of the development tree under `/tmp/r67`, with the pinned inputs that `research/f13_final/prepare.py` materialises
  under `/tmp/pins`. Neither is part of this release.
* Build: `python3.12 -IBS build.py --jobs 2` in `/tmp/r67/research/f13_final`: **136 s**, exit 0. It runs `rustc --edition 2021 -C overflow-checks=yes -O`
  on the Rust readers (no crates, so no network and no `cargo` needed) and `g++ -std=c++20 -O3` on the five C++ files
  (`forks/branch cross envelope pressure row`). The `-ftrapv`/sanitiser C++ in `halfturn/*` is compiled by its own `replay.py`.
* Toolchain: CPython **3.12.3** (`/usr/bin/python3.12`; `replay.py` and `replay.sh` demand 3.12), g++ 13.3.0 (Ubuntu 24.04), rustc/cargo 1.97.0,
  Linux 6.18, Intel Xeon @ 2.30 GHz, 4 vCPU under load, so the runtimes are inflated.
  The committed transcripts were produced with CPython 3.12.14 and Debian g++ 14.2 / Windows clang++; nothing in the outputs depended on it.
* Env for every run: `OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=1`; numpy not needed. `python3` was shimmed to 3.12 via a
  PATH entry for the shell scripts (`replay.sh`, `run_forks.sh`). Flags `-X utf8 -IBS` for #192 (as `rerun.py` does), `-IBS` for #177/#185.
* Read-only on the repo: all outputs went to `/tmp/r67out`; no `__pycache__` (`-B`).
* Wall time of the whole exercise about 2 h 15 min with up to 8 processes in parallel. Sum of per-job seconds: #192 30,143 s; #177 about 3,500 s; #185 1,045 s.
* `paths/scan.py` and `narrow.py` need `-BS`, not `-IBS`, because `-I` hides `cover.py`.

## 3. Per-reader results: #177 (cwd `monostable-9-through-13/programme`; all exit 0)

| ID | Command | s (contended) | Committed transcript | Result | Smallest margin |
|---|---|---:|---|---|---|
| P01 | `replay.py primary` | 418 | `logs/primary.txt` | byte-identical, `PASS 4766/4766` | 5+6 central min scaled margin **7,584,894,407 / 64e9** (printed) |
| P02 | `replay.py audit` | 855 | `logs/audit.txt` | byte-identical | audit min surplus **118,534,423,046** (printed) |
| P03 | `split38/verify_extensions.py` | 82 | `split38/extension-replay.log` | byte-identical (`Excluded F13 6961`, `6595`) | harness: min D2 surplus 13,503 units (rel 1.5e-8) |
| P04 | `audit38/audit.py extensions` | 233 | `audit38/extensions.log` | byte-identical | n/p |
| P05 | `audit38/audit.py main` | 80 | `audit38/main.log` | byte-identical | n/p |
| P06 | `audit38/audit.py templates` | 0.5 | `audit38/templates.log` | byte-identical | structural |
| P07 | `rotation/check38_scope.py` | 0.06 | `rotation/check38_scope.txt` | byte-identical | structural |
| P08 | `rotation/check38_replay.py` | ~515 | `rotation/check38_replay.txt` | identical except printed ns timings | drives P03-P05 + mutations |
| P09 | `rotation/interface47.py` | 0.06 | `rotation/interface47.log` | byte-identical | structural |
| P10 | `audit38/audit47.py` | 65 | `audit38/audit47.log` | byte-identical | n/p |
| P11 | `audit38/check56.py` | 2.1 | `audit38/check56.log` | byte-identical | structural |
| P12 | `other/verify.py` | 151 | `other/verify.txt` | byte-identical, 17 controls | harness: min D1 56,510,113 (rel 1.0e-4); S2 51,923 (rel 3.2e-7) |
| P13 | `other/check_angles.py` | 31 | `other/angles_checked.txt` | byte-identical | harness: D1 56,090,929 (rel 8.4e-5) |
| P14 | `other/check_shift.py` | 18 | `other/shift_checked.txt` | byte-identical | harness: D1 1,103,216 (rel 2.0e-6) |
| P15 | `rotation/check9.py` | 0.2 | `rotation/check9-scope.txt` | byte-identical (names all nine) | rational `1331/4096 < 1/3` |
| P16 | `twins/verify.py` | 131 | `twins/verify.log` | byte-identical | harness: S2 1,011 units (rel 7.0e-9); D1 61,538 |
| P17 | `twins/audit.py` | ~880 | `twins/audit.log` | byte-identical | n/p |
| P18 | `ledger.py`, `audit_ledger.py` | 1.7 | `ledger.json` self-check | pass (43 survivors, 3,264 strict rows) | bookkeeping |
| P19 | `dp-audit/replay.py 5` | 32 | `dp-audit/replay.log` | byte-identical | n/p |
| P20 | `rounding.py` | 39 | `logs/rounding.txt` | byte-identical (122,880 bins) | n/a |
| - | `rotation/run_forks.sh` | 116 | `rotation/forks.log` | identical after the two version lines (Python 3.12.14 / Debian c++ 14.2 in the committed one) | `worst 1000023..1000045` ratios, all > 1 |
| - | `rotation/run_lower.sh` | 127 | `rotation/lower.log` | identical after the two version lines | - |
| - | `fork_check.py`, `lower_check.py` | few | `fork_check.log`, `lower-check.log` | byte-identical | - |

`harness` = `margin_harness67.py` (a copy of the censusties instrumentation, extended; §6). `n/p` = the reader prints no margin and the
harness's regexes do not reach its comparison.

## 4. Per-reader results: #185 (`bash replay.sh <group>`; each `PASS` line is a `diff -u` of the reader's stdout against its committed `.log`)

| Group | Wall (s) | PASS lines | vs `receipts/<group>.txt` |
|---|---:|---:|---|
| tip1 (`siblings/verify`) | 360 | 1 | identical |
| tip2 (`siblings/independent 2 4 5 short 3`) | 159 | 1 | identical |
| pivots (16 readers incl. `early_replay`, `verify`, `audit`, `verify4399`, `three/*`, `more/*`, `reuse`) | 177 | 16 | identical (trailing space and Python patch version only) |
| rotate (`ends`, `check 2`, `one primary 3`, `one audit 3`, `mutation 2`, `mutation 3`) | 123 | 6 | identical |
| paths (`siblings/scope`, `mutations`, `height10/*`, `next10/*`) | 226 | 8 | identical |

Margins (harness, through the shared `twelve-cleanroom/verify_twelve.py` kernel; units are the kernel's integer sector units):
T3813 min S2 1,932,810; T6254 112,738 (rel 4.3e-7); T4399 5,551,054; T5522 3,613,110; T4443 2,130,564; class 3/4 (T5763, T12199, T12163) 28,841,316;
T11721 160,009,604; T4764/T9560 D1 138,651,124. Not reached by the harness: `read_low`, `siblings/verify`, `next10`, `rotate/check` (T5566, T5602, T9239, T9275, T6596, T9994, T4001).

## 5. #192 results

Rows are in `replay_results.tsv` (`stage=192`). Summary per note (jobs deduplicated across notes):

| Note | Trees | Jobs | Exit 0 | Output = committed transcript (byte/line/mod-timing) | CPU-wall of the jobs (s, contended) | Smallest printed surplus |
|---|---|---:|---:|---:|---:|---|
| FIVE.md | T7504, T7507, T7716, T7704, T7498 | 14 | 14 | 13 | 2216 | 550287027 (J008) |
| turns/T7075.md | T7075 | 1 | 1 | 1 | 1172 | n/p |
| T7718.md | T7718 | 11 | 11 | 10 | 4610 | 1120615173 (J019) |
| turns/T7076.md | T7076 | 10 | 10 | 10 | 2255 | n/p |
| forks/T7461.md | T7461 | 16 | 16 | 16 | 2973 | n/p |
| T7508.md | T7508 | 16 | 16 | 14 | 3985 | 1174675739 (J028) |
| CROSSING.md | T4765, T11362 | 57 | 57 | 37 | 8346 | 15 (J057) |
| forks/STEM.md | T9561 | 20 | 20 | 19 | 4102 | 16 (J092) |
| T12485.md | T12485 | 65 | 65 | 38 | 9647 | 15 (J057) |
| forks/PAIR.md | T11533 | 10 | 10 | 10 | 1548 | 1 (J130) |
| paths/TRUNKS.md | T12119, T12342 | 14 | 14 | 13 | 1208 | 1 (J138) |
| FOUR.md + paths/TRANSFER.md + construct/TRANSFER.md | T10271, T10463, T10643 | 11 | 11 | 10 | 1408 | 118534423046 (J151) |

"Output = committed transcript" counts jobs whose complete stdout equals a committed `.log`/`.txt` (byte-identical, or identical modulo timings, or every line
verbatim in a committed transcript, or `receipts.py --replay`, which asserts equality itself). The other 32 jobs (19 `signed.py` modes, `bend.py` and 7 `bend_menu.py`, `earlier.py 5`,
`make_lower.py`, `extension.py`, `fringe.py pen`, `joint.py`) have no committed byte transcript: the committed evidence is `third35.txt`/`first86.txt` PASS lines.
For them the match is exit 0 plus the reader's own strict assertion (`signed.py:19,49` `assert result['surplus']>0`; each band also ends in `PASS second DP ...`).
"Smallest printed surplus" is the minimum over the numbers each reader prints after `surplus`, `minimum` or `min`, in that reader's own scaled integer units, so
the numbers are not comparable across readers. Highlights that agree with the notes: FIVE walk 6 3 = **550,287,027** and 5 3 = 2,939,265,953 (/64e9, FIVE.md l.81-84);
T7718 menu 1,120,615,173 (T7718.md l.31); T7508 1,174,675,739 and 8,643,897,192 (T7508.md l.94-95); STEM j=6 s=1 820,742, s=2 236,066,025 and j=4 band 16 (STEM.md l.78-84, 153-156); TRUNKS k=4 etc.

## 6. Margins and ties

**Question:** does each reader's exclusion survive a tie, i.e. is it a strictly positive surplus (or strict violation) on closed boxes?

**Comparison forms found, each strict on integers after outward rounding (P, with E for the counts above):**

| Where | Test | Closed boxes |
|---|---|---|
| `twelve-cleanroom/verify_twelve.py:385` | `neg > 8 * pos` (pos rounded up by +1 per sector) | halves `[(l,m),(m,r)]` share the midpoint (l.824) |
| same, `shared()` l.411, l.436 | `sums[-1] > target`; `left + right > need` | - |
| same l.673 | `return total > 0` | - |
| `independent_audit.py:418, 590` | `require(balance > 0)`, `require(net > 0)` | - |
| `programme/split38/verify.py:65` | `neg > target + 8*pos` | `split()` l.74 |
| `split38/proof47.py:104`, `smallnorm/cover.py:59,79`, `central/fringe.py:74` | `stack.extend([(a,m),(m,b)])`, `total>0`, `neg>8*pos` | shared midpoints |
| `programme/general/verify.py:294` | `require(margin>0)` per slice | - |
| `minimum13/transfer/verify.py:23`, `siblings/...` | `visit(l,j..)+visit(j,r..)` | shared split points |
| `f13_final/forks/walk.py:56`, `forks/stem_pair.py` (`gap>0`), `signed.py:19,49` | `req(margin>0)`, `gap>0`, `assert surplus>0` | shared midpoints in the Rust walkers |

Hypothesis side: no reader assumes strict blocking; the weak edge enters as a closed inequality (the shared inputs S1-S14 of `paths/censusties/README.md` §1, re-read for the readers above; nothing new found).
The `check(l<m<r)` at `split38/verify.py:73` is a non-degeneracy guard for subdivision, not a geometric hypothesis.
**Result: no reader's comparison would need to change for ties.** The hazard recorded in censusties (§6.4, a verifier for the tie claim must use `z >= 0`) does not arise: none of these readers forms a pole comparison.

**Recorded minima (all strictly positive):** printed, see §3-§5; instrumented (`margin_harness67.py`, in memory only, regexes for six idioms S1, S2, D1, D2, D3, T1) over passing comparisons:
`split38/verify.py` D2 949,558 (main), 13,503 (extensions); `verify_twelve.py` shared() S2 as low as **705 units (rel 1.8e-9)** in `split38/verify.py`, 1,011 in twins, 9,397 in proof47;
the relative figure is the surplus divided by the target it is compared to, and is a property of the **certificate leaves**, not of the geometry: a tie is a point of a closed leaf and is covered whenever the leaf passes.
**Tightest in absolute integer units:** T11533 (`stem_pair.py` J130 prints `minimum 1` for k = 5, 6, 7, 8), T12119/T12342 (`common_stem.py` J138 `minimum 1` family), T9561 band 16 (`first_menu 4`, STEM.md l.153-156), `signed.py 705` band 15.
These are legitimate strict passes (an outward-rounded integer gap of at least one unit), like `stem10/check` in censusties §3, but they are where a re-derivation or a finer rounding would pay first.

## 7. Findings and caveats

1. **No NOT-COVERED tree.** Each of the 67 appears in a reader's own transcript or in the note's replay list.
2. **#177 4+7 attribution is by prose.** `check56.log` and `check38_scope.txt` name the 5+6 and 3+8 attachments; no 4+7 reader prints 7010, 7049, 7066, 7072, 7269, 7413.
   Their coverage is the profile in `split38/HIGH47.md` ("additional rows through depth two, children of the short second row at depth three, descendants of the long second row through depth five").
   `attach_map.py` confirms from `ledger.json` that the seven trees are 2743 (label 0, new leaf at depth 1), 7269 (label 1, depth 2), 7413 (label 2, depth 3), and 7010, 7049, 7066, 7072 (labels 5-8 on the long arm, new leaves at depths 2-5), i.e. inside that profile; the labels outside it (3, 4, 9, 10, 11) are the trees 7461, 7509, 7075, 7076, 7077, none of which is in the 29. `proof47.py` itself was replayed and is byte-identical; I did not re-derive that its allowances cover those attachment depths (A).
3. **T4765 / T11362 / T9561 attribution** is by the tables in `CROSSING.md` and `STEM.md`; the replay covers every reader named there and in the linked notes (`CHART`, `README`, `PATHS`, `SWITCH`, `REACH`, `LATE`, `construct/STEM`), but not the proofs of the analytic lemmas.
4. **Not replayed (and not needed for these 67):** `minimum13` groups `research`, `sibling-region`, `ledger`; the rest of the ~830 `rerun.py` jobs; `halfturn/*` beyond `run_forks.sh`/`run_lower.sh`.
5. **Not a defect, but worth a note:** the `-I` flag breaks `paths/scan.py` and `narrow.py` (README says `-BS`); `receipts.py N --replay` takes 10-25 min each under load; `bend.py`, `make_lower.py` and `bend_menu.py` print nothing, so their only evidence is exit 0.
6. Replay is computational: same-input, same-output, strict asserts. It does not add an independent derivation of the geometric lemmas (that is item 2 of censusties §6, unchanged).

## Files

| File | What |
|---|---|
| `README.md` | This note. |
| `tie_status_update.tsv` | 67 rows: tree_id, status (YES), reader, receipt_match, min_margin. For the ledger to merge over `censusties/tie_status.tsv`. |
| `tree_reader_map.tsv` | tree_id, stage, our_route, excluding readers. |
| `replay_results.tsv` | One row per reader/job: command, cwd, exit, seconds, receipt comparison, committed transcript, smallest printed margin. |
| `attach_map.py` | Attachment label and depth table for the 22 trees of 3+8, 4+7, 5+6; check against `ledger.json`. |
| `margin_harness67.py` | In-memory margin recorder used for the harness numbers (stdlib; run from /tmp; writes nothing). |
| `scripts/` | The runners used (paths are `/tmp` paths) and `build_tables.py`, which regenerates the TSVs from `/tmp/r67out`. |
| `logs/` | Every raw output: `f13_final_NNN.log` (job NNN), `programme_or_m13_*.out`, `harness_*.err`, timings, raw runner rows. |
