# Closeout and historical diagnostics (`rust66_s66p_tail`)

## GCP partition checkpoint

The mixed section proof covers all physical parents. The accepted mixed proof uses 8,179 direct parents and 13 individual shear trees. The replay has verified 3473 of 4096 partitions for g0a and 3516 of 4096 for g0b. See the [first log](logs/c27up_g0a_tri2-parts-gcp.log) and [second log](logs/c27up_g0b_tri2-parts-gcp.log). The unpartitioned GCP runs stopped before completion after the mixed result was accepted. Earlier Windows observations below are historical.

Direct coverage is 8179 of 8192 partitions including 1190 from local commit `f65d3afe5`. The two local logs concatenate those committed records in numeric order. Source identity, manifest digests, membership, exact closed boxes and tree counts were verified. The 413 refined children are checked at depth 18. A complete set of 64 can replace a missing parent after adding 63 internal nodes. No partition was counted twice.

The [local assignment](logs/local-assignment-gcp.log) reserved 1,192 partitions separately from GCP.

## Historical record before the mixed closeout
All runs below used `rustc --edition 2021 -O -C overflow-checks=yes` with exact `i128`/`U256` integer arithmetic (`S = 2^40`, `BSCALE = 2^48`), strict outward rounding, strict inequalities (`gap > 0`), and dynamic 24-core work-stealing over closed boxes.

## 1. `c26up_g0` (`cov4`, `gamma in [-1, -3/4]`) — **SUPERSEDED by `c26up_g0_f5` (PASS)**

- Historical `cov4` run ([`logs/c26up_g0.log`](logs/c26up_g0.log)): **FAIL** (`fail_reason: min_width`) in `60.451s`, `nodes 6852698 | leaves 3426113` (`113342 n/s`, `min_gap 3.137757e-10`, `csum a8261dd7c3c38352`).
- Unresolved box (width `< 1e-7`):
  `[(0.2499949336051941, 0.24999499320983887), (0.7372199296951294, 0.7372199892997742), (0.43843066692352295, 0.4384307265281677), (0.8081081509590149, 0.8081082105636597), (-0.9743042588233948, -0.97430419921875)]`.
- Cross-check against reference Python `research/closeout/paths/lf66d/cov4.py` on the enclosing rational box also returned `FAIL nodes 2` (genuine `cov4` kernel hole near `gamma = -0.9743`).
- **Resolution:** After `cov4b_review` (`AGREE`) cleared `F5B3 = Fifth(2, 96)` for `c26up`, **`c26up_g0_f5`** ([`logs/c26up_g0_f5.log`](logs/c26up_g0_f5.log)) **PASSED** in `31.196s` with `nodes 1,013,401 | leaves 506,701 | f5: 191,960 | min_gap 1.142863e-6 | csum 20f395fcb3fdd4f1`. Together with `c26up_g1..g7`, **`c26up` is now closed across all of `gamma in [-1, 1]`**.

## 2. `c27up_g0a` (`cov4`, `gamma in [-1, -49/50]`) — `max_nodes = 80,000,000` (open)

- Log: [`logs/c27up_g0a.log`](logs/c27up_g0a.log)
- Status: **FAIL** (`fail_reason: max_nodes`) in `773.516s`
- Progress: `nodes 80003673 | leaves 40001582` (`103432 n/s`, `min_gap 1.100489e-10`, `csum 3957408a361fad34`)
- Leaves: `{prefix_A: 34, radius_A: 532152, inclined: 21, plane_A: 39433439, plane_B: 35936}`
- Unresolved box (width `~1.5e-5`, NOT at `min_width`):
  `[(0.320098876953125, 0.3201141357421875), (0.77764892578125, 0.7776641845703125), (0.5654040344238176, 0.565425170898429), (0.9921142578124922, 0.9921264648437429), (-0.9800781249999986, -0.9799999999999969)]`
- Follow-up queued: `c27up_g0a_tri2` (already wired in `src/main.rs` using `cov4b`, `Fifth(1,4) + Fifth(3,96)`, `--tri2`, `COV4B_ALPHAS_FAST`).

## 3. `c27up_g0b` / `c27up_g0b_tri2` (`cov4b`, `gamma in [-49/50, -4/5]`, `Fifth(1,4)` + `Fifth(3,96)`) — incomplete

- Baseline `c27up_g0b` ([`logs/c27up_g0b.log`](logs/c27up_g0b.log)): stopped cleanly at the initial 15-minute ceiling (`918.1s`, `nodes 14530797 | leaves 7265183 | q~192 | 15827 n/s`), no `min_width` hit.
- Hoisted + `--tri2` run `c27up_g0b_tri2` ([`logs/c27up_g0b_tri2.log`](logs/c27up_g0b_tri2.log)): started cleanly (~`26.8k n/s` early, `16.4k n/s` sustained) and logged progress through **`2271.6s`** (`nodes 37,244,909 | leaves 18,622,235 | q~196 | 16396 n/s`, no `min_width` hit and no panic text), after which its process terminated unexpectedly before printing a completion summary.
- Follow-up: re-run `c27up_g0b_tri2` (and `c27up_g0a_tri2`) once the 24 cores are free; consider splitting `gamma` in `[-49/50, -4/5]` into smaller sub-slices (e.g. `[-49/50, -9/10]`, `[-9/10, -4/5]` or finer) so each slice completes and checkpoints independently.

## 4. Historical Note: `controls` & Device Guard `4551` (resolved)

- An intermediate rebuild after updating control #7 from `ctl_l22_22_nocorr` to `ctl_l22_33_nocorr` briefly encountered Windows Device Guard `4551`.
- The subsequent clean compile (`rust66_s66p_tail_prep.exe`) ran without issue and passed `fifth_controls` (`rc=0`), `c27up_check` (`rc=0`), `controls` (`rc=0`, all 8 negative controls caught including `ctl_l22_33_nocorr` failing at `min_width` in `0.181s`), and `c26up_g0_f5` (`rc=0`).
