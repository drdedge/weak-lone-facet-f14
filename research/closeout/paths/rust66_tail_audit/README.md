# Linux Audit & Cross-OS Verification: `rust66_s66p_tail`

Independent Linux x86_64 audit and replay of `research/closeout/paths/rust66_s66p_tail/` (`6b7d2509fc44a708cb5364a5be4fc1e616b91c61`).

## Environment

- **Host OS**: Linux x86_64 (Ubuntu 24.04, 4 vCPUs)
- **Compiler**: `rustc 1.100.0 (0ef1bc386 2026-11-09)`
- **Build flags**: `rustc --edition 2021 -O -C overflow-checks=yes` (binaries staged strictly outside repo under `/tmp/rust66_tail_bin/` and `/tmp/rust66_tail_probe/`)
- **Python verifier**: `python3 -IBS` (pure stdlib `int` / `fractions.Fraction`, zero floating point)

## Cross-OS Bit-for-Bit Comparison vs GCP (`6b7d2509`)

| Target | GCP (`24` threads) | Linux (`4` threads) | Match |
|---|---|---|---|
| `l22_32` | `PASS \| nodes 1412871 \| leaves 706436 \| min_gap 6.618184e-7 \| csum 06b8e0d51dddd30e` (`18.392s`) | `PASS \| nodes 1412871 \| leaves 706436 \| min_gap 6.618184e-7 \| csum 06b8e0d51dddd30e` (`445.861s`) | Exact bit-for-bit (incl. `csum`) |
| `c26up_g0_f5` (`563c704f`) | `PASS \| shards 241 \| nodes 1013401 \| leaves 506701 \| min_gap 1.142863e-6 \| csum 20f395fcb3fdd4f1` (`31.2s`) | `PASS \| shards 241 \| nodes 1013401 \| leaves 506701 \| min_gap 1.142863e-6 \| csum 20f395fcb3fdd4f1` (`455.962s`) | Exact bit-for-bit (incl. `csum`; `logs/c26up_g0_f5.log`) |
| `c26up_g1` | `PASS \| nodes 11349 \| leaves 5675 \| min_gap 3.480851e-3` | `PASS \| nodes 11349 \| leaves 5675 \| min_gap 3.480851e-3 \| csum 44796257ece841f7` | Exact tree/counts/`min_gap` (`csum` = `main.rs` FNV-1a) |
| `c26up_g2` | `PASS \| nodes 4743 \| leaves 2372 \| min_gap 4.382555e-6` | `PASS \| nodes 4743 \| leaves 2372 \| min_gap 4.382555e-6 \| csum 09ef641eeb1b98a6` | Exact tree/counts/`min_gap` |
| `c26up_g3` | `PASS \| nodes 3835 \| leaves 1918 \| min_gap 2.874888e-2` | `PASS \| nodes 3835 \| leaves 1918 \| min_gap 2.874888e-2 \| csum dc2a97040fa5cfe8` | Exact tree/counts/`min_gap` |
| `c26up_g4` | `PASS \| nodes 3387 \| leaves 1694 \| min_gap 2.272613e-2` | `PASS \| nodes 3387 \| leaves 1694 \| min_gap 2.272613e-2 \| csum 04b7b5692864c340` | Exact tree/counts/`min_gap` |
| `c26up_g5` | `PASS \| nodes 2979 \| leaves 1490 \| min_gap 3.584284e-2` | `PASS \| nodes 2979 \| leaves 1490 \| min_gap 3.584284e-2 \| csum d173e3586ebd5622` | Exact tree/counts/`min_gap` |
| `c26up_g6` | `PASS \| nodes 2753 \| leaves 1377 \| min_gap 4.519975e-2` | `PASS \| nodes 2753 \| leaves 1377 \| min_gap 4.519975e-2 \| csum 586fa7542c42f6af` | Exact tree/counts/`min_gap` |
| `c26up_g7` | `PASS \| nodes 2621 \| leaves 1311 \| min_gap 2.121441e-2` | `PASS \| nodes 2621 \| leaves 1311 \| min_gap 2.121441e-2 \| csum 0444f8657c90ed1b` | Exact tree/counts/`min_gap` |
| `c27up_g0c` | `PASS \| nodes 59713 \| leaves 29857 \| min_gap 4.333738e-4` | `PASS \| nodes 59713 \| leaves 29857 \| min_gap 4.333738e-4 \| csum f81d4dd0d0d8d975` | Exact tree/counts/`min_gap` |
| `chk_cov4b_c27up_g1` | `PASS \| nodes 15279 \| leaves 7640 \| min_gap 7.400512e-4` | `PASS \| nodes 15279 \| leaves 7640 \| min_gap 7.400512e-4 \| csum cb18c7e652209f0a` | Exact tree/counts/`min_gap` |
| `chk_cov4b_c27up_g3` | `PASS \| nodes 769 \| leaves 385 \| min_gap 2.780272e-4` | `PASS \| nodes 769 \| leaves 385 \| min_gap 2.780272e-4 \| csum 01ccde295fd15e81` | Exact tree/counts/`min_gap` |
| `chk_cov4b_off_c27up_g3` | `PASS \| nodes 769 \| leaves 385 \| min_gap 2.780272e-4` | `PASS \| nodes 769 \| leaves 385 \| min_gap 2.780272e-4 \| csum 01ccde295fd15e81` | Exact tree/counts/`min_gap` |
| `l22_22` | `PASS \| nodes 15085 \| leaves 7543 \| min_gap 9.459756e-4` | `PASS \| nodes 15085 \| leaves 7543 \| min_gap 9.459756e-4 \| csum 54b9554740adec65` | Exact tree/counts/`min_gap` |
| `l22_33` | `PASS \| nodes 166591 \| leaves 83296 \| min_gap 1.490347e-6` | `PASS \| nodes 166591 \| leaves 83296 \| min_gap 1.490347e-6 \| csum 6441691400cae09c` | Exact tree/counts/`min_gap` |

## Linux Controls & `ctl_l22_33_nocorr` Result

On Windows/GCP, rebuilding `controls` after changing control #7 to `ctl_l22_33_nocorr` was blocked by Windows Device Guard (`error 4551`). On Linux x86_64:
- **`controls`** (`logs/controls.log`): All 8 negative controls (`ctl_c26up_g0_W0.70`, `ctl_c26up_g0_nocorr`, `ctl_c27up_g0a_W0.70`, `ctl_c27up_g0b_nocorr`, `ctl_c27up_g0b_W0.75`, `ctl_l22_32_nocorr`, **`ctl_l22_33_nocorr`** [`FAIL | nodes 200385 | leaves 100133 | fail_reason: max_nodes | 87.208s`], `ctl_c27up_g0b_nofifth`) failed as required, outputting **`controls overall: PASS`** with **`exit_code=0`**.
- **`fifth_controls`** (`logs/fifth_controls.log`): All 5 valid `fifthcheck` runs (`violations 0`), all 3 bad mutations (`a0`, `noG` x2 -> `CAUGHT`), both valid `fifthgain` runs (`violations 0`), and `fifthgain bad=x3` (`CAUGHT`) passed: **`fifth_controls overall: PASS`**, **`exit_code=0`**.
- **`ctl-fail-exit`** (`logs/ctl_fail_exit.log`): `ctl_fail_exit_c26up_W0.75 | FAIL` exited with **`exit_code=1`**.
- **`c26up_g0` `cov4b` hole probe** (`logs/c26up_g0_hole_probe.log`): `cov4` fails at node 1 (`min_width`); `cov4b` (`Fifth(1,4) + Fifth(2,96)`, 9 `ALPHAS`, and also 2 `ALPHAS`) closes the exact hole box and a $\pm 10^{-5}$ box around it in **1 node** (`inclined: 1`).

## Wave 4E (`2c885805e`) & `lf66d` Small-Slice Replay Summary

- **Wave 4E diff audit (`563c704f..2c885805e`: `cov.rs`, `main.rs`, `tpk5.rs`):** Verdict **SOUND** (`AUDIT.md`); `/tmp/rust66_tail_2c88` `SHA256SUMS` `32/32` OK. Bit-for-bit regressions confirmed in `2c885805e`: `partition-c26up_g0_f5-gcp.log` (`1,013,401` / `506,701`, `csum 20f395fcb3fdd4f1`), `partition-l22_32-gcp.log` (`1,412,871` / `706,436`, `csum 06b8e0d51dddd30e`), `partition-cov23_cross-gcp.log` (`e23m2` `2,613,435`, `c22m0` `5,651,525`, `e25m2` `3,350,865`), and `partition-ctl-fail-exit-gcp.log` (`rc=1`).
- **Partition checkpoint (`2c885805e`, zero duplicates, zero `FAIL`, all `nodes + 1 == 2 * leaves`):**
  - `c27up_g0a_tri2`: **`1,466 / 4,096` PASS** (`4,681,892` nodes, `2,341,679` leaves, non-contiguous `min_idx=4, max_idx=4094`).
  - `c27up_g0b_tri2`: **`1,549 / 4,096` PASS** (`4,264,609` nodes, `2,133,079` leaves, non-contiguous `min_idx=2, max_idx=4094`).
  - Combined: **`3,015 / 8,192` done**, **`5,177 / 8,192` remaining** (`2,630` of `g0a` + `2,547` of `g0b`).
- **Linux exact Python `lf66d` replays (`python3 -IB` from `/tmp`):** All `9/9` passed matching `lf66d/logs/` identically:
  - `logs/lf66d_c22m3.log`: PASS `13,495` nodes (`min gap 0.0006329126399577945`, `48.2s`).
  - `logs/lf66d_e25m3.log`: PASS `23,331` nodes (`min gap 0.0006992055341470405`, `81.8s`).
  - `logs/lf66d_c27up_g1_7.log`: `g1..g7` PASS (`15,429`, `1,557`, `769`, `553`, `495`, `533`, `555` nodes; identical `min gap` values). Every `lf66d` passed cover is now independently verified.

## Running the Independent Verifier

Run from `/tmp` with zero flags:

```bash
python3 -IBS research/closeout/paths/rust66_tail_audit/check_tail_audit.py | tee research/closeout/paths/rust66_tail_audit/verify.log
```

Negative controls (each must exit nonzero):

```bash
for ctl in bad_fifth_a0 bad_fifth_nog broken_gamma_tiling trunc_div2 bad_tree_invariant; do
  python3 -IBS research/closeout/paths/rust66_tail_audit/check_tail_audit.py --control "$ctl" && exit 1 || echo "$ctl -> CAUGHT"
done
```

Verify checksums inside this directory:

```bash
sha256sum -c SHA256SUMS
```
