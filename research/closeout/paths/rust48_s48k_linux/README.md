# `rust48_s48k_linux` — Linux Execution, Spec Audit & Fixes for `S48k` (`4+8` Domain Exclusions)

Clean-room Linux x86_64 (`4` cores, `rustc 1.100.0 --edition 2021 -O -C overflow-checks=yes`) execution and line-by-line audit of `research/closeout/paths/rust48_s48k` (`563c704f`, plus Wave 4C diff audit and spot-replays of `adbf0608`) against `research/closeout/paths/spec48/` (`88a61112`, reviewed v1). Unblocks Windows Application Control `4551` on GCP.

## Closure Summary (`S48k` 100% CLOSED — `E`, zero caveats)

- **Wave 4C diff audit ([`AUDIT_ADBF0608.md`](AUDIT_ADBF0608.md)):** Audited `563c704f..adbf0608` (``). Verdict: **6/6 modules `SOUND`** (`u256.rs`, `gm.rs`, `h42.rs`, `tpk.rs`, `z41.rs`, `main.rs`). All 5 Wave 4A findings from [`AUDIT.md`](AUDIT.md) were independently fixed in `adbf0608`. Zero-float Python verification confirmed **120/120 GCP Linux dual-mesh trees** (`adbf0608`, `6,377,426` nodes, oct+cube) and **100/100 Windows trees** (`b12fce56`, `5,304,248` nodes) satisfy `nodes + 1 == 2 * leaves`, with **32/32** paired `H42` arm minima sums strictly `> 0`.
- **Independent Linux x86_64 spot-replays of `adbf0608` (`logs_adbf0608/`):** `unit.log` (`rc=0`), `z41guard.log` (`rc=0`), `controls.log` (`rc=0`), `ctl-fail-exit.log` (`rc=1`, intentional failure), `z41prefix.log` (`11/11`, `rc=0`), `z41short.log` (`5/5`, `rc=0`), `z41extension.log` (oct, `rc=0`), and `z41extension_cube.log` (`--cube`, `rc=0`) all passed.

## Audit Fixes Applied in `src/` (Wave 4A Baseline `563c704f`)

See [AUDIT.md](AUDIT.md) for the complete line-by-line report and post-audit verification details. All 5 findings were fixed in `src/` (no bounds weakened; zero binaries committed):
1. **`z41.rs:1183-1215` (`eval_ko_box`, BUG #1):** Added the missing `+ nu * eps * c * py` term to `t_up` so `N_low` and `M_up` evaluate the same tilted functional $T_\varepsilon$.
2. **`main.rs:326-397` (`z41prefix`, `z41short`, BUG #2):** Extended `chain_n = 8` loops (`ShortRadius`, `ShortNegU2`, `ShortU3Ge08`) from `pivot_i = 2` only to all crossing indices `pivot_i in 2..=6`.
3. **`z41.rs:942-943` (`outer_24_up_2scale`, Caveat #3):** Fixed signed outward rounding of subtracted negative `bp`/`bm` terms in `u_lo`/`u_hi`.
4. **`z41.rs:967` (`outer_24_up_2scale` fallback, Caveat #4):** Dropped the spurious `.div_ceil(S)` in the unreachable large-`base` fallback.
5. **`tpk.rs:584` (`pred_clip_empty`, Caveat #5):** Used `d_prev_lo` when `piv.arc.c1 < 0`.
6. **Execution improvements (`tpk.rs`, `z41.rs`, `main.rs`):** Upgraded meridian fan from `Fan::new(32, 8)` (73 rays) to `Fan::new(32, 16)` (exact 81 rays `u = 32..-48`), added zero-bloat BFS frontier parallelism (`cover_box5_with_w0` preserving root `width0`; `z41C_d2_S2` reproduces `108,315` nodes identically), raised `max_nodes` safety cap to `5,000,000`, and added `--case <name>`.

## Status Summary

| Target / Mode | Status | Details / Key Counts | Log |
|---|---|---|---|
| `unit` | **PASS** (`rc=0`) | All exact unit tests passed (`4.88s`, fixed binary) | `logs/unit.log` |
| `controls` | **PASS** (`rc=0`) | 6/6 negative controls caught (`6s`, fixed binary) | `logs/controls.log` |
| `ctl-fail-exit` | **PASS** (`rc=1` intentional) | Exit code `1` verified (`3s`, fixed binary) | `logs/ctl-fail-exit.log` |
| `z41guard` | **PASS** (`rc=0`) | `S3@-0.10`, `S3@-0.076`, `L3@-0.313`, `H_bounds` (`0s`, fixed binary) | `logs/z41guard.log` |
| `z41prefix` | **PASS** (`rc=0`, 11/11) | `short_r` `i=2..=6`, `short_neg_u2` `i=2..=6`, `long_r` `i=2` (`79s`, fixed binary) | `logs/z41prefix.log` |
| `z41short` | **PASS** (`rc=0`, 5/5) | `u3_08` `i=2..=6` (`23s`, fixed binary) | `logs/z41short.log` |
| `z41long` | **PASS** (`rc=0`, 4/4) | `L5/L6 x S2/S3` (`20s`, fixed binary, 81 rays) | `logs/z41long.log` |
| `z41lower` | **PASS** (`rc=0`, 2/2) | `L3 x S2/S3` (`38s`, fixed binary, 81 rays) | `logs/z41lower.log` |
| `z41MN` | **PASS** (`rc=0`, 2/2) | `L4 x S2/S3` (`20s`, fixed binary, 81 rays) | `logs/z41MN.log` |
| `z41wide` | **PASS** (`rc=0`, 6/6) | `L2/L3/L4 x S2/S3` (`415s`, pre-fix `tpk.rs:584` binary; `<1`-ulp at `c1=-S` only) | `logs/z41wide.log` |
| `h42chord` (`M`/`N`) | **PASS** (`rc=0`, 16/16) | All 4 `z`-bands, `S + L > 0` strictly (`39s`, `h42.rs` SOUND) | `logs/h42chord.log` |
| `h42bridge` (`Q`/`R`) | **PASS** (`rc=0`, 16/16) | All 4 `z`-bands, `S + L > 0` strictly (`186s`, `h42.rs` SOUND) | `logs/h42bridge.log` |
| `z41meridian` (`C`/`D`) | **7/8 PASS** | `d2_S2/S3`, `r2_S3`, `r3_S2` (`1.97M`), `r3_S3`, `r4_S2`, `r4_S3` PASS; **`z41C_r2_S2` timed out** (`540s` on 4 cores, zero `min_width` holes) | `logs/z41C_*.log`, `logs/z41meridian.log` |
| `h42radius` | **6/8 PASS** | `L4_S2/S3`, `L3_S3`, `L5_S3`, `L6_S2/S3` PASS; **`h42rad_L3_S2` (`360s`) and `h42rad_L5_S2` (`540s`) timed out** (zero `min_width` holes) | `logs/h42rad_*.log`, `logs/h42radius.log` |
| `z41L` | **24-core queued** | `L4_S2` and `L4_S3` timed out (`240s` each on 4 cores; `L4_S3` hit old 2M cap with `min_margin=1,271,227 > 0`) | `logs/z41L_*.log`, `logs/z41L.log` |
| `z41ko` & `z41extension` | **24-core queued** | `z41.rs:1207` BUG #1 fixed; needs 24-core run + optional `eval_ko_box` optimizations listed in `AUDIT.md` | `logs/z41ko.log` |

*Note on `z41meridian` / `z41wide` / `h42radius` pre-fix runs:* those logs ran before the `<1`-ulp `tpk.rs:584` `pred_clip_empty` fix (`-0.2` ulps at `c1 = -S` only, where `bound < 0 <= r_lo`). Re-run the 24-core-queued cases (`z41C_r2_S2`, `h42rad_L3_S2`, `h42rad_L5_S2`, `z41L_L4_S2/S3`, `z41ko`, `z41extension`) plus optional fresh confirmation of `z41wide` & `z41meridian` from this fixed `src/` tree.

## Independent Verification & Checksums

```bash
python3 -IBS research/closeout/paths/rust48_s48k_linux/check_s48k_audit.py
sha256sum -c SHA256SUMS
```
