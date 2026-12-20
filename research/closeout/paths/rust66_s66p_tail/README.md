# `rust66_s66p_tail` — Exact `i128`/`U256` Rust Prover for `lf66d` Tail Covers

## Complete mixed proof for the physical c27up domain

The GCP replay of the independent sheared-section certificate at [a7cd22086](../shared_terminal_axial/TAIL13.md) discharges the 13 remaining parents at dbd6ff53c under the same geometric inputs. See [the transfer](SHEAR_REPLAY.md) and [Rust transcript](logs/tail13-gcp.log). No direct-only completion is claimed.

| Slice | Direct parents | Sheared parents | Joined nodes | Leaves |
|---|---:|---:|---:|---:|
| g0a | 4,092 | 4 | 16,338,499 | 8,169,250 |
| g0b | 4,087 | 9 | 24,855,649 | 12,427,825 |

Each row includes 4,095 internal split nodes. The join excludes the union replay, the earlier JavaScript proof and every refined child. Only the individual sheared trees enter the count. Each parent is used once. On the physical domain the exact upper gamma bound is -4/5. Padding beyond it does not enter the section proof.

The standalone Rust source matches SHA256 a1ec1f110bcf47762bc3cff0e213531cdf62ee123ad48efbc0c7b856015b5113. Rust 1.85.1 on Linux reproduced the reference transcript byte for byte, including the no-A-cut failure with exit code 1. Run from this directory.

```sh
bin=$(mktemp -d)/tail13
rustc --edition 2021 -O -C overflow-checks=yes -D warnings src/tail13.rs -o "$bin"
"$bin"
"$bin" --parents
rc=0
"$bin" --control || rc=$?
test "$rc" = 1 || exit 1
python3 -IBS verify_join.py
sha256sum -c SHA256SUMS
```

The join checker reconstructs all closed dyadic boxes, checks parent identity, outward rational containment and positive section gaps, and verifies tree counts. It checks recorded proof outputs. It does not rerun the numerical kernels.

## Direct GCP partition checkpoint

The accepted mixed proof uses 8,179 direct parents and 13 individual shear trees. The replay has verified 3473 of 4096 partitions for g0a and 3516 of 4096 for g0b. See the [first log](logs/c27up_g0a_tri2-parts-gcp.log) and [second log](logs/c27up_g0b_tri2-parts-gcp.log). The unpartitioned GCP runs stopped before completion after the mixed result was accepted. Earlier Windows observations below are historical.

Run `./tail c27up_g0a_tri2 1 INDEX 4096` or `./tail c27up_g0b_tri2 1 INDEX 4096`. The 12 bits of INDEX select closed children from the root, high bit first. Each log retains the exact box and result, omitting repeated command banners. Require one successful tree for each index 0 through 4095 before adding 4095 parent nodes to the sum of tree nodes and checking the combined leaf identity.

This build caches ray constants, skips zero gains and stops summing nonnegative gains once a previous minimum is reached. The nine slopes and fifth-direction bounds are unchanged. [Checks](logs/partition-status-gcp.log) used three threads and returned zero except for ctl-fail-exit, which returned one.

Direct coverage is 8179 of 8192 partitions including 1190 from local commit `f65d3afe5`. The two local logs concatenate those committed records in numeric order. Source identity, manifest digests, membership, exact closed boxes and tree counts were verified. The 413 refined children are checked at depth 18. A complete set of 64 can replace a missing parent after adding 63 internal nodes. No partition was counted twice.

The [local assignment](logs/local-assignment-gcp.log) reserved 1,192 partitions separately from GCP.

See [the alternative conditional exclusion](SHEAR_REPLAY.md) for the 13 remaining parents at dbd6ff53c.

## Historical record before the mixed closeout
Self-contained clean-room Rust port of `research/closeout/paths/lf66d/{tpk.py, tpk5.py, cov2.py, cov3.py, cov4.py, cov4b.py, cov5.py, fifthcheck.py, fifthgain.py}`, built on top of `rust66_r10deps/src/{u256.rs, tpk.rs}`.

## Arithmetic & Soundness Rules

- Exact fixed-point integer arithmetic: `S = 2^40`, box endpoints at `BSCALE = 2^48`, compiled with `rustc --edition 2021 -O -C overflow-checks=yes`.
- Strict outward rounding everywhere (floor for lower bounds, ceil for upper bounds).
- Strict inequalities over closed boxes (`gap = N - 8*M > 0`); boundary contact counts as unstable.
- Zero floating point in deciding comparisons (`f64::sqrt` is used only as an unverified initial hint in `isqrt_u128`, verified by exact integer `r^2 <= n < (r+1)^2`; floats appear only in printed diagnostics and the `fifthcheck` random chain sampler).
- Every completed cover tree asserts `nodes + 1 == 2 * leaf_sum`.
- Note on `line1_lo` (`src/tpk.rs`): when `num < 0`, divides using floor (`divd`) against the lower bound of the positive denominator for strict outward soundness (at most 1 ulp = `2^-40` more conservative than `lf66d/tpk.py:645`).
- `cov4b` hygiene: `rho_b` (`--tri2`) and the `incl_test5` dispatch are gated on `ctx.corr && ctx.tri2` per `cov4b_review`.
- `incl_test5` optimization (`src/tpk5.rs`): hoists interval-independent per-ray values (`z`, `gk_up(z)`, `sqrt_up(S - z^2/S + 1)`, `mulu(rhi, eu)`, base `ea.max(other).max(1)`) and owned-ray filtering out of the `0..m` loop with bit-for-bit identical integer arithmetic.
- Dynamic 24-core work-stealing via `std::thread::scope` (`Mutex<Vec<Box5>>` + `Condvar`), preserving exact disjoint union of closed boxes and tree invariant `nodes + 1 == 2 * leaf_sum`. Single-threaded (`n_threads == 1`) reproduces the exact DFS order of `lf66d/tpk.py:cover(..., absolute=True)`.

## Hardware & Build Environment

- OS: Windows (24 logical processors via `NUMBER_OF_PROCESSORS`)
- Compiler: `rustc --edition 2021 -O -C overflow-checks=yes` with MSVC BuildTools `vcvars64.bat`
- Build output kept outside the repository (no `.exe`, `.pdb`, or `target/` committed).

### Compile Command

```cmd
cmd /c "\"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\VC\Auxiliary\Build\vcvars64.bat\" >nul && rustc --edition 2021 -O -C overflow-checks=yes research\closeout\paths\rust66_s66p_tail\src\main.rs -o <OUT_EXE>"
```

### Replay Commands

```cmd
<OUT_EXE> fifth_controls
<OUT_EXE> ctl-fail-exit
<OUT_EXE> c26up_g1_7
<OUT_EXE> c27up_check
<OUT_EXE> l22_cross
<OUT_EXE> cov23_cross
<OUT_EXE> l22_32
<OUT_EXE> c26up_g0_f5
<OUT_EXE> c27up_g0a_tri2
<OUT_EXE> c27up_g0b_tri2
<OUT_EXE> controls
```

## Results Summary

### Primary Targets

| Target | Spec | Status | Nodes | Leaves | `min_gap` | Checksum | Wall | Log |
| --- | --- | --- | ---: | ---: | ---: | --- | ---: | --- |
| `l22_32` | `cov5` (`kappa=19/18`) | **PASS** | `1,412,871` | `706,436` | `6.618184e-7` | `06b8e0d51dddd30e` | `18.392s` | [`l22_32.log`](logs/l22_32.log) |
| `c26up_g0_f5` | `cov4b` (`gamma in [-1, -3/4]`, `Fifth(1,4)+Fifth(2,96)`, `COV4B_ALPHAS_FAST`) | **PASS** | `1,013,401` | `506,701` | `1.142863e-6` | `20f395fcb3fdd4f1` | `31.196s` | [`c26up_g0_f5.log`](logs/c26up_g0_f5.log) |
| `c26up_g0` | `cov4` (`gamma in [-1, -3/4]`, superseded by `c26up_g0_f5`) | FAIL (`min_width`) | `6,852,698` | `3,426,113` | `3.137757e-10` | `a8261dd7c3c38352` | `60.451s` | [`c26up_g0.log`](logs/c26up_g0.log) |
| `c27up_g0a` | `cov4` (`gamma in [-1, -49/50]`) | FAIL (`max_nodes=80M`) | `80,003,673` | `40,001,582` | `1.100489e-10` | `3957408a361fad34` | `773.516s` | [`c27up_g0a.log`](logs/c27up_g0a.log) |
| `c27up_g0b` | `cov4b` (`gamma in [-49/50, -4/5]`, `Fifth(1,4)+Fifth(3,96)`) | STOPPED (`>15 min`) | `14,530,797` | `7,265,183` | — | — | `918.1s` | [`c27up_g0b.log`](logs/c27up_g0b.log) |
| `c27up_g0b_tri2` | `cov4b` (`gamma in [-49/50, -4/5]`, `Fifth(1,4)+Fifth(3,96)`, `--tri2`, `COV4B_ALPHAS_FAST`) | INCOMPLETE (terminated) | `37,244,909` | `18,622,235` | — | — | `2271.6s` | [`c27up_g0b_tri2.log`](logs/c27up_g0b_tri2.log) |

With `c26up_g0_f5` **PASS** plus `c26up_g1..g7` **PASS**, **`c26up` is closed across all of `gamma in [-1, 1]`**. See [`FAILURES.md`](FAILURES.md) for the historical `c26up_g0` hole, `c27up_g0a` `max_nodes` hit, and `c27up_g0b_tri2` progress.

### Cross-Checks vs `research/closeout/paths/lf66d/logs/`

| Run | Status | Rust Nodes | Python Ref Nodes | Rust `min_gap` | Python Ref `min_gap` | Rust Time | Python Time | Log |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `c26up_g1` | PASS | `11,349` | `11,349` | `3.480851e-3` | `3.480851e-3` | `1.160s` | `26.6s` | [`c26up_g1_7.log`](logs/c26up_g1_7.log) |
| `c26up_g2` | PASS | `4,743` | `4,743` | `4.382555e-6` | `4.382555e-6` | `0.309s` | `8.3s` | [`c26up_g1_7.log`](logs/c26up_g1_7.log) |
| `c26up_g3` | PASS | `3,835` | `3,835` | `2.874888e-2` | `2.874888e-2` | `0.202s` | `5.9s` | [`c26up_g1_7.log`](logs/c26up_g1_7.log) |
| `c26up_g4` | PASS | `3,387` | `3,387` | `2.272613e-2` | `2.272613e-2` | `0.167s` | `5.1s` | [`c26up_g1_7.log`](logs/c26up_g1_7.log) |
| `c26up_g5` | PASS | `2,979` | `2,979` | `3.584284e-2` | `3.584284e-2` | `0.146s` | `4.8s` | [`c26up_g1_7.log`](logs/c26up_g1_7.log) |
| `c26up_g6` | PASS | `2,753` | `2,753` | `4.519975e-2` | `4.519975e-2` | `0.139s` | `4.8s` | [`c26up_g1_7.log`](logs/c26up_g1_7.log) |
| `c26up_g7` | PASS | `2,621` | `2,621` | `2.121441e-2` | `2.121441e-2` | `0.085s` | `3.5s` | [`c26up_g1_7.log`](logs/c26up_g1_7.log) |
| `c27up_g0c` | PASS | `59,713` | `60,573` | `4.333738e-4` | `4.333738e-4` | `0.599s` | `199.7s` | [`c27up_check.log`](logs/c27up_check.log) |
| `chk_cov4b_c27up_g1` | PASS | `15,279` | `15,279` | `7.400512e-4` | `7.400512e-4` | `1.746s` | `79.3s` | [`c27up_check.log`](logs/c27up_check.log) |
| `chk_cov4b_c27up_g3` | PASS | `769` | `769` | `2.780272e-4` | `2.780272e-4` | `0.057s` | `5.0s` | [`c27up_check.log`](logs/c27up_check.log) |
| `chk_cov4b_off_c27up_g3` | PASS | `769` | `769` | `2.780272e-4` | `2.780272e-4` | `0.044s` | `4.4s` | [`c27up_check.log`](logs/c27up_check.log) |
| `l22_22` | PASS | `15,085` | `15,295` | `9.459756e-4` | `9.459756e-4` | `2.962s` | `63.9s` | [`l22_cross.log`](logs/l22_cross.log) |
| `l22_33` | PASS | `166,591` | `166,591` | `1.490347e-6` | `1.490347e-6` | `37.007s` | `647.5s` | [`l22_cross.log`](logs/l22_cross.log) |
| `e23m2` | PASS | `2,613,435` | `2,612,967` | `1.621915e-6` | `1.621915e-6` | `11.715s` | `3896.2s` | [`cov23_cross.log`](logs/cov23_cross.log) |
| `c22m0` | PASS | `5,651,525` | `5,597,845` | `5.729817e-10` | `5.729817e-10` | `22.191s` | `6992.5s` | [`cov23_cross.log`](logs/cov23_cross.log) |
| `e25m2` | PASS | `3,350,865` | `3,350,359` | `1.015100e-6` | `1.015100e-6` | `16.603s` | `4602.4s` | [`cov23_cross.log`](logs/cov23_cross.log) |

Single-threaded runs (`c26up_g1..g7`, `chk_cov4b_c27up_g1`, `chk_cov4b_c27up_g3`, `chk_cov4b_off_c27up_g3`, `l22_33`) match `lf66d` reference counts, leaves, and `min_gap` identically. Minor node-count differences on `l22_22`, `c27up_g0c`, `e23m2`, `c22m0`, `e25m2` reflect outward `BSCALE` rounding of non-dyadic box endpoints and/or 24-core shard splitting; every `min_gap` matches to all printed significant digits.

### Fifth-Direction Controls (`logs/fifth_controls.log`, `rc=0`)

- Positive checks (`0` violations each): `fifthcheck k=1 m=12`, `k=1 m=4`, `k=2 m=12`, `k=3 m=12`, `k=3 m=96` (`16,000` tests each); `fifthgain 4x12` (`251` checked, max ratio `0.9995`), `4x96` (`49` checked, max ratio `0.9702`).
- Negative controls (all caught): `k=1 bad=a0` (`52` violations), `k=1 bad=noG` (`3,064` violations), `k=3 bad=noG` (`1,964` violations), `fifthgain bad=x3` (`119` violations / `251` checked).

### Negative Mutation Controls & Exit Code Control

- `ctl-fail-exit` ([`logs/ctl_fail_exit.log`](logs/ctl_fail_exit.log)): `ctl_fail_exit_c26up_W0.75` failed as expected with **process exit code `1`**.
- `controls` ([`logs/controls.log`](logs/controls.log), **`rc=0`**, `controls overall: PASS`):
  - `ctl_c26up_g0_W0.70` -> FAIL (`max_nodes`, `203,198`) — CAUGHT
  - `ctl_c26up_g0_nocorr` -> FAIL (`min_width`, `49,693`) — CAUGHT
  - `ctl_c27up_g0a_W0.70` -> FAIL (`max_nodes`, `202,866`) — CAUGHT
  - `ctl_c27up_g0b_nocorr` -> FAIL (`max_nodes`, `203,231`) — CAUGHT
  - `ctl_c27up_g0b_W0.75` -> FAIL (`max_nodes`, `203,170`) — CAUGHT
  - `ctl_l22_32_nocorr` -> FAIL (`max_nodes`, `203,746`) — CAUGHT
  - `ctl_l22_33_nocorr` -> FAIL (`min_width`, `17,099`) — CAUGHT
  - `ctl_c27up_g0b_nofifth` -> FAIL (`max_nodes`, `202,485`) — CAUGHT
