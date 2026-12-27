# `rust66_s66u` — Exact `i128`/`U256` Rust Covers for `S66u` (6+6, `sqrt(z) >= 0.24`)

> **Superseded by [rust66_s66u_fix](../rust66_s66u_fix/README.md).** `src/main.rs` here is the version before a rounding fix: in
> `check_feasible` (lines 195-196) two upper bounds are rounded down. Ledger row S66u rests on the corrected source and the logs in
> `rust66_s66u_fix`. This folder is kept as the source to which the audit in `../rust66_audit` refers.

Clean-room multi-threaded exact fixed-point Rust verifier covering all Step-1 and Step-3 large-alignment bands of `S66u` matching `research/closeout/paths/lf66b/domain.py` and `lf66b/logcover.py`.

No third-party source code from the Zenodo archive (`10.5281/zenodo.25196536`) was extracted, compiled, or executed; mathematical specifications were checked read-only in memory (`the archive policy`).

## Arithmetic & Soundness Rules

- **Fixed-point scale**: `S = 2^40` (`~9.09e-13` resolution, `>1000x` finer than the `10^9` ratio threshold), compiled with `rustc --edition 2021 -O -C overflow-checks=yes`.
- **Exact outward rounding**: All lower bounds are floored (`muld`, `divd`, `sqd`, `rat_lo`), all upper bounds are ceiled (`mulu`, `divu`, `squ`, `rat_hi`). Triple products in `U256` and `quad_div_ceil_rat` use exact integer arithmetic with overflow checks enabled.
- **Zero floats in deciding comparisons**: `f64::sqrt` is used strictly as an unverified initial hint in `isqrt_u128` (enforced by exact integer bounds `r^2 <= n < (r + 1)^2`), and `f64` hints in `hint_pk_for_quad` only select valid positive rational parameters `p = p_k / 256` plugged into exact integer inequalities.
- **the weak convention (strict inequality over closed boxes)**: Every accepted moment leaf satisfies `floor(10^9 * N_lo / M_hi) > 1_000_000_000` strictly over its closed box; boundary contact is never accepted.
- **Complete binary-tree invariant**: Every completed cover asserts `nodes + 1 == 2 * (moment_leaves + infeas_leaves)` and `ran == n_cells` across all initial cells.
- **Fourth-component convexity (`l26region`, `l26mixed`, `l24broad_b2`)**: For each fixed `lam4`, support bounds are maximized over `{B_0, B_1}` first before intersecting (taking pointwise `min`) across `lam4`, matching `tmp/l26region.md`.
- **Fifth-azimuth secant lemma precondition**: `AzArc::from_u` splits into 4 quadrants and asserts `u0 >= 0 || u1 <= 0`.
- **`C_3` tangent bound (`g_hi`)**: Exact `(t_lo, t_hi, d_lo, d_hi)` from rational `t_num / t_den`; uses `d_hi` when `chi_hi >= 0` and `d_lo` when `chi_hi < 0`.

## Domain Tiling Verification

Step 1 (`s in [0.24, 0.708]`, types `(2, 2)`, `(B_+, B_-) in [0.1, 1.4]^2`):
- `l23split`: `[0, 1]^2`, `Q in [1.50, 2.40]`, `R in [1, 1.86]`, cap `1.4251`, min ratio `1.20`
- `l24broad_a`: `[0.1, 1.0] x [1.0, 1.2]`, `Q in [1.50, 2.20]`, `R in [1, 1.50]`, cap `1.25`, min ratio `1.20`
- `l24broad_b1`: `[1.0, 1.2] x [0.1, 1.0]`, `Q in [1.50, 2.20]`, `R in [1, 1.50]`, cap `1.25`, min ratio `1.20`
- `l24broad_b2`: `[1.0, 1.2] x [1.0, 1.2]`, `Q in [1.50, 2.20]`, `R in [1, 1.50]`, cap `1.25`, min ratio `1.20` (fourth-pole slab active)
- `l26region`: `[1.2, 1.4]^2`, `Q in [1.50, 2.30]`, `R in [1, 1.55]`, cap `1.25`, min ratio `1.20` (fourth-pole slab active)
- `l26mixed_a1`: `[0.1, 1.0] x [1.2, 1.4]`, `Q in [1.50, 2.30]`, `R in [1, 1.55]`, cap `1.25`, min ratio `1.20` (fourth-pole slab active)
- `l26mixed_a2`: `[1.0, 1.2] x [1.2, 1.4]`, `Q in [1.50, 2.30]`, `R in [1, 1.55]`, cap `1.25`, min ratio `1.20` (fourth-pole slab active)
- `l26mixed_b`: `[1.2, 1.4] x [0.1, 1.2]`, `Q in [1.50, 2.30]`, `R in [1, 1.55]`, cap `1.25`, min ratio `1.20` (fourth-pole slab active)

Step 3 (`s in [0.24, 0.50]`, `Q in [1.37, 2.40]`, `R in [1, 1.76]`, cap `1.25`, predecessor lower bound `L(B)` for type 3 with `B <= 0.70`):
- `l26pivot_23`: types `(2, 3)`, `B_+ in [0.1, 1.4]`, `B_- in [-0.02, 1.3]`
- `l26pivot_32`: types `(3, 2)`, `B_+ in [-0.02, 1.3]`, `B_- in [0.1, 1.4]`
- `l26pivot_33`: types `(3, 3)`, `B_+, B_- in [-0.02, 1.3]`

`tiling` (`logs/tiling.log`) checks exact grid coverage of `[0.1, 1.4]^2` across the Step-1 rectangles: **PASS (9/9 grid cells covered)**.

## Results Summary

All runs executed on Windows (24 logical CPU cores, `rustc 1.97.0`).

| Band | Status | Cells | Nodes | Moment leaves | Infeas leaves | `min_ratio` (`> 10^9`) | Checksum | Wall (s) | Log |
|---|---:|---:|---:|---:|---:|---:|---|---:|---|
| `l23split` | PASS | 1152/1152 | 65,239,393 | 32,618,070 | 1,627 | 1,000,000,001 | `2858aad4a8d5baf9` | 149.778 | `logs/l23split.log` |
| `l24broad_a` | PASS | 864/864 | 270,045,217 | 135,022,018 | 591 | 1,000,000,001 | `50ee143403c93082` | 833.672 | `logs/l24broad.log` |
| `l24broad_b1` | PASS | 864/864 | 19,071,753 | 9,535,785 | 92 | 1,000,000,002 | `56a1a80da1d5d869` | 48.668 | `logs/l24broad_b1.log` |
| `l24broad_b2` | PASS | 432/432 | 26,471,889 | 13,235,770 | 175 | 1,000,000,001 | `a142c0b060ac6cc3` | 90.300 | `logs/l24broad_b2.log` |
| `l26region` | PASS | 288/288 | 228,299,811 | 114,149,705 | 201 | 1,000,000,001 | `1f373a153ddc266d` | 562.076 | `logs/l26region.log` |
| `l26mixed_a1` | PASS | 1152/1152 | 100,633,051 | 50,314,976 | 1,550 | 1,000,000,001 | `45f5d2c22636626d` | 294.695 | `logs/l26mixed_a1.log` |
| `l26mixed_a2` | PASS | 1152/1152 | 214,952,085 | 107,474,585 | 1,458 | 1,000,000,001 | `c57847d08496fb00` | 606.628 | `logs/l26mixed_a2.log` |
| `l26mixed_b` | PASS | 576/576 | 18,873,779 | 9,436,824 | 66 | 1,000,000,001 | `c89d270e75e2b7df` | 74.327 | `logs/l26mixed_b.log` |
| `l26pivot_23` | PASS | 1536/1536 | 12,395,029 | 6,196,763 | 752 | 1,000,000,002 | `c3938c3f58274963` | 37.288 | `logs/l26pivot.log` |
| `l26pivot_32` | PASS | 1536/1536 | 47,897,889 | 23,948,209 | 736 | 1,000,000,001 | `162291021ef753bc` | 125.505 | `logs/l26pivot.log` |
| `l26pivot_33` | PASS | 1536/1536 | 1,922,837 | 960,531 | 888 | 1,000,000,008 | `ffea36a96591057b` | 9.259 | `logs/l26pivot.log` |
| **Total (PASS)** | **11/11** | **11,136** | **1,005,802,733** | **502,893,236** | **8,136** | **1,000,000,001** | — | **2,832.196** | — |

Notes:
- Every single passing band satisfies `nodes + 1 == 2 * (moment_leaves + infeas_leaves)` and `min_ratio >= 1_000_000_001 > 1_000_000_000`.
- `logs/l24broad.log` retains the original verified `l24broad_a` PASS (`270,045,217` nodes, `833.672s`); the superseded coarse `l24broad_b` (`cube(3)`, no fourth-pole slab) failed at `[1.12031, 1.12109] x [1.19678, 1.19785]` and was replaced by the clean exact split `l24broad_b1` + `l24broad_b2`, both of which passed in `138.968s` combined.
- Similarly, `l26mixed_a` was split into `l26mixed_a1` (`[0.1, 1.0] x [1.2, 1.4]`) and `l26mixed_a2` (`[1.0, 1.2] x [1.2, 1.4]`) to subdivide the wide `[1.0625, 1.2000]` initial cell cleanly.

## Negative / Mutation Controls

All controls live in `src/main.rs` (`controls` and `ctl-fail-exit` modes):

- `ctl_s_050_100` (`l26region` at invalid `s in [0.050, 0.100]`): **FAIL** as expected (`90.738s`).
- `ctl_l23split_s100_150` (`l23split` at invalid `s in [0.100, 0.150]`): **FAIL** as expected (`1.904s`).
- `ctl_wide_R3_cap3` (`l26region` with widened `R <= 3.0`, cap `3.0`): **FAIL** as expected (`28.612s`).
- `ctl_flip_round_s050` (`l26region` at `s in [0.050, 0.100]` with `M_hi` scaled to `99%`): **FAIL** as expected (`107.827s`).
- `ctl-fail-exit` (asserts failing control returns nonzero process exit code): **exit code 1** (`69.252s`, `logs/ctl_fail_exit.log`).

## Build & Replay Commands

```bash
rustc --edition 2021 -O -C overflow-checks=yes research/closeout/paths/rust66_s66u/src/main.rs -o rust66_s66u
./rust66_s66u tiling
./rust66_s66u controls
./rust66_s66u ctl-fail-exit   # must exit nonzero
./rust66_s66u l23split
./rust66_s66u l24broad_a
./rust66_s66u l24broad_b1
./rust66_s66u l24broad_b2
./rust66_s66u l26region
./rust66_s66u l26mixed_a1
./rust66_s66u l26mixed_a2
./rust66_s66u l26mixed_b
./rust66_s66u l26pivot
```

On Windows with MSVC Build Tools, run `vcvars64.bat` before invoking `rustc`. Compiled binaries are kept outside the repository.
