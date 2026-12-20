# Independent Line-by-Line Audit: `rust66_s66p_tail` (``)

**Source audited**: `research/closeout/paths/rust66_s66p_tail/` (commit `6b7d2509fc44a708cb5364a5be4fc1e616b91c61`).  
**Reference specs**:
- `research/closeout/paths/lf66d/{cov2.py, cov3.py, cov4.py, cov4b.py, cov5.py, tpk.py, tpk5.py}`
- `research/closeout/paths/cov4b_review/REVIEW.md`
- Bug classes checked from `research/closeout/paths/rust66_audit/AUDIT.md`

**Compiler & Host**: `rustc 1.100.0 (0ef1bc386 2026-11-09)` with `--edition 2021 -O -C overflow-checks=yes` on Linux x86_64 (4 vCPUs).

---

## Executive Verdicts

| Module / Target | Verdict | Summary |
|---|---|---|
| `src/u256.rs` | **SOUND** | Exact 4-limb carry/borrow, `mul_u128_u128`, `mul` overflow guards, `div_rem` (valid even for `rhs >= 2^255`), `isqrt_u128` (`f64` hint verified by integer squares), `mul_div_floor/ceil_i128` (exact across all signs), `U256::mul_ge_i128`, `I256`, `shr80`/`shr120`. |
| `src/tpk.rs` | **SOUND** | Exact `S = 2^40` outward-rounded port of `lf66d/tpk.py`. Signed `muld`/`mulu`/`divd`/`divu` semantics match Python floor/ceil identically. Unified `plane_test(..., rot)` has NO missing `td` denominator bug (`T = ceil(tn * S^3 / (own.rlo * (w_lo * td - tn * c1)))`). Zero truncating `/ 2` bugs; zero float decisions. |
| `src/tpk5.rs` | **SOUND** | Exact `S = 2^40` outward-rounded port of `lf66d/tpk5.py` (`Fifth`, `unit_bound`, `ref_sup`, `incl_prep2`, `incl_gain2`, `incl_test5`). `m`-monotonicity for `z < c0lo` holds for all signs of `c0lo`; strict `gap > 0` (the weak convention); exact integer linearization `N + gain_A + gain_B <= N_direct`. |
| `src/cov.rs` | **SOUND** | All boxes, `WEIGHTS = [3,4,3,4,1]`, `DEFAULT_TILTS`, `DEFAULT_ALPHAS`, `COV4B_ALPHAS`, `ROTS`, `KAP`/`BP`/`AQ` formulas, `cos_parts`, `kappa_range`, and turn/prefix/axial/volume/inclined/plane/rot rules match `lf66d/{cov2,cov3,cov4,cov4b,cov5}.py`. (`C22m3` dead-code warning only.) |
| `src/main.rs` | **SOUND** | Exact closed-box `BSCALE = 2^48` bisection (`l + (h - l) / 2` with `h - l >= 2`), `shard_box` + work-stealing `run_parallel`, `assert_eq!(total_nodes + 1, 2 * leaf_sum)`, exact target/slice definitions and 8 negative controls. |
| `l22_32` (`cov5`) | **SOUND** | Full cover verified on Linux x86_64 matching GCP bit-for-bit (`1,412,871` nodes, `706,436` leaves, `min_gap 6.618184e-7`, `csum 06b8e0d51dddd30e`). |
| `c26up_g1..g7`, `c27up_g0c`, `l22_22`, `l22_33` | **SOUND** | All slices `PASS` on Linux x86_64 matching GCP `nodes`, `leaves`, leaf counts, `corr`, and `min_gap` bit-for-bit (`csum` matches `main.rs:374-378` FNV-1a). |
| `c26up_g0` (`cov4`) | **GENUINE HOLE** | `cov4` genuinely fails at `min_width` (`2^-24`); `cov4b` probe (`Fifth(1,4) + Fifth(2,96)` + 9 `ALPHAS`, and even 2 `ALPHAS`) closes the exact hole box and a `+-1e-5` neighborhood in **1 node**. |
| `` `SHA256SUMS` | **CAVEAT (historical `6b7d2509` only)** | Fixed in `2c885805e` (`32/32` OK in `/tmp/rust66_tail_2c88`). |
| `2c885805e` diff (`cov.rs`, `main.rs`, `tpk5.rs`) | **SOUND (Wave 4E)** | `ray_constants`, zero-gain skip (`tpk5.rs:475`), cyclic early break (`tpk5.rs:505-514`), and 12-bit dyadic partitioner (`main.rs:486-512`) are all exact and sound; regressions pass bit-for-bit (`c26up_g0_f5` `1,013,401` `csum 20f395fcb3fdd4f1`, `l22_32` `1,412,871` `csum 06b8e0d51dddd30e`, `e23m2`/`c22m0`/`e25m2` PASS, `ctl-fail-exit` `rc=1`). |

### Wave 4E Diff Audit (`563c704f..2c885805e`) & Partition Checkpoint

1. **`tpk5::ray_constants` (`cov.rs:63,120-122,225`, `tpk5.rs:331-342`):** Precomputes box-independent `(eu, early_up)` per `(alpha, ray)` — exact hoist, zero arithmetic change.
2. **Zero-gain skip (`tpk5.rs:475`):** Skips a ray only when `r.lam == cap_lam` (forces `dl <= 0`), `r.ea >= r.sa.max(r.sb)` (competitor/early bound already caps `h`, so `hn >= h` and `dl <= 0`), or `r.sa == r.sb` (symmetric tie leaves competitor binding, so `dl <= 0`). Sound.
3. **Cyclic permutation & early break (`tpk5.rs:505-514`):** Visits all `fif.iv.len()` intervals shifted by `len/2` (finite minimum is order-independent); breaks inner ray sum when `tot >= prev` (exact because every summand is nonnegative). Sound.
4. **12-bit dyadic partitioner (`main.rs:486-512`):** Deterministically splits `root` into `4,096` closed boxes (`4,095` shared parent nodes) via `pick_split_dim` using the 12 bits of `index`, MSB first; union of all `4,096` closed boxes equals `root`. Sound.
5. **Verified `2c885805e` checkpoint (`3,015 / 8,192` partitions, zero duplicates, all `nodes + 1 == 2 * leaves`, zero `FAIL`):**
   - `c27up_g0a_tri2`: **`1,466 / 4,096` PASS** (`min_idx=4`, `max_idx=4094`, **non-contiguous** — filter strictly against completed index set!, `4,681,892` nodes, `2,341,679` leaves).
   - `c27up_g0b_tri2`: **`1,549 / 4,096` PASS** (`min_idx=2`, `max_idx=4094`, **non-contiguous**, `4,264,609` nodes, `2,133,079` leaves).
   - **Remaining open in `6+6`:** `5,177 / 8,192` partitions (`2,630` of `c27up_g0a_tri2` + `2,547` of `c27up_g0b_tri2`).

---

## 1. Line-by-Line Audit Against `rust66_audit` Bug Classes

### 1.1 Missing Denominator Powers in Rotated / Scaled Tests (`plane_test`, `cov3_test`, `incl_test5`)
- **Rotated meridian (`tpk.rs:809-922`, `cov.rs:497-533`)**:
  Unlike `rust66_r10deps` (which had a separate `plane_test_rotated` missing a factor of `td` in `td * m_lo`), `rust66_s66p_tail` routes `rot_A` and `rot_B` through the unified `tpk::plane_test(..., rot = Some((cn, cd)))`:
  - `tpk.rs:826-830`: `w_lo = mul_div_floor_i128(w_lo, cn, cd)` and `fp_own = None; fp_oth = None;`.
  - `tpk.rs:840-843`: `pyo = mul_div_ceil_i128(py, cn, cd)` (matches `lf66d/tpk.py:482`).
  - `tpk.rs:857-864`: `den = w_lo * td - tn * arc.c1` (scaled by `td * S`), and `big_t = ceil(tn * S^3 / (own.rlo * den))`. Every power of `td`, `S`, and `own.rlo` is exact.
  - `cov.rs:374-383`: `kappa_range(g0s, g1s, cn, cd)` properly encloses `gamma * C + sqrt(1 - gamma^2) * sqrt(1 - C^2)` for `C = cn / cd`.
- **`BSCALE` vs `S` in `cov2_test` / `cov3_test` (`cov.rs:612, 703, 716`)**:
  Box endpoints live at `BSCALE = 2^48 = 256 * S`, while `Pivot` fields (`rlo`, `arc.shi`) live at `S = 2^40`. Every direct comparison multiplies `S`-scaled quantities by `256` (`100_000 * 256 * a.rlo > 76820 * u1 + 64025 * 256 * a.arc.shi`), matching `cov2.py:76` and `cov3.py:60, 69`.
- **`incl_test5` & `incl_prep2` (`tpk5.rs:164-265, 332-533`)**:
  `eu = div_ceil_i128(e, ad)` (`tpk5.rs:412`), `mul_div_floor_i128(2 * an, slo, ad)` (`:367`), `mul_div_floor_i128(an, muld(a.arc.slo, slo), ad)` (`:399`), `mul_shr120_floor_i128` (`S^3 = 2^120`, `:264`), and `shr80_to_i128_checked` (`S^2 = 2^80`, `:431`) all carry exact scaling exponents.

### 1.2 Signed `muld` / `mulu` / `divu` / `divd` Semantics
In `u256.rs:384-419`:
- `mul_div_floor_i128(a, b, d)` (`d > 0`) computes exact $\lfloor ab/d \rfloor$ across all sign combinations (returning `0` when `a == 0 || b == 0`, subtracting `1` from magnitude when negative with nonzero remainder).
- `mul_div_ceil_i128(a, b, d) = -mul_div_floor_i128(-a, b, d)` computes exact $\lceil ab/d \rceil$.
- `tpk.rs:54-73`: `muld` = `mul_div_floor_i128(..., S)`, `mulu` = `mul_div_ceil_i128(..., S)`, `divd` = `mul_div_floor_i128(..., S, b)`, `divu` = `mul_div_ceil_i128(..., S, b)`.

Every signed call site was audited and verified sound:
- `Arc::up` (`tpk.rs:380-381`): `mulu(self.c0, px) + mulu(..., py)` (both round toward $+\infty$ even for negative products).
- `Pivot::dot_up` (`tpk.rs:444`): `mulu(if x_up >= 0 { self.rhi } else { self.rlo }, x_up)`.
- `gam_dot_up` (`tpk.rs:473`): `mulu(if py >= 0 { g1 } else { g0 }, py)`.
- `cut_lower` (`tpk.rs:518`): `muld(if c0 >= 0 { oth.rlo } else { oth.rhi }, c0)`.
- `pd_prep` (`tpk.rs:728-765`): `n2 < 0` uses `divu(n2, p.rhi)`, `mu < 0` uses `divu(mu, hhi)`, `v3hi` uses `divu(S, p.rlo) - muld(p.c0, x)` (exact even when `p.c0 < 0`).
- `line1_lo` (`tpk.rs:1061-1070`): `num < 0` uses `divd(num, muld(clo, p.arc.slo))`.
- `kterm` (`tpk.rs:1073-1080`): `num < 0` uses `divu(num, p.arc.shi)`.
- `rad_bound_up` (`tpk.rs:1295`): `mulu(c1, if c1 >= 0 { vb } else { va })`.
- `Fifth::unit_bound` (`tpk5.rs:137`): `mulu(c0lo, z)` (correct for all signs of `c0lo`, `z`).
- `ref_sup` (`tpk5.rs:154`): `divu(x_up, e_up).clamp(-S, S)` (upper bound even for `x_up < 0`).
- `cos_parts` (`cov.rs:361`) and `kappa_range` (`cov.rs:380-381`): exact outward bounds.

### 1.3 Truncating `/ 2` and `muld`/`mulu` Direction Checks
- **No truncating `/ 2` bugs**: Every halving of `S + z` (`tpk5.rs:118`), `S + c1` / `S + c2` (`cov.rs:362-363`), `S +- g0/g1` (`tpk.rs:1052-1055`), `rho0`/`rho1` (`tpk.rs:603-604`), `p0` (`tpk.rs:1315`), and `S + c0/c1` (`tpk.rs:452-453`) uses `div_floor_i128` or `div_ceil_i128`. The remaining `/ 2` sites are `l + (h - l) / 2` (with `h - l >= 2`, `h >= l`), `(bl + 1) / 2`, `stack.len() / 2`, and positive table bisection `(a + b) / 2`.
- **No `muld` on upper bounds / `mulu` on lower bounds**: All upper/lower bound multiplications round in the required outward direction.
- **Minor conservative difference (sound)**: In `tpk.rs:874-878, 888-892, 1211-1215, 1224-1228` and `tpk5.rs:373-377, 393-397`, subtracting `gn`/`go`/`ga`/`gb` clamps `big_m` at `0` when `gn >= big_m && big_m > 0` (whereas Python `tpk.py`/`tpk5.py` allows `M` to go negative), which is strictly more conservative.

### 1.4 `tpk5.rs` Fifth-Direction Bound, Monotonicity, the weak convention, and Tree Invariants
- **`Fifth::new` (`tpk5.rs:80-112`)**: `A_RANGE` is `[0, 1]` ($k=1,2$) and `[1/2, 1]` ($k=3$). `cheb_rat` is strictly increasing on each `A_RANGE[k]`. `c0lo = floor_s(c0n, c0d).max(-S)`, `s0up = sqrt_up(S - muld(c0lo, c0lo) + 1).min(S)`, `c1hi = ceil_s(c1n, c1d).min(S)`, `amul = ceil_s(a1^k)`.
- **`unit_bound` when `z < c0lo` (`tpk5.rs:135-140`)**: When `z' <= z/S < c0lo/S <= C <= 1` (for any sign of `c0lo` and `z`), $\arccos z' > \arccos C \ge 0$, so $\cos(\arccos z' - \arccos C)$ is decreasing in $C$ and increasing in $z'$. Substituting `c0lo/S` for $C$ and `z/S` for $z'$ is strictly sound; clamping `mm` to `[-S, S]` keeps `S + mm >= 0`.
- **the weak convention strictness**: All domain boxes and `a`-intervals are closed; all boundary contacts (`|q_{i+1}|^2 = q_{i+1} \cdot q_i`, `sa == sb`, `big_n == 8 * big_m`, `lhs == 81 * S^2`) are retained; every exclusion test requires strict inequality (`<` or `>`, returning `gap > 0`).
- **Closed splitting & tree invariant**: `shard_box` (`main.rs:28-82`) and `run_parallel` (`main.rs:253-262`) bisect into closed `(l, m)` and `(m, h)` with `l < m < h`, and `run_parallel` (`main.rs:387-394`) asserts `total_nodes + 1 == 2 * leaf_sum` on every `PASS`.
- **Zero float decisions**: `f64` appears solely in `u256::isqrt_u128` (`:342`, strictly bounded by integer square assertions), `main.rs` (`:290-291, 381-384, 419-421`, diagnostic logging only), and `tpk5.rs` (`:548-725`, diagnostic `fifthcheck`/`fifthgain` self-checks only).

### 1.5 Target & Control Parameter Audit vs `lf66d/`
All targets (`l22_32`, `l22_22`, `l22_33`, `c26up_g0`, `c26up_g1..7`, `c27up_g0a`, `c27up_g0b`, `c27up_g0c`, `e23m2`, `c22m0`, `e25m2`) and all 8 negative controls in `main.rs:800-947` match `lf66d/{cov2,cov3,cov4,cov4b,cov5}.py` exactly. Closed `gamma` slices cover `[-1, 1]` with shared endpoints:
- `c26up`: `[-1,-3/4]`, `[-3/4,-1/2]`, `[-1/2,-1/4]`, `[-1/4,0]`, `[0,1/4]`, `[1/4,1/2]`, `[1/2,3/4]`, `[3/4,1]`.
- `c27up`: `[-1,-49/50]`, `[-49/50,-4/5]`, `[-4/5,-3/4]`, plus `g1..g7`.

### 1.6 Note on `` Checksum & `csum` Discrepancies
1. **`SHA256SUMS` in ``**: All 5 `src/*.rs` files, `README.md`, `FAILURES.md`, and 8 of 11 logs pass `sha256sum -c SHA256SUMS`. Three log files (`logs/c27up_g0b.log`, `logs/controls.log`, `logs/ctl_fail_exit.log`) fail `sha256sum -c` because they were annotated/re-summarized in commit `6b7d2509` after `SHA256SUMS` was recorded.
2. **`csum` in `c26up_g1_7`, `c27up_check`, `l22_cross`**: Linux reproduces **every** GCP node count, leaf count, per-label leaf breakdown, `corr` counter, and `min_gap` bit-for-bit on `l22_32`, `c26up_g1..7`, `c27up_g0c`, `chk_cov4b_*`, `l22_22`, and `l22_33`. On `l22_32`, `csum` also matches GCP bit-for-bit (`06b8e0d51dddd30e`). On `c26up_g1_7`, `c27up_check`, and `l22_cross`, Linux's `csum` matches `main.rs:374-378` FNV-1a exactly (e.g. `44796257ece841f7` for `c26up_g1`), showing those three GCP logs were recorded before `main.rs:374-378` was finalized to its committed checksum formula.

---

## 2. Diagnostic Probe: `c26up_g0` Hole Box under `cov4b` (`logs/c26up_g0_hole_probe.log`)

Using an isolated probe binary in `/tmp/rust66_tail_probe/` (leaving `/tmp/rust66_tail_src/` untouched), we tested the exact `c26up_g0` hole box from `FAILURES.md`:
`[(0.2499949336051941, 0.24999499320983887), (0.7372199296951294, 0.7372199892997742), (0.43843066692352295, 0.4384307265281677), (0.8081081509590149, 0.8081082105636597), (-0.9743042588233948, -0.97430419921875)]`
(exact dyadic box of width $2^{-24} \approx 5.96\times 10^{-8}$ at `BSCALE = 2^48`):

| Probe Configuration | Verdict | Nodes | Leaves | `min_gap` | Notes |
|---|---|---|---|---|---|
| `cov4` baseline (`DEFAULT_ALPHAS`, no `Fifth`) | **FAIL** (`min_width`) | 1 | 0 `{}` | `None` | Reproduces `c26up_g0` `cov4` hole box |
| `cov4b`: `Fifth(1,4) + Fifth(2,96)`, 9 `COV4B_ALPHAS` | **PASS** | 1 | 1 `{inclined: 1}` | `2.354523e0` | Closes immediately via expanded `ALPHAS` (`f5:0`) |
| `cov4b`: `Fifth(1,4) + Fifth(2,96)`, 2 `DEFAULT_ALPHAS` | **PASS** | 1 | 1 `{inclined: 1}` | `2.759990e-1` | Closes immediately via fifth-direction gain (`f5:1`) |
| `Fifth(1,4) + Fifth(3,96)`, 9 `COV4B_ALPHAS` (diag only) | **PASS** | 1 | 1 `{inclined: 1}` | `2.354523e0` | Note: `k=2` (`Fifth(2,96)`) is the valid 3rd-pole bound for `c26up` |
| Widened $\pm 10^{-5}$ box, `Fifth(1,4) + Fifth(2,96)`, 9 `ALPHAS` | **PASS** | 1 | 1 `{inclined: 1}` | `2.344305e0` | Entire $\pm 10^{-5}$ neighborhood closes in 1 leaf |

**Finding**: The `c26up_g0` `cov4` hole is purely an artifact of `cov4` lacking both the fifth-direction bound and the expanded 9 `COV4B_ALPHAS`. Either `COV4B_ALPHAS` alone OR `Fifth(1,4) + Fifth(2,96)` alone closes the hole box in 1 node (`inclined: 1`), and `cov4b` closes the entire $\pm 10^{-5}$ neighborhood around it in 1 node.
