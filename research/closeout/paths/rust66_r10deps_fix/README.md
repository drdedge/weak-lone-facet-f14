# `rust66_r10deps_fix` — Soundness & Outward-Rounding Fixes for `R10` Dependencies

Fixed clean-room exact `i128`/`U256` prover derived from `research/closeout/paths/rust66_r10deps/src/*.rs`, addressing all 3 audited defects in [`AUDIT.md`](../rust66_audit/AUDIT.md) without weakening any mathematical bound.

- **Compiler:** `rustc 1.100.0 (0ef1bc386 2026-11-09)` with `--edition 2021 -O -C overflow-checks=yes` (compiled strictly to `/tmp/rust66_fix_bin/rust66_r10deps_fix`; zero build artifacts in repo).
- **Shared modules (`src/u256.rs`, `src/tpk.rs`):** **Unchanged** (byte-identical to ``). Consequently, `c17angles`, `c17both`, `c17high`, and `a17joint` (already cross-OS verified `SOUND` in `rust66_audit`) were not re-run.
- **Executed modes on 4 cores:** `selftest`, `e17prefix` (plus `e17prefix_ctl_cot`), `c18proof` (`m9` bit-for-bit re-verified post-Stage-2 at `b1216910c973bcd5`, `m10` via `[0..768, 768..896, 896..1024]`, `m11` via `[0..512, 512..768, 768..896, 896..1024]`, `m12`, `ctl`), **`l22quarter_22` (FULL `0..1024` PASS)**, **`l22quarter_33` (FULL `0..1024` PASS)**, **`l22quarter_32` (`1,024/1,024` shards PASS across `0..896`, `896..960` + 16-way `951`, `960..1024` + 16-way `1011`)**, `l22quarter_ctl` (plus `l22quarter_ctl_td`), `ctl-fail-exit` (`rc=1`). **ALL 7 R10 dependencies (`S66p2`) are now 100% closed!**

---

## 1. Exact Diff & Soundness Audit of Fixes (`src/deps.rs`, `src/main.rs`)

### A. `l22quarter` — `plane_test_rotated` (`src/deps.rs`)
1. **Missing `td` factor (`td^2 * m_ref` vs `td * m_lo`):**
   - **Bug:** `t_den_lo = mul_div_floor_i128(tn * S, den, td * m_lo)` omitted a factor of `td`, making `t_den_lo` `100x` too large and `big_m` `100x` too small for `td = 100`.
   - **Fix:** Exact 256-bit floor computation `U256::mul_u128_u128((tn as u128) * (S as u128), den as u128).div_floor(U256::mul_u128_u128((td as u128) * (td as u128), m_ref as u128))`, matching `t*(1 - t*c1/m_ref) = (tn*den)/(td^2*m_ref)` scaled by `S`. Added `one_th > 1000 * S` overflow guard (valid since `-d <= 1/r - d => 1 - t*d/m <= 1 + t*h`, so `M >= (1 + t*h)^3 / t > 1.8e9 >> N`).
2. **Signed `own_py` (`py < 0`):**
   - **Bug:** `if py >= 0 { mulu(py, c_rot) } else { muld(py, c_rot) }` used `muld` (rounds toward `-inf`) for negative `py`, violating `own_py >= py * c_rot`.
   - **Fix:** `let own_py = mulu(py, c_rot);` — `mul_div_ceil_i128` rounds toward `+inf` for both `py >= 0` and `py < 0`.
3. **`arc.c1 < 0` monotonicity in `m`:**
   - **Bug:** Used `m_lo` unconditionally in `den = m_lo * td - tn * arc.c1`. When `arc.c1 < 0`, `1 - t*d/m` decreases in `m`, so `m_lo` overestimated `1 - t*d/m`.
   - **Fix:** `let m_hi = mulu(arc.shi, c_rot);` and `let m_ref = if arc.c1 >= 0 { m_lo } else { m_hi };`, with `den = m_ref * td - tn * arc.c1 > 0` (always positive when `arc.c1 < 0`).
   - *(Note: unrotated `plane_test` / `plane_test_ext` use the triangle form `T = t / (r * (w - t*d))` where `w - t*d` increases in `w` regardless of the sign of `d`, so `w_lo * td - tn * arc.c1` remains unconditionally sound.)*
4. **Stage 2 turn-bound precision & `ulim = 0.85` (`l22quarter_32`/`33`):**
   - **Root cause:** Fixed 32-step `third_turn_radius_hi` gave `~0.0025` slack on `[0.9, 1.0]`, causing `l22quarter_33` shard `1014` to fail at `min_width` (with `rhi_32 = 0.750000007 > 0.75` vs exact `0.747099 < 0.75`); `ulim = 0.10` omitted the valid `c17` first-pole cut on `u in (0.10, 0.85]` (`COMMON_meridian.md:53`); `3,3` omitted symmetric arm ordering `d <= f` (`spec66/l22quarter.md:12,59`).
   - **Fix:** Kept `third_turn_radius_hi` untouched (preserving `c18proof` bit-for-bit); added exact adaptive `turn_exceeds` (16 intervals × depth-8 bisection, strict `<`), `cos_delta_hi` (allows `< 0` when `delta > pi/2`), `find_turn_c_lo` (guarded by `turn_exceeds(..., 0)` so `theta < pi/2`), `3,3` ordering `b_lo(b[0].0) > b_hi(b[1].1)`, and `ulim = rat_hi(85, 100)`.
   - *(Note: `c22low_first_pole_cut_lo` in `src/deps.rs:109` is dead code across all 7 R10 dependencies — `c22_two_sided` is `false` at every call site; flagged separately for any future caller to pass `g_hi = -g0`.)*
5. **Regression controls:** `l22quarter_ctl` executes `inclined_plane_test` and `plane_test_rotated`; `l22quarter_ctl_td` catches missing `td`.

### B. `e17prefix` (`src/deps.rs`)
1. **`cot_max` sign bug (`c_max < 0`):**
   - **Bug:** `divu(c_max, s_min)` underestimated `cot` (more negative) when `c_max < 0` (`theta > pi/2`), inflating `den = S - mulu(k, cot_max)` and underestimating `big_m`.
   - **Fix:** Since `cot(theta)` is strictly decreasing on `(0, pi)` (`[th0, th1] subset [0.54, 2.14]`), `cot_max` evaluates at `th0`: `if c0_hi >= 0 { divu(c0_hi, s0_lo) } else { divu(c0_hi, s0_hi) }`. Verified `divu` rounds toward `+inf` on negative numerators.
2. **`sin(t_j)` sign bug (`st0 < 0`):**
   - **Bug:** `ct0 - mulu(k, if st0 >= 0 { st1 } else { st0 })` used `st0` (lower bound) when `st0 < 0`, overestimating `V_j` because `k > 0`.
   - **Fix:** Unconditionally use upper bound `st1` / `sn1` (`ct0 - mulu(k, st1)`, `cn0 - mulu(k, sn1)`).
3. **`alpha` & `delta` outward rounding + `.max(1)` denominator guards:**
   - Bound (5) uses `alpha_hi = rat_hi(55, 100)` for `th0 * (step - 1) >= alpha_hi * step` and `(th0 - alpha_hi).max(0)`, `alpha_lo = rat_lo(55, 100)` for `C_{step-1}(alpha_lo)`, and asserts base-proof `3 * C_3(pi_lo - alpha_lo - delta_hi) < cos_d_lo`.
   - `c7p` uses `delta_lo = rat_lo(delta_num, 1000)` in `(pi_lo + delta_lo) / 7`.
   - Replaced `.max(1)` denominator clamps in `h_pt` and `big_m` (`k_den_lo = muld(k, den)`) with explicit `<= 0` skips so rounding to `0` can never underestimate `big_m` or `h_hi`.
4. **Regression control:** Added `e17prefix_ctl_cot` testing witness box `(J=4, step=4, p=57/40, th=[1.65, 1.78], r=[0.46868, 0.46968])`, where fixed `cot_max` gives `7.999335 <= 8` (`closed=None`) while buggy `divu(c_max, s_min)` gives `8.001131 > 8` and falsely closes.

### C. `c18proof` & `inclined_plane_test` (`src/deps.rs`)
1. **`third_turn_radius_hi` & `sep_cos_hi`:** Replaced truncating `(S + a1) / 2` and `(S +- hh) / 2`, `(S +- bb) / 2` with `div_ceil_i128(..., 2)`.
2. **`inclined_plane_test`:** Replaced truncating `(S - g0) / 2` and `(S + g1) / 2` in `cp_hi` / `sp_hi` with `div_ceil_i128(..., 2)`, and replaced `.max(1)` in `j_hi` denominators with `if rw_lo <= 0 || bz_lo <= 0 { return None; }`.

### D. CLI Sharding (`src/deps.rs`, `src/main.rs`)
Added `run_5d_range` and optional `[start end]` shard-range CLI arguments on `c18proof_{m9,m10,m11,m12}` and `l22quarter_{22,32,33}` plus progress logging, preserving exact tree invariants (`nodes + slice_len == 2 * leaves`, global union `sum(nodes) + 1023 + 1 == 2 * sum(leaves)`).

---

## 2. Execution Results & Comparison vs Buggy `rust66_r10deps`

| Mode / Case | Fixed Verdict | Fixed Nodes | Fixed Leaves | Fixed `min_gap` / `min_ratio` | Fixed Checksum | Wall (4 cores) | Buggy `rust66_r10deps` Comparison |
|---|---|---:|---:|---|---|---:|---|
| `a27ang_32_main` | PASS | 5,499 | 2,750 | `4.179010e-3` | `a8dee6e07a052ae7` | 2.284s | Identical (`5,499` / `a8dee6e07a052ae7`) |
| `a27ang_33_main` | PASS | 2,899 | 1,450 | `8.375205e-3` | `dcb7d22b7389e545` | 0.706s | Identical (`2,899` / `dcb7d22b7389e545`) |
| `a27ang_32_ctl_glo-1` | FAIL (exp) | 8,593 | 4,263 | `7.540257e-8` | `2d2cec8da75a6545` | 3.077s | Identical |
| `a27ang_33_ctl_glo-1` | FAIL (exp) | 114 | 0 | `None` | `e604823a24902a31` | 0.037s | Identical |
| `c17base_m1_main` | PASS | 27,643 | 13,822 | `1.127128e-3` | `5a340c78a06a736b` | 2.888s | Identical (`27,643` / `5a340c78a06a736b`) |
| `c17base_m1_ctl_cap1` | FAIL (exp) | 200,001 | 99,996 | `1.133021e-4` | `0f0943db9d4dcea2` | 28.653s | Identical |
| `ctl-fail-exit` | FAIL (`rc=1`) | 550 | 97 | `2.506257e-2` | `c27e77d7971fe46b` | 0.316s | `rc=1` verified (`OVERALL: FAIL`) |
| `e17prefix_J3` | PASS | 1,063 | 532 | `8000095` (`*1e6`) | — | 2.595s | `1,063` / `532` / `8000095` |
| `e17prefix_J4` | PASS | 1,835 | 918 | `8000147` (`*1e6`) | — | 4.465s | Was `8000148` (shifted `-1` after rounding fix) |
| `e17prefix_J3` (`p=1.10`) | FAIL (exp) | 132 | 46 | `-1` | — | 0.212s | Identical |
| `e17prefix_ctl_cot` | FAIL (exp) | 1 | 0 | `None` | — | — | New regression ctl (`closed=None`) |
| `c18proof_m9_22` | PASS | 145,759 | 72,880 | `6.526526e-5` | `b1216910c973bcd5` | 8.957s | Identical (re-verified post-Stage-2) |
| `c18proof_m10_32` (`0..1024` union) | PASS | 3,497,135 | 1,748,568 | `1.390090e-7` | per-slice | 500.609s | Identical total (`3,497,135` / `1,748,568` / `1.390090e-7`) |
| `c18proof_m11_23` (`0..1024` union) | PASS | 4,295,021 | 2,147,511 | `1.334470e-6` | per-slice | 521.111s | Identical total (`4,295,021` / `2,147,511` / `1.334470e-6`) |
| `c18proof_m12_33` | PASS | 514,583 | 257,292 | `5.072320e-5` | `2b2fe3ba5eb085d5` | 87.921s | Identical |
| `c18proof_ctl` | FAIL (exp) | 100,001 | 49,994 | `1.084318e-6` | `e03b6a363d0b72c7` | 32.831s | Identical |
| `l22quarter_22` (`0..1024`) | PASS | 119,681 | 59,841 | `6.796618e-6` | `372245b4f2450d64` | 58.334s | Buggy closed in `2,047` nodes (`783` false rotated leaves) |
| `l22quarter_33` (`0..1024`) | PASS | 242,827 | 121,414 | `1.127755e-5` | `c884e75dbeea683b` | 73.060s | Buggy closed in `33,975` nodes (`2,687` false leaves) |
| `l22quarter_32` (`0..896`) | PASS | 186,338 | 93,617 | `2.927750e-5` | `86256e32d94fbe16` | 24.198s | Buggy closed full `32` in `2,047` nodes (`379` false leaves) |
| `l22quarter_32` (`896..960`, 63/64) | PASS (partial log) | per-shard | per-shard | per-shard | — | <240s | Shards `896..950, 952..959` all `ok=true` (incl. `950`: `283,215` nodes) |
| `l22quarter_32` (`951..952`, 16/16 subs) | PASS | 841,605 | 420,803 | `2.059273e-6` | — | 253.205s | Exact 16-way split of `shards[951]` using unchanged `src/*.rs` |
| `l22quarter_32` (`960..1024`, 63/64) | PASS (partial log) | per-shard | per-shard | per-shard | — | <240s | Shards `960..1010, 1012..1023` all `ok=true` (incl. `1010`: `238,453` nodes) |
| `l22quarter_32` (`1011..1012`, 16/16 subs) | PASS | 703,637 | 351,819 | `3.175576e-6` | — | 215.401s | Exact 16-way split of `shards[1011]` using unchanged `src/*.rs` |
| `l22quarter_ctl` | FAIL (exp) | 50,001 | 24,995 | `2.108342e-4` | `e2b30c8606110290` | 39.652s | Includes rotated/inclined tests + `ulim=0.85` |
| `l22quarter_ctl_td` | FAIL (exp) | 1 | 0 | `None` | `a8c7f832281a39c5` | 0.001s | Regression ctl catching missing `td` |

`c18proof_m10` shard breakdown: `[0..768]` `241,114` / `120,941` (`22.025s`), `[768..896]` `128` / `128` (`0.007s`), `[896..1024]` `3,254,870` / `1,627,499` (`478.577s`), plus `1,023` split nodes = `3,497,135` nodes / `1,748,568` leaves.
`c18proof_m11` shard breakdown: `[0..512]` `243,406` / `121,959` (`24.724s`), `[512..768]` `2,882` / `1,569` (`0.869s`), `[768..896]` `2,334,986` / `1,167,557` (`322.390s`), `[896..1024]` `1,712,724` / `856,426` (`173.128s`), plus `1,023` split nodes = `4,295,021` nodes / `2,147,511` leaves.

---

## 3. Optional Single-Invocation Confirmation (`l22quarter_32` on 24 cores)

All `1,024/1,024` shards of `l22quarter_32` passed cleanly on Linux 4 cores (`951` and `1011` split 16-way on unchanged `src/{u256,tpk,deps}.rs` to stay within the 590s per-command limit). On a 24-core host with no wall limit, `l22quarter_32` can be run in one invocation for a single combined checksum:
```bash
/tmp/rust66_fix_bin/rust66_r10deps_fix l22quarter_32
```

---

## 4. Verification & Checksums

```bash
python3 -IBS research/closeout/paths/rust66_r10deps_fix/verify_fixes.py \
  | tee research/closeout/paths/rust66_r10deps_fix/verify.log
sha256sum -c SHA256SUMS
```
