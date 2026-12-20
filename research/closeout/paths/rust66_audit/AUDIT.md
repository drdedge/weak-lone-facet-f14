# Line-by-Line Code & Specification Audit (`rust66_s66u` and `rust66_r10deps`)

Audited source: `` (`abbd86def`), extracted and checksum-verified (`SHA256SUMS` 100% `OK` in both crates).
Reference specifications: `research/closeout/paths/spec66/*.md`, `lf66b/{domain.py, logcover.py}`, `lf66c/{tpk.py, README.md}`.
Compiler audited under: `rustc 1.100.0 (0ef1bc386 2026-11-09)` with `--edition 2021 -O -C overflow-checks=yes` on Linux x86_64.

---

## Executive Verdicts & Findings Summary

| Target | Verdict | Summary |
|---|---|---|
| `u256.rs` (both crates) | **SOUND** | Exact carry/borrow, `mul_u128_u128`, `mul`, `div_rem` (even for `rhs >= 2^255`), `isqrt_u128`, `mul_div_floor/ceil_i128`, `mul_ge_i128`. |
| `rust66_s66u` (all 11 bands) | **SOUND** *(resolved by `6cc59568` / `7e3157789`)* | Original `abbd86def` had `< 1`-ulp `muld -> mulu` caveat at `main.rs:195-196`; fixed in `6cc59568` (11/11 Windows bands PASS, `1,005,802,733` nodes, `min_ratio >= 1,000,000,001`) and `7e3157789` (`research/closeout/paths/rust66_s66u_fix/`, all 11/11 GCP Linux Spot bands PASS, `1,005,802,733` nodes, `502,901,372` leaves, `nodes + 1 == 2 * leaves`, bit-for-bit cross-OS match with `6cc59568`, including `l26mixed_a1` `100,633,051` nodes `csum 8fe03d0565202971`). Valid-band `REJECT inward M` witness replayed locally on Linux from `f9464102` (byte-identical `src/` to `7e3157789`) in `logs/s66u_f94_controls.log`. |
| `rust66_r10deps::tpk.rs` & self-tests (`a27ang`, `c17base`, `e23b`) | **SOUND** | Faithful `i128`/`U256` port of `lf66c/tpk.py` with exact outward rounding and zero float decisions. |
| `rust66_r10deps`: `c17angles`, `c17both`, `c17high`, `a17joint` | **SOUND** | All domain boxes, thresholds, early-pole `kap` factors, turn rules, first-pole cuts, and strict checks match `spec66/`. |
| `rust66_r10deps`: `c18proof` | **SOUND-WITH-CAVEAT** | 0.5-ulp truncation in `(S + a1) / 2` (`deps.rs:453`) and `(S +- hh) / 2` (`deps.rs:472-473`) instead of `div_ceil_i128`; swamped by `min_gap >= 1.39e-7` (`~150,000` ulps). |
| `rust66_r10deps`: `e17prefix` | **BUG** | Outward-rounding violation in `cot_max` (`deps.rs:737`) when `c_max < 0` (up to ~1% underestimation of `M`) and in `sin(t_j)` (`deps.rs:776-777`) when `t_j < 0`. Needs fix & re-run before crediting as `E`. |
| `rust66_r10deps`: `l22quarter` | **BUG** | **Critical factor-of-`td` (`100x`) bug** in `plane_test_rotated` (`deps.rs:302`: `td * m_lo` instead of `td * td * m_lo`), making `big_m` 100x too small and falsely closing `3,849/19,036` leaves (`783/1024` in `22`). Must NOT be credited as `E`. |

---

## Prominent Issues Found

### 1. CRITICAL BUG — `rust66_r10deps/src/deps.rs:302` (`plane_test_rotated`, `l22quarter` only)
- **Code**:
  ```rust
  let den = m_lo * td - tn * arc.c1;
  ...
  let t_den_lo = mul_div_floor_i128(tn * S, den, td * m_lo);
  let mut big_m = divu(num, t_den_lo);
  ```
- **Defect**: By `spec66/l22quarter.md` §4(a), the denominator of $M$ is $t (1 - t d / m) = \frac{tn}{td} \cdot \frac{td \cdot m - tn \cdot d}{td \cdot m} = \frac{tn \cdot \text{den}}{td^2 \cdot m}$. Because `den` is scaled by $S$ and `m_lo` is scaled by $S$, `mul_div_floor_i128(tn * S, den, td * m_lo)` omits a factor of `td` in the denominator (requiring `td * td * m_lo`).
- **Impact**: For `tilts` with `td = 100`, `t_den_lo` is **100× too large** and `big_m` is **100× too small**. In GCP's `logs/l22quarter.log`, leaf index `5` (`plane_test_rotated`) closed `783 / 1024` leaves in `l22quarter_22`, `379 / 1024` in `l22quarter_32`, and `2687 / 16988` in `l22quarter_33`, explaining why `l22quarter` finished in only `2,047` / `33,975` nodes vs `55,905`–`975,519` nodes in the archive. Because `l22quarter_ctl` did not call `plane_test_rotated`, the control failed and did not expose the bug.
- **Additional issues in `plane_test_rotated`**:
  - `deps.rs:284`: `own_py = if py >= 0 { mulu(py, c_rot) } else { muld(py, c_rot) }` uses `muld` instead of `mulu` for negative `py` (1-ulp unsound upper bound).
  - `deps.rs:294, 302`: if `arc.c1 < 0`, `1 - t d / m` decreases in `m`, so `m_lo` overestimates `1 - t d / m` instead of using `m_hi` (`COMMON_meridian.md:38`).

### 2. OUTWARD-ROUNDING BUG — `rust66_r10deps/src/deps.rs:737, 776-777` (`e17prefix` only)
- **`deps.rs:737`**: `let cot_max = divu(c_max, s_min);` — when `c_max < 0` ($\theta \in (\pi/2, 2.13]$), dividing negative `c_max` by `s_min` (smaller positive sine) instead of `s_max` yields a **more negative** `cot_max` (`cot_buggy < cot_true`). That inflates `den = S - mulu(k, cot_max)` (`deps.rs:767`) and **underestimates `big_m`** (by up to ~1% on wide $\theta$ boxes in `[1.6, 2.13]`, contradicting `spec66/e17prefix.md:35` "cot$\theta$ upper bound uses $\theta_{lo}$").
- **`deps.rs:776-777`**: `ct0 - mulu(k, if st0 >= 0 { st1 } else { st0 })` (and `sn0`/`sn1`) uses `st0` (lower bound of $\sin t_j$) instead of `st1` (upper bound) when `st0 < 0` and `k > 0`. Overestimates $V_j$ by `k * (st1 - st0)` (~10–20 ulps, `~1e-11`).
- **Minor `< 1` ulp note (`deps.rs:675, 717-720`)**: `alpha = rat_lo(55, 100) < 0.55`. Because the path bound `(5)` RHS `C_{step-1}(alpha) * cos(th0 - alpha)` is increasing in `alpha` on `th0 >= step * alpha / (step - 1)`, `alpha_lo` is `~7.3e-13` smaller than exact `0.55` (harmless if the first-crossing threshold itself is `alpha_lo`).

### 3. OUTWARD-ROUNDING CAVEAT — `rust66_s66u/src/main.rs:195-196` (`check_feasible`)
- **Code**:
  ```rust
  let q_hi = q1
      .min(muld(spec.cap_ratio, hp.1))
      .min(divu(muld(spec.cap_ratio, hm.1), r0.max(1)));
  ```
- **Defect**: `q_hi` is an upper bound on $Q$, so both `cap_ratio * hp.1` and `cap_ratio * hm.1` must use `mulu`, not `muld`.
- **Impact**: At most `< 1` ulp ($\sim 9 \times 10^{-13}$ at $S = 2^{40}$) below `cap_ratio * H_hi`:
  - In `l23split`, `cap_ratio = rat_hi(14251, 10_000)` already carries `+0.0001` (`+1.1e8` ulps) slack above `57/40 = 1.425`, so `muld` never falls below `57/40 * H_hi`.
  - In `5/4` bands (`l24broad`, `l26region`, `l26mixed`, `l26pivot`), `e23bound`/`e25third` prove strict inequality $Q k < 5/4 H$, and all passing leaves satisfy `floor(10^9 * N_lo / M_hi) > 10^9` (`>= 1,100` ulps margin over `1`). Still, `mulu` should replace `muld` in any re-run.

### 4. MINOR 0.5-ULP CAVEATS — `rust66_r10deps/src/deps.rs:453, 472-473` (`c18proof`)
- `third_turn_radius_hi` (`deps.rs:453`): `(S + a1) / 2` truncates by 0.5 ulp when `S + a1` is odd (vs `div_ceil_i128(S + a1, 2)`). Swamped by interval overestimation on `[a0, a1]` when `y_hi > 0`; at `y_hi = 0` max is at `a1 = S`, where `S + S` is even.
- `sep_cos_hi` (`deps.rs:472-473`): `(S + hh) / 2` and `(S - hh) / 2` truncate by 0.5 ulp inside `squ` when odd; `c18proof` `min_gap` is `>= 1.39e-7` (`~150,000` ulps).

---

## Detailed Module-by-Module Audit

### 1. `u256.rs` (both crates)
- `add` (`:59-69`) and `sub` (`:72-87`): 4-limb `u64` ripple carry/borrow using `u128`/`i128` intermediates (`max s = 2^65 - 1`), asserting `carry == 0` / `borrow == 0`.
- `shl` (`:90-114`): handles `bits == 0` and `1..255`, shifts across limbs without `>= 64` shifts, asserts all shifted-out words/bits are `0`.
- `mul_u128_u128` (`:158-179`): schoolbook 64-bit limb split; max limb-column sum `< 2^66`, exact 256-bit result.
- `mul` (`:182-206`): checks `k = i + j >= 4` for both `self.0[i] != 0 && rhs.0[j] != 0` and `carry != 0`.
- `div_rem` (`:210-236`): 128-bit fast path + binary long division for 256-bit. Note: before `r = r.shl(1)` at bit `i`, `r <= a >> (i + 1) <= a >> 1 < 2^255`, so `r.shl(1)` never overflows even when `rhs >= 2^255` (verified in `check_audit.py`).
- `isqrt_u128` (`:296-322`): for `n < 2^104`, uses `(n as f64).sqrt()` strictly as an unverified hint and enforces exact integer `(g+1)^2 > n` and `g^2 <= n`; for `n >= 2^104`, initializes `x = 1 << ceil(bit_len(n) / 2) > floor(sqrt(n))` (`x <= 2^64`, so `x + n/x < 2^65`) and runs integer Newton iteration until `y >= x`.
- `mul_div_floor_i128` / `mul_div_ceil_i128` (`:344-379`): exact sign handling via `U256` product and `div_rem_u128` with checked `i128::try_from`.
- `U256::mul_ge_i128` (`:269-289`): handles zero/mixed signs without overflow.

### 2. Outward Rounding & Zero-Float-Decision Discipline
All `f64` occurrences across both crates were audited:
- **Diagnostic printing only**: `main.rs` / `deps.rs` wall-clock timings, `min_gap` formatting, and unresolved-box logging.
- **Unverified hint in `isqrt_u128`**: strictly bounded by integer assertions.
- **Unverified hint in `s66u.rs` (`hint_pk_for_quad`, `b5_ti`, `b6_ti`)**: selects integer `(ti, p_k)` with `8 <= p_k <= 16384` and `t_num / t_den in (1/2, 1]`, which is immediately evaluated via exact `i128`/`U256` outward-rounded `eval_one_exact` / `quad_div_ceil_rat`. Zero floats enter any decision.

### 3. `rust66_s66u` vs `spec66/{COMMON_3d_moment,l23split,l24broad,l26region,l26pivot}.md` & `lf66b/`
- **All 11 band boxes**:
  - Step 1 (`s in [.240, .708]`, `s_cuts_708`, types `(2, 2)`, `use_min_120 = true`):
    - `l23split`: `[0, 1]^2`, `Q in [1.50, 2.40]` (`q_cuts` split at `1.78`), `R in [1, 1.86]`, `cap = 1.4251`, `use_slab4 = false`.
    - `l24broad_a`, `_b1`, `_b2`: `[.1, 1] x [1, 1.2]`, `[1, 1.2] x [.1, 1]`, `[1, 1.2]^2`, `Q in [1.50, 2.20]` (`1.81, 1.91`), `R in [1, 1.50]`, `cap = 1.25` (`use_slab4 = true` on `b2`).
    - `l26region`, `l26mixed_a1`, `_a2`, `_b`: `[1.2, 1.4]^2`, `[.1, 1] x [1.2, 1.4]`, `[1, 1.2] x [1.2, 1.4]`, `[1.2, 1.4] x [.1, 1.2]`, `Q in [1.50, 2.30]` (`1.958`), `R in [1, 1.55]`, `cap = 1.25`, `use_slab4 = true`.
    - Tiling completeness over `[0.1, 1.4]^2` verified (`9/9` grid cells; confirmed in `check_audit.py`).
  - Step 3 (`s in [.240, .500]`, `s_cuts_500`, `Q in [1.37, 2.40]` (`1.85, 2.10`), `R in [1, 1.76]`, `cap = 1.25`, `use_min_120 = false`, `use_pred_l = true`):
    - `l26pivot_23`, `l26pivot_32`, `l26pivot_33`: type 2 in `[.10, 1.40]`, type 3 in `[-.02, 1.30]`, `kap = 1.115` (`> (1 + 7/sqrt(74))/(2 * 7/sqrt(74))`), `L(B)` applied only to `ptype == 3` on `b1 <= 0.70` with exact constants `d_* in [.81373, .81374]`, `z_* in [.58123, .58124]`, minimizer in `[.514, .515]`.
- **Fourth-component convexity order (`s66u.rs:1044-1063`)**: For each fixed `lam4`, `compute_arm_support_mode` evaluates at `b0` and `b1`, takes `max(b0, b1)` first, and only then takes pointwise `min` across `lam4`. Matches `l26region.md:34`.
- **`AzArc::from_u` (`s66u.rs:611-640`)**: Splits circle into 4 quadrants, asserts `u0 >= 0 || u1 <= 0`, computes exact endpoint bounds and `sec_hi = squ(S + t_hi^2)` with `t_hi = divu(u1 - u0, (S + muld(u0, u1)).max(1))`.
- **`C_3` tangent sign dispatch (`s66u.rs:435-443, 801-802`)**: `c3_t_params` computes `(t_lo, t_hi, d_lo, d_hi)` for `4 - 1/t^2`; `d_for_chi` selects `d_hi` when `chi_hi_lam >= 0` and `d_lo` when `chi_hi_lam < 0`.
- **the weak convention & invariants**: `scaled_ratio_floor` checks `ratio > 1_000_000_000` strictly (`main.rs:264, 857`), and `run_region` asserts `ran == n_cells` and `nodes + 1 == 2 * (moment_leaves + infeas_leaves)`.
- **Minor observation (`s66u.rs:680`)**: `slab_j_up` tests `in_slab` using `e_hi`; for all dyadic `slab6` endpoints used (`-1..1` at power-of-2 steps), `sa`/`rho` ceiling rounding easily covers the `O(S^{-2})` gap if `p_z / |P|` were within 1 ulp of a slab boundary.

### 4. `rust66_r10deps` vs `spec66/` & `lf66c/`
- `tpk.rs` (`Arc`, `Pivot`, `g_up`, `g3_enc`, `cut_lower`, `plane_test`, `Cube`, `volume_test`, `cover_box`): exact `i128`/`U256` match to `lf66c/tpk.py`.
- `c17_first_pole_cut_lo` (`deps.rs:27-76`): exact match to `COMMON_meridian.md` §5 and `c17angles.md`.
- `c22low_first_pole_cut_lo` (`deps.rs:81-169`): matches `lf66c/README.md` §R10.4 (1)–(2) (not invoked by any of the 7 deps, which pass `c22_two_sided = false`).
- `c17angles`, `c17both`, `c17high`, `a17joint`: all mode boxes, `kap` constants (`1`, `193/186`, `1.001`, `1.038`, `49/48`), turn rules, axial tests, and `c17_first_pole_cut_lo` thresholds (`0.1` vs `0.85`) match `spec66/`.
- `c18proof`: matches `spec66/c18proof.md`, with minor 0.5-ulp truncation caveat in `third_turn_radius_hi`/`sep_cos_hi`.
- `e17prefix`: Taylor `sin_cos_enc` degree-18 series and tail pad `ceil(|t|^19 / (18 * 18!)) + 4` are mathematically sound (verified in `check_audit.py`), **but** `cot_max` (`deps.rs:737`) and `sin(t_j)` (`deps.rs:776-777`) have outward-rounding sign bugs (`BUG`).
- `l22quarter`: `volume_test` and `inclined_plane_test` match `l22quarter.md`, **but** `plane_test_rotated` (`deps.rs:302`) has the critical 100× missing-`td` bug (`BUG`).
