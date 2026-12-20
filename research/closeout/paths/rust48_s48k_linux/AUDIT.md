# Line-by-Line Code & Specification Audit (`rust48_s48k_linux`)

Audited source: `research/closeout/paths/rust48_s48k_linux/src/{u256.rs,gm.rs,tpk.rs,h42.rs,z41.rs,main.rs}`.
Reference specifications: `research/closeout/paths/spec48/` (`88a61112`, reviewed v1).
Audit checker: [`check_s48k_audit.py`](research/closeout/paths/rust48_s48k_linux/check_s48k_audit.py) (pure `int`/`Fraction`, zero floats; run log in [`verify.log`](research/closeout/paths/rust48_s48k_linux/verify.log)).

---

## Executive Verdicts by Module

| Module | Verdict | Summary |
|---|---|---|
| [`u256.rs`](research/closeout/paths/rust48_s48k_linux/src/u256.rs) | **SOUND** | Exact 256-bit arithmetic (`add`, `sub`, `shl`, `mul_u128_u128`, `mul`, `div_rem` safe for `rhs >= 2^255`, `isqrt_u128`, `mul_div_floor/ceil_i128`, `mul_ge_i128`, `I256`, `Rat`). |
| [`gm.rs`](research/closeout/paths/rust48_s48k_linux/src/gm.rs) | **SOUND** | Exact outward-rounded `muld`/`mulu`/`divd`/`divu`/`sqd`/`squ`, degree-18/20 `sin_cos_enc`, `acos_enc`, `g3_enc`, `g4_enc`, `g_enc_exact(5..=9)`, `b_z_up`, `g_tangent_params`, `h_depth_enc`, `AzArc`, `Mesh`, `slab_j_up`, `quad_div_ceil_rat`. Zero floats in decisions (`f64` only in `hint_pk_for_quad`). |
| [`tpk.rs`](research/closeout/paths/rust48_s48k_linux/src/tpk.rs) | **SOUND-WITH-CAVEAT** | `Arc`, `Pivot`, `Fan`, `cut_lower`, `c22low_cut_lo`, `plane_test_s48`, `volume_test_mesh`, `support_neg_third_empty`, `cover_box5_with_w0` are sound. **Caveat (`tpk.rs:584`)**: `pred_clip_empty` uses `mulu(piv.arc.c1, d_prev_hi)` even when `c1 < 0` (should use `d_prev_lo`); `< 1` ulp dip (`-0.2` ulps) only at `c1 = -S` with `prev_0_8` where `bound < 0 <= r_lo`. Minor proof note (`tpk.rs:408`): `.max(0)` on `a_t` is sound because `x >= x_opp` guarantees `A_true >= 0`. |
| [`h42.rs`](research/closeout/paths/rust48_s48k_linux/src/h42.rs) | **SOUND** | Exact sheared-section provers `h42chord` (`M`/`N`) and `h42bridge` (`Q`/`R`): prefix ball corner guard (`400/267 = 2/1.335`), predecessor clips (including signed `b1 < 0` branching), weighted secant lower bound, positive-side `pred_height_upper` & `short2_pred_row_ok`, opposite-sign `cube_lo`, `x < 0` tail (`sigma = +1` only), strict `margin > target_t`, `nodes + 1 == 2 * leaves`. |
| [`z41.rs`](research/closeout/paths/rust48_s48k_linux/src/z41.rs) | **BUG** | Meridian provers (`z41meridian`, `z41long`, `z41wide`, `z41L`, `h42radius`, `z41lower`, `z41MN`), `z41guard`, `z41prefix`/`z41short` engines, and `run_meridian_spec_par` are sound. **BUG (`z41.rs:1207`)**: `eval_ko_box` omits `+ nu * eps * c * py` in `t_up` while `outer_24_up_2scale` uses `eps = 0.20`, breaking `int T = 0` on asymmetric `lam`. **Caveats**: `z41.rs:942-943` (`u_lo`/`u_hi` sign flip for `B < 0`) and `z41.rs:968` (latent `2^40`x `S`-scale loss in unreachable fallback for `base > 8192`). |
| [`main.rs`](research/closeout/paths/rust48_s48k_linux/src/main.rs) | **BUG** | CLI dispatch, unit tests, and controls. **BUG (`main.rs:329-330, 342`)**: `z41prefix` (`ShortRadius`, `ShortNegU2`) and `z41short` (`ShortU3Ge08`) with `chain_n = 8` only run `pivot_i = 2`, omitting crossing indices `i = 3..=6` (`2..=n-2`). |

---

## Executive Verdicts by `spec48` Target

| `spec48` Target | Code Scope | Verdict | Notes & Log Status |
|---|---|---|---|
| `z41prefix` (`LongRadius`, `n=4`) | `z41.rs:59-403`, `main.rs:331` | **SOUND** | Only `i = 2` exists (`2..n-2`); `z41pre_long_r` passed in `logs/z41prefix.log` (`189` nodes). |
| `z41prefix` (`ShortRadius`, `ShortNegU2`, `n=8`) | `z41.rs:59-403`, `main.rs:329-330` | **BUG** | `main.rs:329-330` only runs `pi = 2`, omitting `i = 3, 4, 5, 6` (`z41prefix.md` §6 requires `i = 2..=6`). Engine in `z41.rs` already supports `pi >= 3`. |
| `z41short` (`u_3^S >= 0.8`, `n=8`) | `z41.rs:102-116, 124-403`, `main.rs:342` | **BUG** | `main.rs:342` only runs `pi = 2`, omitting `i = 3, 4, 5, 6` (`z41short.md` §2 & `z41prefix.md` §6 require `i = 2..=6`). |
| `z41guard` | `z41.rs:801-860` | **SOUND** | `S3@-0.10`, `S3@-0.076`, `L3@-0.313`, and `H_i` bounds across all 6 `KoArm`s pass (`logs/z41guard.log`). |
| `z41meridian` (`z41C/D`, 8 specs) | `z41.rs:704-713`, `tpk.rs` | **SOUND-WITH-CAVEAT** | Matches `z41AJ.md` (`cut=0.8`, `B_pre=1.333`, `kappa in {1, 1.125, 1.17}`). Minor `< 1` ulp caveat at `tpk.rs:584` (`pred_clip_empty` at `c1 = -S` only). Logs: `d2_S2/S3`, `r3_S2/S3`, `r4_S2/S3` PASS; `r2_S2` running; `r2_S3` not yet run separately. |
| `z41long` (`z41G/H`, 4 specs) | `z41.rs:714-719`, `tpk.rs` | **SOUND-WITH-CAVEAT** | Matches `z41AJ.md` (`L_5/L_6`, `r in [.333333, 1]` superset, `kappa=1.25`, `p08`). Minor caveat `tpk.rs:584`. All 4 PASS in `logs/z41long.log` (39s). |
| `z41wide` (`z41I/J`, 6 specs) | `z41.rs:720-727`, `tpk.rs` | **SOUND-WITH-CAVEAT** | Matches `z41AJ.md` §4b (`L_3` uses `p23`, `L_4` & `S_3` use `p08`, `kappa in {1, 1.125, 1.25}`, cube/octahedron volume test). Minor caveat `tpk.rs:584`. All 6 PASS in `logs/z41wide.log` (415s). |
| `z41L` (`L_4` strengthening, 2 specs) | `z41.rs:728-731`, `tpk.rs` | **SOUND-WITH-CAVEAT** | Matches `z41AJ.md` §4b (`gam in [-0.84, -0.5]`, `p08`, `kappa=1.25`). Minor caveat `tpk.rs:584`. Logs incomplete (`z41L_L4_S3` hit old 2M node cap; `z41L.log` timed out at 550s). |
| `h42radius` (8 specs) | `z41.rs:732-741`, `tpk.rs` | **SOUND-WITH-CAVEAT** | Matches `h42radius.md` (`L_3/L_4/L_5` use `p23`, `L_6/S_3` use `p08`, `kappa in {1.25, 1.335, 1.374}`). Minor caveat `tpk.rs:584`. Logs: `L4_S2/S3`, `L3_S3`, `L5_S3`, `L6_S2/S3` PASS; `L3_S2` hit old 1.5M cap; `L5_S2` timed out at 540s. |
| `z41lower` (2 specs) | `z41.rs:450-465, 527-531, 742-745` | **SOUND-WITH-CAVEAT** | Matches `z41lower.md` (`ua` boxes, `ub=(-0.076, 0.8)`, `z41lower_r3_clip_empty` sound). Minor caveat `tpk.rs:584`. Both PASS in `logs/z41lower.log` (62s). |
| `z41MN` (2 specs) | `z41.rs:746-750`, `tpk.rs` | **SOUND-WITH-CAVEAT** | Matches `z41MN.md` (`L_4` `[-1, .666667]`, `a in [.80, 1]`, `p23`, `kappa=1.335`, `gam in [-.5, 1]`). Minor caveat `tpk.rs:584`. Both PASS in `logs/z41MN.log` (68s). |
| `z41ko` (12 ordered pairs) | `z41.rs:862-1253, 1308-1476` | **BUG** | Unit scale `1,024,000,000` misreading correctly withdrawn (`ratio > 1_000_000_000` strict at `z41.rs:1223`). **BUG (`z41.rs:1207`)**: `t_up` omits `+ nu * eps * c * py`. **Caveats**: `z41.rs:942-943` & `968`. Timed out at 540s (`logs/z41ko.log`). |
| `z41extension` (8 segments, `41`/`14`) | `z41.rs:862-1306, 1345-1471` | **BUG** | Segments `[316,330], [330,352], [352,406], [406,500]` and `L3ext`/`S2` arms match `z41extension.md`. Inherits **BUG (`z41.rs:1207`)** and caveats `z41.rs:942-943, 968`. No log yet. |
| `h42chord` (`h42M` / `h42N`) | `h42.rs:54-96, 154-695` | **SOUND** | Exact match to `COMMON_chord48.md`, `h42M.md`, `h42N.md`. All 16 band-sides PASS in `logs/h42chord.log` (39s). |
| `h42bridge` (`h42Q` / `h42R`) | `h42.rs:98-695` | **SOUND** | Exact match to `COMMON_chord48.md`, `h42Q.md`, `h42R.md`, `h42bridge.md`. All 16 band-sides PASS in `logs/h42bridge.log` (186s). |

---

## Detailed Findings (Exact Line Numbers)

### 1. CRITICAL BUG — `z41.rs:1207` (`eval_ko_box`, affects `z41ko` & `z41extension`)
- **Code (`z41.rs:1207`)**:
  ```rust
  let t_up = px + mulu(spec.nu, if pz >= 0 { mulu(s1, pz) } else { mulu(s0, pz) });
  ```
- **Defect**: In `outer_24_up_2scale` (`z41.rs:935-943`), `M_up` is computed for the tilted functional
  $$T(x, y, z) = x + \nu (s z + \varepsilon c y), \qquad p = \frac{\nu(1+\varepsilon)}{2}, \quad q = \frac{\nu(1-\varepsilon)}{2},$$
  with `spec.eps = rat_lo(20, 100)` (`0.20`). On the negative-moment side, `eval_ko_box` evaluates `t_up` as $x + \nu s z$, **omitting the $+\nu \varepsilon c y$ term**.
- **Impact**: By `COMMON_tilted3d48.md` §2 (line 54) & §3 (line 64), $\int T = 0$ only links $\int (-T)_+$ and $\int T_+$ for the **same** $T$. Because `lam[i]` depends on the asymmetric arm supports (`arm_p`, `arm_m`, `AzArc`) and is NOT symmetric under $y \mapsto -y$, omitting $\nu \varepsilon c y$ causes $-t_{\text{up}}$ to overestimate $(-T)_+$ on vertices with $y > 0$ (e.g., at $P = (-1, 5, 0)$ with $\nu = 0.5, \varepsilon = 0.2, c = 0.95$, $-T_0 = 1.0$ vs $-T_\varepsilon = 0.525$, a $1.9\times$ overestimate). In `logs/ctl-fail-exit.log`, `305` leaves falsely passed on the invalid domain $s \in [0.20, 0.25]$.
- **Required Fix**: Compute `c_lo = sqd((S - mulu(s1, s1)).max(0))` and `c_hi = squ((S - muld(s0, s0)).max(0))`, bound `eps * c * py` upward (`let py = vy * S; let eps_c_py = mulu(spec.eps, if py >= 0 { mulu(c_hi, py) } else { mulu(c_lo, py) });`), and add `mulu(spec.nu, eps_c_py)` (or combine `sz_hi + eps_c_py` before `mulu(spec.nu, ...)`).

### 2. CRITICAL BUG — `main.rs:329-330, 342` (Missing `pivot_i = 3..=6` in `z41prefix` & `z41short`)
- **Code (`main.rs:328-332, 342`)**:
  ```rust
  ("z41pre_short_r", PrefixCase::ShortRadius { cap_num: 78, cap_den: 100 }, 8u32, 2u32),
  ("z41pre_short_neg_u2", PrefixCase::ShortNegU2, 8, 2),
  ("z41pre_long_r", PrefixCase::LongRadius { cap_num: 616, cap_den: 1000 }, 4, 2),
  ...
  let r = run_prefix_case("z41short_u3_08", PrefixCase::ShortU3Ge08, 8, 2, true, false, 200_000, box_rat_lo(1, 10_000));
  ```
- **Defect**: By `z41prefix.md` §§2, 6 and `z41short.md` §2, for $n_A = 8$ (`ShortRadius`, `ShortNegU2`, `ShortU3Ge08`), the first long pole crossing $\alpha = 0.7$ can occur at any index $i \in \{2, 3, 4, 5, 6\}$ (`2..=n-2`). Although `z41.rs::run_prefix_case` implements `pivot_i >= 3` (`z41.rs:164-174, 206-209, 263-267, 372-374`), `main.rs` only runs `pi = 2` (confirmed in `logs/z41prefix.log` and `logs/z41short.log`). Note: `z41pre_long_r` (`n_A = 4`) only has $i = 2$, so it is unaffected and **SOUND**.
- **Required Fix**: Loop `for pi in 2..=6` for the three `chain_n = 8` prefix/short exclusions.

### 3. OUTWARD-ROUNDING CAVEAT — `z41.rs:942-943` (`outer_24_up_2scale`)
- **Code (`z41.rs:942-943`)**:
  ```rust
  let u_lo = S - mulu(p_hi, bp1.max(0)) - muld(p, bp1.min(0)) - mulu(q_hi, bm1.max(0)) - muld(q, bm1.min(0));
  let u_hi = S - muld(p, bp0.max(0)) - mulu(p_hi, bp0.min(0)) - muld(q, bm0.max(0)) - mulu(q_hi, bm0.min(0));
  ```
- **Defect**: For negative `bp1 < 0` or `bm1 < 0`, `muld(p, bp1.min(0)) <= p * bp1`, so subtracting `muld` makes `u_lo` `< 1` ulp **too large**. Conversely, subtracting `mulu(p_hi, bp0.min(0))` makes `u_hi` `< 1` ulp **too small**.
- **Required Fix**: Use `mulu(p, bp1.min(0))` / `mulu(q, bm1.min(0))` in `u_lo`, and `muld(p_hi, bp0.min(0))` / `muld(q_hi, bm0.min(0))` in `u_hi`.

### 4. LATENT SCALING CAVEAT — `z41.rs:966-968` (`outer_24_up_2scale` fallback)
- **Code (`z41.rs:966-968`)**:
  ```rust
  let t1 = b2.mul(U256::from_u128(S as u128)).div_ceil(den_a);
  let t2 = b2.div_ceil(den_b);
  t1.mul(t2).div_ceil(U256::from_u128(S as u128)).to_u128_checked() as i128
  ```
- **Defect**: `b2` is $S^2$-scaled, `den_a = cs_lo * x` is $S^2$-scaled, and `den_b = 2 * S * pq_lo` is $S^2$-scaled. Thus `t1` is $S^1$-scaled and `t2` is $S^0$-scaled (unscaled), so `t1 * t2` is already $S^1$-scaled. Dividing by `S` at line 968 strips the scale factor (`2^40`× underestimate).
- **Reachability**: `b2.bit_len() * 2 + 40 <= 255` (`z41.rs:960`) holds whenever `base <= 8192 * S`. All `S48k` K/O domains have `base <= 3 * S` (`b2.bit_len() <= 84`), so the fast path (`z41.rs:961-964`) always executes. Still, `.div_ceil(S)` should be removed from line 968.

### 5. OUTWARD-ROUNDING CAVEAT — `tpk.rs:584` (`pred_clip_empty`)
- **Code (`tpk.rs:584`)**:
  ```rust
  let bound = mulu(piv.arc.c1, d_prev_hi) + mulu(piv.arc.shi, s_prev_hi);
  ```
- **Defect**: When `piv.arc.c1 < 0`, `c1 * d_prev` decreases in `d_prev`, so the upper bound requires `d_prev_lo` (`if piv.arc.c1 >= 0 { d_prev_hi } else { d_prev_lo }`).
- **Impact**: For `prev_2_3` (`z41.rs:429`), `d_prev_hi = rat_hi(666_666, 1_000_000) < 2/3` (`~7e8` ulps conservative). For `prev_0_8` (`z41.rs:469`), `d_prev_hi = rat_hi(8, 10)` dips `0.2` ulps below `-0.8 * S` at `c1 = -S` (where `bound < 0 <= r_lo` anyway); for all `-S < c1 < 0`, the `+0.4`-ulp slack in `s_prev_hi = rat_hi(6, 10)` keeps `bound >= exact`.

### 6. MINOR PROOF NOTE — `tpk.rs:408` (`e25third_cut_lo`)
- At `tpk.rs:408`, `a_t = (x - mul_div_ceil_i128(tn, height, td)).max(0)` clamps rather than returning `0` if negative (unlike `c22low_cut_lo` at `tpk.rs:310`). Because `x >= x_opp` (`tpk.rs:390`) certifies $x - t H_2^{\text{true}}(x) \ge 0$ in exact reals, `a_t` can only be negative by 1–3 ulps of upward rounding in `height` (`tpk.rs:406`), so clamping to `0` remains $\le A_{\text{true}}$ and sound.

---

## Checklist of the 4 Anti-Bug Classes (from `rust66_audit`)

1. **Missing denominator powers / missing `* S` scale factors**:
   - `plane_test_s48` (`tpk.rs:468-470`): `big_t` uses `tn << 120` over `own.rlo * (w_lo * td - tn * c1)`, exact (`S^3 / S^2 = S`).
   - `cut_lower` (`tpk.rs:219-231`): `c4 << 40` over `td^2 * tn * xn * b3` (`S^5 / S^4 = S`), exact.
   - `c22low_cut_lo` (`tpk.rs:286`): `x_opp = ceil(tn * S^2 / (td * den_x))`, exact.
   - `e25third_cut_lo` (`tpk.rs:382, 390`): `den = bottom * td + tn * c0` includes `td`, so `ceil(tn * S^2 / den_x)` is exact.
   - `volume_test_mesh` (`tpk.rs:557-568`): `lam^3 * s / S^3` and `total * dl > 81 * S^2`, exact.
   - `h42.rs:374, 569`: `divu(..., 3 * S)` and `divu(num, nx * cfg.eps)` divide by `S`-scaled denominators correctly.
   - `eval_ko_box` (`z41.rs:1215-1219`): 3 right-shifts by `S_BITS = 40` (`d * lam^3 * smm / S^3`), exact.
   - **Caught**: `z41.rs:968` (`outer_24_up_2scale` unreachable fallback drops a factor of `S`).
2. **Signed outward rounding on `muld`/`mulu`/`divd`/`divu`**:
   - `z41guard` (`z41.rs:806-831`): `b_s3 = rat_lo(-10, 100)`, `mulu(rat_lo(8, 10), b_s3)`, `rat_lo(-76, 1000)`, `rat_lo(-313, 1000)` with `mul_div_ceil_i128(2, b_l3l, 3)` are all outward-sound (`muld(b_s3, b_s3)` on line 809 uses `b_s3 < -0.10` consistent with `b_s3` as the tested coordinate; exact `-0.10` margin is `> 10^9` ulps).
   - `z41lower_r3_clip_empty` (`z41.rs:450-465`): `rat_hi(666_666, 1_000_000) < 2/3` by `~7e8` ulps, so `mulu` with `u_hi <= 0` is conservative, and `(2u + sqrt(5)w)/3` increases on `[-1, 0]`.
   - `cot_up` (`z41.rs:238`), `h_depth_enc` (`gm.rs:872-881`), `compute_ko_arm_support` (`z41.rs:1038-1057`), `pred_height_upper` (`h42.rs:243-256`), `h42.rs` clips (`:360-386`) & `m`-monotonicity (`h42.rs:445, 499`): all handle negative signs properly.
   - **Caught**: `z41.rs:942-943` (sign flip in `outer_24_up_2scale` for `bp1, bp0, bm1, bm0 < 0`) and `tpk.rs:584` (`pred_clip_empty` for `c1 < 0`).
3. **Truncating integer `/ 2` vs `div_ceil_i128`/`div_floor_i128`**:
   - `make_pivot_a` (`tpk.rs:130-131`, `h42.rs:345-346`), `g_enc_exact(2)` (`gm.rs:536-537`), `c_up(2)` (`gm.rs:645`): use `div_floor_i128` / `div_ceil_i128`.
   - `z41.rs:1068`: `((bxv + mulu(a_hi, j_use) + 1) / 2)` has nonnegative numerator (`bxv >= 0, a_hi >= 0, j_use >= 0`), exact `div_ceil`.
   - Bisection midpoints (`tpk.rs:714`, `h42.rs:462, 537, 670, 674, 678`, `z41.rs:348, 614`): exact integer partition `[l, m]` and `[m, h]` of closed boxes.
4. **`muld` on upper bounds / `mulu` on lower bounds**:
   - Checked across all modules; only occurrences are `z41.rs:942-943` (noted above) and `z41.rs:1207` (omitted term, not wrong rounding helper).

---

## Performance & Timeout Root-Cause Analysis (Logs)

1. **`z41C_r2_S2` (running), `h42rad_L3_S2` (hit 1.5M cap), `h42rad_L5_S2` (540s timeout), `z41L_L4_S2/S3` (2M cap / 550s timeout)**:
   - `Fan::new(32, 16)` (`z41.rs:489`, 81 rays) × 10 tilts (`z41.rs:490-493`) runs ~1,620 ray evaluations per surviving box; `volume_test_mesh` (`cube(3)` = 218 vertices) is called even when `dl < 0.02 * S` (`COMMON_meridian48.md` §4 skips `Delta_lo < 0.02`).
   - Several runs (`z41C_r2_S2`, `h42rad_L3_S2`, `h42rad_L5_S2`, `z41L_L4_S3`) were invoked single-threaded (`--threads` defaults to `1` at `main.rs:279`) and/or prior to raising `max_nodes` to `5_000_000` (`main.rs:349-350`), whereas `run_meridian_spec_par` with `--threads 4` achieves ~2.6× throughput (`z41meridian.log`).
   - Note: `h42rad_L5_S2` is the heaviest `h42radius` case (`771,567` nodes in archive); `z41L_L4_S3` (`use_octahedron: true`) uses `octahedron(5)` instead of `cube(3)`.
2. **`z41ko` (540s timeout in `logs/z41ko.log`)**:
   - `eval_ko_box` (`z41.rs:1173-1177`) evaluates only 4 coarse quadrant `AzArc`s (`[-1, 0]`, `[0, 1]`, `sec_hi = sqrt(2)`) and the unsplit `[-1, 1]` slab (`slab_j_up` saturates at `e_hi`), uses a single fixed `(nu = 0.50, eps = +0.20)` across all 12 modes (even short-first modes needing `eps < 0`, with no adaptive `(nu, eps)` retry table), omits `Q_*`/`R_*` rescaling (`q1`/`r0` used directly), omits cross-arm `Q` pruning (`qm_lo/r1 <= Q <= qm_hi/r0`), and shards only along `ko_r_knots` (`sched_depth = 0`, `Octahedron(7)`).
   - Note on `main.rs:59`: `tree_id` prints `r.ok && (r.nodes + 1 == 2 * r.leaves)`, which is always `false` for multi-shard `z41ko`/`z41extension` (`nodes + shards.len() == 2 * leaves`, each shard checked individually via `st.assert_tree_invariant()`).

---

## Independent Verification (`check_s48k_audit.py`)

Executed from `/tmp` via `python3 -IBS .../check_s48k_audit.py` (AST-checked: 0 float literals):
- Verifies signed `muld`/`mulu`/`divd`/`divu`, `U256::div_rem` safety (`rhs >= 2^255`), `sin_cos_pt_enc`, `B(z)` join continuity, `g_tangent_params`, `H_2` min, `slab_j_up`.
- Verifies `spec48/` exact rational constants (`G_2, G_3, G_4` ratios, `cos(4*arccos(.74)/3) > .554`, `z41guard` inequalities, `h42radius` §4 cotangent bounds, `h42chord`/`h42bridge` tangent triples, `400/267 = 2/1.335`, quadrature weights, weighted secant lemma, `cube_lo`, `cut_lower`, `e25third` `x_opp`, BFS frontier binary-tree invariant).
- Reproduces all 2 BUGs and 3 CAVEATs and rejects 7/7 negative controls (`--control ...`).

---

## Post-Audit Fixes Applied (Verified on `rust48_s48k_fixed`)

All 5 audit findings (2 BUGs + 3 CAVEATs) were fixed directly in `research/closeout/paths/rust48_s48k_linux/src/` and compiled cleanly with `rustc --edition 2021 -O -C overflow-checks=yes` (zero binaries inside the repository):

1. **Fix 1 — `tpk.rs:584` (`pred_clip_empty`, Caveat #5):** Uses `d_ref = if piv.arc.c1 >= 0 { d_prev_hi } else { d_prev_lo }` before `mulu(piv.arc.c1, d_ref)`.
2. **Fix 2 — `z41.rs:942-943` (`outer_24_up_2scale`, Caveat #3):** Replaced `muld` with `mulu` for subtracted negative `bp1.min(0)` / `bm1.min(0)` terms in `u_lo`, and `mulu` with `muld` for subtracted negative `bp0.min(0)` / `bm0.min(0)` terms in `u_hi`.
3. **Fix 3 — `z41.rs:967` (`outer_24_up_2scale` fallback, Caveat #4):** Removed the spurious `.div_ceil(S)` on `t1.mul(t2)` so the fallback preserves its `S^1` scale.
4. **Fix 4 — `z41.rs:1183-1215` (`eval_ko_box`, BUG #1):** Added exact outward-rounded `eps * c * py` term (`c_lo`/`c_hi` from `s0`/`s1`, sign-dispatched `c_py_hi`/`c_py_lo` and `spec.eps`) into `t_up = px + mulu(spec.nu, sz_hi + eps_c_py_hi)` so `N_low` and `M_up` evaluate the exact same tilted functional $T_\varepsilon$. *(Note: `ctl-fail-exit` still exits `1` on the invalid $s \in [0.20, 0.25]$ box with `nodes=912`, `leaves=305` closing on valid-for-`T_eps` regions and failing on the unresolved region.)*
5. **Fix 5 — `main.rs:326-397` (`z41prefix`, `z41short`, BUG #2):** Extended both dispatch loops to cover all crossing indices `pivot_i in 2..=6` for `chain_n = 8` (`ShortRadius`, `ShortNegU2`, `ShortU3Ge08`; `LongRadius` kept at `chain_n = 4, pivot_i = 2`).
- **Verification on `rust48_s48k_fixed`:** `unit` (`rc=0`, 5s), `controls` (`rc=0`, 6s), `ctl-fail-exit` (`rc=1`, 3s), `z41guard` (`rc=0`, 0s), `z41prefix` (**11/11 PASS**, 79s), `z41short` (**5/5 PASS**, 23s), `z41long` (**4/4 PASS**, 20s), `z41lower` (**2/2 PASS**, 38s), `z41MN` (**2/2 PASS**, 20s).
- **Still queued for 24-core (hit 4-core timeout, zero `min_width` holes):** `z41C_r2_S2`, `h42rad_L3_S2`, `h42rad_L5_S2`, `z41L_L4_S2/S3` (pending log), `z41ko` (also needs the `eval_ko_box` optimization notes above), and `z41extension`.

