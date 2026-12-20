# Wave 4B Spec Audit: `rust57_s57k` vs `spec57` (v1)

- **Audited source**: `/tmp/rust57_src/src/*.rs` (`` @ `e3c87ea9`)
- **Canonical specification**: `/tmp/spec57_v1/*.md` (`d6f269f5`, `SHA256SUMS` verified)
- **Exact verifier**: [check_s57k_audit.py](research/closeout/paths/rust57_s57k_linux/check_s57k_audit.py) (pure stdlib `int` / `Fraction` / `math.isqrt` only, zero `float`)

---

## Executive Summary & Verdict Table

Out of **9 modules** audited line-by-line against `spec57` v1 and the four anti-bug classes:
- **6 `SOUND`**: `u256.rs`, `c28.rs`, `tilted3d.rs`, `s66u.rs`, `e28pos.rs`, `main.rs`
- **3 `BUG`** (2 distinct soundness defects; 1 inherited): `tpk.rs` (1 `BUG`), `meridian.rs` (1 inherited `BUG`), `pivot5d.rs` (1 `BUG`, 1 `CAVEAT`)

| Module | Verdict | Bugs | Caveats | Key Findings |
|---|---|---:|---:|---|
| `u256.rs` | **SOUND** | 0 | 0 | Exact `U256`/`I256`, `mul_ge_i128`, `isqrt_u128`, `div_floor_i128`/`div_ceil_i128`, `mul_div_floor_i128`/`ceil`. Overflow-safe under `-C overflow-checks=yes` for all callers (`rhs < 2^255`). |
| `tpk.rs` | **BUG** | 1 | 0 | **Bug 1 (`tpk.rs:814-845`, High)**: `acos_enc(x).1` branches on `c_lo > xc` instead of `c_hi <= xc`, underestimating `arccos(x/S)*S` (e.g., by ~58 units at `x = 99/101`, and returning `1` instead of `>= 1,482,911` at `x = S - 1`). All `G_j` tables, `g3_enc`, `g4_enc`, `Arc`, `Pivot`, `cut_lower`, `volume_test`, `sin_cos_enc`, `cover_box`, `run_5d` are sound. |
| `meridian.rs` | **BUG** | 1 | 0 | **Bug 1 (inherited, `meridian.rs:538, 663`, High)**: `th1 = acos_enc(u0).1` in circle mode and `dh = acos_enc(rat_lo(99, 101)).1` in `spec_e28angle_t3` receive underestimated upper angle bounds, inflating `ang_rem_lo = (pi_lo - delta_hi - th1).max(0)` in `rejected_by_radius`. Remainder (`BEnvelope`, `pred_triangle_cut_lo` incl. `u < 0`, `test_meridian_box`, `9999*N > 8*10001*M` 1-bp perturbation, `(S1)-(S4)`) is sound. |
| `pivot5d.rs` | **BUG** | 1 | 1 | **Bug 2 (`pivot5d.rs:93`, Critical)**: `c22_opp_cut_lo` uses `g_lo` (`-g1`) instead of `g_hi` (`-g0`) in `h2_lo = divd(..., mulu(g_lo, w_hi))`, overestimating `H_2(1)` and subtracting a phantom cut when `g0 < g1 < 0`. **Caveat 1 (`pivot5d.rs:183-188`, Low)**: `meridian_test_s57` lacks `c28.rs:403`'s `h`/`big_t` overflow guard. All 14 `e28high`/`e28low` boxes, `l26azwide`, `l26short-a`, `l3_turn_r_hi`, `pred80_r_hi` are otherwise sound. |
| `c28.rs` | **SOUND** | 0 | 0 | `pen_turn_sup_up` unimodality & `-S` branch at `a0 <= 1/sqrt(2)`, `pred_radius_up` derivative test + 32-step grid, `prune`/`captrim`/`inclined_c28`, `volume_c28`, `meridian_c28`, `b_pred_lo`/`a_pred_lo`, and adaptive 16-knot subdivision are all sound. (Info: `valid_chart` checks `b_pred_long_lo` but omits `b_pred_lo`.) |
| `tilted3d.rs` | **SOUND** | 0 | 0 | `simultaneous_scale` (`Q_*, R_*, M_*`), `early_support_up`, `eval_neg_tilted_lo` (`ecy_up` with `ed * S` denominator & signed `c_lo`/`c_hi`), `oct`/`cube` strict `>` checks, `c28extra` discard rule, and closed splits are all sound. |
| `s66u.rs` | **SOUND** | 0 | 0 | `a_enc`, `h2_enc`, `h3_enc_arm` (incl. `L_3` and `S_3` turn bounds), `c3_t_params`, `c4_t_params`, `AzArc`, `slab_j_up`, `quad_div_ceil_rat`, `compute_arm_support_m` (penultimate factor `2`, convexity in `B`), and `scaled_ratio_floor_n` are all sound. |
| `e28pos.rs` | **SOUND** | 0 | 0 | Exact match to `e28pos.md`: 1,280 records (`40 z * 2 b * 16 k`), 10,240 direct rows (`rho=1, a=0`), affine chord `upper(z,b,k)` with `c_lo = sqd(rat_lo(998 - z, 1000))`, strict `rear_valid`, and replay controls. |
| `main.rs` | **SOUND** | 0 | 0 | CLI dispatch, `run_selftest`, and `ctl-fail-exit` (`rc = 1`). |

---

## Anti-Bug Class Cross-Check

1. **(a) Signed outward rounding (`muld`/`mulu`/`divd`/`divu` with negative operands)**
   - **Caught**: `pivot5d.rs:93` (`c22_opp_cut_lo`) passes `g_lo = -g1` into the denominator of `h2_lo` (`H_2(1) = (1/r - u)/(g w)`), which has the **wrong monotonicity direction** in `g` (**Bug 2**). Also `tpk.rs:828` (`acos_enc`) uses `c_lo > xc` to bisect both `lo` and `hi` (**Bug 1**).
   - **Verified sound elsewhere**: `tpk::Arc::up` (`476-477`), `tpk::Pivot::dot_up` (`540`), `tpk::gam_dot_up` (`562`), `tpk::cut_lower` (`673`), `tpk::sin_cos_enc` (`807`), `meridian::pred_triangle_cut_lo` (`130-136, 147, 152`), `pivot5d::own_pred_cut_lo` (`43-49, 58`), `pivot5d::l3_turn_r_hi` (`238-242`), `pivot5d::pred80_r_hi` (`253-257`), `c28::pivot_sup_pen` (`179-188`), `c28::early_c28_up` (`199-203`), `c28::meridian_c28` (`376-379`), `c28::inclined_c28` (`663-698`), `s66u::h3_enc_arm` (`77-92, 117, 142`), `s66u::AzArc::from_u` (`313-317`), `s66u::slab_j_up` (`366-367`), `s66u::compute_arm_support_m_at_b` (`473-492`), `tilted3d::simultaneous_scale` (`49-56`), `tilted3d::early_support_up` (`128`), `tilted3d::eval_neg_tilted_lo` (`172-179`).

2. **(b) Truncating integer division (`/` on `i128`/`u128`)**
   - Every raw `/` across all 9 files occurs on provably non-negative numerators and positive denominators (`S/2`, `div_ceil`/`div_floor` used for all potentially negative or odd numerators such as `(S + x)/2` in `tpk.rs:331,409,419`, `c28.rs:850`, `s66u.rs:473..`, `tilted3d.rs:176..`).

3. **(c) Missing scale factors**
   - Verified across all modules: `b_lo`/`b_hi` (`BSCALE/S = 2^8`), `cut_lower` (`d1 = td^2 * tn`, `c4.shl(S_BITS)` over `xnu * b3`), `meridian` & `c28` fan sums (`lam` scaled by `S/e_int` or `S/e_incl`, `m` divided by `td`, `d_l` divided by `S`, `term` divided by `S^2`), `volume_test` / `volume_c28` (`div_floor(S^3)` vs `81 * S^2`), `s66u::quad_div_ceil_rat` (`P_DEN = 256`), `tilted3d::eval_neg_tilted_lo` (`ecy_up` denominator `ed * S`, three `>> S_BITS` shifts), `tilted3d::simultaneous_scale` (`eval_m24` `S^4 / S^3 = S`), `e28pos` (`UNIT = 10^7`, `ROW = 10^{12}`).

4. **(d) the weak convention strictness & closed box overlaps**
   - All moment acceptances are strict (`n > 8 * m` in `meridian.rs:262`, `pivot5d.rs:1024`, `c28.rs:1082`; `lhs.gt(rhs)` in `tpk.rs:752`, `c28.rs:512`; `n_lo > m_star && rf > ratio_scale` in `tilted3d.rs:453-455`; `9999 * n > 8 * 10001 * m` in `meridian.rs:476`; `1000 * v^2 > 1000 * u^2 + z * w^2` in `e28pos.rs:50`).
   - All axial/cap exclusions are strict (`<`, `>`). All box bisections and `make_a_knots` / `seeds` share the exact cut midpoint/knot (`(l, m)` and `(m, h)`).

---

## Detailed Module-by-Module Audit

### 1. `u256.rs` — **SOUND**
- `U256` (`add`, `sub`, `shl`, `shr1`, `mul_u64`, `mul_u128_u128`, `mul`, `div_rem`, `div_rem_u128`, `mul_ge_i128`): exact 256-bit arithmetic with explicit overflow panics (`assert!`) under `-C overflow-checks=yes`.
  - Note: `U256::div_rem` (`u256.rs:224`) shifts `r.shl(1)`, which requires `rhs < 2^255`; every caller (`div_rem_u128`, `isqrt_u256`, `g3_enc`, `cut_lower`, `simultaneous_scale`) enforces `rhs < 2^255` (the latter two via explicit `<= 255` bit-length guards).
- `isqrt_u128` (`u256.rs:296-321`): uses `(n as f64).sqrt()` strictly as an unverified hint for `n < 2^104`, then enforces exact integer bounds `g^2 <= n < (g+1)^2` via `checked_mul`. For `n >= 2^104`, starts at `1 << shift >= sqrt(n)` and runs exact integer Newton iteration.
- `div_floor_i128` (`325-330`), `div_ceil_i128` (`334-339`), `mul_div_floor_i128` (`343-372`), `mul_div_ceil_i128` (`376-378`): exact for all `d > 0` and all non-`i128::MIN` inputs (no intermediate overflow via `U256`).
- `I256` (`382-428`) and `Rat` (`433-456`): exact.

---

### 2. `tpk.rs` — **BUG**

#### Finding 1 (BUG — High): `acos_enc` underestimates the upper bound `.1` (`tpk.rs:814-845`)
- **Location**: `tpk.rs:825-844`
- **Root Cause**:
  `acos_enc(x)` computes `[lo, hi]` enclosing `arccos(x / S) * S` using a single binary search:
  ```rust
  while lo + 1 < hi {
      let mid = lo + (hi - lo) / 2;
      let (_, _, c_lo, _) = sin_cos_enc(mid);
      if c_lo > xc { lo = mid; } else { hi = mid; }
  }
  ...
  if c_lo_at_hi > xc && hi < pi_hi { hi += 1; }
  ```
  Because `sin_cos_enc(mid)` pads `cos(mid/S)` downward by `tail_pad >= 4` (`tpk.rs:801-805`), `c_lo(mid) <= cos(mid/S) * S - 4`. Setting `hi = mid` whenever `c_lo(mid) <= xc` only enforces `cos(hi/S) * S - pad <= xc`, **not** `cos(hi/S) * S <= xc`. The post-loop `if c_lo_at_hi > xc` check likewise compares `c_lo` rather than `c_hi`, so it never corrects `hi` when `c_lo(hi) <= xc < cos(hi/S) * S <= c_hi(hi)`.
  - For `lo`, `c_lo(lo) > xc` does certify `cos(lo/S) > xc/S`, so `acos_enc(x).0` remains a sound lower bound.
  - For `hi`, `acos_enc(x).1` can be **strictly smaller** than `arccos(x / S) * S`.
- **Exact Counterexamples** (verified in [check_s57k_audit.py](research/closeout/paths/rust57_s57k_linux/check_s57k_audit.py)):
  1. At `x = rat_lo(99, 101) = 1077739120295` (used by `meridian.rs:663` for `delta_hi` in `e28angle_t3`):
     `acos_enc(x)` returns `(219173684620, 219173684621)`, where `cos(219173684621 / S) - x / S ≈ +1.045e-11 > 0` (verified via exact 26-term rational Taylor bounds in `Fraction`), meaning `hi` underestimates `arccos(99/101) * S` by **~58 units** of `S`.
  2. At `x = S - 1 = 1099511627775`:
     `sin_cos_enc(mid).2 <= S - 4 < S - 1` for all `mid >= 0`, so `acos_enc(S - 1)` returns `(0, 1)`, whereas `arccos((S - 1)/S) * S ≈ 1,482,910.4` (underestimated by **>1.48 million** units!).
- **Minimal Patch (`tpk.rs:823-844`)**:
  Replace the single search with two separate binary searches — `lo` via `c_lo >= xc` (certifying `cos(lo) >= xc`) and `hi` via `c_hi <= xc` (certifying `cos(hi) <= xc`):
  ```rust
  let mut lo = 0i128;
  let mut hi_l = pi_hi;
  while lo + 1 < hi_l {
      let mid = lo + (hi_l - lo) / 2;
      if sin_cos_enc(mid).2 >= xc { lo = mid; } else { hi_l = mid; }
  }
  let mut lo_r = 0i128;
  let mut hi = pi_hi;
  while lo_r + 1 < hi {
      let mid = lo_r + (hi - lo_r) / 2;
      if sin_cos_enc(mid).3 <= xc { hi = mid; } else { lo_r = mid; }
  }
  assert!((lo == 0 || sin_cos_enc(lo).2 >= xc) && (hi == pi_hi || sin_cos_enc(hi).3 <= xc));
  (lo, hi)
  ```
  (Note: handling `lo == 0` and `hi == pi_hi` in the assertion is necessary because `sin_cos_enc(0)` has `c_lo = S - 4` and `sin_cos_enc(pi_hi)` has `c_hi > -S` due to `tail_pad = 4`.)

#### Other Components in `tpk.rs` — **SOUND**
- `G_j` tables (`165-354`): `cheb_q_enc` at `Q = 2^64` (`Q_BITS = 64`, `KT = 2^14` divides `Q`), `qmul_enc` overflow assertions (`p.0[3] == 0 && (p.0[2] >> 63) == 0`), `branch_start` for `j in {3,4,5,6,8}`, `make_table` monotonicity and `cheb_q_enc(j, h).0 >= tgt` check, and `g_up` using `mul_div_ceil_i128(x, KT, S)`.
- `g3_enc` (`357-390`) & `g4_enc` (`394-404`): exact cubic bisection in `I256` and exact `(1 + sqrt((1+u)/2))^2 / 4` outward rounding.
- `Arc::new`/`up`/`low` (`450-516`), `Pivot::sup`/`dot_up` (`528-542`), `make_pivot_j`/`make_pivot_actual_j` (`546-556`): exact outward bounds.
- `cut_lower` (`664-699`), `volume_test` (`702-753`), `sin_cos_enc` (`764-811`), `c_n_angle_up`/`lo` (`849-880`), `cover_box` (`901-964`), `run_5d` (`968-1117`): all sound.

---

### 3. `meridian.rs` — **BUG**

#### Finding 2 (BUG — High, inherited from `tpk::acos_enc`): Underestimated upper angles in circle mode and Test 3 (`meridian.rs:538, 663`)
- **Location**: `meridian.rs:538` (`let (_, th1) = acos_enc(u0);`) and `meridian.rs:663` (`let (_, dh) = acos_enc(rat_lo(99, 101));`)
- **Impact**:
  1. In `spec_e28angle_t3` (`meridian.rs:663`), `delta_hi = dh = 219173684621` is ~58 units below `arccos(99/101) * S` (though `scalar_checks` at line 796 only compares `spec.delta_hi >= delta_lo` where `delta_lo = acos_enc(rat_hi(99, 101)).0`, which is also below `arccos(99/101)*S`, so the check silently passes).
  2. In `run_first_cross_circle` (`meridian.rs:538`), `th1` is underestimated on every box `(u0, u1)`, inflating `ang_rem_lo = (pi_lo - spec.delta_hi - th1).max(0)` in `rejected_by_radius` (`meridian.rs:293`) and slightly underestimating `suf_up = c_n_angle_up(arm_n + 1 - step, ang_rem_lo)` (`meridian.rs:294`).
- **Fix**: Fixed automatically by patching `tpk::acos_enc`. (Note `meridian.rs:62` `acos_enc(cos_phi_hi).0` and `meridian.rs:537` `acos_enc(u1).0` and `meridian.rs:790` `acos_enc(rat_hi(99, 101)).0` all use `.0`, which is already sound.)

#### Other Components in `meridian.rs` — **SOUND**
- `BEnvelope::eval_angle_up` & `eval_cos_up` (`30-72`): Test 1 `max(C_3, 0.77*C_6)`, Test 2 `C_2(theta_0)*C_4((phi - theta_0)_+)` (sound upper bound on `C_2*C_4(|phi - theta_0|)`), Test 3 `max(C_4, 0.67*C_8)`.
- `pred_triangle_cut_lo` (`92-161`): handles `step == 2` (including `u < 0`, using `w^2 - delta^2 = 4 r (r - u)`) and `step >= 3` (`cot(alpha_lo)` lower bound via `ca_lo / sa_hi`), verifying `h1_lo > y_hi` and subset triangle `(x0_hi, H(x0_hi)), (1, H(1)), (1, y_hi/S)`.
- `test_meridian_box` (`166-269`): `Fan::new(24, 40)`, `lam_cap = 8`, `big_m` / `big_n` exact scaling, strict `big_n > 8 * big_m`.
- Multiplicative 1-bp perturbation (`meridian.rs:392-401, 473-479`): tracks weakest `(n, m)` across all moment leaves of the frozen cover and tests `9999 * n > 8 * 10001 * m`.
- `scalar_checks` (`760-800`): verifies `(S1)-(S4)` strictly, including `T_8` branch `(pi + delta_lo)/8` (`meridian.rs:791`)! (Spec note: circle mode reuses angle thresholds `0.615, 0.635, 0.430` rad, explicitly permitted by `e28angle.md:69`.)

---

### 4. `pivot5d.rs` — **BUG** (plus 1 **CAVEAT**)

#### Finding 3 (BUG — Critical): `c22_opp_cut_lo` uses `g_lo` instead of `g_hi` in `h2_lo` denominator (`pivot5d.rs:93`)
- **Location**: `pivot5d.rs:74, 93, 192`
- **Root Cause**:
  In the opposite-side `depth == 2` first-pole cut (`COMMON_meridian57.md` §6.1), `g = -gamma in [g_lo, g_hi] = [-g1, -g0]` (`g1 < 0`). `H_2(1) = (1/r - u)/(g w)` is **strictly decreasing** in `g`. Therefore, a sound **lower** bound `h2_lo` on `H_2(1)` requires dividing by an **upper** bound `g_hi * w_hi` (`g_hi = -g0`), **not** `g_lo * w_hi` (`g_lo = -g1`).
  `c22_opp_cut_lo` does not even accept `g_hi` (`-g0`), and line 93 computes:
  ```rust
  let h2_lo = divd(divd(S, r_hi) - u_hi, mulu(g_lo, w_hi).max(1));
  ```
  Note that `y_hi` (`pivot5d.rs:92`), `eta_hi` (`106`), `den_x` (`111`), `h2_x0_hi` (`122`), and `h2_hi` (`123`) all correctly use `g_lo`; **only `h2_lo` at line 93 requires `g_hi`**.
- **Exact Counterexample** (verified in `check_s57k_audit.py`):
  Take the valid box `u = rat_lo(84, 100)`, `r = rat_lo(92, 100)` (`r <= (1 + u)/2 = 0.92`, `2r - u = 1`, `delta = 0`), `gamma in [-0.9, -0.4]` (`g_lo = 0.4`, `g_hi = 0.9`), tilt `tn/td = 1/10`:
  - At the box point `gamma = -0.9` (`g = 0.9`): exact `H_2(1) ≈ 0.505719` (`Y_* ≈ 0.327649`).
  - Meanwhile `y_hi / S ≈ 0.737214 > H_2(1)`, so `H_2(1) - y_hi / S < 0` (the subset triangle `h2_lo - y_hi` does not exist!).
  - Yet buggy `c22_opp_cut_lo` computes `h2_lo = 1251098294589` (`1.137867 * S`, >2.25x true `H_2(1)`!) and returns a phantom subtraction of **`170,001,626,260`** (`0.1546 * S`) from `big_m`!
  - This affects every `pivot5d` run where `oth_depth == 2 && g1 < 0` (`e28low_A2B2_*`, `e28high_A2B3_*`, `e28high_A3B2_*`, `e28high_A4B2_*`, `l26azwide_L2`, `l26azwide_L3`, `l26short_caps85_L2`, `l26short_less_L2`).
- **Minimal Patch**:
  1. Add `g_hi: i128` parameter to `c22_opp_cut_lo` (`pivot5d.rs:74`):
     `fn c22_opp_cut_lo(oth: &Pivot, g_lo: i128, g_hi: i128, tn: i128, td: i128) -> i128`
  2. Update `pivot5d.rs:93`:
     `let h2_lo = divd(divd(S, r_hi) - u_hi, mulu(g_hi, w_hi).max(1));`
  3. Update call site `pivot5d.rs:192`:
     `oc = oc.max(c22_opp_cut_lo(oth, -g1, -g0, tn, td));`

#### Finding 4 (CAVEAT — Low): Missing `h`/`big_t` overflow guard in `meridian_test_s57` (`pivot5d.rs:183-188`)
- **Location**: `pivot5d.rs:177-188`
- **Detail**: Unlike `c28.rs:403` (`if h > 128 * S || big_t > 4096 * S { continue; }`), `meridian_test_s57` has no magnitude guard on `h` and `big_t` before computing `mulu(mulu(S + big_t, h_t), mulu(one_th, one_th))`. If a box approaches `u = +-1` (`w_lo ~ 2^-11 * S` at `min_w = 1e-7`) and hits `den = w_lo * td - tn * arc.c1 == 1`, `big_t ~ 2^88`, `h_t ~ 2^51`, `one_th ~ 2^54`, pushing `big_m` near `2^127` (`i128::MAX` overflow panic under `-C overflow-checks=yes`).
- **Minimal Patch (`pivot5d.rs:185-186`)**:
  Add `if h > 128 * S || big_t > 4096 * S { continue; }` right after `big_t` (matching `c28.rs:403`).

#### Other Components in `pivot5d.rs` — **SOUND**
- `own_pred_cut_lo` (`18-71`), `l3_turn_r_hi` (`231-245`), `pred80_r_hi` (`249-259`): all sound.
- `e28high` & `e28low` (`263-649`): all 14 boxes (`4` low-chart + `10` pair boxes) partition/cover `e28high.md` §"Case division" and §"Run list" cleanly (`e28high_A4B2_arat` uses `ub_low = [-0.02, 0.80]`, `ab_all = [0.77, 1]`, a strict superset of `e28high.md:64`); line 613-617 verifies `3 * 0.78 * G_4(0.8) * G_4(-0.8) < 1`; long-only axial test (`373`); `u_lt80` / `pred80_r_hi` cuts (`377-386`).
- `l26azwide` (`841-878`) & `l26short-a` (`916-988`): union axial test (`792`), `l3_turn_r_hi` cut (`784-790`), `volume_test` (`796`), `meridian_test_s57` (`802-835`). (Note: `l26short_caps85_L3` uses `kap = 1.301 >= 1.125`, `b_l3_cot_lo = 0.8 <= 4/3`, and `l3_turn_r_hi` which is strictly weaker than `0.9*(0.8u + 0.6w)` on `d <= 0.21`, all sound.)

---

### 5. `c28.rs` — **SOUND**
- **Configs & Chart (`42-115, 734-766`)**: matches `c28four.md` (`4+2`, `4+3`, `extra` with `b_pred_lo = 1.685, 1.2997, 1.1338`, `b_pred_long_lo = 1.685, 1.2997`, `a_pred_lo = 0.61`, `kap = 1.131, 1.175`, `n_knots = 12, 16`). Line 762-765 independently checks `Arc(v_long_lo, S).shi < a_pred_lo + 1` and `G_2(u_s_lo) * sqrt(1 - u_s_lo^2) < a_pred_lo + 1`. (Minor informational note: `valid_chart` at `734-747` checks `b_pred_long_lo` against the reference config but omits checking `b_pred_lo`; `root[1]` at line 803 correctly spans `(-BSCALE, cfg.u_s_hi)` in both `4+2` and `4+3`/`extra`.)
- **`pen_turn_sup_up` (`136-165`) & `pivot_sup_pen` (`168-194`)**: exact unimodality via `a_* = cos(arccos(z)/(k+2))`. For `k = 2` and `a0c <= 0.707107`, sets `t0_lo = -S` so `zh < t0_lo` never triggers; for `zl > t1_hi`, even when `a1c <= 1/sqrt(2)`, `a_* >= 1/sqrt(2) >= a1c` holds on `[zl, zh]` (so `a_1` is indeed the maximum). For `full_a = (S/2, S)`, `pivot_sup_pen` returns `g_up(piv.j, z_hi)`.
- **`pred_radius_up` (`211-240`)**: valid derivative-sign test at `v_lo` (since `log(((d + cos t)/(d+1)) cos(theta - t))` is strictly concave in `t`) and 32-step subinterval envelope.
- **`c28_pred_cut_lo` (`270-346`)**: checks `w_lo <= d_hi` for `depth == 2`, `B > u/w` and `u Y <= w - (r-u)/A` (with `a_hi = a_pred_lo + 1`) for `depth >= 3`.
- **`prune`, `captrim`, `inclined_c28` (`523-732`)**: exact Cauchy-Schwarz derivation for `prune` (`norm((u D + d E)/h, E) <= (u_+ D / w + |E|)/c'`, valid for `u < 0` as well as `u >= 0`), exact `(1 - x_0)(x_0^2 + 2 x_0 + 3)` weight, exact two-point linear certificate in `captrim` (valid because `2 q_1 . D = r w c' > 0`), and `early_c28_up` (`198-207`) with `[e_lo, e_hi]` handling both `px >= 0` and `px < 0`.
- **`meridian_c28` (`350-438`), `volume_c28` (`442-513`), adaptive knot subdivision (`934-1019`)**: exact; `pending` stack capacity `20 >= 16 + 3`; every unresolved knot splits at `div_floor(ak.0 + ak.1, 2)` and requires all covering sub-intervals to close.

---

### 6. `tilted3d.rs` — **SOUND**
- **`simultaneous_scale` (`24-109`)**: exact outward `p, q, u_lo, u_hi, cs_lo`, `24 * M_*` with `U256` overflow-guarded fast path + exact fallback, `Q_*` upper bound (`min(q1)`), `R_*` lower bound (`max(r0)`).
- **`early_support_up` (`115-136`)**: exact `L_3` asymmetric bound (`1.301` for `px > 0`, `(1 + d_*)/2 * (d_* px + z_* rho)` with `d_lo = 0.624695, d_hi = 0.624696, z_hi = 0.780869` for `px <= 0`) and `kap_extra = 1.125` for `S_3`.
- **`eval_neg_tilted_lo` (`140-196`)**: `ecy_up` divides by `ed * S` (`tilted3d.rs:176, 178`) and picks `c_hi` when `en * py >= 0`, `c_lo` when `en * py < 0`; tetrahedron accumulation shifts `>> S_BITS` (`40`) three times safely in `u128` (`< 2^100`).
- **`run_tilted_code` (`291-594`)**: matches `l26eps57.md` (`codes 23, 32, 34, 43`, `q <= 2.45`, `B_3^L <= 1.70`, `c28extra` discard `B_2^S > 1.14 && B_3^L > 1.30`) and `l26short.md` (`codes 12, 21, 14, 41`, `q <= 2.80`, `B_3^L <= 1.30`), `oct` (`1e9`) and `cube` (`1.024e9`) strict `>` acceptance (`n_lo > m_star && rf > ratio_scale`), closed box tightening (`q0, q1`, `bx.r0, bx.r1`), and closed bisection splits.

---

### 7. `s66u.rs` — **SOUND**
- **`a_enc`, `h2_enc`, `h3_enc_arm` (`23-163`)**: exact endpoints & minima (`8/(3 sqrt(3))` at `1/sqrt(3)` for `H_2`; `24 - 16 sqrt(2)` at `sqrt(2) - 1` for `H_3`), plus `L_3` turn bound (`b1 <= 0.215`, `d_lo/d_hi`, `z_hi`) and `S_3` turn bound (`b1 <= 0.67`, min `25/18` at `B = 0.5`).
- **`c3_t_params`, `c4_t_params` (`167-186`), `quad_div_ceil_rat` (`373-384`), `compute_arm_support_m_at_b` (`418-641`)**: exact `L_1..L_4` relaxations; penultimate factor `2` (`2 * L_m(0)` vs `L_m(J)`) verified; convexity in `B` (`compute_arm_support_m` at `b0, b1`) sound; `AzArc` (`sec_hi` chord bound) and `slab_j_up` (`e_lo = e_hi - 1`) sound; `f64` is strictly confined to `hint_pk_for_quad` and `ti` selection (`s66u.rs:387-410, 463-464, 501, 541-609`) with zero effect on deciding comparisons.

---

### 8. `e28pos.rs` — **SOUND**
- Matches `e28pos.md` completely:
  - `K` (17 knots, 16 intervals), `z in (0..80).step_by(2)` (40 values), `b in [570, 656]` (2 values) -> `1,280` records (`10,240` direct rows with `rho = ROW`, `a = 0`).
  - `upper(z, b, k)` (`26-35`) computes exact outward `(4 k P_hi - 3(b_lo + 3 z / 5000)) / c_lo` with `c_lo = sqd(rat_lo(998 - z, 1000))` (valid since `z_true <= (z + 2)/1000`).
  - `replay` (`53-77`) checks domain bounds, exact tiling, and `budget * S >= bound * UNIT` at both endpoints of all 8 rows.
  - `rear_valid(v, u, w, z)` (`49-51`) enforces strict `v > 0 && 1000 * v * v > 1000 * u * u + z * w * w`, with boundary test `(3, 1, 10, 80) => false` vs `(3, 1, 10, 78) => true` (`103-104`).
  - Direct-line (`rho = 1, a = 0`) budgets are explicitly permitted by `e28pos.md:3, 25, 30` (not intended to close the narrow-chart theorem tightly).

---

### 9. `main.rs` — **SOUND**
- Dispatches all modes cleanly, `run_selftest` (`40-119`) exercises exact primitive identities, and `ctl-fail-exit` (`184-187`) exits with code `1`.

---

## Independent Pure-Python Audit Verification

Executed from `/tmp` with `python3 -IBS`:
```text
PASS: verify_g_and_t8
PASS: verify_e28pos (1280 records, 10240 rows, strict rear guard)
PASS: verify_c28 (16-knot tiling, prune weight, pred constants, pen peak)
PASS: verify_tilted3d_and_s66u (simultaneous_scale, ecy_up, pen factor 2, oct/cube)
PASS: verify_meridian (1-bp perturbation, step=2 u<0 cut)
PASS: verify_bugs_discovered (acos_enc & c22_opp_cut_lo exact proofs + fixes)
PASS (negative control caught): neg1_strict_moment_equality
PASS (negative control caught): neg2_meridian_1bp_perturbation
PASS (negative control caught): neg3_tilted3d_missing_scale_s
PASS (negative control caught): neg4_s66u_missing_pen_factor_2
PASS (negative control caught): neg5_e28pos_rear_equality
PASS (negative control caught): neg6_signed_ecy_negative_py
PASS (negative control caught): neg7_c28_weakened_b_pred
PASS (negative control caught): neg8_buggy_acos_enc_enclosure
ALL CHECKS PASSED (8 negative controls caught)
```
