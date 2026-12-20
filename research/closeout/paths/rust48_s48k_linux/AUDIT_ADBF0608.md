# Wave 4C Diff Audit: `` (`adbf0608`) vs `spec48` v1 (`88a61112`)

- **Audited commit:** `adbf0608` (``, `research/closeout/paths/rust48_s48k/`), staged with verified `SHA256SUMS` (`OK` on all 69 entries) at `/tmp/rust48_adbf/`.
- **Diff baseline:** `git diff 563c704f..adbf0608 -- research/closeout/paths/rust48_s48k/src/`.
  - **Changed under `src/`:** [`z41.rs`](file:///tmp/rust48_adbf/src/z41.rs), [`main.rs`](file:///tmp/rust48_adbf/src/main.rs), [`tpk.rs`](file:///tmp/rust48_adbf/src/tpk.rs).
  - **Unchanged under `src/` (`git diff` empty):** [`gm.rs`](file:///tmp/rust48_adbf/src/gm.rs), [`h42.rs`](file:///tmp/rust48_adbf/src/h42.rs), [`u256.rs`](file:///tmp/rust48_adbf/src/u256.rs).
- **Reference specification:** `spec48` v1 (`88a61112`) staged at `/tmp/spec48_v1/*.md`.
- **Wave 4A baseline:** [`AUDIT.md`](research/closeout/paths/rust48_s48k_linux/AUDIT.md).
- **Pure-stdlib Python log verifier (zero floats, AST float count = 0):** [`verify_adbf_logs.py`](local analysis).

---

## 1. Module-by-Module Verdict Table

| Module | `563c704f..adbf0608` Status | Verdict | Summary & Exact Citations |
|---|---|---|---|
| [`u256.rs`](file:///tmp/rust48_adbf/src/u256.rs) | Unchanged (`git diff` empty) | **SOUND** | Exact 256-bit arithmetic (`U256`, `I256`, `isqrt_u128`, `div_floor_i128`, `div_ceil_i128`, `mul_div_floor_i128`, `mul_div_ceil_i128`); matches Wave 4A `AUDIT.md`. |
| [`gm.rs`](file:///tmp/rust48_adbf/src/gm.rs) | Unchanged (`git diff` empty) | **SOUND** | Exact outward-rounded `muld`/`mulu`/`divd`/`divu`/`sqd`/`squ`/`norm2_hi`, `sin_cos_enc`, `g_enc_exact`, `h_depth_enc`, `AzArc`, `Mesh`, `slab_j_up`, `quad_div_ceil_rat`, `scaled_ratio_floor`, `regression_checks`; zero floats in decisions. |
| [`h42.rs`](file:///tmp/rust48_adbf/src/h42.rs) | Unchanged (`git diff` empty) | **SOUND** | Exact `h42chord` (`M`/`N`) and `h42bridge` (`Q`/`R`) sheared-section provers, `controls()`, `margin_ok()`, `nodes + 1 == 2 * leaves`. |
| [`tpk.rs`](file:///tmp/rust48_adbf/src/tpk.rs) | Modified (`+18 / -17`) | **SOUND** | Wave 4A #5 (`pred_clip_empty` `d_prev_lo` at [`tpk.rs:590`](file:///tmp/rust48_adbf/src/tpk.rs#L590)) fixed. `c22low_cut_lo` fixed for wide-box projection factor ([`tpk.rs:258-265`](file:///tmp/rust48_adbf/src/tpk.rs#L258-L265)), `(u+eta)/(1+u*eta)` monotonicity ([`tpk.rs:285-287`](file:///tmp/rust48_adbf/src/tpk.rs#L285-L287)), and `opposite` height bound ([`tpk.rs:309-315`](file:///tmp/rust48_adbf/src/tpk.rs#L309-L315)). `volume_test_mesh` asserts `strict_gt` and uses `lhs.gt(rhs)` ([`tpk.rs:575-576`](file:///tmp/rust48_adbf/src/tpk.rs#L575-L576)). `cover_box5` uses shard-independent `w * weights[i]` ([`tpk.rs:680-690`](file:///tmp/rust48_adbf/src/tpk.rs#L680-L690)). |
| [`z41.rs`](file:///tmp/rust48_adbf/src/z41.rs) | Modified (`+2013 / -161`) | **SOUND** | Wave 4A #1, #3, #4 all fixed. Rebuilt K/O engine (`ArmCache`, `Heading`, `tilt_schedule`, `normalisers`, `Moment`, `moment_lower`, `eval_ko_box`, `run_ko_shards`, `ko_ledger`, `mesh_valid`, `ko_guards`, `kq_upper`) is outward-rounded, strictly the weak convention compliant, and overflow-safe under `-C overflow-checks=yes`. Fixed `recover_a_interval_guarded` (`H/k` at [`z41.rs:1501-1502`](file:///tmp/rust48_adbf/src/z41.rs#L1501-L1502)), `Fan::new(32, 16)` (81 rays at [`z41.rs:502`](file:///tmp/rust48_adbf/src/z41.rs#L502)), `z41lower_r3_clip_empty` ([`z41.rs:485`](file:///tmp/rust48_adbf/src/z41.rs#L485)). |
| [`main.rs`](file:///tmp/rust48_adbf/src/main.rs) | Modified (`+308 / -101`) | **SOUND** | Wave 4A #2 (`z41prefix`/`z41short` `pi in 2..=cn - 2` at [`main.rs:549`](file:///tmp/rust48_adbf/src/main.rs#L549)) fixed. Adds `div_floor_i128`/`div_ceil_i128` for `pi/3` ([`main.rs:98-99`](file:///tmp/rust48_adbf/src/main.rs#L98-L99)), `gm::regression_checks()` ([`main.rs:73`](file:///tmp/rust48_adbf/src/main.rs#L73)), `split_meridian` ([`main.rs:396-465`](file:///tmp/rust48_adbf/src/main.rs#L396-L465)), `ko-case`/`ko-shard`, `h42::controls() & z41::ko_guards()` ([`main.rs:509`](file:///tmp/rust48_adbf/src/main.rs#L509)), and `h42::margin_ok` ([`main.rs:657,672`](file:///tmp/rust48_adbf/src/main.rs#L657-L672)). |

---

## 2. Wave 4A Closure Table

All 5 Wave 4A findings from [`AUDIT.md`](research/closeout/paths/rust48_s48k_linux/AUDIT.md) are confirmed **FIXED** in `adbf0608`:

| Wave 4A ID | Finding | Status in `adbf0608` | Verification & Exact Citation |
|---|---|---|---|
| **#1 (CRITICAL BUG)** | `z41.rs` `eval_ko_box` / `Moment` omitted `+ nu * eps * c * py` in `t_up` | **CLOSED / FIXED** | `Moment` computes `cl = sqd(S - mulu(s1, s1))`, `ch = squ(S - muld(s0, s0))` ([`z41.rs:2258-2259`](file:///tmp/rust48_adbf/src/z41.rs#L2258-L2259)), `c = if eps * y < 0 { cl } else { ch }`, and `t.push(x * S + mulu(nu, z * if z < 0 { s0 } else { s1 } + mulu(c, eps * y)))` ([`z41.rs:2310-2311`](file:///tmp/rust48_adbf/src/z41.rs#L2310-L2311)) using the exact same `(nu, eps)` as `outer_24_up_2scale` and `normalisers`; `moment_lower` rounds `-T` downward via `mm[i] = muld(l, -m.t[i])` ([`z41.rs:1981`](file:///tmp/rust48_adbf/src/z41.rs#L1981)). |
| **#2 (CRITICAL BUG)** | `main.rs` `z41prefix`/`z41short` omitted `pivot_i = 3..=6` for `chain_n = 8` | **CLOSED / FIXED** | [`main.rs:523-559`](file:///tmp/rust48_adbf/src/main.rs#L523-L559) loops `for pi in 2..=cn - 2` (`2..=6` for `z41pre_short_r`, `z41pre_short_neg_u2`, `z41short_u3_08` with `cn = 8`; `2..=2` for `z41pre_long_r` with `cn = 4`). Confirmed in `z41prefix-final-gcp.log` (11 trees) and `z41short-final-gcp.log` (5 trees). |
| **#3 (CAVEAT)** | `z41.rs` `outer_24_up_2scale` signed `u_lo`/`u_hi` (`muld`/`mulu` swap when `bp, bm < 0`) | **CLOSED / FIXED** | [`z41.rs:1535-1544`](file:///tmp/rust48_adbf/src/z41.rs#L1535-L1544) uses `mulu(p, bp1.min(0))` / `mulu(q, bm1.min(0))` in `u_lo`, and `muld(p_hi, bp0.min(0))` / `muld(q_hi, bm0.min(0))` in `u_hi`. Matches `normalisers` ([`z41.rs:1943-1944`](file:///tmp/rust48_adbf/src/z41.rs#L1943-L1944)). |
| **#4 (CAVEAT)** | `z41.rs` `outer_24_up_2scale` fallback dropped `S` factor on `t2` | **CLOSED / FIXED** | [`z41.rs:1570-1575`](file:///tmp/rust48_adbf/src/z41.rs#L1570-L1575) multiplies `b2` by `S` in both `t1` (`div_ceil(den_a)`) and `t2` (`div_ceil(den_b)`), so `t1.mul(t2).div_ceil(S)` preserves the exact `S^1` scale. |
| **#5 (CAVEAT)** | `tpk.rs` `pred_clip_empty` used `d_prev_hi` when `piv.arc.c1 < 0` | **CLOSED / FIXED** | [`tpk.rs:590`](file:///tmp/rust48_adbf/src/tpk.rs#L590) selects `if piv.arc.c1 < 0 { d_prev_lo } else { d_prev_hi }` before `mulu(piv.arc.c1, ...)`. |

---

## 3. Detailed Audit of New/Modified Code (`563c704f..adbf0608`)

### 3.1 `z41.rs` K/O Engine, `ArmCache`, `Moment`, `normalisers`, `ko-case`, `z41extension`

1. **`ArmCache` key correctness ([`z41.rs:1783-1845`](file:///tmp/rust48_adbf/src/z41.rs#L1783-L1845)):**
   - Key type: `(i128, i128, i128, i128, Heading)` = `(sigma, b, s0, s1, key_h)` where `key_h = Heading::full()` if `h.lo < 0 && h.hi > 0` else `h`.
   - Lifetime/scope: instantiated per worker thread inside `run_ko_shards` ([`z41.rs:2735`](file:///tmp/rust48_adbf/src/z41.rs#L2735)), so `mesh` (`Mesh::cube(sched.n)` or `Mesh::octahedron(sched.n)`), `sched.n`, `spec.arm_p`, and `spec.arm_m` are fixed across the entire `ArmCache` lifetime.
   - Within `eval_ko_box` ([`z41.rs:2351-2354`](file:///tmp/rust48_adbf/src/z41.rs#L2351-L2354)), `sigma = +1` is used exclusively for `spec.arm_p` and `sigma = -1` exclusively for `spec.arm_m`, so `sigma` uniquely identifies the arm (`KoArm`).
   - Unscaled raw supports depend only on `(mesh, arm, sigma, b, s0, s1, h)` (independent of `Q, R, nu, eps`). When `h.lo < 0 && h.hi > 0`, the direction-free bound ([`z41.rs:1814-1833`](file:///tmp/rust48_adbf/src/z41.rs#L1814-L1833)) ignores `(h.sign, h.lo, h.hi, h.z0, h.z1)` and depends only on `(sigma, b, s0, s1)`, matching `Heading::full()` in the key. Eviction (`self.raw.clear()` at [`z41.rs:1838-1840`](file:///tmp/rust48_adbf/src/z41.rs#L1838-L1840)) is always sound.
   - Endpoint convexity in `B`: for fixed heading/displacement, `A(B) * G_k((Bx + V)/(A(B)|P|))` is the convex support function `|q| G_k(q . P / (|q| |P|))` restricted to `q(B) = B e + v_sigma`, and for `m = 0` (`S_3`), `max(0, Bx + V, (Bx + V + A min(J, J'))/2)` is also convex in `B`. Hence the supremum over valid `(psi, h)` is convex in `B`, so evaluating `ap = supports(..., bp0)` and `bp = supports(..., bp1)` independently (each with its own valid tangent `(a, d)` and AM-GM `pk`) and taking `ap[i].max(bp[i])` in `moment_lower` is sound per `COMMON_tilted3d48.md` §3.

2. **`compute_ko_arm_support` ([`z41.rs:1583-1714`](file:///tmp/rust48_adbf/src/z41.rs#L1583-L1714)):**
   - Sign-exact mesh inner products `v_lo, v_hi, w_lo, w_hi, dot_hi` ([`z41.rs:1634-1639`](file:///tmp/rust48_adbf/src/z41.rs#L1634-L1639)) use exact integer coordinates `y = sigma * vy`, `vz`, `vx` with `v_sigma = sigma*c*D + s*w`, `w'_sigma = -sigma*s*D + c*w` (`COMMON_tilted3d48.md` §2).
   - `m == 0` (`S_3`, [`z41.rs:1652-1662`](file:///tmp/rust48_adbf/src/z41.rs#L1652-L1662)): uses `div_ceil_i128(bxv + mulu(a_hi, j_use), 2).max(bxv).max(0)` (replacing earlier truncating `/ 2` and allowing negative `bxv` before `max(0)`).
   - `m >= 1` ([`z41.rs:1664-1711`](file:///tmp/rust48_adbf/src/z41.rs#L1664-L1711)): independently optimizes penultimate `2 * L_m(0)` (at `pen_pk`) vs `L_m(Z)` (`both`, when `pen > last`) capped by `G_{m+1}` and `h_all`, and last `L_m(j_hi)` (at `pk`), using exact `quad_div_ceil_rat` (`n >= 0`) and `mulu(d, ...)` (`d > 0`). Early break ([`z41.rs:1706-1708`](file:///tmp/rust48_adbf/src/z41.rs#L1706-L1708)) fires only when `best_pen <= h_mid && best_last <= h_mid`, which cannot alter `h_mid.max(best_pen).max(best_last)`.

3. **`normalisers` ([`z41.rs:1927-1951`](file:///tmp/rust48_adbf/src/z41.rs#L1927-L1951)):**
   - Computes $p, q \in [p_{\text{lo}}, p_{\text{hi}}] \times [q_{\text{lo}}, q_{\text{hi}}]$, $u_0 > 0, u_1 \ge u_0$ outward-rounded with sign-dispatched `mulu`/`muld`.
   - $Q_* = \frac{u_0 + h Q_1}{u_0 / Q_0 + h}$ is decreasing in $u$ and increasing in $h = p + q R_1$ (since $Q_1 \ge Q_0$), so using `u0`, upper `h = ph + mulu(qh, r1)`, `divd(u0, q0)` in the denominator, `divu(...)`, and `.min(q1)` yields a sound upper bound `qs >= Q * l`.
   - $R_* = R_0 \frac{v + p + q R_1}{v + p + q R_0}$ (with $v = u / Q_0$) is decreasing in $v$; using `v = divu(u1, q0)`, lower bounds in numerator, upper bounds in denominator, `muld(r0, divd(...)).max(r0)`, and `inv_r = divu(S, rs)` yields a sound upper bound on $\ell / R$.

4. **`Moment`, `moment_lower`, `accepts`, `m_hi_scale_pct` ([`z41.rs:1953-2001, 2260-2322, 2358-2360, 2630`](file:///tmp/rust48_adbf/src/z41.rs#L1953-L2001)):**
   - `early_base` ([`z41.rs:2260-2273`](file:///tmp/rust48_adbf/src/z41.rs#L2260-L2273)): for `x <= 0 && kap > S`, takes `.max(...)` over ALL applicable `d_prev_w` branches (`arm_p` and `arm_m`), matching `COMMON_tilted3d48.md` §3 item 1. Scaled by `mulu(qs, early_base[i])`.
   - Same `(nu, eps)` from `tilt_schedule` ([`z41.rs:1846-1923`](file:///tmp/rust48_adbf/src/z41.rs#L1846-L1923)) enters `outer_24_up_2scale`, `normalisers`, and `Moment.t`.
   - `m_hi_scale_pct`: asserted `>= 100` ([`z41.rs:2630`](file:///tmp/rust48_adbf/src/z41.rs#L2630)), passed as `100` by all CLI modes (`ko-case`, `z41ko`, `z41extension`, `ctl-fail-exit`), applied via `mul_div_ceil_i128(raw, m_hi_scale_pct, 100)` ([`z41.rs:2305`](file:///tmp/rust48_adbf/src/z41.rs#L2305)).
   - `accepts(n, m)` checks `n > m && m > 0` **strictly** ([`z41.rs:1961`](file:///tmp/rust48_adbf/src/z41.rs#L1961)).
   - Cube unit `1_024_000_000` vs Oct unit `1_000_000_000` ([`z41.rs:2764-2768`](file:///tmp/rust48_adbf/src/z41.rs#L2764-L2768)): `cap_ratio` is used strictly as a reporting scale in `scaled_ratio_floor(lo, test.upper, spec.cap_ratio)` AFTER `accepts(lo, test.upper)` passes, with `assert!(ratio >= spec.cap_ratio)` ([`z41.rs:2359-2360`](file:///tmp/rust48_adbf/src/z41.rs#L2359-L2360)), matching `COMMON_tilted3d48.md` §0 and `z41ko.md` §4.
   - Mixed-sign triangle midpoint Jensen ([`z41.rs:1988-1994`](file:///tmp/rust48_adbf/src/z41.rs#L1988-L1994)): exact `div_floor_i128(parts, 8)` with nonnegative `d, lam, h` (`d <= 11`, `lam <= 12*S`, `h <= 720*S`, max product `< 2^105 << 2^127 - 1`, zero `i128` overflow risk; `>> S_BITS` is on positive integers).

5. **`eval_ko_box`, `Heading`, `kq_upper`, `recover_a_interval_guarded`, `run_ko_shards` ([`z41.rs:1475-1508, 1734-1780, 2153-2889`](file:///tmp/rust48_adbf/src/z41.rs#L2153-L2889)):**
   - `kq_upper` ([`z41.rs:1475-1483`](file:///tmp/rust48_adbf/src/z41.rs#L1475-L1483)): long-arm axial rule `3 * A * G_{9-i}(-c0)` with sign-correct `c0 = divd(b0, if b0 < 0 { a0 } else { a1 }).max(-S)`.
   - `recover_a_interval_guarded` ([`z41.rs:1488-1508`](file:///tmp/rust48_adbf/src/z41.rs#L1488-L1508)): fixed inversion from `k/H` to `H/k` (`a_lo = divd(h_lo, k_hi.max(1)).max(arm.a_min)`, `a_hi = divu(h_hi, k_lo.max(1)).min(S)`), matching `COMMON_tilted3d48.md` §4.
   - `eval_ko_box` `lower` ([`z41.rs:2175-2192`](file:///tmp/rust48_adbf/src/z41.rs#L2175-L2192)): predecessor turn-loss bound `(a^2) / (w * (z + d*b1))` uses `a = a_enc(b0, b1).0` (min on `[b0, b1]`) and `if b1 < 0 { d } else { d + 1 }` (max denominator at `b1`), rounded down, used ONLY for `qp_lo`/`qm_lo` feasibility (never passed into `recover_a_interval_guarded`).
   - `Heading::branch` ([`z41.rs:1751-1779`](file:///tmp/rust48_adbf/src/z41.rs#L1751-L1779)): splits `sign` first, then bisects `u` at `0` so zero-straddling intervals never reach `AzArc::from_u`, then splits `z`-slabs (`slabs == 3` tiles `[-1, -0.333], [-0.333, 0.333], [0.333, 1]` exactly).
   - `qstack` & `rescue` ([`z41.rs:2382-2461`](file:///tmp/rust48_adbf/src/z41.rs#L2382-L2461)): preserves binary tree invariant (`visited_q + 1 == 2 * leaves_q`, `visited + 1 == 2 * leaves`); `retries` cache is keyed by `(lo, hi)` only for `(p, m)`-independent `local` / `make_tests`; `rescue` branches `(p, m)` and re-pushes both children onto `stack` so each child is rechecked on the full `[q0, q1]`.
   - `run_ko_shards` ([`z41.rs:2609-2889`](file:///tmp/rust48_adbf/src/z41.rs#L2609-L2889)): asserts `mesh_valid`, `m_hi_scale_pct >= 100`, closed shard adjacency (`pair[0][4].1 == pair[1][4].0`, covering `[spec.r0, spec.r1]` and `[spec.s0, spec.s1]`), `results.len() == shards.len()` when `agg.ok`, and `agg.assert_tree_invariant()` after adding `results.len() - 1` fan nodes. (`ko_L2_S2_min_width_regression` shard override at [`z41.rs:2698-2708`](file:///tmp/rust48_adbf/src/z41.rs#L2698-L2708) is gated strictly to `run_ko_diagnostic("witness", 1, ...)`.)

6. **`ko_ledger`, `mesh_valid`, `ko_guards` ([`z41.rs:2003-2151`](file:///tmp/rust48_adbf/src/z41.rs#L2003-L2151)):**
   - `ko_ledger` verifies all 12 standard modes (`51, 15, 50, 5, 41, 14, 40, 4, 31, 13, 30, 3`) and 2 extension modes (`41, 14`), domain boxes `Q in [1.28, 2.565], R in [1, 2.35]`, and contiguous `s` tiling up to `0.500`; asserted in `ko_std_specs()` and `ko_extension_specs()`.
   - `mesh_valid` verifies exact triangle count, distinct vertices, `|det| == n`, `d == n`, convex surface membership, edge step `<= 1`, and oriented closed manifold (`edges == (2, 0)`).
   - `ko_guards` verifies all 9 negative/unit guards (`tie`, `p_zero`, `u_zero`, `signed_eps`, `cube_unit`, `star`, `missing_mode`, `missing_extension`, `ledger_gap`).

### 3.2 Anti-Bug Class Checklist (`563c704f..adbf0608`)

- **(a) Signed outward rounding (`muld`/`mulu`/`divd`/`divu`):**
  - Fixed `outer_24_up_2scale` `u_lo`/`u_hi` ([`z41.rs:1535-1544`](file:///tmp/rust48_adbf/src/z41.rs#L1535-L1544)), `pred_clip_empty` ([`tpk.rs:590`](file:///tmp/rust48_adbf/src/tpk.rs#L590)), `Moment.t` `eps * y` sign dispatch ([`z41.rs:2310-2311`](file:///tmp/rust48_adbf/src/z41.rs#L2310-L2311)), `normalisers` ([`z41.rs:1943-1950`](file:///tmp/rust48_adbf/src/z41.rs#L1943-L1950)), `compute_ko_arm_support` `v_lo/v_hi/w_lo/w_hi` ([`z41.rs:1634-1639`](file:///tmp/rust48_adbf/src/z41.rs#L1634-L1639)), `kq_upper` ([`z41.rs:1479`](file:///tmp/rust48_adbf/src/z41.rs#L1479)), `eval_ko_box` `lower` & `local` `u0`/`u1` ([`z41.rs:2185, 2224-2225`](file:///tmp/rust48_adbf/src/z41.rs#L2185-L2225)).
- **(b) Truncating `/` vs `div_floor_i128`/`div_ceil_i128`:**
  - Fixed `main.rs:98-99` (`div_floor_i128(pi_lo, 3)` / `div_ceil_i128(pi_hi, 3)`), `split_meridian` ([`main.rs:410`](file:///tmp/rust48_adbf/src/main.rs#L410)), `compute_ko_arm_support` `m == 0` ([`z41.rs:1659`](file:///tmp/rust48_adbf/src/z41.rs#L1659)), `z41lower_r3_clip_empty` ([`z41.rs:485`](file:///tmp/rust48_adbf/src/z41.rs#L485)), `Heading::branch` ([`z41.rs:1758, 1765, 1773`](file:///tmp/rust48_adbf/src/z41.rs#L1758-L1773)), `moment_lower` ([`z41.rs:1993`](file:///tmp/rust48_adbf/src/z41.rs#L1993)), `qstack` midpoint ([`z41.rs:2451`](file:///tmp/rust48_adbf/src/z41.rs#L2451)). Remaining `/ 2` in `cover_box5` (`l + (h - l) / 2`, [`tpk.rs:697`](file:///tmp/rust48_adbf/src/tpk.rs#L697)) and `phi` bisection (`p0 + (p1 - p0) / 2`, [`z41.rs:366`](file:///tmp/rust48_adbf/src/z41.rs#L366)) have positive widths `h - l > min_width >= 1` and `p1 - p0 > 1`.
- **(c) Scale factors (`S`, `BSCALE`, `1,024,000,000` vs `1,000,000,000`):**
  - Fixed `outer_24_up_2scale` fallback ([`z41.rs:1570-1575`](file:///tmp/rust48_adbf/src/z41.rs#L1570-L1575)). Verified `BSCALE = 2^48` (`<< 8` / `b_lo`/`b_hi`), `S = 2^40`, `S2 / sup` in `moment_lower`, and `cap_ratio` (`1_024_000_000` cube vs `1_000_000_000` oct) used purely as display unit after strict `accepts`.
- **(d) the weak convention strictness & closed cover:**
  - `accepts` enforces `n > m && m > 0` ([`z41.rs:1961`](file:///tmp/rust48_adbf/src/z41.rs#L1961)); `volume_test_mesh` asserts `strict_gt` and enforces `lhs.gt(rhs)` ([`tpk.rs:575-576`](file:///tmp/rust48_adbf/src/tpk.rs#L575-L576)); `run_z41guard` enforces `h_lo <= q_min` and `upper >= max_allowed` strict rejection ([`z41.rs:1358, 1367`](file:///tmp/rust48_adbf/src/z41.rs#L1358-L1367)); `h42chord`/`h42bridge` check `h42::margin_ok` ([`main.rs:657, 672`](file:///tmp/rust48_adbf/src/main.rs#L657-L672)); closed intervals tile contiguously in `split_meridian`, `run_ko_shards`, `Heading::branch`, `qstack`, `cover_box5`.
- **Overflow safety (`-C overflow-checks=yes`):**
  - `U256` guards `outer_24_up_2scale`, `cut_lower`, `volume_test_mesh`, `plane_test_s48`, `quad_div_ceil_rat`, `mul_div_floor/ceil_i128`. In `moment_lower` ([`z41.rs:1996-1997`](file:///tmp/rust48_adbf/src/z41.rs#L1996-L1997)), `d <= 11`, `lam <= 12*S`, `h <= 720*S` keep intermediate products `< 2^105 << i128::MAX` (`2^127 - 1`).

---

## 4. Log-Invariant Verification Summary (`/tmp/rust48_adbf/logs/*.log`)

Verified via pure-stdlib Python [`verify_adbf_logs.py`](local analysis) (zero floats, AST float count = `0`) across all 62 `.log` files:

- **Exit status logs (`status-*-gcp.log`):**
  - `status-checks-gcp.log`: `unit rc=0`, `controls rc=0`, `ctl-fail-exit rc=1`, `z41guard rc=0`, `z41extension rc=0`, `z41extension --cube rc=0`.
  - `status-final-gcp.log`: all 11 groups (`z41prefix`, `z41short`, `h42chord`, `h42bridge`, `z41L`, `h42radius`, `z41meridian`, `z41wide`, `z41long`, `z41lower`, `z41MN`) exited `rc=0`.
  - `status-oct-gcp.log`: all 12 `ko_*` octahedral runs (`ko_L2_S2` at `depth=4`, remaining 11 at `depth=1`) exited `rc=0`.
  - `status-cube-gcp.log`: all 12 `ko_*` cube runs (`ko_L2_S2` at `depth=4`, remaining 11 at `depth=1`) exited `rc=0`.
- **Unit, Guard, and Negative Control logs (GCP Linux & Windows):**
  - `unit-gcp.log`, `unit.log`: `UNIT SUMMARY ok=true` (zero `UNIT FAIL`).
  - `controls-gcp.log`, `controls.log`: `CONTROLS SUMMARY all_ok=true`, `h42 M1=true M2=true M3=true signed_secant=true`, and 9/9 `ko_control ... true`.
  - `ctl-fail-exit-gcp.log`, `ctl_fail_exit.log`: `ok=false`, exiting with code `1`.
  - `z41guard-gcp.log`, `z41guard.log`: `S3@-0.10:PASS,S3@-0.076:PASS,L3@-0.313:PASS,H_bounds:PASS`.
- **Completed Proof Trees (`ok=true`, `tree_id=true`, `nodes + 1 == 2 * leaves`, `leaves == infeas + sec_leaves + vol_leaves`):**
  - **GCP Linux (`*-gcp.log`): 120 / 120 trees PASS:**
    - `z41prefix-final-gcp.log`: 11 trees (`z41pre_short_r` `i=2..=6`, `z41pre_short_neg_u2` `i=2..=6`, `z41pre_long_r` `i=2`)
    - `z41short-final-gcp.log`: 5 trees (`z41short_u3_08` `i=2..=6`)
    - `z41meridian-final-gcp.log`: 8 trees
    - `z41long-final-gcp.log`: 4 trees
    - `z41wide-final-gcp.log`: 6 trees
    - `z41L-final-gcp.log`: 2 trees
    - `h42radius-final-gcp.log`: 8 trees
    - `z41lower-final-gcp.log`: 2 trees
    - `z41MN-final-gcp.log`: 2 trees
    - `h42chord-final-gcp.log`: 16 trees (`M`, `N` × bands `b0..b3` × `S`/`L`)
    - `h42bridge-final-gcp.log`: 16 trees (`Q`, `R` × bands `b0..b3` × `S`/`L`)
    - `ko_*_oct_d*-gcp.log`: 12 trees
    - `ko_*_cube_d*-gcp.log`: 12 trees
    - `z41extension-gcp.log` (oct): 8 trees
    - `z41extension_--cube-gcp.log` (cube): 8 trees
  - **Windows (non-`-gcp.log`): 100 / 100 trees PASS:**
    - `z41prefix` (11), `z41short` (5), `z41meridian` (8), `z41long` (4), `z41wide` (6), `z41L` (2), `h42radius` (8), `z41lower` (2), `z41MN` (2), `h42chord` (16), `h42bridge` (16), `z41ko` (12), `z41extension` (8).
  - *Note on `ko_L4_S2` (`ko_L4_S2_oct_d1-gcp.log:148` and `z41ko.log:591`):* printed `"min_margin":1000000000` is the floored reporting integer `floor(N_low * 10^9 / M_up)` computed after `accepts(lo, test.upper)` (`z41.rs:1961, 2358-2360`) verified strict `N_low > M_up`.
- **Paired H42 Arm Minima Sums (`S_min_margin + L_min_margin > 0`):**
  - **32 / 32 pairs verified strictly `> 0`** (16 GCP pairs + 16 Windows pairs across `h42chord_M/N` and `h42bridge_Q/R`, `b0..b3`).
