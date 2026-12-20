# Wave 4D Diff Audit: `rust57_s57k` @ `0488de88` vs `spec57` (v1)

- **Audited source**: `` @ `0488de88` (`research/closeout/paths/rust57_s57k/src/*.rs`, staged and `SHA256SUMS`-verified at `/tmp/rust57_0488/`; exact byte-for-byte match verified against `git show 0488de88:...`)
- **Diff baseline**: `e3c87ea9..0488de88` across the 5 modified files (`c28.rs`, `main.rs`, `pivot5d.rs`, `tilted3d.rs`, `tpk.rs`); `u256.rs`, `meridian.rs`, `s66u.rs`, `e28pos.rs` are unchanged from Wave 4B ([AUDIT.md](research/closeout/paths/rust57_s57k_linux/AUDIT.md)).
- **Canonical specification**: `/tmp/spec57_v1/*.md` (`d6f269f5`, `SHA256SUMS` verified)
- **Verification mode**: Line-by-line code & spec audit plus pure-stdlib zero-float Python verification of invariants and all `/tmp/rust57_0488/logs/*-gcp.log` and `status-*-gcp.log` replay logs.

---

## Executive Summary & Verdict Table

Out of **9 modules** in `0488de88`:
- **6 `SOUND`**: `u256.rs`, `c28.rs`, `tilted3d.rs`, `s66u.rs`, `e28pos.rs`, `main.rs`
- **1 `SOUND-WITH-CAVEAT`**: `pivot5d.rs` (Wave 4B **Bug 2 fixed**; Wave 4B **Caveat 1 still open**)
- **2 `BUG`**: `tpk.rs` (Wave 4B **Bug 1 unpatched** in `0488de88`; diff changes are `SOUND`), `meridian.rs` (unchanged; inherits Wave 4B **Bug 1**)

| Module | Diff vs `e3c87ea9` | Verdict | Bugs | Caveats | Key Findings |
|---|---|---|---:|---:|---|
| `u256.rs` | Unchanged | **SOUND** | 0 | 0 | Unchanged from Wave 4B (`SOUND`). |
| `tpk.rs` | `+21 / -6` (`cover_box`, `run_5d`) | **BUG** | 1 | 0 | Diff changes (absolute-width split `num > best_num`, `div_floor_i128(h-l, 2)`, progress logging) are **SOUND**. **Wave 4B Bug 1 (`tpk.rs:814-845`, High) remains UNPATCHED** in `0488de88` (`acos_enc` branches on `c_lo > xc`, underestimating `.1`; already patched in `rust57_s57k_linux/src/tpk.rs:814-845`). |
| `meridian.rs` | Unchanged | **BUG** | 1 | 0 | Unchanged from Wave 4B; inherits **Bug 1** at `meridian.rs:538, 663` (`acos_enc(...).1`). |
| `pivot5d.rs` | `+348 / -140` | **SOUND-WITH-CAVEAT** | 0 | 1 | **Wave 4B Bug 2 FIXED** (`Opp::new` at `pivot5d.rs:144-146` uses `h_hi = mulu(g_hi, w)` in `v_lo`). `z_interval`, `ray_up`, `own_pred_cut_lo`, `Opp::new`/`Opp::cut`, `opposite_s`, `fan_prefix`/`fan_lower`, `cap_lam / e`, `chart_supported`, and `run_e28high_ctl` are **SOUND**. **Wave 4B Caveat 1 (`pivot5d.rs:347-349`, Low) remains open** (plus `Opp::cut:222-224` lacks a `12 * S` / `mul_div_ceil` guard in `depth == 2`, unreachable under `h_lo > delta`). |
| `c28.rs` | `+195 / -78` | **SOUND** | 0 | 0 | `pivot_sup_pen`, `s2_disk_z`, `moment_floor`, `c28_pred_cut_lo` (`disk_z` & `a_pred_lo`), `meridian_c28`/`volume_c28`/`inclined_c28` (`own_a == (S/2, S)` skip & `Opp`), `prune` (`min(A, 1/B)` & completing-the-square `distance`), `captrim` (`z_lo`), `4096` shards, `narrow` alpha gating, coarse deferral, and 3-level adaptive knot subdivision are all **SOUND**. (`valid_chart` still omits `b_pred_lo`; `c28extra`/`c28_ctl` remain open per `FAILURES.md`.) |
| `tilted3d.rs` | `+412 / -148` | **SOUND** | 0 | 0 | `eval_neg_tilted_lo` (`early` table, `sz_up`, `ecy_up`, `muld`), `SupportCache` & `supports` convexity, `witness_23` (16 slab pairs on `oct(13)`), `[oct(8), oct(13)]`/`[cube(3), cube(6)]` meshes (`<= 866 < MAX_VERTS = 1024`), closed `q`/`r` tightening, strict `rf > ratio_scale` acceptance, closed slab splits, and weighted axis splits are all **SOUND**. |
| `s66u.rs` | Unchanged | **SOUND** | 0 | 0 | Unchanged from Wave 4B (`SOUND`). |
| `e28pos.rs` | Unchanged | **SOUND** | 0 | 0 | Unchanged from Wave 4B (`SOUND`). |
| `main.rs` | `+1 / -0` | **SOUND** | 0 | 0 | Adds `"witness23" => tilted3d::witness_23()` (`main.rs:146`). |

---

## Status of Wave 4B Bugs & Caveats in `0488de88`

1. **Wave 4B Bug 1 (`tpk.rs:814-845`, inherited at `meridian.rs:538, 663`) — STILL UNPATCHED in `0488de88`**:
   - `acos_enc(x)` in `/tmp/rust57_0488/src/tpk.rs:825-844` is identical to `e3c87ea9`: it still bisects `hi` using `c_lo > xc` (`tpk.rs:828`) and post-checks `c_lo_at_hi > xc` (`tpk.rs:840`), underestimating `arccos(x/S) * S` (e.g. by ~58 units at `x = rat_lo(99, 101)` and returning `(0, 1)` at `x = S - 1`).
   - Note: This defect was already patched in [rust57_s57k_linux/src/tpk.rs](research/closeout/paths/rust57_s57k_linux/src/tpk.rs#L814-L845) using dual `c_lo >= xc` / `c_hi <= xc` bisections. It does not affect `pivot5d.rs`, `c28.rs`, `tilted3d.rs`, or `e28pos.rs` (only `meridian.rs` calls `acos_enc`).
2. **Wave 4B Bug 2 (`pivot5d.rs:93` in `e3c87ea9`) — FIXED in `0488de88`**:
   - `c22_opp_cut_lo` was replaced by `Opp::new` / `Opp::cut` (`pivot5d.rs:129-231`), which takes both `g = -g1` (`g_lo`) and `g_hi = -g0`, computes `h_hi = mulu(g_hi, w)` (`pivot5d.rs:144`), and computes `v_lo = divd(divd(S, r_hi) - u, h_hi)` (`pivot5d.rs:146`, with `divd(S, r_hi) - u >= 0` always since `r_hi <= S` and `u <= S`).
   - Tested on the Wave 4B Bug 2 counterexample (`u = 0.84, r = 0.92, gamma in [-0.9, -0.4]`): `Opp::new` yields `v_lo = 556043686484 <= y = 810570726073`, returning `None` (no phantom cut).
3. **Wave 4B Caveat 1 (`pivot5d.rs:347-349`) — STILL OPEN in `0488de88` (Low)**:
   - `meridian_test_s57` (`pivot5d.rs:347-349`) still lacks `c28.rs:431`'s `if h > 128 * S || big_t > 4096 * S { continue; }` overflow guard before `mulu(mulu(S + big_t, h_t), mulu(one_th, one_th))`.
   - Additionally, `Opp::cut` (`pivot5d.rs:222-224`) computes `div_ceil_i128(tn * vx, td)` and `div_ceil_i128(tn * self.v_hi, td)` in `i128` without `mul_div_ceil_i128`, and `Opp::new` only enforces `v_hi.max(divu(inv_r_hi, h_lo)) < 12 * S` for `depth >= 3` (`pivot5d.rs:177`), not `depth == 2`. On reachable `depth == 2` boxes, `h_lo > delta` (`w^2 - delta^2 = 4r(r-u)`) prevents `r_lo = 1` and `h_lo = 1` from holding simultaneously, keeping `tn * v_hi << i128::MAX`, so this remains a Low-severity defensive caveat.

---

## Detailed Diff Audit by Module

### 1. `pivot5d.rs` — **SOUND-WITH-CAVEAT**

- **`z_interval` (`pivot5d.rs:17-21`) — SOUND**:
  - Computes `lo = rho.0 - mulu(S - rho.0, q.arc.c1)` and `hi = rho.1 - muld(S - rho.1, q.arc.c0)`, clamped with `(2 * q.rlo - q.arc.c1, 2 * q.rhi - q.arc.c0)`.
  - For depth 2, `z = 2r - u = rho - (1 - rho)u` with `rho in [rho.0, rho.1] <= S`: since `S - rho >= 0`, `mulu(S - rho.0, c1)` and `muld(S - rho.1, c0)` round outward for both signs of `c0, c1`.
- **`ray_up` (`pivot5d.rs:26-41`) — SOUND**:
  - `endpoint(c, w) = div_ceil_i128(px * c + py * (if py > 0 { w.1 } else { w.0 }), S)` rounds up for all signs of `px, py, c`.
  - When `py <= 0`, `px*c + py*sqrt(1-c^2)` is convex on `[c0, c1]`, so `max(endpoint(a.c0, a.s0), endpoint(a.c1, a.s1))` (`pivot5d.rs:29-31`) is exact.
  - When `py > 0`, `px*c + py*sqrt(1-c^2)` is concave, with derivative sign `px*sqrt(1-c^2) - py*c`:
    - `px * (if px >= 0 { a.s1.0 } else { a.s1.1 }) > py * a.c1` (`pivot5d.rs:32`) certifies `f'(c1) > 0` for both `px >= 0` and `px < 0` (even if `a.c1 < 0`).
    - `px * (if px >= 0 { a.s0.1 } else { a.s0.0 }) < py * a.c0` (`pivot5d.rs:35`) certifies `f'(c0) < 0` for both `px >= 0` and `px < 0`.
    - Interior fallback (`pivot5d.rs:38-40`) computes `ceil(sqrt(px^2 + py^2))` with `px^2 + py^2 <= 2*(2700*S)^2 < 2^105 << 2^127` (overflow-safe).
- **`own_pred_cut_lo` (`pivot5d.rs:46-111`) — SOUND**:
  - `depth == 2` (`pivot5d.rs:64-78`): uses `z_interval(own, rho)` and `z_abs_lo = 0` when `[z_lo, z_hi]` straddles `0`, enforces `d_hi < w_lo`, and bounds `Y_*` by `min(divu(w_hi + d_hi, 2*r_lo), divu(2*(r_hi - u_lo), w_lo - d_hi))`.
  - `depth >= 3` (`pivot5d.rs:79-90`): enforces `muld(b_cot_lo, w_lo) > u_hi.max(0)` and uses `u_div_r_hi = if u_hi >= 0 { divu(u_hi, r_lo) } else { divu(u_hi, r_hi) }` so `one_minus_lo = (S - u_div_r_hi).max(0)` is sound even for `u_hi < 0`.
- **`Opp::new` & `Opp::cut` (`pivot5d.rs:128-231`) — SOUND (with Low overflow-hygiene caveat in `Opp::cut`)**:
  - Preconditions (`pivot5d.rs:141`): `g <= 0 || h_lo <= 0 || r <= u || r <= 0` returns `None`.
  - `v_lo` (`pivot5d.rs:146`): uses `h_hi = mulu(g_hi, w)` and `divd(S, r_hi) - u >= 0` (since `r_hi <= S` and `u <= S`). Fixes Wave 4B Bug 2.
  - `depth == 2` (`pivot5d.rs:149-176`):
    - **Negative-`z` check**: `let (z, _) = z_interval(q, rho);` (`pivot5d.rs:150`) discards `z_hi` without computing `z_abs_lo`. However, `z_interval` takes `.max(2 * q.rlo - q.arc.c1)` (`pivot5d.rs:20`), and `pivot5d.rs:141` guarantees `q.rlo > q.arc.c1` and `q.rlo > 0`. Splitting on the sign of `u = q.arc.c1`: if `u >= 0` then `2r - u = r + (r - u) > 0`; if `u < 0` then `2r > 0` and `-u > 0`, so `2r - u > 0`. Hence `1 <= z <= z_true <= S` (after `if z > S { return None; }` at `151`) holds unconditionally, making `delta = squ(S - muld(z, z))` (`154`) sound and non-panicking!
    - `y` (`159-160`) takes the min of two sound upper bounds on `Y_* = 2(r-u)/(gw - delta) = ((w+delta)/(2r))*(1 + w(1-g)/(gw - delta))` (sound since `S - g >= 0`, `w_hi` in numerators, `h_lo = muld(g, w_lo)` in `den`).
    - `eta` (`161-168`): `den = muld(g, sqd(4 * muld(r, r - u)))`, `eta = divu(mulu(delta, transverse), den)`, guarded by `eta >= S`.
    - `x` (`169-175`): `(u + eta)/(1 + u*eta)` increases in both arguments on `[-1, 1] x [0, 1)`; `den = muld(r, S + muld(u, eta))` and `divu((u + eta).max(0), den)` are sound.
  - `depth >= 3` (`pivot5d.rs:176-196`): enforces `v_hi.max(divu(inv_r_hi, h_lo)) < 12 * S`, `l = divu(u.max(0), h_lo) < b`, `j = sqd((muld(b, b) - mulu(l, l)).max(0)) > 0`, `p = muld(b, r - u) > d = mulu(w, transverse)`, `threshold = u + divu(d, j) < r`, and `radical = sqd((muld(p, p) - mulu(d, d)).max(0))`, returning `(divu(threshold.max(0), r), divu((h_hi - radical).max(0), r))`. Exact match to `COMMON_meridian57.md` §6.2.
  - `Opp::cut` (`pivot5d.rs:212-230`): exact `COMMON_meridian57.md` §6.1/6.2 opposite-side triangle subtraction, disjoint from `opposite_s` (which sits above `V(X)`) and `own_pred_cut_lo` (which sits in `Y_plane >= 0`).
- **`opposite_s` (`pivot5d.rs:235-245`) — SOUND**: exact `S` triangle from `COMMON_meridian57.md` §5, using `p` (`rhi` if `c0 < 0` else `rlo`) and `b = muld(muld(rlo, slo), (-g1).max(0))` (`pivot5d.rs:327-328`).
- **`fan_prefix` & `fan_lower` (`pivot5d.rs:252-281`) — SOUND**:
  - `q[k]` is exact quadratic expansion of `(x - t y)^2 + (x - t y)(u - t v) + (u - t v)^2`; `q[k].div_euclid(S)` and `muld(det, ...)` round every coefficient downward (valid since `det >= 0` and `t, t^2 > 0`).
  - `fan_lower`: on `Fan::new(n, ext)`, `r.4 > 0` holds for `u = n..1`, `X/Y` increases on `u = n..1`, and `f(-v) = (n^2 - v^2)*td + 2*n*tn*v` is concave with `f(0) > 0`, so `r.3 * td >= tn * r.4` is `false* true+ false*`, validating `partition_point` for both `lo` and `hi`.
- **`meridian_test_s57` (`pivot5d.rs:285-365`)**:
  - `lams[i] = (S2 / h).min(cap_lam / e)` (`pivot5d.rs:317`) with `cap_lam = lam_cap * S2` enforces the exact geometric `1/8` support floor `lambda * E <= 8` (`e = (n^2 + u^2) * S`).
  - `big_t` (`339-346`) uses `tn * S2 * S` only when `tn <= 127` (`127 * 2^120 < 2^127`), falling back to `U256` for `tn >= 128`.
  - **Caveat 1** (`pivot5d.rs:347-349`): still lacks `c28.rs:431`'s `h`/`big_t` overflow guard.
- **`chart_supported` & `run_e28high_ctl` (`pivot5d.rs:572-586, 840-920`) — SOUND**: pins `cut == 0.8`, `kap >= 1.125`, `floor_a >= -0.334`, `floor_b_ratio <= 0.77`, `threshold <= 0.78`, and rejects 6 mutated controls + `e28high_ctl_a85` (`e28high_exploratory_uA2`/`uB2` are informational and not ANDed into `ok`).

### 2. `c28.rs` — **SOUND**

- **`pivot_sup_pen` (`c28.rs:168-194`)**: defers `xl`, `z_lo` computation until after the `(S/2, S)` early return. Sound.
- **`s2_disk_z` (`c28.rs:270-272`)**: `(rho0 - mulu(S - rho0, u1), rho1 - muld(S - rho1, u0))`, sound for `0 <= rho0 <= rho1 <= S`.
- **`moment_floor<B>` (`c28.rs:277-284`)**: exact bit-shift floor for `B in {80, 120}` with `assert_eq!(c >> (r - 1), 0)` preventing signed `i128` overflow.
- **`c28_pred_cut_lo` (`c28.rs:289-363`)**:
  - `disk_z = Some((z_lo, z_hi))`: uses `z_abs_lo` (`0` if straddling `0`), enforces `w_lo > d_hi`, returns `divu(w_hi + d_hi, 2 * r_lo)`.
  - `disk_z = None`: checks `muld(b_cot_lo, w_lo) > u_hi && b_cot_lo > 0` (`B > u/w` even for `u < 0`); for `u_lo > 0`, refines `y_hi` with `.min(divu((w_hi - divd(r_lo - u_hi, a_hi)).max(0), u_lo))` using `a_hi = a_pred_lo + 1` (verified at `c28.rs:851-856` against both `sqrt(1 - v_long^2)` for `L_3` and `((1 + t)/2) sqrt(1 - t^2)` for `S_2` with `t > 1/2`). Sound.
- **`meridian_c28` / `volume_c28` / `inclined_c28` (`c28.rs:367-822`)**:
  - Skips `arc.low(...)` when `own_a == (S / 2, S)` (dead since `pivot_sup_pen` ignores `x_lo`).
  - `meridian_c28:438-440` subtracts `Opp::cut(tn, td)` disjointly alongside `cut_lower` and `c28_pred_cut_lo`.
- **`prune` (`c28.rs:543-609`)**:
  - `c28.rs:558`: `p.rlo <= u.max(0) + divu(d1, b).min(mulu(d1, a_hi))` enforces `Q_D > 0` using `|Q_E| <= min(A, 1/B)`.
  - `c28.rs:569-589`: completing-the-square identity `|E + s'(u/w) D| < c' sqrt(B^2 - (u/w)^2) D` gives `distance = min(distance, plus.max(minus))` when `ff + e0_lo > 0 && ff - e0_hi > 0`, with signed `e0_lo` and `e0_hi` bounds. Sound.
- **`captrim` (`c28.rs:617-667`)**: receives `z_lo` from `s2_disk_z`, guards `z <= 0 || z > S`, checks two dyadic points strictly. Sound.
- **`run_c28_cfg` (`c28.rs:839-1133`)**: `4096` initial shards (`expect_pass`), `alphas` restricted to `&alphas[..2]` for coarse boxes (`(ul1 - ul0).max(us1 - us0) >= S / 128`), knot refinement deferred for width `> S / 32`, and up to `levels = 3` adaptive knot subdivisions (`pending` capacity `20 >= 16 + 3`, every unresolved sub-interval split at `div_floor_i128(ak.0 + ak.1, 2)` with both halves required to close). (`valid_chart` at `824-837` still checks `b_pred_long_lo` and omits `b_pred_lo`.)

### 3. `tilted3d.rs` — **SOUND**

- **`eval_neg_tilted_lo` (`tilted3d.rs:171-224`)**: precomputes `early` table (`363-369`), computes exact `sz_up = if vz >= 0 { s1 * vz } else { s0 * vz }`, `ecy_up = div_ceil_i128(en * vy * c_hi/c_lo, ed)` (canceling `S` from `py = vy * S`, `|en * vy * c| < 2^50`), and `mm[i] = muld(l, -t_up)` (exact since `l <= 8*S < 2^63` and `|t_up| < 2^47 < 2^63`).
- **`SupportCache` & `supports` (`tilted3d.rs:326-361`)**: caches per `(mesh, sigma, m, b, s0, s1, arc.sign_c, arc.u0, arc.u1, slab.0, slab.1)` with `fast_only = false` (full tangent fallback) and pointwise `.max(...)` over endpoints `b0, b1` (convexity in `B`, `COMMON_moment57.md` §3).
- **`witness_23` (`tilted3d.rs:394-451`)**: verifies all `16` slab pairs across `[-S, -S/2, 0, S/2, S]` on `Mesh::octahedron(13)` (`min_ratio = 1239823425 > 1000000000`).
- **`run_tilted_code` (`tilted3d.rs:455-819`)**:
  - Uses `[octahedron(8), octahedron(13)]` (`678` pts) or `[cube(3), cube(6)]` (`866` pts), both `< MAX_VERTS = 1024`, with `t1..t4 < 2^104` in `u128` (`eval_neg_tilted_lo:216-220`).
  - Closed `q0..q1` / `r0..r1` tightening (`598-611`), `c28extra` discard (`580-590`), strict `rf > ratio_scale` acceptance (`689`; `scaled_ratio_floor_n` enforces `unit * n >= (unit + 1) * m_star > unit * m_star`), closed slab splits (`696-713`), and closed weighted axis splits (`728-765`).

### 4. `tpk.rs` & `main.rs` — **`tpk.rs`: BUG (unpatched Bug 1) / `main.rs`: SOUND**

- **`tpk.rs:915-1125`**: `cover_box` and `run_5d` switch from `root_width0`-normalized comparison to `num > best_num` (`num = w * weights[i]`) and `m = l + div_floor_i128(h - l, 2)`. Both pre-sharding and post-sharding use the identical split rule; `w > min_width >= 1` ensures `l < m < h` strictly; closed halves `(l, m)` and `(m, h)` cover `[l, h]`. **SOUND**.
- **`tpk.rs:814-845` (`acos_enc`)**: **Wave 4B Bug 1 remains UNPATCHED in `0488de88`** (already patched in `rust57_s57k_linux/src/tpk.rs`).
- **`main.rs:146`**: adds `"witness23" => tilted3d::witness_23()`. **SOUND**.

---

## Pure-Python Log & Invariant Verification (`/tmp/rust57_0488/logs/`)

Verified with zero-float `python3 -IBS` across all **20 `*-gcp.log` files** and **3 `status-*-gcp.log` files** (`17` modes):
- **Exit codes**: all `status-*-gcp.log` and `*-gcp.log` exit `0`, except `ctl-fail-exit` (`rc=1`).
- **Tree invariant (`nodes + 1 == 2 * leaves`) & strict acceptance**: verified on **every completed (`PASS`) tree** across all groups:
  - `e28angle-verify-gcp.log` (`rc=0`): **6/6 PASS** (`t1..t3` angle & circle; `nodes + 1 == 2 * (rad + mom)`).
  - `e28high-verify-gcp.log` (`rc=0`): **18/18 PASS** (`4` first-cross + `14` 5D covers `e28low_A2B2_*`, `e28high_A2B3_*`, `e28high_A3B2_*`, `e28high_A3B3_*`, `e28high_A4B3_*`, `e28high_A4B2_*`).
  - `e28pos-verify-gcp.log` (`rc=0`): **1,280** `z=...` records (`10,240` direct rows) + `PASS` with shrink/domain/strict-rear/swapped-chart/gap controls caught.
  - `l26azwide-verify-gcp.log` (`rc=0`): **2/2 PASS** (`L2`: `4161` nodes / `2081` leaves; `L3`: `16269` nodes / `8135` leaves).
  - `l26short-a-verify-gcp.log` (`rc=0`): **4/4 PASS** (`caps85_L2`: `220983`/`110492`; `caps85_L3`: `93851`/`46926`; `less_L2`: `2627`/`1314`; `less_L3`: `7531`/`3766`).
  - `l26eps57-verify-gcp.log` (`rc=0`): `witness_23` (`min_ratio = 1239823425 > 10^9`) + **8/8 PASS** (`23, 32, 34, 43` on `oct` with `min_ratio > 10^9` and `cube` with `min_ratio > 1.024e9`).
  - `l26short-b-verify-gcp.log` (`rc=0`): **8/8 PASS** (`12, 21, 14, 41` on `oct` & `cube`).
  - `c28four-verify-gcp.log` (`rc=0`): **4/4 PASS** (`42_drv1`: `569741`/`284871`; `42_drv2`: `545089`/`272545`; `43_drv1`: `387935`/`193968`; `43_drv2`: `381279`/`190640`).
  - Control & test logs: `selftest-new-gcp.log` (`rc=0`), `witness23-new-gcp.log` (`rc=0`), `e28angle-ctl-verify-gcp.log` (`rc=0`), `e28high-ctl-verify-gcp.log` (`rc=0`, 6 guards rejected, exploratory `uA2`/`uB2` PASS, `ctl_a85` FAIL), `l26azwide-ctl-verify-gcp.log` (`rc=0`), `l26short-a-ctl-verify-gcp.log` (`rc=0`), `l26eps57-ctl-verify-gcp.log` (`rc=0`), `l26short-b-ctl-verify-gcp.log` (`rc=0`), `ctl-fail-exit-verify-gcp.log` (`rc=1`).
- **Additional pure-Python checks (`python3 -IBS`)**: verified `Opp::new` on Wave 4B Bug 2's counterexample (`y = 810570726073 >= v_lo = 556043686484 -> None`), `ray_up` across all signed `(px, py, c0, c1)` combinations, and `fan_lower` `partition_point` contiguity across `Fan(30, 15)`, `Fan(24, 40)`, `Fan(24, 16)`, and `Fan(30, 16)`.
