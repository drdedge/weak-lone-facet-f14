# Independent Audit: 6+6 `c27up` Mixed Exact Rust Proof (`rust66_s66p_tail` + `tail13.rs`)

- **Date:** 20 December 2026
- **Branch:** ``
- **Pinned inputs:**
  - `` @ `ec4c6f577e40e7b84c77cbd1803c75da56d7dba5` (mixed closeout `d1f7ec0ec` + `ec4c6f577`)
  - `` @ `a7cd22086ec8687ad2e77ea55db17bb34630b4c1` (`TAIL13.md`, `tail13.rs`, `tail13.log`, `tail13_audit.py`)
  - Prior direct 8,179-parent checkpoint: `dbd6ff53c` (incorporating `local/s66-tail-partitions` @ `f65d3afe5`)
  - Prior Wave 4E audited crate: `2c885805e` (`research/closeout/paths/rust66_tail_audit/`)
- **Verdict:** **`SOUND` (`E` — mixed exact Rust proof)**
  - `8,179` depth-12 parents excluded by direct exact `cov4b`/`tri2` Rust covers (`4,092` `g0a` + `4,087` `g0b`)
  - `13` complementary depth-12 parents excluded by standalone exact Rust sheared-section certificate `tail13.rs` (`4` `g0a` + `9` `g0b`)
  - **Explicit framing (the weak convention):** These 13 replacements are **not** direct `cov4b` `PASS` runs. They are separate exact integer Rust sheared-section exclusions over outward-rounded boxes containing every physical point of the 13 missing `2^48` parents.

---

## 1.1 SHA-256 & Source Integrity

1. `research/closeout/paths/rust66_s66p_tail/` was imported verbatim from `ec4c6f577` (59 text files, 4,204,513 bytes, zero binaries). All **58/58** entries in `rust66_s66p_tail/SHA256SUMS` pass `sha256sum -c --quiet SHA256SUMS`.
2. `git diff --stat 2c885805e ec4c6f577 -- research/closeout/paths/rust66_s66p_tail/src/` shows **only** `src/tail13.rs` added (`458` lines / `459` newline-terminated lines); `cov.rs`, `main.rs`, `tpk.rs`, `tpk5.rs`, and `u256.rs` are byte-identical to Wave 4E `2c885805e` (previously audited `SOUND` in `research/closeout/paths/rust66_tail_audit/`).
3. `ec4c6f577:research/closeout/paths/rust66_s66p_tail/src/tail13.rs` is byte-identical to `a7cd22086:research/closeout/paths/shared_terminal_axial/tail13.rs`:
   - SHA-256: `a1ec1f110bcf47762bc3cff0e213531cdf62ee123ad48efbc0c7b856015b5113`
4. All **33/33** entries in `a7cd22086:research/closeout/paths/shared_terminal_axial/SHA256SUMS` passed `sha256sum -c --quiet SHA256SUMS` in isolated staging (`/tmp/audit_a7cd`).

---

## 1.2 Independent Compilation & Linux Replay of `tail13.rs`

Compiled cleanly with zero warnings on Linux (`rustc 1.100.0 (0ef1bc386 2026-11-09)`):

```sh
rustc --edition 2021 -O -C overflow-checks=yes -D warnings \
  research/closeout/paths/rust66_s66p_tail/src/tail13.rs -o /tmp/tail13
```

Exact replay results (full transcript in `logs/tail13-linux.log`, `diff -u` **byte-identical** to both `rust66_s66p_tail/logs/tail13-gcp.log` and `a7cd22086:tail13.log`):

| Invocation | Exit code | Result |
|---|---:|---|
| `/tmp/tail13` (enclosing union box) | `0` | `PASS nodes=13113 leaves=6557 empty=458 min_gap=56` |
| `/tmp/tail13 --parents` (13 individual boxes) | `0` | 13/13 `PASS`, all `nodes + 1 == 2 * leaves`, all `min_gap > 0` |
| `/tmp/tail13 --control` (mutated `k = K -> 0`) | `1` | stderr: `UNRESOLVED no_A_cut [350000, 600000, 770000, 990000, 10000] baseline=777644 gap=-3527255` |

### Individual 13 Replacement Trees (used in final counts)

| Slab-ID | Outward box `[u, v, p, rho, t]` (`× 10^-6`) | Nodes | Leaves | Empty | `min_gap` (`× 10^-6`) |
|---|---|---:|---:|---:|---:|
| `a-3528` | `[250000,446299,750000,899999,0]..[375000,532875,812500,1000000,10001]` | 303 | 152 | 6 | 4,317 |
| `a-3530` | `[250000,532874,750000,899999,0]..[375000,619450,812500,1000000,10001]` | 307 | 154 | 7 | 699 |
| `a-3534` | `[375000,532874,750000,899999,0]..[500000,619450,812500,1000000,10001]` | 199 | 100 | 0 | 5,852 |
| `a-3535` | `[375000,532874,812500,899999,0]..[500000,619450,875000,1000000,10001]` | 259 | 130 | 4 | 12,427 |
| `b-3419` | `[250000,532874,687500,899999,9999]..[375000,619450,750000,1000000,100000]` | 743 | 372 | 0 | 3,992 |
| `b-3528` | `[250000,446299,750000,899999,9999]..[375000,532875,812500,1000000,100000]` | 1,491 | 746 | 23 | 109 |
| `b-3530` | `[250000,532874,750000,899999,9999]..[375000,619450,812500,1000000,100000]` | 1,357 | 679 | 18 | 11 |
| `b-3532` | `[375000,446299,750000,899999,9999]..[500000,532875,812500,1000000,100000]` | 951 | 476 | 0 | 2,790 |
| `b-3534` | `[375000,532874,750000,899999,9999]..[500000,619450,812500,1000000,100000]` | 917 | 459 | 0 | 704 |
| `b-3535` | `[375000,532874,812500,899999,9999]..[500000,619450,875000,1000000,100000]` | 1,077 | 539 | 16 | 1,904 |
| `b-3560` | `[250000,619449,750000,899999,9999]..[375000,706025,812500,1000000,100000]` | 643 | 322 | 9 | 190 |
| `b-3564` | `[375000,619449,750000,899999,9999]..[500000,706025,812500,1000000,100000]` | 449 | 225 | 0 | 3,151 |
| `b-3565` | `[375000,619449,812500,899999,9999]..[500000,706025,875000,1000000,100000]` | 521 | 261 | 12 | 1,217 |

*(Smallest strict gap across the 13 individual shear trees: `699` millionths on `g0a` (`a-3530`), `11` millionths on `g0b` (`b-3530`).)*

---

## 1.3 Existing Checkers & Brand-New Independent Verifier

1. `verify_join.py` (from `rust66_s66p_tail/`): `PASS` — `g0a parents=4096 nodes=16338499 leaves=8169250`, `g0b parents=4096 nodes=24855649 leaves=12427825`.
2. `tail13_audit.py` (from `a7cd22086`, verified against `dbd6ff53c`): `PASS` — identical missing IDs and totals.
3. **`reconcile_mixed.py`** (this directory, pure Python 3.12 stdlib, AST-enforced zero floats, `python3 -IBS` from `/tmp`):
   - `PASS reconcile_mixed: 58/58 SHA256SUMS OK, 5-D volumes conserved, math invariants OK, Linux==GCP bit-for-bit`
   - `PASS negative controls (6/6 caught)`: `missing_parent`, `duplicate_parent`, `bad_shear_containment`, `bad_gamma_clip`, `bad_tree_invariant`, `union_double_count`.

---

## 1.4 Independent `2^48` Domain Reconstruction & Complement Proof

Verified against `cov.rs:46` (`WEIGHTS = [3, 4, 3, 4, 1]`), `cov.rs:140-158` (`cov4_root(second=true)`), and `main.rs:490-508`:
- Scale: `BSCALE = 2^48 = 281,474,976,710,656`.
- Root coordinates `(u, p, v, rho, gamma)` with outward `box_rat_lo`/`box_rat_hi`:
  - `u in [-1, 1]`, `p in [0, 1]`, `v in [1/10, 7926/10000]`, `rho in [4/5, 1]`.
  - Slab `a`: `gamma in [-1, -49/50]` (`g_hi = -275845477176442`, `+0.88` ulp above `-49/50`).
  - Slab `b`: `gamma in [-49/50, -4/5]` (`g_lo = -275845477176443`, `-0.12` ulp below `-49/50`; `g_hi = -225179981368524`, `+4/5` ulp = `2.842e-15 < 2^-48` above `-4/5`).
  - Closed shared slab cut face at `-49/50` has zero gap (`g_a_hi >= -49/50 >= g_b_lo`).
- Splitting: 12 closed binary splits high-bit-first, maximum absolute weighted width `(3, 4, 3, 4, 1)` (first maximum on ties), signed floor midpoint `floor(lo + hi, 2)` (`lo < mid < hi`).
- **5-D exact integer volume conservation:** `sum_{i=0}^{4095} vol(parent(mode, i)) == vol(root_box(mode))` holds identically for both `mode = a` and `mode = b`.
- **Direct parent logs (`8,179` unique parents):** Every record in `c27up_g0{a,b}_tri2-{local,parts}-gcp.log` matches exact box coordinates, `scale=2^48`, `parent_nodes_total=4095`, `PASS`, `rc=0`, `sum(bucket_counts) == leaves`, and `nodes + 1 == 2 * leaves`, with zero duplicates.
- **Exact complement in `{0..4095}`:**
  - `g0a`: `[3528, 3530, 3534, 3535]` (4 IDs)
  - `g0b`: `[3419, 3528, 3530, 3532, 3534, 3535, 3560, 3564, 3565]` (9 IDs)

---

## 1.5 Geometric Shear Transfer Verification

- Original coordinates `(u, p, v, rho, gamma)` map to sheared coordinates `(u, v, p, rho, t)` where:
  - `t = (1 + gamma) / 2`
  - `q = rho * (1 + v) / 2` (with `p` the actual `A4` radius; verified in `tail13.rs:265-266`: `q = floor(md(rho, S + v), 2)` and `q_hi = ceil(mu(rho_hi, S + end_b), 2)`).
- Outward conversion (`tail13.rs:403-408`) floors lower bounds and ceils upper bounds to scale `S = 10^6`.
- Gamma clipping (`tail13.rs:407-408`): `l[4] = max(0, ...)` and `h[4] = min(100000, ...)` intersects only the `< 2^-48` dyadic padding above `-4/5` (`4/5` grid unit = `2.842e-15`) with the true physical domain `gamma in [-1, -4/5]` (`t in [0, 0.10]`). Zero physical points are lost.
- Exact `Fraction` containment verified in `reconcile_mixed.py` for all 13 boxes across all 5 coordinates, including all cut faces and endpoints, and confirmed strictly inside the enclosing product:
  - `u in [0.25, 0.50]`, `v in [0.44, 0.71]`, `p in [0.6875, 0.875]`, `rho in [0.89, 1.0]`, `t in [0.0, 0.10]`.
- Negative control `bad_gamma_clip` proves removing the physical `[-1, -4/5]` intersection fails containment on `b-3419` (`14073748835533/140737488355328 > 1/10`).

---

## 1.6 First-Principles Audit of Mathematical Hypotheses

Checked directly against `c27up` (`lf66d/cov4.py`, `src/cov.rs`, `TAIL13.md`, `spec66/COMMON_meridian.md`):

1. **Pivot selection & remaining links:** `A4` (2 links remaining: `k = 3` terminal, `k = 2` predecessor) and `B2` (4 links remaining: `k = 5` terminal, `k = 4` predecessor), matching `cov4_root(second=true)` and `W = 7926/10000`.
2. **Predecessor cosines `>= W = 7926/10000`:** Marked-arm predecessors at indices 2 and 3 satisfy cosine `>= W` by the `c27up` branch assumption.
3. **Early diameter ball `1.175` (`tail13.rs:133,423`):**
   - `A2` ratio bound: `(1 + W) / (2 W) = 8963 / 7926 ≈ 1.130835226 < 1.175`.
   - `A3` ratio bound: `(2 + W) / (3 W) = 13963 / 11889 ≈ 1.174446968 < 1.175` (using `2 + s^3 - 3s = (1 - s)^2(s + 2)`).
   - Both asserted in exact integers at `tail13.rs:423`.
4. **Unit diameter ball for first `B` predecessor:** Follows directly from root comparison `z_0 . z_1 >= ||z_1||^2` with unit root.
5. **`A` predecessor cone `K = 1.2998` (`tail13.rs:7,424`):** Valid iff `W^2 > K^2 (1 - W^2)`. Verified exact: `W^2 - K^2(1 - W^2) ≈ +9.1018e-5 > 0`.
6. **`A4` radius cap & derivative (`tail13.rs:251-253,425`):** Upper bound `f(d, u) = (2 + d)(d u + sqrt(1-d^2)sqrt(1-u^2))/3` satisfies:
   `3 d/dd f(d, u) = ((2 + 2d) u sqrt(1-d^2) - (2d^2 + 2d - 1) sqrt(1-u^2)) / sqrt(1-d^2)`.
   Since `(2 + 2d)/(2d^2 + 2d - 1)` has derivative `(-4d^2 - 8d - 6)/(2d^2 + 2d - 1)^2 < 0` (with `2W^2 + 2W - 1 > 0`), `sqrt(1-d^2)` decreases in `d`, and `u/sqrt(1-u^2)` increases in `u`, checking at `(d, u) = (W, 0.5)` suffices for all `[W, 1] × [0.25, 0.50]`. Verified exact by squaring: `1.194700 < 2.543699`. Substituting `d = W` gives `cap(d)`, which is increasing in `d` on `[0.25, 0.50] ⊂ [0, W]`, so `cap(end_a)` upper-bounds the whole box.
7. **`B1` cone & normalized radius (`tail13.rs:191-200,265-266`):** `B1 = (e + m)/2` with `||m|| <= 1` and next link `m . n_B >= rho - (1 - rho) v`. Code uses lower `rho` and upper `end_b` (`- 1` safety margin), then `cot((theta_v + theta_h)/2) = sqrt(x / (1 - x))` rounded down (`floor`, `root`, `down`).
8. **Prefix & comparison links (`tail13.rs:421-422`):** `143 * 0.6875 = 98.3125 > 75 = 50 * (1 + 0.50)`; `v_hi = 0.71 < W = 0.7926`; `0.80 <= rho <= 1`.
9. **Centred section inequality (Lemma 5.2, `L12c`):** Uses `12 int F_-^2 <= 96 int F_+^2` (factor `8` at `tail13.rs:278`: `n - 8 * (ma[i] + mb[j])`).
10. **No extra axial-supplier assumption or circularity:** Verified — `tail13.rs` assumes only the existing `c27up` branch reduction, weak comparison links, and Lemma 5.2 (`L12c`), with zero circular dependence on `S66p`, `S66m2`, or any unproved axial lemma.

---

## 1.7 Line-by-Line Adversarial Audit of `tail13.rs` (459 lines)

| Component | Lines | Audit finding |
|---|---|---|
| Signed outward rounding (`floor`, `ceil`, `md`, `mu`, `down`, `up`, `root`, `sl`, `sh`) | `16–44` | `floor` uses `i128::div_euclid` (asserts `b > 0`), `ceil = -floor(-a, b)` (checked `(-3,2) -> (-2,-1)` at line 420). `root` uses exact `i128::isqrt`; `sh` adds `+ 1` conservatively. |
| Denominator powers & overflow safety | `3–4, 50–65` | Checked `i128` throughout compiled with `-C overflow-checks=yes`. Largest recurrence scale is `S^5 = 10^30 << i128::MAX ≈ 1.7e38`. Zero floating-point operations anywhere. |
| Chebyshev support tables (`table`, `Tables::g`) | `50–80` | Start indices satisfy `2*(35356*20)^2 > S^2` and `(4*40451*20 - S)^2 > 5*S^2` (line 69), so `T_k` increases strictly on each domain. `floor(b + S*den, den)` under-approximates `T_k(x)` and `ceil(x^k, den)` over-approximates `x^k`, giving a sound upper bound on `cos^k(acos(z)/k)` for all `z in [-1, 1]`; `len == 2,000,001` asserted. |
| `Arm`, `Fan`, `tangent` | `81–161` | `order == 3` (`A`) uses `y = h`, `order == 5` (`B`) uses `y = -l`; negative products branch on `y >= 0` (`big_w` vs `w`). `ax` rounds down so `-ax` rounds up. `tangent` floors all downward weights `w` and `n`. |
| Contiguous-interval `credit` | `163–190` | Retains disjoint arm-winning rays where `own[i] > max(other[i], base[i])`. Evaluates exact weighted mean `[floor(moment, mass), ceil(moment, mass)]` against `arm.support(..., false)` with outward `mu`; early-outs at `0` once `extra >= budget`. |
| `cone_b` | `191–200` | Asserts `0 < h < S`; computes lower bound on `(1 + cos(theta_v + theta_h))/2` via `floor`/`mu` and returns `0` if nonpositive. |
| `allowance`, raw-width positivity, 4-chord integral | `201–249` | **Line 205 explicitly asserts `S > mu(s, end + mu(B, hi))`** (raw width strictly positive over the entire tested box). **Lines 230–240** compute the exact 4-chord integral `12 int_l^h x^2 C(x) dx = (h - l)[(3l^2 + 2lh + h^2)y + (l^2 + 2lh + 3h^2)z]` (verified algebraically on exact `Fraction` samples in `reconcile_mixed.py`), hitting `h = S` exactly at `i = 4`. Note: `sqrt(max(0, h(t)))` is **not** concave across a zero crossing, so soundness of `max(0, max(at(lo), at(hi)))` relies on the cut guard (`w >= B * p_hi` and `cut < 1` at lines `210, 215`; see `SHEAR.md`), which guarantees `a^2 - t * b^2 >= 0` on the tested `[lo, hi]`, where `sqrt((1-t)(a^2 - t*b^2))` is concave and `at(t)` is convex in `t`. Choosing `pair` vs `plain` once per box preserves convexity in `s`. |
| `cap` and 4-corner `check` | `251–296` | `Empty` only when `p > cap(end_a)` strictly. All 4 radius corners `(p_hi/p, q_hi/q)` must pass `gap > 0` strictly (`N > 8M`), asserting `top.h[index] >= r.h[index]` (line 280). |
| Subdivision & tree invariant | `297–348` | Closed binary splits (`left[j] = mid; right[j] = mid`) with weights `[12, 8, 2, 6, 10]` and `floor(l + h, 2)`. Zero/negative gap forces split or `exit(1)`. Asserts `nodes + 1 == 2 * leaves`, `leaves > empty`, `least > 0`. |
| `parent()` mapping | `365–413` | Bit-for-bit identical split rule to `cov.rs` + `main.rs:490-508`, plus outward `S = 10^6` conversion and physical `[-1, -4/5]` gamma clip. |
| `--control` | `427–439` | Genuine geometric mutation: runs `check` at passing point `[350000, 600000, 770000, 990000, 10000]` with `k = K` (`gap = 777,644 > 0`) then `k = 0` (`gap = -3,527,255 <= 0`), prints `UNRESOLVED no_A_cut` to stderr, exits `1`. |

---

## 1.8 Final Mixed-Tree Count Reconciliation

Only the **8,179** direct parent trees and the **13** individual replacement shear trees are counted (plus `4,095` parent-joining internal nodes per slab). **Explicitly excluded:** the enclosing union proof (`13,113` nodes), Node/JS `shear.js` replay, refined child duplicate logs (`logs/*-refined-gcp.log`), unfinished searches, and overlapping local racers.

| Slab | Direct parents | Direct nodes / leaves | Shear parents | Shear nodes / leaves | Join nodes | Total parents | Total nodes | Total leaves | `nodes + 1 == 2 * leaves` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `g0a` | 4,092 | 16,333,336 / 8,168,714 | 4 | 1,068 / 536 | 4,095 | 4,096 | **16,338,499** | **8,169,250** | Exact (`16,338,500 == 16,338,500`) |
| `g0b` | 4,087 | 24,843,405 / 12,423,746 | 9 | 8,149 / 4,079 | 4,095 | 4,096 | **24,855,649** | **12,427,825** | Exact (`24,855,650 == 24,855,650`) |
| **Sum** | **8,179** | **41,176,741 / 20,592,460** | **13** | **9,217 / 4,615** | **8,190** | **8,192** | **41,194,148** | **20,597,075** | Exact per slab |

---

## 1.9 the weak convention & Evidence-Standard Verdict

Every acceptance across both proof families (`cov4b`/`tri2` and `tail13.rs`) enforces strict inequality (`gap > 0`) on closed outward-rounded boxes with weak blocker links (`>= 1`), shared closed cut faces, exact integer arithmetic, overflow checks, and failing mutation controls.

**Verdict: `SOUND` — valid mixed exact Rust exclusion closing `S66p` (`E`) and `S66m2` (`E`) under the weak convention.** The 13 replacement parents are always reported transparently as standalone exact Rust sheared-section exclusions, never as direct `cov4b` `PASS` runs.
