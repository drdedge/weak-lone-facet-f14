# `rust66_audit` — Independent Cross-OS Linux x86_64 Audit & Replay

Independent line-by-line code/specification audit and Linux x86_64 (`4` cores, `-C overflow-checks=yes`) cross-OS replay of `` (`abbd86def`: `rust66_s66u/` and `rust66_r10deps/`) against `research/closeout/paths/spec66/*.md`, `lf66b/{domain.py, logcover.py}`, and `lf66c/{tpk.py, README.md}`.

## Environment & Integrity

- **OS / CPU**: `Linux devbox 6.18.65 #1-DevBox SMP PREEMPT_DYNAMIC @1795419406 x86_64 GNU/Linux` (`4` logical cores)
- **Compiler**: `rustc 1.100.0 (0ef1bc386 2026-11-09)`
- **Compile flags**: `rustc --edition 2021 -O -C overflow-checks=yes` (binaries staged strictly outside repo in `/tmp/rust66_audit_bin/`)
- **Source checksums**: `sha256sum -c SHA256SUMS` passed `100%` (`OK` on all files) in both extracted crates (`rust66_s66u/` and `rust66_r10deps/`).

---

## Audit Verdicts

| Crate / Theorem | Verdict | Replay Coverage | Notes |
|---|---|---|---|
| `u256.rs` (both crates) | **SOUND** | Exercised + `check_audit.py` | Exact carry/borrow, `mul_u128_u128`, `mul`, `div_rem`, `isqrt_u128`, `mul_div_*`, `mul_ge_i128`. |
| `rust66_s66u` (all 11 bands) | **SOUND** *(caveat closed by `6cc59568` / `7e3157789`)* | `tiling` (9/9), `controls` (4/4 incl. valid-band `REJECT inward M` on `f9464102`, byte-identical `src/` to `7e3157789`), `ctl-fail-exit` (`rc=1`), `l24broad_b1`, `l26pivot_23`, `l26pivot_33` bit-for-bit; 11/11 Windows bands PASS on `6cc59568` (`1,005,802,733` nodes, `min_ratio >= 1,000,000,001`) + **all 11/11 GCP Linux Spot bands PASS on `7e3157789`** (`1,005,802,733` nodes, `502,901,372` leaves, `nodes + 1 == 2 * leaves`, bit-for-bit cross-OS match with `6cc59568`, incl. `l26mixed_a1` `100,633,051` nodes `csum 8fe03d0565202971`). | Original `abbd86def` `main.rs:195-196` `muld` caveat fixed to `mulu` in `6cc59568` & `7e3157789`; Linux replay of `f9464102` `controls` caught `N=52593224311204`, `mutated M=52256703416156`, `outward M=52784548905209` (`logs/s66u_f94_controls.log`). |
| `rust66_r10deps` self-tests (`a27ang`, `c17base`, `e23b`) | **SOUND** | `100%` replayed bit-for-bit | Faithful port of `lf66c/tpk.py`. |
| `rust66_r10deps`: `c17angles` | **SOUND** | `100%` replayed bit-for-bit (`4/4` PASS + ctl) | All boxes, thresholds, `c17_first_pole_cut_lo`, and controls verified. |
| `rust66_r10deps`: `c17both` | **SOUND** | `100%` replayed bit-for-bit (`4/4` PASS + ctl) | All modes, `kap = 193/186`, turn rules, and controls verified. |
| `rust66_r10deps`: `c17high` | **SOUND** | `100%` replayed bit-for-bit (`4/4` PASS + ctl) | All modes, `kap = 1.001 / 1.038`, turn rules, and controls verified. |
| `rust66_r10deps`: `a17joint` | **SOUND** | `100%` replayed bit-for-bit (`5/5` PASS + ctl) | All modes, `kap = 49/48`, turn rules, and controls verified. |
| `rust66_r10deps`: `c18proof` | **SOUND-WITH-CAVEAT** | `100%` replayed bit-for-bit (`4/4` PASS + ctl) | Minor `0.5`-ulp truncation in `(S + a1) / 2` (`deps.rs:453`) and `(S +- hh) / 2` (`deps.rs:472-473`) instead of `div_ceil_i128`; swamped by `min_gap >= 1.39e-7`. |
| `rust66_r10deps`: **`e17prefix`** | **BUG** | `100%` replayed bit-for-bit (`2/2` PASS + ctl) | Outward-rounding sign bugs: `cot_max = divu(c_max, s_min)` (`deps.rs:737`) underestimates `M` when `c_max < 0` (up to ~1%), and `st0`/`sn0` (`deps.rs:776-777`) uses lower bound of `sin(t_j)` when `t_j < 0`. Needs fix + re-run before crediting `E`. |
| `rust66_r10deps`: **`l22quarter`** | **BUG** | `100%` replayed bit-for-bit (`3/3` PASS + ctl) | **Critical 100x bug (`deps.rs:302`)**: `plane_test_rotated` computes `t_den_lo = mul_div_floor(tn * S, den, td * m_lo)` instead of `td * td * m_lo`, making `big_m` `100x` too small and closing `3,849/19,036` leaves (`783/1024` in `22`, `379/1024` in `32`, `2687/16988` in `33`). Must **NOT** be credited as `E`. |

See [AUDIT.md](research/closeout/paths/rust66_audit/AUDIT.md) for full line-by-line analysis.

---

## Cross-OS Windows vs Linux Bit-for-Bit Comparison

### 1. `rust66_r10deps` (43/43 replayed; 42/42 deterministic bit-for-bit + `ctl-fail-exit` rc=1)

Notes on execution: `selftest`, `c17base0`, `e23b5`, `e17prefix`, `l22quarter`, `c17angles`, `c17both`, `a17joint`, `c17high`, and `ctl-fail-exit` were run directly on the unmodified `/tmp/rust66_audit_bin/rust66_r10deps` binary. Because `c18proof` (`~11.8` min on 4 cores) exceeds the sandbox's `590s` per-command wall limit when run in a single invocation, its 5 sub-cases (`c18proof_m9_22`, `c18proof_m12_33`, `c18proof_ctl`, `c18proof_m10_32`, `c18proof_m11_23`) were dispatched individually via `/tmp/rust66_audit_bin/split_r10` with zero algorithmic changes.

| Case | Status | Win Wall (s) | Lin Wall (s) | Nodes (Win = Lin) | Leaves (Win = Lin) | `min_gap` / `min_ratio` (Win = Lin) | Checksum (Win = Lin) | Match |
|---|---|---:|---:|---:|---:|---:|---|---|
| `a27ang_32_main` | PASS | 0.337 | 1.608 | 5,499 | 2,750 | `4.179010e-3` | `a8dee6e07a052ae7` | BIT-FOR-BIT |
| `a27ang_33_main` | PASS | 0.045 | 0.448 | 2,899 | 1,450 | `8.375205e-3` | `dcb7d22b7389e545` | BIT-FOR-BIT |
| `a27ang_32_ctl_glo-1` | FAIL | 0.472 | 2.776 | 8,593 | 4,263 | `7.540257e-8` | `2d2cec8da75a6545` | BIT-FOR-BIT |
| `a27ang_33_ctl_glo-1` | FAIL | 0.006 | 0.041 | 114 | 0 | `None` | `e604823a24902a31` | BIT-FOR-BIT |
| `c17base_m1_main` | PASS | 0.223 | 1.944 | 27,643 | 13,822 | `1.127128e-3` | `5a340c78a06a736b` | BIT-FOR-BIT |
| `c17base_m1_ctl_cap1` | FAIL | 3.458 | 23.570 | 200,001 | 99,996 | `1.133021e-4` | `0f0943db9d4dcea2` | BIT-FOR-BIT |
| `c17base_m0_main` | PASS | 19.392 | 133.143 | 755,979 | 377,990 | `5.580763e-6` | `0396e1c75edfda03` | BIT-FOR-BIT |
| `e23b_m5_main` | PASS | 2.806 | 39.227 | 454,395 | 227,198 | `2.384451e-6` | `0dd564611ee6e1c5` | BIT-FOR-BIT |
| `e23b_m5_ctl_rhi84` | FAIL | 28.524 | 201.460 | 800,001 | 399,996 | `1.799018e-6` | `d0497785da0c78ce` | BIT-FOR-BIT |
| `e17prefix_J3` | PASS | 0.535 | 3.503 | 1,063 | 532 | `8000095` | — | BIT-FOR-BIT |
| `e17prefix_J4` | PASS | 0.931 | 5.109 | 1,835 | 918 | `8000148` | — | BIT-FOR-BIT |
| `e17prefix_J3` (ctl) | FAIL | 0.045 | 0.246 | 132 | 46 | `-1` | — | BIT-FOR-BIT |
| `l22quarter_22` (BUG) | PASS | 0.138 | 0.506 | 2,047 | 1,024 | `3.436029e-2` | `753b8e4456a39a9f` | BIT-FOR-BIT |
| `l22quarter_32` (BUG) | PASS | 0.106 | 0.297 | 2,047 | 1,024 | `2.388602e-1` | `d4095ca3cf10f52f` | BIT-FOR-BIT |
| `l22quarter_33` (BUG) | PASS | 0.100 | 0.978 | 33,975 | 16,988 | `4.145153e-3` | `1be8564ade3acf6b` | BIT-FOR-BIT |
| `l22quarter_ctl` | FAIL | 2.610 | 15.457 | 50,001 | 24,994 | `3.215735e-5` | `486a6f187696a5b3` | BIT-FOR-BIT |
| `c17angles_m2_LL` | PASS | 0.459 | 2.723 | 9,947 | 4,974 | `5.763024e-4` | `e1e18b43ab114681` | BIT-FOR-BIT |
| `c17angles_m3_LH` | PASS | 0.794 | 7.481 | 45,881 | 22,941 | `3.799635e-4` | `258f8057998bb2c4` | BIT-FOR-BIT |
| `c17angles_m4_HL2` | PASS | 0.795 | 9.226 | 41,885 | 20,943 | `5.957765e-5` | `6289106fadd234ee` | BIT-FOR-BIT |
| `c17angles_m5_HL3` | PASS | 0.177 | 1.167 | 11,833 | 5,917 | `1.891395e-3` | `6697ae368a918818` | BIT-FOR-BIT |
| `c17angles_ctl` | FAIL | 1.986 | 13.680 | 100,001 | 49,990 | `1.534356e-1` | `83d6253b9782bb87` | BIT-FOR-BIT |
| `c17both_m6_LM` | PASS | 1.236 | 7.552 | 37,679 | 18,840 | `6.413303e-5` | `67c569f9688f45a1` | BIT-FOR-BIT |
| `c17both_m7_ML` | PASS | 1.066 | 7.082 | 45,391 | 22,696 | `7.532848e-5` | `1038f583343bc00b` | BIT-FOR-BIT |
| `c17both_m8_HL` | PASS | 0.977 | 18.794 | 474,349 | 237,175 | `2.860809e-3` | `675b7ddb0111109a` | BIT-FOR-BIT |
| `c17both_m9_LH` | PASS | 0.140 | 1.415 | 9,429 | 4,715 | `7.113185e-4` | `1f503c70b3e85816` | BIT-FOR-BIT |
| `c17both_ctl` | FAIL | 1.756 | 12.273 | 50,001 | 24,992 | `3.441706e-6` | `20cb9a9e4928f379` | BIT-FOR-BIT |
| `a17joint_EE` | PASS | 13.258 | 147.027 | 720,263 | 360,132 | `7.537340e-6` | `6cb68067edc0e719` | BIT-FOR-BIT |
| `a17joint_EL` | PASS | 1.492 | 29.303 | 654,145 | 327,073 | `2.396411e-5` | `e21c91ef2f837d8c` | BIT-FOR-BIT |
| `a17joint_LE` | PASS | 0.398 | 3.813 | 50,477 | 25,239 | `1.281031e-4` | `c6bb90d46d1c3a20` | BIT-FOR-BIT |
| `a17joint_EH` | PASS | 1.627 | 32.874 | 761,453 | 380,727 | `1.505641e-5` | `f24fef1da676f190` | BIT-FOR-BIT |
| `a17joint_HE` | PASS | 1.298 | 13.853 | 141,095 | 70,548 | `1.505641e-5` | `a5aee716a4b48df7` | BIT-FOR-BIT |
| `a17joint_ctl` | FAIL | 2.415 | 16.836 | 100,001 | 49,988 | `4.842332e-5` | `c4629b0e96ae65a7` | BIT-FOR-BIT |
| `c18proof_m9_22` | PASS | 0.853 | 9.798 | 145,759 | 72,880 | `6.526526e-5` | `b1216910c973bcd5` | BIT-FOR-BIT |
| `c18proof_m10_32` | PASS | 48.194 | 310.890 | 3,497,135 | 1,748,568 | `1.390090e-7` | `f8e14a033c91bbc3` | BIT-FOR-BIT |
| `c18proof_m11_23` | PASS | 46.605 | 309.930 | 4,295,021 | 2,147,511 | `1.334470e-6` | `5e66eaec9a563d12` | BIT-FOR-BIT |
| `c18proof_m12_33` | PASS | 6.818 | 57.420 | 514,583 | 257,292 | `5.072320e-5` | `2b2fe3ba5eb085d5` | BIT-FOR-BIT |
| `c18proof_ctl` | FAIL | 3.869 | 26.273 | 100,001 | 49,994 | `1.084318e-6` | `e03b6a363d0b72c7` | BIT-FOR-BIT |
| `c17high_m10_JM` | PASS | 37.540 | 241.979 | 2,646,217 | 1,323,109 | `7.553196e-6` | `9be6d42ecb744b78` | BIT-FOR-BIT |
| `c17high_m11_MJ` | PASS | 29.517 | 192.667 | 2,423,963 | 1,211,982 | `3.322657e-8` | `86061f4b19ead5df` | BIT-FOR-BIT |
| `c17high_m12_JH` | PASS | 0.445 | 6.951 | 190,853 | 95,427 | `3.665105e-5` | `15185f60e15d2d64` | BIT-FOR-BIT |
| `c17high_m13_HJ` | PASS | 0.404 | 5.663 | 164,803 | 82,402 | `1.115433e-4` | `6c92510386137137` | BIT-FOR-BIT |
| `c17high_ctl` | FAIL | 2.759 | 18.861 | 100,001 | 49,972 | `3.025523e-3` | `bc67c3f767469d4f` | BIT-FOR-BIT |
| `ctl-fail-exit` | FAIL (`rc=1`) | 18.007 | 0.292 | 24/32 vs 5/32 shards | — | — | — | `rc=1` + same unresolved box |

### 2. `rust66_s66u` (tiling, 4/4 controls, `ctl-fail-exit` rc=1, 3 fast bands bit-for-bit; 8 slower bands code-audited)

On 4 Linux cores (`-C overflow-checks=yes`), `rust66_s66u` wall times run `~11–13x` slower than the 24-core Windows box, so bands taking `> ~50s` on Windows (`l26mixed_b` at `74.3s`, `l24broad_b2` at `90.3s`, `l26pivot_32` at `125.5s`, `l23split` at `149.8s`, `l26mixed_a1` at `294.7s`, `l26region` at `562.1s`, `l26mixed_a2` at `606.6s`, `l24broad_a` at `833.7s`) exceed the `590s` single-command limit here and were audited by line-by-line code/spec inspection rather than re-run. `l26pivot_33` and `ctl_flip_round_s050` were dispatched via `/tmp/rust66_audit_bin/split_s66u` (exact `spec_l26pivot(3,3)` / `c4` code, unbundled from `l26pivot_32` / first 3 controls).

| Band / Check | Status | Win Wall (s) | Lin Wall (s) | Cells | Nodes (Lin) | Moment / Infeas (Lin) | `min_ratio` | Checksum (Lin) | Match |
|---|---|---:|---:|---:|---:|---:|---:|---|---|
| `tiling` | PASS | — | <0.01 | 9/9 | — | — | — | — | PASS (9/9) |
| `l24broad_b1` | PASS | 48.668 | 548.429 | 864/864 | 19,071,753 | 9,535,785 / 92 | `1,000,000,002` | `56a1a80da1d5d869` | BIT-FOR-BIT |
| `l26pivot_23` | PASS | 37.288 | 475.169 | 1536/1536 | 12,395,029 | 6,196,763 / 752 | `1,000,000,002` | `c3938c3f58274963` | BIT-FOR-BIT |
| `l26pivot_33` | PASS | 9.259 | 54.105 | 1536/1536 | 1,922,837 | 960,531 / 888 | `1,000,000,008` | `ffea36a96591057b` | BIT-FOR-BIT |
| `ctl_s_050_100` | FAIL | 90.738 | 193.901 | 4/8 (4 thr) | 11 | 0 / 0 | `-1` | `4d25767f9dce13f5` | FAIL + same unresolved |
| `ctl_l23split_s100_150` | FAIL | 1.904 | 4.842 | 4/8 (4 thr) | 11 | 0 / 0 | `-1` | `4d25767f9dce13f5` | FAIL + same unresolved |
| `ctl_wide_R3_cap3` | FAIL | 28.612 | 99.745 | 4/8 (4 thr) | 800,011 | 399,949 / 0 | `1,000,000,020` | `b85ad50c51038a38` | FAIL + same unresolved |
| `ctl_flip_round_s050` | FAIL | 107.827 | 397.992 | 4/8 (4 thr) | 11 | 0 / 0 | `-1` | `4d25767f9dce13f5` | FAIL + same unresolved |
| `ctl-fail-exit` | FAIL (`rc=1`) | 69.252 | 130.966 | 4/8 (4 thr) | 50,011 | 24,975 / 0 | `1,000,001,349` | `7b60707655c76fe6` | `rc=1` + same unresolved |
| `l23split`, `l24broad_a`, `l24broad_b2`, `l26region`, `l26mixed_{a1,a2,b}`, `l26pivot_32` | Code-audited | 74–834 | >590s est. | — | — | — | — | — | Code-audited only |

---

## Independent Checker (`check_audit.py`)

Run from `/tmp` via:
```bash
python3 -IBS research/closeout/paths/rust66_audit/check_audit.py
```
Verifies in pure stdlib exact `Fraction`/`int` arithmetic (zero floats):
1. `U256` limb carry/borrow, `mul`, `div_rem` (including `rhs >= 2^255`), `isqrt_u128`, `mul_ge_i128` (`[PASS] u256_edge_cases`).
2. `sin_cos_enc` degree-18 Taylor remainder bound on extremal/boundary angles (`[PASS] sin_cos_deg18_taylor`).
3. `C_3` tangent sign dispatch (`chi_hi >= 0` vs `< 0`) and `AzArc` secant lemma (`[PASS] c3_tangent_and_azarc`).
4. Step-1 `[0.1, 1.4]^2` tiling, `s_cuts` continuity, and `l26pivot` `L(B)` constants (`[PASS] step1_tiling_and_lb`).
5. the weak convention strictness (`N_lo == M_hi` rejected) and exact witnesses for all 3 bugs (`deps.rs:302`, `s66u/main.rs:195`, `deps.rs:737`) (`[PASS] decision6_and_bug_witnesses`).
6. Six mandatory negative controls (`bad_taylor`, `flip_c3`, `broken_tiling`, `relaxed_ratio`, `rot_missing_td`, `qhi_muld`), all verified to exit nonzero (`0.191s` total; saved to [verify.log](research/closeout/paths/rust66_audit/verify.log)).
