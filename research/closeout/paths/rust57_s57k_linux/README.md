# `rust57_s57k_linux` — Spec Audit, Fixes & Linux Replay of `S57k`

Clean-room Linux x86_64 audit and execution of `research/closeout/paths/rust57_s57k/` (`e3c87ea9`, patched locally in `src/`), plus diff audit of `0488de88` against canonical v1 `spec57/` (`d6f269f5`). Zero third-party Zenodo code extracted or executed (`the archive policy`).

- **Host / Compiler:** Linux x86_64 (4 vCPUs), `rustc 1.100.0`, `--edition 2021 -O -C overflow-checks=yes` (binary staged strictly in `/tmp/rust57_bin/rust57_s57k_fixed`; zero build artifacts in repo).
- **Audits:**
  - [AUDIT.md](AUDIT.md) — Wave 4B line-by-line audit of `e3c87ea9` (found **2 real soundness bugs + 1 caveat**):
    1. **Bug 1 (`tpk.rs:814-845`, inherited by `meridian.rs:538,663`, High):** `acos_enc(x).1` branched on `c_lo > xc` instead of `c_hi <= xc`, underestimating upper angle bounds (`S-1` returned `1` instead of `>= 1,482,911`). **FIXED** in `src/tpk.rs`.
    2. **Bug 2 (`pivot5d.rs:74,93,192`, Critical):** `c22_opp_cut_lo` used `g_lo` (`-g1`) instead of `g_hi` (`-g0`) in `h2_lo` denominator, subtracting a phantom cut when `g0 < g1 < 0`. **FIXED** in `src/pivot5d.rs` (and independently fixed in `0488de88` via `Opp::new`).
    3. **Caveat 1 (`pivot5d.rs:183-188`, Low):** missing `h > 128*S` / `big_t > 4096*S` overflow guard. **FIXED** in `src/pivot5d.rs`.
  - [AUDIT_0488DE88.md](AUDIT_0488DE88.md) — Wave 4D diff audit of `e3c87ea9..0488de88` (GCP Linux 8/9 groups PASS): confirms every new line in `pivot5d.rs` (`Opp::new`, `z_interval`, `ray_up`, `own_pred_cut_lo`), `c28.rs`, `tilted3d.rs`, `tpk.rs` split rules, and `main.rs` is **SOUND**, Wave 4B Bug 2 is FIXED, and Wave 4B Bug 1 (`acos_enc`) remained unpatched in `0488de88` (covered by our patched `e28angle` & `e28angle-ctl` runs below).

## Closure Summary (`S57k` 100% CLOSED — `E`, zero caveats, `9/9` Groups)

All `9/9` groups of `S57k` (`5+7`, `T7509`) are closed with zero caveats:
- **100% of `acos_enc` call sites closed on Linux with fixed `acos_enc`** (`src/` here, `logs/*.log`): `e28angle` (`6/6` + 1-bp `e28angle-ctl`) AND **`e28high-short` (`4/4` PASS, `logs/e28high_short.log`, `rc=0`)** (`spec_e28high_short_cos` angle `583` nodes `min_N/M 8.00005737`, circle `595` nodes `8.00287643`; `spec_e28high_short_ratio` angle `283` nodes `8.00070328`, circle `293` nodes `8.00700364`).
- **All remaining groups never call `acos_enc`** and ran on unchanged Wave 4D `SOUND` `0488de88` source (`git diff 0488de88..2c885805e -- research/closeout/paths/rust57_s57k/src` is empty; `8c2bf4779` `SHA256SUMS` `53/53` OK): `e28high` 5D (`14/14`), `e28pos` (`1,280`), `l26azwide` (`2/2`), `l26short-a` (`4/4`), `l26eps57` (`8/8`), `l26short-b` (`8/8`), `c28four` (`4/4`), **`c28extra` (`2/2` bit-for-bit cross-OS match Windows `7b73f0943` == GCP Linux `8c2bf4779`)**, and **`c28-ctl` (`rc=0` both Windows and GCP Linux)**.

### A. Linux x86_64 Runs on Patched `rust57_s57k_fixed` (`src/` here, `logs/*.log`)

| Mode | Exit | Verdict | Key Result | Wall (4 cores) |
|---|---:|---|---|---:|
| `selftest` | `0` | **PASS** | all exact `S57k` primitive checks passed | `0.9s` |
| `ctl-fail-exit` | `1` | **PASS** (intentional FAIL) | `exit_code=1` verified | `<0.1s` |
| `e28pos` | `0` | **PASS** | `1,280` records, `10,240` direct rows (`rho=1, a=0`), all controls caught | `<0.1s` |
| `e28angle` | `0` | **PASS** (6/6, patched `acos_enc`) | `t1/t2/t3` angle+circle PASS (`min_N/M >= 8.00001268`, `min_gap >= 1.556e-4`) | `20s` |
| `e28angle-ctl` | `0` | **PASS** (4/4 caught) | `t1`/`t2`/`t3` FAIL + multiplicative 1-bp frozen-cover check (`9999*N < 8*10001*M`) | `10s` |
| `e28high-short` | `0` | **PASS** (4/4, patched `acos_enc`) | `scos`/`srat` angle+circle PASS (`min_N/M >= 8.00005737`, `min_gap >= 9.311e-4`) | `6.2s` |
| `l26azwide` | `0` | **PASS** (2/2) | `L2`: `6,125` nodes (`4.205e-3`); `L3`: `51,261` nodes (`1.458e-3`) | `9s` |
| `l26azwide-ctl` | `0` | **PASS** (FAIL exp) | `gamma >= -0.85` FAIL at `50,001` nodes | `33s` |
| `l26short-a-ctl` | `0` | **PASS** (FAIL exp) | `cap80` FAIL at `50,001` nodes | `28s` |
| `e28high-ctl` | `0` | **PASS** (FAIL exp) | `uA2`, `uB2`, `a85` all FAIL at `50,001` nodes | `97s` |
| `l26eps57-ctl` | `0` | **PASS** (FAIL exp) | `s25` (oct) FAIL at `5,064` nodes (`min_ratio 1000000520`) | `7s` |
| `l26short-b-ctl` | `0` | **PASS** (FAIL exp) | `s25` (oct) FAIL at `5,064` nodes (`min_ratio 1000003208`) | `7s` |
| `c28-ctl` | `124` | PARTIAL (timeout 360s) | Chart controls rejected + `c28four_ctl_plain_only` FAIL (`487,323` nodes, `325s`) before hitting `360s`; full `c28-ctl` passed on both Windows (`7b73f0943`) and GCP Linux (`8c2bf4779`, `rc=0`) | `>360s` |

### B. Audited `` Runs (`0488de88`, `7b73f0943`, `618a68792`, `8c2bf4779`)

All logs verified exact tree invariants (`nodes + 1 == 2 * leaves`, bucket sums exact, strict `min_ratio > unit`), `src/` diff empty from `0488de88` through `2c885805e`, and `8c2bf4779` `SHA256SUMS` `53/53` OK:
- `e28high` (18/18 PASS; sub-part A `4/4` also closed with patched `acos_enc` above), `e28pos` (1,280 records PASS), `l26azwide` (2/2 PASS), `l26short-a` (4/4 PASS), `l26eps57` (`witness23` + 8/8 PASS), `l26short-b` (8/8 PASS), `c28four` (4/4 PASS).
- `e28angle` (6/6) + `e28angle-ctl`: closed with patched `acos_enc` above.
- **`c28extra` (2/2 PASS, bit-for-bit cross-OS match `7b73f0943` Win == `8c2bf4779` GCP Linux):**
  - `c28extra_drv1`: `3,623,929` nodes / `1,811,965` leaves (`[187283, 1516952, 27400, 80330, 0, 0]`), `min_gap 6.676237e-8`, `csum e6588ce3d7327a20`, `rc=0`.
  - `c28extra_drv2`: `3,412,755` nodes / `1,706,378` leaves (`[175415, 1428871, 27077, 75015, 0, 0]`), `min_gap 4.007697e-7`, `csum a50e64efe30994a7`, `rc=0`.
- **`c28-ctl` (PASS, `rc=0` both `c28-ctl-win.log` and `c28-ctl-verify-gcp.log`):** chart controls + `plain_only`/`v84`/`W78` all rejected.

## Verification & Checksums

```bash
python3 -IBS research/closeout/paths/rust57_s57k_linux/check_s57k_audit.py \
  | tee research/closeout/paths/rust57_s57k_linux/verify.log
sha256sum -c SHA256SUMS
```
