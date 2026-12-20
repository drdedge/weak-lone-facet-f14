# Scope of the Checks: Two-Tier Verification Guide

This directory implements a two-tier verification harness for `pub_package`,
separating fast deterministic hygiene and exact-rational spot checks
(`check.sh`, under 30 seconds) from full clean-room rebuilds (`replay.sh`).

## Trust-Boundary Matrix

| Tier / Component | What it verifies | Runtime | External / Trust Assumptions |
|---|---|---:|---|
| **Tier 1: `check.sh`** | `SHA256SUMS` across closed packages (`f14lean`, `l12_proofs`, `census_audit`, `cov4b_review`, `lf48s`, `rust66_audit`, `rust66_r10deps_fix`, `rust66_s66p_tail`, `rust66_mixed_audit`, `rust66_tail_audit`, `rust48_s48k_linux`, `rust57_s57k_linux`, `lf48s_verify`, `analytic_proofs`, `spec_reconcile`, `spec48`, `spec57`, `spec66`, `shared_terminal_axial`, `pub_package`, plus `lean_geom` with `--with-lean`); `verify_pub.py` (hygiene, `\claimref` vs `CLAIMS_LEDGER.md`, `\locator` registry, LaTeX balance and escaping, `bash -n`); fast pure-stdlib exact `int`/`Fraction` verifiers (`check_audit.py`, `verify_fixes.py`, `check_tail_audit.py`, `reconcile_mixed.py`, `check_s57k_audit.py`, `verify_l12_proofs.py`, `verify_census_audit.py`, `check_ledger.py`) | `< 30s` | Python 3.12 stdlib (`-IBS`, zero floats). Does not recompile Lean or Rust, does not run `cov4b_review` (`112s`), and does not touch external Zenodo archives. |
| **Tier 2: `replay.sh`** | Stages into `mktemp -d` and logs OS/Python/`rustc`/Lean versions + source SHA-256s (incl. `tail13.rs`) to `environment.txt`; runs `check.sh --with-lean`; runs `verify_pub.py --negative-controls` (`10/10` caught), `reconcile_mixed.py --negative-controls`, `verify_cov4b_review.py` (`lf66d` parity), `check_s48k_audit.py`, Paper A `run.py` (plus `--full` if `RUN_PAPER_A_FULL=1`), Lean `f14lean` (`Std`, `--real`, `--tamper`) and `lean_geom` (`verify.py`, `--tamper`), clean-room Rust `-O -C overflow-checks=yes` replays (incl. `tail13.rs` union, `--parents`, and `--control` `rc=1`), and `lf48s_verify/verify_lf48s.py` when `LF_ARCHIVE_DIR` is supplied | minutes to hours | Requires Lean `v4.36.0` + Mathlib `v4.36.0` cache for `--real`/`lean_geom`; `rustc` for Rust replays; external `LF_ARCHIVE_DIR` (`Lone_Facet_sources.zip`, `proof-data.zip`, SHA-256 verified and read strictly in memory) for `lf48s_verify`. |
| **Outside Lean / `[CLOSEOUT_PENDING]`** | Lean `TopConcrete.lean` takes `hLow`, `hCEN`, `hTreeCensus` and `hNT`/`hBodyNT` (`X3`), and `hX13`/`hRES` (`X4`: $F \ne 13$ is not formalized in Lean) as explicit hypotheses. All computational `A`-rows across all three live arms (`S66p`, `S66m2`, `S66p2`, `S66u`, `S57k`, `S48k`) are closed with zero caveats (`c27up` via dual independent closeouts: `shared_terminal_axial` `corners.py` + `shear.rs` zero seam gap, AND `rust66_s66p_tail` mixed exact Rust proof `8,179` direct + `13` `tail13.rs` sheared-section exclusions). *(Note: `lf48s_verify/` is kept under its existing directory name; `check.sh` and `replay.sh` reference that path.)* | — | Jiang's Zenodo archive code is never executed (`J17`); Reshetov's 2014 coordinates are cited only (`U4`) and never bundled. |

## Usage

Fast tier (default):
```bash
bash research/closeout/paths/pub_package/verification/check.sh
```

Fast tier including `lean_geom/SHA256SUMS` (after parallel Lean tracks freeze):
```bash
bash research/closeout/paths/pub_package/verification/check.sh --with-lean
```

Clean-room full replay (with optional external archive directory):
```bash
LF_ARCHIVE_DIR=/path/to/external/zenodo \
  bash research/closeout/paths/pub_package/verification/replay.sh
```
