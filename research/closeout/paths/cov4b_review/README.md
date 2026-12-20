# `cov4b` Independent Referee Review

Independent first-principles mathematical and exact-arithmetic audit of `research/closeout/paths/lf66d/cov4b.py` and `tpk5.py` (fifth-direction support bound and `--tri2` interaction) prior to crediting `item 77`.

## Executive Verdict

| Item | Result | Notes |
|---|---|---|
| **Overall Verdict** | **`AGREE`** | No mathematical bugs, missing cases, or rounding flaws found. |
| **Clearance for `c27up_g0b` (GCP / remote workers)** | **CLEARED** | Cleared to run `cov4b.py c27up --set 4 -49/50 -4/5` (and remaining `c27up_g0a` / `c26up_g0` / `l22_32` slices). |
| Fifth-direction bound (`tpk5.py`) | **Sound (P + E)** | Re-derived from first principles; `A_RANGE`, negative $\cos(\theta-\delta_5)$, perspective monotonicity in $E_{\text{up}}$, and outward rounding all hold. |
| Ray ownership & linearization (`incl_test5`) | **Sound (P + E)** | Ties (`sa == sb`) claim zero gain; integer-floored linearized sum $\le$ `_direct_min` proved exact integer-for-integer. |
| `--tri2` interaction (`incl_prep2` / `incl_gain2`) | **Sound (P + E)** | Re-derived and checked on exact rational boundary first poles; minor CLI note: `rhoB` is not gated on `CORR` if `--nocorr --tri2` are combined (`cov4b.py:109`). |
| the weak convention (boundary contact unstable) | **Compliant** | All boxes and $a$-intervals are closed; weak chains and ray-owner ties retained; all deciding exclusions strict. |
| `cov4b.py` vs `cov4.py` & `gamma` tiling | **Verified** | Diff is minimal and intentional; `[-1, -49/50] ∪ [-49/50, -4/5] ∪ [-4/5, -3/4] ∪ [-3/4, 1] = [-1, 1]`. |

## Findings and Minor Notes

- **Zero bugs or caveats affecting soundness.**
- Two minor non-blocking hygiene notes (documented in [REVIEW.md](REVIEW.md)):
  1. `cov4b.py:109`: `--tri2` (`rhoB`) is not gated on `CORR` (`--nocorr`), though `--tri2` is off by default and `incl_gain2` remains mathematically sound regardless.
  2. `tpk5.py:49,142`: `Fifth(k, m)` assumes `m >= 1` (enforced by `cov4b.py:61-63`), and `incl_test5` assumes `X >= 0` on `fan.rays` (satisfied by `ifan = tpk.Fan(24, 0)`).

## Files

| File | Purpose |
|---|---|
| `REVIEW.md` | Full first-principles derivation, code & rounding audit, the weak convention audit, `cov4b.py` vs `cov4.py` diff, and verdict. |
| `verify_cov4b_review.py` | Standalone exact `Fraction`/`int` verifier (zero floats in deciding checks, 6 negative controls, and `/tmp/cov4b_src` replay of all 11 `lf66d` `ctl_fifth*` runs). |
| `verify.log` | Exact captured stdout of `verify_cov4b_review.py`. |
| `SHA256SUMS` | SHA-256 checksums for `README.md`, `REVIEW.md`, `verify_cov4b_review.py`, and `verify.log`. |

## Replay

Run standalone from `/tmp` (exits nonzero on failure or unexpected arguments; ~112s including full `fifthgain --fifth 4 96` replay):

```bash
R=/path/to/weak-lone-facet-f14/research/closeout/paths/cov4b_review
cd /tmp && python3 -IBS "$R/verify_cov4b_review.py"
```

Verify checksums:

```bash
cd "$R" && sha256sum -c SHA256SUMS
```
