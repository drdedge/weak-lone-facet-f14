# pub_package: Modular Publication Package & Two-Tier Verifier

**Author:** David S. Edgeley, Independent Researcher, ORCID `0009-0005-9120-0802`
**Directory:** `research/closeout/paths/pub_package/`

A clean, modular LaTeX manuscript and two-tier verification package for
$F_{\min} = 14$ under the weak-contact convention (boundary contact counts as
unstable): zero computational `A`-rows remain across all three live arms
(`E 42, P 50, A 8`), while the non-formalized Lean~4 bridges (`X3`, `X4`)
remain explicitly flagged as `[CLOSEOUT_PENDING]`.

## Contents

- `build/` — Modular LaTeX sources (`main.tex` < 120 lines, `macros_locator.tex`
  with compile-time `\PackageError`-validated `\locator` and `\claimref`
  macros across all 104 `CLAIMS_LEDGER.md` IDs, sections
  `01`–`05`, and `references.tex`). Zero compiled PDFs, `.aux`/`.log` LaTeX
  scratch files, binaries, Reshetov coordinates, or Zenodo archive files are
  bundled.
- `verification/` — Two-tier verification harness (`check.sh` fast tier < 30s,
  `replay.sh` full clean-room tier in `mktemp -d`, and `README.md` trust-boundary
  matrix).
- `verify_pub.py` — Pure-stdlib (`int`/`Fraction`, zero floats) hygiene,
  ledger, locator, LaTeX syntax, and `bash -n` verifier with 10 built-in
  negative controls (covering `.tex`, `.md`, `.sh`, `.py`, and `.json`).
- `SHA256SUMS` — Integrity manifest for all files in `pub_package/`.

## Building the PDF

`pdflatex`/`latexmk` are not installed in this container; build the PDF cleanly
in an external scratch directory on any TeX Live system via:

```bash
mkdir -p /tmp/pub_tex_test
cp -a research/closeout/paths/pub_package/build/* /tmp/pub_tex_test/
(cd /tmp/pub_tex_test && pdflatex -interaction=nonstopmode -halt-on-error main.tex \
  && pdflatex -interaction=nonstopmode -halt-on-error main.tex)
```

`\ifdefined\pdftrailerid\pdftrailerid{}\fi` and `\pdfsuppressptexinfo=-1` in
`build/main.tex` ensure deterministic PDF output when compiled with `pdflatex`.

## Two-Tier Verification

1. **Fast tier (< 30s):** checks `SHA256SUMS` across closed packages, runs
   `verify_pub.py`, and runs all closed fast exact-rational Python checkers
   from `/tmp` under `python3 -IBS`:
   ```bash
   bash research/closeout/paths/pub_package/verification/check.sh
   ```
   Pass `--with-lean` to also verify `lean_geom/SHA256SUMS` once parallel Lean
   tracks freeze.

2. **Clean-room full replay:** stages into `mktemp -d`, records OS/toolchain
   versions and source SHA-256s to `environment.txt`, and dispatches Lean~4
   rebuilds + `--tamper`, Rust `-O -C overflow-checks=yes` replays, and
   extended Python verifiers (plus `lf48s/verify_lf48s.py` when `LF_ARCHIVE_DIR`
   points to an external copy of the Zenodo zips):
   ```bash
   bash research/closeout/paths/pub_package/verification/replay.sh
   ```

## BibTeX Entry

```bibtex
@misc{edgeley2026pubpackage,
  author = {Edgeley, David S.},
  title  = {Minimum Facets of Homogeneous Monostable Polyhedra: Weak-Tie Theory, Machine-Checked Concrete Bridges, and Audited Exact Search},
  year   = {2026},
  note   = {ORCID 0009-0005-9120-0802. Modular publication and verification package at research/closeout/paths/pub\_package/}
}
```
