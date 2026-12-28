# Minimum Facets of Homogeneous Monostable Polyhedra ($F_{\min} = 14$, Weak-Contact Convention)

**Author:** David S. Edgeley, Independent Researcher<br>
[ORCID](https://orcid.org/0009-0005-9120-0802) · [Google Scholar](https://scholar.google.com/citations?user=j99-vIsAAAAJ&hl=en) · [GitHub](https://github.com/drdedge)<br>
**Version:** 2.1.0 (2026-12-28); see [`CHANGELOG.md`](CHANGELOG.md)<br>
**Zenodo DOI (all versions):** [10.5281/zenodo.25462625](https://doi.org/10.5281/zenodo.25462625)<br>
**Version 2.1.0 (2026-12-28):** [10.5281/zenodo.25731246](https://doi.org/10.5281/zenodo.25731246)<br>
**Version 2.0.0 (2026-12-28):** [10.5281/zenodo.25728519](https://doi.org/10.5281/zenodo.25728519)<br>
**Version 1.0.0 (2026-12-20):** [10.5281/zenodo.25462626](https://doi.org/10.5281/zenodo.25462626)<br>
**License:** Dual license — MIT License for original source code; CC-BY-4.0 for manuscript text, documentation, and verification logs (see [`LICENSE`](LICENSE)).

---

## Overview

This repository is the curated clean-room release and verification package for:

> *Minimum Facets of Homogeneous Monostable Polyhedra: Weak-Tie Theory, Machine-Checked Concrete Bridges, and Audited Exact Search*

Under the **weak-contact stability convention**, a facet of a compact homogeneous convex polyhedron $K \subset \mathbb{R}^3$ is *stable* if and only if the orthogonal projection of the volume centroid lies strictly in the relative interior of that facet; boundary contact counts as *unstable* ($\text{links} \ge 1$). Across the complete primary proof route (**104 claims-ledger rows / 100 atomic claims: `E 42, P 50, A 8`, `Comp 4`, zero open computational `A`-rows**), all polytopes with $F \le 13$ are excluded and a rational 14-facet witness is exhibited, establishing $F_{\min} = 14$:

- **Upper bound (`U1`–`U3`):** An independent rational 14-facet monostable polytope is kernel-certified in Lean 4 (`f14lean`, `UP.Witness14.cert`) and discharged unconditionally onto concrete bounded 3-polytopes with Bochner-integral centroids in `LeanGeom` (`exists_monostable_14`, `certBridge_concrete`).
- **Lean 4 formalization (`f14lean` + `LeanGeom`):**
  - `f14lean`: `110 Std + 5 R` theorems on standard axioms (`propext`, `Classical.choice`, `Quot.sound`), `6/6` tamper tests rejected.
  - `LeanGeom`: **`14` modules, `138` audited main theorems** on Lean `v4.36.0` + Mathlib `v4.36.0` (`fc4f59e5`), standard axioms only, zero warnings, adding `WeakCenterpiece.lean` (`18` theorems: named `Adm13`, frame-only closed limits for Lemma Z and Theorem 6.1', Lemma A non-dependence, height-$\le 3$ chain caps) and `LowerBound12.lean` (`21` theorems: `L12d` weak-blocker padding, polar contraction duality, `hLow` reduction bridge, section-ratio-8 contradiction, depth 1–4 cosine bounds). Preceding `12`-module / `99`-theorem snapshot `362448b0` passed an isolated clean-room build (`6,080` jobs, `0` errors, `8/8` tamper rejections).
- **Lower bound $F \le 12$ (`L12a`–`L12e`):** Weak-blocker padding to 12 labels avoids strict-only truncation; exact analytic proofs (`l12_proofs/`) and all `4,766` twelve-label trees (`export/papers/thirteen-faces/`) pass weak-tie controls.
- **13-node census (`C1`–`C8`):** The five stages exclude 12,481 whole trees (12,367 + 47 + 29 + 18 + 20). With two separate arm cases the weak-comparison tie audit closes `12,483` of `12,486` rooted trees (`T5888` and `T6597` closed via `T1`–`T8`), leaving only the three live arms `4+8` (`T7077`), `5+7` (`T7509`), and `6+6` (`T7719`).
- **Three live arms (zero open computational `A`-rows):** Audited exact integer `i128`/`U256` outward-rounded Rust verifiers (`-O -C overflow-checks=yes`) and zero-float pure-stdlib Python checkers close `4+8` (`S48k`), `5+7` (`S57k`), and `6+6` (`S66u`, `S66p2`, `S66p`, `S66m2`), with **dual independent exact closeouts for `6+6` `c27up`**:
  - *Closeout A:* `shared_terminal_axial/` (`corners.py` + `#[forbid(unsafe_code)]` Rust `shear.rs`, zero seam gap, `9/9` Rust + `6/6` Python controls `rc=1`).
  - *Closeout B:* `rust66_s66p_tail/` mixed exact Rust proof (`8,179` direct `cov4b`/`tri2` covers plus `13` standalone `tail13.rs` sheared-section exclusions — *not* direct `cov4b` passes; audited `SOUND` in `rust66_mixed_audit/`).
- **Explicit Lean 4 scope boundary:** The concrete 14-facet upper bound, top-level reduction, and route-independent analytic cores are kernel-checked on standard axioms, while `hLow`, `hCEN`, `hTreeCensus` and `hNT`/`hBodyNT` (`X3`) and the $F \ne 13$ exclusion (`X4`) enter Lean 4 as explicit hypotheses rather than formalized theorems.

---

## Quickstart Verification

### 1. Fast Integrity & Exact-Arithmetic Tier (`< 30 s`, zero external dependencies)

Requires Python 3.12+ and standard coreutils (`sha256sum`, `bash`).

```bash
bash research/closeout/paths/pub_package/verification/check.sh --with-lean
python3 -IBS research/closeout/paths/pub_package/verify_pub.py --negative-controls
(cd export/papers/thirteen-faces && python3 -I run.py)
```

Expected output: `21/21` `SHA256SUMS` `OK`, `verify_pub.py` `PASS` (`10/10` negative controls caught), `8/8` fast exact-rational checkers `PASS`, and Paper A checksum/sanity `PASS`.

To check every checksum manifest under `research/closeout/paths`, including the folders added in version 2:

```bash
find research/closeout/paths -name SHA256SUMS -print0 | while IFS= read -r -d '' f; do
  (cd "$(dirname "$f")" && sha256sum -c --quiet SHA256SUMS) || exit 1
done
```

### 2. Full Clean-Room Replay Tier

```bash
bash research/closeout/paths/pub_package/verification/replay.sh
```

Supports `REPLAY_MODE=all|lean|rust|python`, `RUN_PAPER_A_FULL=1`, and optional `LF_ARCHIVE_DIR=/path/to/external/zenodo` (for read-only in-memory checking of external data tables; never bundled and never executed).

### 3. Build the Preprint PDF

Requires `pdflatex` (TeX Live 2023+ recommended). Builds into a scratch directory without leaving artifacts in `pub_package/build/`:

```bash
mkdir -p /tmp/f14_pdf && cp -r research/closeout/paths/pub_package/build/* /tmp/f14_pdf/
(cd /tmp/f14_pdf && pdflatex -interaction=nonstopmode -halt-on-error main.tex && pdflatex -interaction=nonstopmode -halt-on-error main.tex && pdflatex -interaction=nonstopmode -halt-on-error main.tex)
```

The manuscript builds deterministically (`\pdftrailerid{}`, `\pdfsuppressptexinfo=-1`) to 13 pages with zero errors, zero overfull boxes, and zero undefined references.

---

## Repository Layout

- `research/closeout/paths/pub_package/` — Modular LaTeX source (`build/`), hygiene/ledger/locator verifier (`verify_pub.py`), two-tier harness (`verification/{check.sh,replay.sh}`).
- `research/closeout/paths/publish_ready/` — `CLAIMS_LEDGER.md`.
- `research/closeout/paths/f14lean/` — Pure-Lean 4 `UP.Cert` kernel certificate and abstract reduction (`110 Std + 5 R`).
- `research/closeout/paths/lean_geom/` — Concrete 3-polytopes, Bochner-integral centroids, `Spec`/`SpecBridge`, `IntervalCert`, `WeakCenterpiece`, `LowerBound12` (`14` modules, `138` main theorems).
- `research/closeout/paths/{l12_proofs,census_audit,treeledger,tiemerge}/` — Exact analytic and census verifiers for $F \le 12$ and the 13-node tree partition.
- `research/closeout/paths/{rust48_s48k_linux,rust57_s57k_linux,rust66_s66u_fix,rust66_r10deps_fix,rust66_s66p_tail,rust66_mixed_audit,rust66_tail_audit,rust66_audit,shared_terminal_axial}/` — Audited exact `i128`/`U256` Rust verifiers, cross-OS replay logs, and independent audit scripts. `rust66_s66u/` is the superseded first source of `S66u`.
- `research/closeout/paths/{ties5888,pricing1,pricing2,pricing3,censusties,replay67}/` — Arguments, checks and logs for `T5888`, `T6597` and the tie audit of the census. The census programs themselves are not included.
- `research/closeout/paths/{nonstrict13_audit,nsreview,lonefacet_reproof}/` — Checks of the wall times, and the library `lflib.py` that the record scripts import.
- `research/closeout/paths/{lf48*,lf57*,lf66*,lfcheck,nonstrict13,thm61*,cov4b_review,spec48,spec57,spec66,spec_reconcile,analytic_proofs}/` — Supporting exact proofs, specifications, and audits referenced by the claims ledger and checkers.
- `export/papers/thirteen-faces/` — Companion verification guide for Paper A ($13 \le F_{\min} \le 14$) exact verifier and source.

---

## Clean-Room Provenance & Scope Notes

- **Third-party archive policy:** K. Jiang's *The Lone Facet Theorem* preprint (DOI [`10.5281/zenodo.25196536`](https://doi.org/10.5281/zenodo.25196536)) is cited strictly as prior literature and external data (`J17`). Neither `Lone_Facet_sources.zip` nor `proof-data.zip` is bundled here, and third-party archive code is never executed.
- **No third-party coordinates bundled:** A. Reshetov (2014) is cited strictly as prior literature (`U4`). No Reshetov 14-facet coordinate tables appear in this package.
- **Analytic scope notes:** `L12b` §3.4 (5+6 walk) and §§5–6 finite loop specifications are proved modulo reader correspondence; `L12c` invokes Ball (1988); `J6` applies on finite partitions; `J11` rests on a read-only kernel trace; `X3` and `X4` remain explicit hypotheses outside Lean 4.
- **Automated-tooling disclosure:** Automated formalization, proof-search, and code-auditing tools assisted under author supervision; every computational claim on the primary route is reproduced by deterministic zero-float exact integer code with negative controls and cross-OS replays, and every Lean 4 theorem is checked solely by the Lean `4.36.0` kernel against standard axioms.

## Scope of reproduction

The fast checks validate the supplied manifests and eight exact checkers. They do not rebuild Lean or Rust. The claims ledger also describes historical checks, including third-party comparisons and earlier stages whose inputs are outside this distribution. Historical run identifiers do not designate commits in this repository. See the verification guide for the scope of the full replay.
