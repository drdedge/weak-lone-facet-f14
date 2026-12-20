# lf66r: referee check of the 6+6 (T7719) analytic inputs S66m, S66l, S66i and the S66g upper k bound

Source: K. Jiang, *The Lone Facet Theorem*, Zenodo 10.5281/zenodo.25196536. The archives
(Lone_Facet_sources.zip, SHA-256 fe3381ae…; proof-data.zip 1896f8d1…; proof-extra.zip c32756c2…,
all verified) were read as data with `zipfile` only. Nothing from them was executed, imported or
compiled. Every script here is ours. The derivations are written out in **PROOF.md**; this README
gives the verdicts, the evidence and what remains.

Labels: **E** = replayed exactly by our code; **P** = proof-checked (re-derived here); **A** = taken as
stated. Convention: boundary contact is unstable (weak comparisons q_j·q_{j−1} ≥ |q_j|², ties allowed).
Scope boundary: the R10 box covers belong to agent lf66d, and the √z ≥ .24 box-run specs to another
agent. Neither is repeated here.

## Verdicts

| Ledger row | Item | Verdict | Label after this folder | Fix? |
|---|---|---|---|---|
| **S66i** | Angular envelope `lem:cos` (setup:99-116) used by R3 / flip / R6 / Rcap | **P** (PROOF §1, Lemma 1; tight on equal-turn chains) | P | none |
| S66i | Global concavity of C₃, C₄, C₅ (all the tangent majorants used) | **P + E** (exact polynomial identities N₃ = −6z, N₄ = −32z³, N₅ = 20z³(1−6z²)) | P | none |
| S66i | a24 opposite-arm row 2.04 − .10t | **P + E** (lf66's 72 tests + Lemma 1/1c). No radius theorem needed | P | none |
| S66i | a26 flip: (1) at t = 0, T, failure analysis, widths, N ≤ 8M contradiction (c25flip.md) | **P** (PROOF §4). Constants **E** (`consts.py`), N − 8M ≥ 6.36328 **E** (lf66b). N ≤ 8M is Lemma 5.2 (ledger L12c, P via Ball) | P, **conditional on e23bound** (k < 1.25 in M; rg > .4(g+b) for pole 1) | none |
| **S66l** | Geometric meaning of the R7 pole-4/5/6 tables (a24ber / a25ber) | **P + E**: PROOF §3, Lemma 3 (rows from the radial estimates, offsets, convex interpolation in b, x, y and t, the y-product loss \|Δy\|\|Δh\|/4, the 17 time chords, the reference atoms); interpolation conditions F1–F4 checked by our own Bernstein code on **all 666 + 19,314 (a24) and 200 + 5,800 (a26) boxes**; the node inequality itself was already E (6,194,760 + 2,007,720 comparisons, lf66/lf66b) | **P** (was E with meaning A) | none |
| **S66m** | R8 radial estimates R₄ = H₄(1 + δ/A), R₅ = H₅(1 + δ/(A+u)) (a23domain.md:62-73, c23clamp.md:14-17) | **P** (PROOF §2, Lemma 2). Stress test 0 violations, attained at δ = 0, control fails | P | none |
| S66m | R8 clamp as a whole (lf66b `clamp.py`) | **P-WITH-FIX** (documentation): lf66b's README does not justify the clamp for **poles 5/6 with x below the grid** (its script checks R₄ only for x < 0). The argument is c23clamp.md:43-56 and is re-derived in PROOF §3 ("Exterior x"). It needs no new computation. Axial limits n₄ = ±e: PROOF §2, P | P + E | add PROOF §3 text to lf66b R8 |
| S66m | Radius theorems: c22low (u₂ > 1/10), e23bound (2r₂/(1+u₂) > 4/5), e25third (b₂ ≥ 1.2 ⇒ r₃ > .8G₃) | **statements and every translation P** (PROOF §5); every consumer uses exactly the stated form (table in PROOF §5). The theorems themselves rest on box covers that are **not** re-run here (lf66d; e23bound mode 5 and c17baseline already P + E in lf66c) | **A** (pending S66p / lf66d) | none |
| **S66g** | Upper k bound κ < 1.255 | **P given e23bound**: G₂(u)/r = (g/r)/H(b) exactly, so e23bound ⇔ g/r < 1.25H ⇒ κ < 1.25(P + ε)/P < 1.255. a27: κ₃ < 1.255 **P given e25third** (g/r₃ < 1.25 g/z³ ≤ 1.25 H_true). Lower bound κ ≥ 1 is P with no radius theorem | P (conditional on S66p) | none |

**No GAP found.** One documentation fix (R8, pole 5/6 below the grid). No certificate or number changes.

**Bottom line.**
* S66l can move from "E, meaning A" to **P**.
* S66i can move to **P, conditional on e23bound**. The envelope and N ≤ 8M are no longer A.
* In S66m, the R8 radial estimates are **P**. The radius theorems stay A until lf66d's covers land.
* S66g's upper bound is P given e23bound.

## S66i: the envelope and N ≤ 8M

* **Lemma 1 (`lem:cos`).** Re-derived step by step (PROOF §1). The proof uses the following facts,
  all valid under weak comparisons:
  * every turning angle lies in [0, π/2) because q_j·q_{j−1} ≥ |q_j|² > 0;
  * the spherical triangle inequality;
  * Jensen's inequality for the concave log cos;
  * cos is decreasing.

  The radius form |q_d| ≤ |q₀|C_d(n₀·n_d) is a corollary: apply the lemma with one step fewer and
  v = q_d. Padding gives C_k ≤ C_{k+1}.
* **Concavity** (needed so that a tangent at a branch point is a *global* upper bound). This is exact
  for k = 3, 4, 5 (`envelope.py` part A). Earlier folders checked only the tangent points
  (lf66 R3, R6; lf66b flip26, Rcap).
* **Stress test** (`envelope.py` part B, 3,000 random weak chains): 0 violations. The ratio is exactly 1
  on the extremal equal-turn chains. The control (C_d in place of C_{d+1}) is violated on 55/55
  extremal chains.
* **Flip (a26).** The logic of c25flip.md was re-derived (PROOF §4):
  * envelope majorants, with the "general ordinate" and "opposite point" bounds;
  * pole 1 at t = 0 by contradiction with the radius theorem;
  * pole 6 is the only possible failure, and it forces q₅·D < 0;
  * the width bound U − L ≥ u + l, which holds even when u + l is negative;
  * the M bound, its monotonicity in s², and the choice of k endpoints;
  * Lemma 5.2 on the central plane span(J, D).

  The 13 finite claims of the flip (plus 8 radius-translation constants), with exact strict margins, are in `consts.py` (`logs/consts.log`). Its
  control changes 5 constants, and all 5 fail (`logs/consts_ctl.log`).
* **How lf66/lf66b use it.**
  * lf66 R3 (a24): poles 2–6 via C_{j−1} ≤ C₅ with r ≤ g/P (k ≥ 1 only). This is consistent.
  * lf66b flip26: k = 1 for the opposite tests, k ∈ {1, 1.25} for N − 8M, M ≤ (4kH_hi − 3(b+βS²))/.97.
    All of these match PROOF §4, and only the k < 1.25 step needs e23bound.

## S66l: what the R7 table means

PROOF §3 (Lemma 3) derives each part of the table test from the radial estimates of Lemma 2:
* the row condition xt + |Y + ov| ≤ H + o (pole 4) and its pole-5 and pole-6 forms;
* the s-band worst case (f affine in s², the sign rule for 1/(1+c), and s₁ in |Z|);
* interpolation in b, x, y (convexity, plus the |Δy||Δh|/4 product loss for pole 6);
* interpolation in t (chords; the 17 pole-6 time chords, with a complete case analysis);
* the reference atoms (jrow 17, 18);
* exterior x (the clamp) and the axial limits.

The interpolation step needs four polynomial inequalities on every box (F1–F4). `bertab.py` checks
them exactly with our own tensor-Bernstein code, independently of the archive's loss rule:

| Range | Boxes F1/F3 (b, x) | Boxes F2/F4 (b, x, y) | Failures | Bisections | Least coefficient F1, F2, F3, F4 | Stored o, p = rebuilt (all 13 band files) |
|---|---:|---:|---:|---:|---|---|
| a24 | 666 | 19,314 | 0 | 0 | 7.06e-15, 4.15e-14, 7.40e-7, 2.42e-6 | yes |
| a26 | 200 | 5,800 | 0 | 0 | 2.56e-13, 3.31e-13, 1.82e-6, 1.09e-6 | yes |

The box counts match the authors' "连续盒" counts (a24domain.md:83 gives 19,314; a26domain.md:63 gives
5,800). F1 and F2 are essentially sharp in Bernstein form (coefficients around 1e-14, all exactly ≥ 0).
This is expected, because the archive subtracts exactly the negative Bernstein mass.

Controls:

| Control | a24 failures | a26 failures |
|---|---|---|
| h, l raised by 0.2% | F1 666/666, F2 18,509/19,314 | F1 160/200, F2 5,475/5,800 |
| o, p raised by 2% | F3 451/666, F4 13,100/19,314 | F3 11/200, F4 3,023/5,800 |

The interpolation conditions are hypothesis-side, so ≥ 0 is all they need.

## S66m: radial estimates and radius theorems

* **Lemma 2** (PROOF §2) gives two bounds: two turns from the pivot give |q₄| ≤ rC₂(n₂·n₄), and
  1 + n₂·n₄ = (A − δ₄)/(g√(1+x²)) exactly, so √(1+x²)/(λ|q₄|) ≥ H₄/(1 − δ₄/A) ≥ H₄(1 + δ₄/A). The fifth
  pole adds one more comparison and the weighted Cauchy bound δ₅ ≤ (δ₄/A + δ₄₅/u)(A + u).
  * `envelope.py` part C: 2,766 random weak chains, 0 violations. The bound is attained (slack 3e-51)
    on the planar equal-turn chain. The control (1 + 2δ/A) fails 87 times.
  * Lemma 2 is the "radial estimates (A)" that lf66b R8 assumed. The clamp's (w, z) forms
    A = L²/(2wz), H₄ = PwU²/(zL²) are identical to it (algebra in PROOF §2).
* **Radius theorems.** Their statements, exact translations and consumers are in PROOF §5:
  * u₂ > 1/10 ⇒ b₂ > 1/√99 > .10.
  * e23bound ⇔ g/r < 1.25H.
  * l23split needs only e17prefix (57/40 < 1.4251) and c17baseline.
  * l24broad and l26region need e23bound; l26pivot needs e25third.
  * The R7 tables, the R8 clamp, the R6 tails and the a24 R3 row need **no** radius theorem (only k ≥ 1).

  The covers that prove the theorems are lf66d's (S66p) and were not touched here.

## S66g: the upper k bound

See PROOF §5. The bound is P, conditional on e23bound (a24, a26) and on e25third (a27, pivot 3).
The numerical slack (κ < 1.255 from 1.25(P + ε) < 1.255P) was already E in lf66/lf66b/lf66c and is
re-checked in `consts.py`.

## Ties

These are summarised from PROOF §6:
* Lemmas 1–3 use only weak comparisons. Lemmas 1 and 2 are attained by equality chains, so no hidden
  strictness is used.
* The interpolation conditions F1–F4 and A_up ≥ A are hypothesis-side, so ≥ 0 suffices.
* Three comparisons must be strict, and all three are:
  * the node tests (N_j) (lf66/lf66b);
  * N − 8M > 0 in the flip (6.36328), because Lemma 5.2 is the closed inequality;
  * the failure hypothesis q·X > 1 of the flip, whose negation is the weak row.
* The radius theorems are strict, but the records only need the closed ranges κ ≤ 1.255 and b ≥ .10.

## What remains

| Item | What is needed | Estimate |
|---|---|---|
| e23bound mode-2 cover, c22low, e25third, l22right covers; c26four/c27four upper end | agent lf66d (S66p); when they pass, S66m's radius part, S66g's upper bound and the S66i condition all become P | lf66d's estimate (≈ 1½–2 weeks in lf66c) |
| e17prefix, c17high, c17both, c17angles, c18proof, a17joint, l22quarter | read-only dependencies of e23bound's reduction (spec agent / lf66d) | 3–4 days (lf66c) |
| a27 flip (`../lf66b/flip27.py`, mixed pivot-2/pivot-3 total 7.20959) | re-derive the pivot-3 version of PROOF §4 (G₄ support after pivot 3, κ₃ via e25third) | ½ day |
| lf66b README R8 | add the pole-5/6 x < x_min argument (PROOF §3, "Exterior x") | 10 min (documentation only) |
| General k | concavity of C_k for every k (only k = 3, 4, 5 are used, and those are proved) | not needed |

## Replay

Run everything from /tmp with `OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=1`. Notation:
* Z = `.../ext/lfdata/proof-data.zip`;
* R = `research/closeout/paths`;
* V = a Python with mpmath (we used `python`).

```
python3 -IB R/lf66r/bertab.py Z a24 R/lf66 R/lfread                 > logs/bertab_a24.log         # ~3 min
python3 -IB R/lf66r/bertab.py Z a24 R/lf66 R/lfread --control h     > logs/bertab_a24_ctl_h.log   # must FAIL
python3 -IB R/lf66r/bertab.py Z a24 R/lf66 R/lfread --control o     > logs/bertab_a24_ctl_o.log   # must FAIL
python3 -IB R/lf66r/bertab.py Z a26 R/lf66 R/lf66b                  > logs/bertab_a26.log         # ~1 min
python3 -IB R/lf66r/bertab.py Z a26 R/lf66 R/lf66b --control h      > logs/bertab_a26_ctl_h.log   # must FAIL
python3 -IB R/lf66r/bertab.py Z a26 R/lf66 R/lf66b --control o      > logs/bertab_a26_ctl_o.log   # must FAIL
V -BEs -I R/lf66r/envelope.py 1 3000                                > logs/envelope.log           # 8 s
python3 -IB R/lf66r/consts.py                                        > logs/consts.log
python3 -IB R/lf66r/consts.py --control                              > logs/consts_ctl.log         # 5 checks fail (expected)
```

* `bertab.py` imports our own `../lf66/ber66.py` (`node_tables`, unmodified), plus `../lfread/proto66.py`
  or `../lf66b/geo26.py` for the grids and the scale.
* Each log starts with its command and ends with `rc=`.
* Integrity: `sha256sum -c SHA256SUMS`.

## Files

| File | Purpose |
|---|---|
| `PROOF.md` | derivations: Lemma 1 (envelope), Lemma 1c (concavity), Lemma 2 (radial estimates), Lemma 3 (table meaning, clamp, axial limits), the flip, the radius translations and consumers, ties |
| `bertab.py` | exact Bernstein check of F1–F4 on every table box (a24, a26), A_up ≥ A, stored offsets = rebuilt |
| `envelope.py` | concavity identities; `lem:cos` and radial-estimate stress tests with controls |
| `consts.py` | exact finite claims of the flip and the radius translations; `--control` |
| `logs/` | all run logs |
| `SHA256SUMS` | checksums |

Archive members cited (SHA-256 prefixes):
* in Lone_Facet_sources.zip: article/setup.tex c797c91c, article/synarms.tex b22b5015;
* in proof-data.zip: tmp/a23domain.md 7af98e1c, tmp/a24domain.md bfe0efc1, tmp/a26domain.md d2ba4f10,
  tmp/c23clamp.md 72752ab8, tmp/c25flip.md c86e6ecb, tmp/e23bound.md 8ec2455f, tmp/c22low.md ff73ceaa,
  tmp/e25third.md 3b332b73, tmp/e17prefix.md eb4c32d4.

No personal details from the archive are recorded here.
