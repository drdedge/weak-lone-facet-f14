# ties5888: are T5888 (2+10) and T6597 (3+9) excluded with ties allowed?

18 December 2026, updated 19 December. A review of the two closures under the weak convention.

> **About this note.** A working review, kept as the record of a check. Commit names refer to the development history,
> not to this repository, and the readers under `research/f13_final` are not part of this release. Where the note calls
> something open or taken as stated, the current status is the one in `../publish_ready/CLAIMS_LEDGER.md`.

## Bottom line

| Tree | Verdict under the weak convention (boundary foot = unstable, links q·p ≥ \|q\|², ties allowed) |
|---|---|
| **T5888 (2+10)** | **YES.** No step uses general position, a strict link or a perturbation of the body. Every exclusion is a strictly positive integer surplus on a closed, outward-rounded box. Every cover is a closed union, and it is checked with a closed shared endpoint 38,237 times. All primary and second readers replay bit-for-bit. |
| **T6597 (3+9)** | **YES**, same reasons. The primary upper reader (236 bands, least surplus 4), the lower readers and the independent later-crossing reader `arms39` all replay bit-for-bit. The second upper reader (`pair39`/`multi39`) was checked from its receipts by `audit39.py` and later re-executed, byte-identical. |

**What these YES verdicts rest on.** Neither proof needs a tie-specific repair. No step is NEEDS-RESTATE in substance and none is STRICT-ONLY (s.4). Both proofs exclude the closed hypothesis set.

**The pricing lemmas.** The tables below label some internal pricing lemmas **A** (taken as stated here): the signed-walk DP and angular-rounding bound, the CHART/REACH ancestor lenses, the VERTICAL width lemma, the BALANCED tilt coefficients, and the LEAF/SHORT3/ANCHOR39 short credits. None depends on the stability convention: each is a bound derived from centring plus closed weak links. They were afterwards re-derived in [pricing1](../pricing1/README.md), [pricing2](../pricing2/README.md) and [pricing3](../pricing3/README.md), with verdict **P** and no gap.

Labels: **P** = re-derived here (by hand, or by the exact scripts in this folder); **E** = replayed exactly from a clean archive; **A** = taken as stated; **UNCLEAR**.
Tie column: **WEAK-OK** / **NEEDS-RESTATE** / **STRICT-ONLY** / **UNCLEAR**.

Sources: `S:` = `git show 423da1f6:research/f13_final/<path>`; `PROOF` = `423da1f6:research/monostable-9-through-13/twelve-cleanroom/PROOF.md`.

---

## 1. Common inputs (both trees)

| # | Step | Where | Tie status | Review |
|---|---|---|---|---|
| C0 | Reduction. A centred 13-facet body has polar rows q_i = a_i/h_i, and facet i is stable iff q_i·q_j < \|q_i\|² for all j. A weak blocker q_i·q_p ≥ \|q_i\|² forces \|q_p\| > \|q_i\| (Cauchy-Schwarz, distinct rows). So the max-norm row e is the unique unblocked row, i.e. the stable root. Scale so \|e\| = 1; all rows then have norm ≤ 1. A body admitting the parent map of T5888 (or T6597) with weak links is in the hypothesis set. | `PROOF:28` | WEAK-OK. The root inequality is strict, but it is a hypothesis, and only \|q\| ≤ 1 is used. | P |
| C1 | Contraction. With centroid 0, −K ⊂ 3K, so −P/3 ⊂ P for P = conv{q_i} = K°. Hence some row q has q·(−e) ≥ 1/3 (the "witness"). | `PROOF:61-65` | WEAK-OK (closed) | P (Minkowski-Radon, dimension 3) |
| C2 | Chain caps. A weak link gives \|q\| ≤ \|p\| cos∠(q,p), so the turn angle is < π/2 strictly, because q ≠ 0. A row k links below a row of norm n has norm ≤ n·cos^k(φ/k), where φ is the total turn: log-concavity of cos plus the spherical triangle inequality. The final projection counts as one more factor. F_k(φ) = cos^k(φ/k) increases in k and decreases in φ. | `PROOF:236ff`; `S:LOW39.md:7-11`; `S:paths/README.md:84-88` | WEAK-OK. The cap is closed, and a nonacute edge is impossible even with a tie. | P |
| C3 | Ball-on-diameter. q·p ≥ \|q\|² ⇔ \|2q − p\| ≤ \|p\|. So the child score is ≤ (W·p + \|W\|\|p\|)/2. Depth one: r² ≤ Z. Depth two: Z ≥ 2r² − r ≥ −1/8, so r ≤ (1+√(1+8Z))/4. | `S:SORTED.md:123-126`; `S:forks/SHORT.md:24-31`; `S:turns/ANCHOR39.md:26-33` | WEAK-OK | P (`scalar_lemmas.py` L4) |
| C4 | Factor-eight central section. For centred K, a plane E through 0 and a linear height H: ∫_{K∩E}(−H)₊² ≤ 8∫_{K∩E}H₊². Proof: Ball's gauge R(v) = (∫G(v,s)^{-4}ds)^{-1/3} is a norm (quantile transport); its unit ball is a centred planar body (first moments ∝ ∫ωR(ω)^{-3}); 2-D contraction bounds the opposite radii ratio by 2; the half moments are R(±(1,0))^{-3}/4; cube it. | `PROOF:169-202` | WEAK-OK. Closed. `PROOF:178-181` says so explicitly: "a ratio exactly eight [does] not refute a body. Only a strict violation after outward bounds excludes a case." | P (outline checked step by step; Jacobians recomputed) |
| C5 | Sector integration with integer outward rounding: inner triangles on the negative side, outer triangles on the positive side, tangent lower bounds of s^{-4} from any trial point. | `PROOF:204-231`; `S:paths/README.md:173-189`; `S:paths/price.py:4-21` | WEAK-OK. Trial points are exact Fractions rounded with `round()` on Fractions. They choose tangents only, and any tangent is valid by convexity. No float decides a sign (s.4.3). | P (tangent validity); A (integer Jacobian bookkeeping) |
| C6 | Signed walk: angular rounding, sorted radii, chord interpolation in Q with \|u''(Q)\| = 4/(1+Q²)^{3/2}, convex nondecreasing continuation costs. | `S:paths/README.md:82-126`; `S:tilted.py:118-119` | WEAK-OK (bounds only) | P for the \|u''\| formula, for cos(a+b) ≤ cos a cos b, and for the `curve` loop being an upper bound. A for the rounding-loss bound 8n\|W\|/m² and for DP correctness. |
| C7 | Pricing rule with width payments: R ≥ 6.80 certified first, 8P ≤ 16/(3√(1+τ²)K³), gM ≥ K, slack bound g(ℓ₊+ℓ₋) ≥ 2KΦ, balanced weights (t,λ_t). | `S:SORTED.md:12-58`; `S:sections/VERTICAL.md:13-49`; `S:turns/BALANCED.md` | WEAK-OK. The preliminary certificates are strict surpluses; the slack inequalities are closed. | A |
| C8 | Ancestor lens: the exact projection of the three weak edges (Z²+X² ≤ Z, \|2b−a\|² ≤ Z, b·u ≥ n); A = cos³(θ/3); w caps. | `S:paths/README.md:128-158`; `S:paths/CHART.md`; `S:paths/REACH.md` | WEAK-OK. Prunes are strict (`x>q`, `rad<0`, `w<-T`, `rmin>r`, `w²+l²>r²`), so boundary boxes are kept. | P (the projection inequalities follow from C3); A (lens code) |
| C9 | Acceptance: a box is excluded only if `price < budget` (integers, outward rounding) or it is empty. A band passes only if `surplus > 0` or it is empty. | `S:paths/obtuse_lens.rs:75,120`; `S:paths/lens.rs:75`; `S:forks/s50.rs:117`; `S:tilt_menu.py:27`; `S:turns/menu39.py:41` | WEAK-OK. The margin is strictly negative (surplus strictly positive) on closed boxes, so ties are covered. | E |

## 2. T5888 (2+10) step map

Hypothesis: centred K, unit root e, short arm e→s1→s2, long arm e→ℓ1→…→ℓ10, all links weak. Write Q = tan(θ/2) for the inclination θ of ℓ3 from e, and n = \|ℓ3\|.

| # | Step | Where | Tie status | Review |
|---|---|---|---|---|
| 5.1 | n ≥ 1/3. The C1 witness lies on the long arm at depth ≥ 4. Rows of depth ≤ 3 score ≤ F_4(π) = 1/4, and s1, s2 score ≤ F_3(π) = 1/8. The witness descends from ℓ3, so its score is ≤ n. | `S:ROOT2.md:5-8` | WEAK-OK | P (`scalar_lemmas.py` L1) |
| 5.2 | The split Q ≤ .500 / Q ∈ [.500, 2.900] uses closed pieces and shares Q = .5. | `S:ROOT2.md:10-14` | WEAK-OK | P |
| 5.3 | Q < 2.900: n ≤ cos³(θ/3) < 1/3 for Q ≥ 2.9 (the cap decreases in θ). | `S:ROOT2.md:12`; `S:tilt_menu.py:15` | WEAK-OK (strict at the closed boundary) | P (exact, L2) + E |
| 5.4 | The 267-band cover of {Q ∈ [.5, 2.9], 1/3 ≤ n ≤ cos³(θ/3)} is a closed union. | `S:tilt_menu.py:8-20`; `S:forks/tip_run.py:8-20` | WEAK-OK | E (both readers) + P (independent `covercheck.py`) |
| 5.5 | Band skip `if h<=l: empty` (cap rounded up ≤ l). | `S:tilted.py:90-91`; `S:ROOT2.md:20-21` | WEAK-OK. A skipped band can hold an admissible point only at n = l = cap exactly, and that point lies in the closed band below that raised the coverage pointer to l. That band is either tested on its full closed box or, if also skipped, has cap ≤ l' < l. Replay: **0 bands skipped.** | P |
| 5.6 | Per-band upper-region test: SORTED pricing (C7), the 2+10 shared short parent (s2 in s1's diameter ball, \|s1\| ≤ √p), and the left-tail saving 8[X−τ(1−p)]₊⁴/(3τ(τp+X)X³). | `S:SORTED.md:121-155`; `S:tilted.py:63-80,83-150` | WEAK-OK. The saving is a lower bound taken at lower bin endpoints (monotone). | P for the saving formula: an exact identity, proved by hand in `saving_identity.py`, which also checks it numerically. A for the rest (C6-C8). |
| 5.7 | Q ≤ .5: Q_j < .65 for every j < first crossing ⇒ positive axial projection. So a first j ≥ 4 with Q_j ≥ .650 exists, and the witness is at depth ≥ j on ℓ_j's subtree. | `S:forks/SHORT.md:9-17` | WEAK-OK. Q_{j−1} < .65 is relaxed to ≤ .65. | P |
| 5.8 | Constraints at crossing j: n_j ≥ 1/3 / F_{11−j}(π−θ_j), n_j ≤ F_j(θ_j), n_j ≤ cos(θ_j − θ_0) with θ_0 = 2atan(.5) for j=4 and 2atan(.65) otherwise. Hence Q_j < 2.550. | `S:forks/SHORT.md:13-20`; `S:forks/s50menu.py:8-13`; `S:construct/check50.py:24-29` | WEAK-OK | P (L3, exact) |
| 5.9 | Joint price on s1: s2·W ≤ (zZ − xX + √Z\|W\|)/2. Saving max{0, min(f−H, f−that)}. Lens strengthening \|B\| ≥ max(√(L²+w²), √((2L−D)₊²+(E−2w)₊²)). | `S:forks/SHORT.md:36-91` | WEAK-OK | P (C3) |
| 5.10 | Conditional left-tail split: if the saving δ ≥ goal = price − neg + 1, the margin is ≥ 1. Otherwise the side row is restricted to side_price < goal (relaxed to a closed bin bound) and the bound is recomputed. | `S:forks/two_side.py:69-75`; `S:construct/TWO.md:36-52` | WEAK-OK. This branch is why the j=6 minimum margin is exactly 1 unit: the bookkeeping caps the recorded margin at 1, which is still a strict integer surplus. | P (logic audited) |
| 5.11 | The split j=5 at n = .600 is closed on both sides (direct ≤ .600, signed ≥ .600). | `S:forks/SHORT.md:22-23,110`; `S:forks/s50menu.py:23` | WEAK-OK | E + P |
| 5.12 | Readers: direct `two_side` (j=5…10), signed `s50menu` (j=4, j=5 high). Second: `construct/two.py`, `joint50`, `check50`. Upper second: `tip_run`. | see s.3 | — | E |

Contradiction: every closed box of the hypothesis set gives N_lower − 8P_upper ≥ 1 integer unit > 0, against C4.

## 3. T6597 (3+9) step map

Short arm e→s1→s2→s3, long arm e→ℓ1→…→ℓ9.

| # | Step | Where | Tie status | Review |
|---|---|---|---|---|
| 6.1 | n = \|ℓ3\| ≥ 1/3. Short rows (depth ≤ 3) score ≤ 1/4, ℓ1 and ℓ2 score ≤ 1/8. | `S:turns/ANCHOR39.md:13-18`; `S:LOW39.md:12-14` | WEAK-OK | P (L1) |
| 6.2 | Q_3 < 2.900, and the upper region Q_3 ∈ [.5, 2.9] is covered by 166 + 70 closed bands; `gaps()` checks the closed union. | `S:THREE.md:15-21`; `S:turns/menu39.py:27-37` | WEAK-OK | P (L2) + E + P (`covercheck.py`) |
| 6.3 | Upper per-band test: sorted width payments with three-label (LEAF) cases, the short credit (SHORT3), the second-row saving, `third39`/`anchor39` + `obtuse_lens`. | `S:turns/ANCHOR39.md`; `S:LEAF.md`; `S:paths/SHORT3.md`; `S:turns/anchor39.py:114`; `S:turns/third39.py:114` | WEAK-OK. The skip `h<=l` is the 5.5 argument, and 0 bands were skipped. | E (primary); A (lemmas) |
| 6.4 | Lower region Q_3 ≤ .5: first j ≥ 4 with Q_j ≥ .65; n ≥ 1/3, nF_{10−j}(π−θ_j) ≥ 1/3, n ≤ F_j(θ_j), n ≤ cos(θ_j − θ_0). Hence Q_j < 2.550. | `S:LOW39.md:12-23` | WEAK-OK | P (L3) |
| 6.5 | Improvement: if (j−1)θ_j ≥ jθ_0, then n ≤ F_{j−1}(θ_0)cos(θ_j − θ_0). The maximiser of cos^{j−1}(v/(j−1))cos(θ_j − v) is v = (j−1)θ_j/j, and the product is log-concave. Thresholds: 3atan(.72) > 4atan(.5) and 4atan(.9) > 5atan(.65). | `S:LOW39.md:24-30`; `S:menu39.py:7-14`; `S:construct/check39.py:9-10` | WEAK-OK | P (L5, L5b exact) |
| 6.6 | Early bands j=4 (all n) and j=5 (n ≥ .600): 303 + 235 closed bands. | `S:LOW39.md:34-91`; `S:early39.py:10-25` | WEAK-OK | E + P (`covercheck.py`) |
| 6.7 | Second-row saving (gain39): Z ≥ −1/8, r ≤ (1+√(1+8Z))/4, X binned up to the circle. | `S:LOW39.md:53-70` | WEAK-OK | P (C3) |
| 6.8 | Later crossings with a conditional δ split: δ ≥ a is excluded iff v + a > 0 (strict). On δ < a, the rows' saving is < a, relaxed to a closed bisection bound. Each goal is used only if val + goal > 0, so the regions above stay excluded. | `S:LOW39.md:93-115`; `S:last39.py:47-60` | WEAK-OK. The strict side is a hypothesis and only its closure is used. | P (invariant checked: after each goal, val bounds the region δ < goal) |
| 6.9 | six39 signed fallback for difficult j=6 boxes. | `S:LOW39.md:117-127`; `S:six39.py` | WEAK-OK (bounds) | A + E (inside `last39 6`) |
| 6.10 | Independent later reader ARMS39 (tridiagonal bound, no signed fallback). | `S:construct/ARMS39.md` | WEAK-OK | E |

Steps 6.1-6.3 and 6.4-6.10 cover all of {Q_3 ≥ .5} ∪ {Q_3 ≤ .5}. The two pieces share Q_3 = .5.

## 4. Strict/weak audit of the code

### 4.1 Coverage readers (closed unions)

Every coverage reader advances its pointer with `l <= n` (or the equivalent `if u>l: break`) and finishes with `>=`:
- `S:tilt_menu.py:17-19`
- `S:forks/tip_run.py:15-18`
- `S:forks/s50menu.py:23-29`
- `S:construct/check50.py:30-37`
- `S:early39.py:19-23`
- `S:turns/menu39.py:31-37`
- `S:paths/audit39.py:36-45`

Emptiness tests are strict:
- `h<l` / `l>h` (`s50menu:25`, `check50:30`)
- `L>U` / `U<L` (`two_side:62`, `last39:69`)
- `3*hi*far<1000*T` (`two_side:56`, `last39:65`)

The one exception is the `h<=l` band skip (5.5), which is covered by the argument given there.

Our independent checker `covercheck.py` uses its own rational bounds: Machin π, alternating-series atan and cos, and dyadic outward rounding. It confirms all six covers. It reports **38,237** strip-band junctions where coverage needs the closed shared endpoint, so the proof really does use closedness, and the kernels honour it (C8, C9). Negative control: removing one band is detected (25 strips).

### 4.2 Kernels

All prunes are strict, so the box boundary is kept:
- `x>q`, `rad<0`, `w<-T`: `obtuse_lens.rs:64-70`, `lens.rs:64-70`, `s50.rs:99-112`, `s50five.rs:101-114`
- `rmin>r`, `w*w+l*l>r*r`: `s50.rs:105-112`

Accepting a box needs `price<budget`, which is strict. Subdivision pushes closed halves that share `mid`.

Two early exits need a word:
- `s50.rs:88` `den<=0 ⇒ Ok` (excluded). `den` bounds the cosine of the turn from a parent at inclination ≤ 2atan(.5), so den ≤ 0 means the turn is nonacute. A weak link forces an acute turn (C2), even at a tie, so this exit is WEAK-OK.
- `tip_check.rs:61` `dot<=0 ⇒ break`: the same reason.

Zero-contribution skips (`tilted.rs:66`, `pen39.rs:79`, `tip_check.rs:83`) drop terms that are exactly 0.

### 4.3 Floats

A scan of the Python dependency closures of the T5888 readers (29 modules) and the T6597 readers (26 modules, overlapping), listed in `deps5888.txt` and `deps6597.txt` and generated by `deps.py`, a stdlib AST walk, finds no float that decides a sign or a constraint.
- `construct/check50.py:27` and `construct/pair_check.py:47` divide by a `Fraction`, so they are exact.
- `round()` is applied only to Fractions, in trial profiles that choose tangents.
- Floats appear only in printed diagnostics (`s50gain.py:65`, `six39.py:42`, `anchor39.py:172`).

### 4.4 Strict comparisons in statements

The strict statements are all of three harmless kinds:
- **Conclusions about a closed set.** "Q_3 > .500" (SHORT), "Q_j < 2.550", "Q < 2.900" say that a closed set is empty, which is the right form.
- **Hypotheses that are only used relaxed.** "δ < a" and "Q_{j−1} < .65".
- **Strict surpluses.** These are the conclusions.

The "Strict comparisons" column of `S:THREE.md:57-61` concerns alternative-parent switching for the three live trees. It is **not** used by either closure. No closure uses a non-parent comparison.

## 5. Replay log

Setup:
- `git archive 423da1f6 research/f13_final | tar -x -C /tmp/t5888`
- All `.rs` files in `.`, `paths`, `forks`, `turns`, `construct` built with `rustc 1.97 --edition 2021 -O -C overflow-checks=yes`. Thirteen fragment files have no `main`; none is used here.
- Python: `-BEs`, from `/tmp`, OMP/OPENBLAS/MKL = 1. Assertions on.
- Times are wall-clock.

Every replay passed (rc = 0) and matched its stored receipt bit-for-bit, line for line, unless noted. Margins are in units of 1/T, T = 64·10⁹.

**T5888**

| Command (archive path) | Time | Result | Receipt | Least surplus |
|---|---:|---|---|---:|
| `tilt_menu.py 0 1` (upper, primary) | 199 s | 267 bands, 11,953 boxes, 5,778,283 ancestors, 0 empty | `eighth5.txt`, ROOT2 | 200 |
| `forks/tip_run.py` (upper, second) | 427 s | 2,400 strips; 9,308 boxes, 3,944,904 nodes | TIP_AUDIT l.177 | 892 |
| `forks/two_side.py 5 6 7 8 9 10` (direct) | 27 s | 77/392/49/20/8/2 leaves; 0/9/1/0/0/0 empty | `two_confirm.log` | j=5 1,019,892,044; **j=6 1**; j=7 5.6e9; j=8 7.0e10; j=9 5.4e11; j=10 3.0e12 |
| `forks/s50menu.py 4` | 65 s | 139 bands, 4,468 boxes, 2,065,592 nodes | `s50m4.log` | 2,702 |
| `forks/s50menu.py 5` | 53 s | 134 bands, 3,120 boxes, 462,594 nodes | `s50m5.log` | 118,342 |
| `construct/two.py`; `two.py 5 333 600` (second, direct) | 3 s; 1 s | 2,5,17,46,398 and 81 leaves | `two.log`, `two5l.log` | 21,695,299 (j=6) |
| `construct/joint50.py 4`; `5` (second, signed) | 98 s; 71 s | 139 / 134 tested, 0 failed | `j50_4.log`, `j50_5.log` | — |
| `construct/check50.py` (second, coverage) | 2 s | 1,826 / 1,090,946 and 1,119 / 153,755 | `j50_summary.log` | 525; 31,196 |

**T6597**

| Command | Time | Result | Receipt | Least surplus |
|---|---:|---|---|---:|
| `early39.py 1` (j=4, j=5 early) | 427 s | 538 bands; j=4 3,744 boxes / 1,483,964 nodes; j=5 3,142 / 431,422 | `early39.txt` | 4,032; 109,910 |
| `last39.py 5 600` | 53 s | 608 leaves | `eleventh22.txt` (PASS) | 29,097,108 |
| `last39.py 6` | 235 s | 1,031 leaves, 13 empty | " | 11,261,405 |
| `last39.py 7`, `8`, `9` | ≤ 1 s each | 55, 14, 2 leaves | " | 1.2e10, 1.9e11, 4.0e11 |
| `construct/arms39.py 9 8 7 6 5` (second, later) | 39 s | 2/13/49/713/525 leaves | `arms39.log` | 1,106,677 (j=6) |
| `paths/audit39.py` (second upper, coverage from receipts) | < 1 s | 166/166 + 70/70 matched, 0 uncovered cells | PAIR39 table | 20; 15 (from logs) |
| `turns/menu39.py --replay 8 r`, r = 0..7 (upper primary) | 1,224 s total (8 shards, 105-260 s each) | 236 bands (166 + 70), 111,185 boxes, 123,790,201 ancestor nodes, 0 empty, 0 missing; all 236 result dicts identical to the receipt | `menu39-output.txt` | **4** |

**Our own scripts** (this folder)

| Command | Time | Result |
|---|---:|---|
| `python3 -IBS scalar_lemmas.py` | < 1 s | L1-L5b pass (`scalar_lemmas.log`) |
| `python3 -IBS covercheck.py /tmp/t5888/research/f13_final` | 12 s | all six covers closed; 38,237 closed junctions; negative control detected (`covercheck.log`) |
| `-BEs saving_identity.py` (needs sympy or mpmath) | ~6 min | identity holds; proved by hand in the docstring (`saving_identity.log`) |

The second upper reader for T6597 (`paths/multi39.py --pair` and rows 0-35 of `--triple`) and the second early reader (`construct/EARLY39`) were replayed on 19 December, byte-identical. That log is not part of this release. The primary reader for each region was replayed in the run above.

## 6. Fixes

The tie question needed **no fix**:
- No step is STRICT-ONLY.
- No code comparison is strict where it must be weak, so no weak copy of a checker was needed.
- The only borderline item, the `h<=l` band skip, is WEAK-OK by the argument at 5.5, and it fired on 0 bands.

Two restatements are recommended for an external write-up. Neither changes any mathematics.

1. **ROOT2 l.20-21 / CHART "Coverage".** Replace "the code can skip a band only when its lower radius reaches the rounded ceiling" with: "A band with ⌈1000·cap⌉ ≤ l is skipped. Its admissible set is contained in {n = l}, which lies in the closed band below it (the coverage pointer reached l through a band with lower end < l)."
2. **two_side.py l.69-75.** Document that the recorded margin is capped at 1 unit whenever the conditional saving is used, so "minimum 1" does not mean the case is marginal.

## 7. Scope

The exclusion of T5888 and T6597 removes these two trees only. The other trees are accounted for in `../tiemerge` and `../treeledger`, and the arms 4+8, 5+7 and 6+6 in the rows S48, S57 and S66 of the ledger.

## Files

- `README.md`: this file.
- `scalar_lemmas.py`, `scalar_lemmas.log`: exact checks L1-L5b.
- `covercheck.py`, `covercheck.log`: the independent closed-cover check of all six band menus.
- `saving_identity.py`, `saving_identity.log`: the left-tail saving identity.
- `deps.py`, `deps5888.txt`, `deps6597.txt`: the import closures of the readers that were audited.
