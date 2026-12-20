# lf66b: clean-room check of the 6+6 a26 and a27 records, the √z ≥ .24 exclusions and the domain cover

This folder continues `../lf66` (the a24 range: pivot 2, .10 ≤ b₂ ≤ 1, √z ≤ .24). It covers:

- the a26 range: pivot 2, 1 ≤ b₂ ≤ 1.4, √z ≤ .24;
- the a27 range: pivot 3, b₂ > 1.4, −.02 ≤ b₃ ≤ 1.30, s ≤ .24;
- the large-alignment exclusions (√z ≥ .24) and their preliminary tests;
- the cover of the authors' 6+6 case tree;
- R8, the fourth-angle clamp.

**How the archive was handled.** The archive is untrusted third-party data. It was read only as data, with `zipfile`, `json` and `numpy.load(allow_pickle=False)`. Nothing from it was executed, imported or compiled. Every formula was re-typed by hand from the text of the archive's members. Our scripts run as `python3 -IB script.py ARGS` from `/tmp`, with paths passed as arguments and `OMP/OPENBLAS/MKL_NUM_THREADS=1`.

**Labels.**

| Label | Meaning |
|---|---|
| **E** | An exact computation, done by our own code. |
| **P** | A derivation by hand (in this README or in `../lf66/README.md`). |
| **A** | Taken on trust from the authors. It was not re-derived. |

**Convention.** Boundary contact counts as unstable (links ≥ 1; ties are excluded). Every comparison that decides an exclusion is checked strictly (see "Ties").

## Verdicts

### Records

| Range | Records reproduced | All negative with our exact bound | Largest Φ_hi | Label |
|---|---|---|---|---|
| a24 (pivot 2, .10 ≤ b₂ ≤ 1); from `../lf66`, regression re-run here | 741/741 (band 230 re-run: 2/2 identical) | yes, 741/741 | −2.5728e-4 | E |
| **a26** (pivot 2, 1 ≤ b₂ ≤ 1.4) | **351/351**, see the field breakdown below | **yes, 351/351** | −3.9652e-4 at (s-band [.23, .24], b = 1.00, k = 1.255); stored g + sc = −3961e-7 | E |
| **a27** (pivot 3, −.02 ≤ b₃ ≤ 1.30) | **82/82** on every field (n, Pareto count, sc, g, worst entry, m = 3.50 + 8.5(k − 1)) | **yes, 82/82** | −0.48386 at (b = 1.30, k = 1.255) | E |

Field breakdown for a26:

- n, Pareto count, sc and the worst entry match the stored values in 351/351 records.
- g matches in 350/351 records. The one mismatch is the record s = 50, b = 1.25, k = 1.00: ours is 65272, the stored value is 65273. It comes from our finer cube root. The archive's own rule, re-implemented in `grule.py`, reproduces 351/351.

The exact bound is the bound of Theorem 6.1, computed with lflib F_hi, G_hi and root_lo:

    Φ_hi = max over the Pareto front of [F_hi(n₊/m, l₊/m) + F_hi(n₋/m, l₋/m) + G_hi(root_lo(n/m, 3))]

- **No record has an exact bound ≥ 0** in either range.
- Φ_hi − (g + sc)/10⁷ lies in [−6.31e-7, −1.15e-7] for a26 and in [−5.74e-7, −1.16e-7] for a27. So the exact bound is always slightly below the archive's integer bound.
- The maximising entry equals the archive's stored worst entry in 351/351 and 82/82 records.
- The Pareto fronts hold 82,825 entries (a26) and 3,718 entries (a27). Both totals match the authors' md files.

### Checks behind the records

Every check that has a negative control was run with it. Each control failed as it should.

| Item | a26 | a27 | Label | Negative control fails? |
|---|---|---|---|---|
| m ≥ M (positive budget) | `pos26.py`: 208/208 rectangles, all direct leaves | `pos27.py`: 40 b-intervals; 19 direct, 33 cut, 12 k-splits (matches e27check.md) | P + E | yes (m − 1%: 14 fail; 21 fail) |
| R1 scale P(b), κ ∈ [1, 1.255] | 9 nodes, **min slack 4.46e-9** (tight but strict), P ≥ 1.654 | 41 knots, H\* − P − .001 ≥ 1.3e-9; chord error < .001 | P + E; the radius theorem e23bound/e25third is A; for a27 the validity of H\* as a minorant is A, with a P sketch | yes |
| R2 first-pole row 1.99 + .70t; R2b second-pole row | pass; identity | pass; second-pole row 1.89 + 1.31t, H₂(1.4) = 1.89715 | P + E | yes |
| R3 opposite-arm row 2.04 − .10t and the flip contradiction | `flip26.py`: 1,220 envelope cells, 6,630 knot tests; N − 8M ≥ 21.78421 − 15.42093 = 6.36328 > 0 (matches c25flip.md) | `flip27.py`: 132 + 2,641 envelope cells; mixed flip on 264 cells, N − 8M ≥ −14.57462 + 21.78421 = 7.20959 > 0 | P + E; the G_j envelope lem:cos and N ≤ 8M are A | yes |
| R4 third-pole (a26) and fourth-pole (a27) chords | 1,456 intervals, min Bernstein coefficient 7.56e-5 | 560 intervals, min 8.95e-5 | P + E | yes |
| R5 fifth pole never the reference above the tie | y ≥ .645; 9 leaf intervals after bisection | y ≥ .40; 3,000 y-cells plus a tail bound | P + E | yes |
| Rcap pole-6 reference height 1.08 at t = 1.20 (new in a26) | 16 tests, min gap .01348 | — | P + E | yes |
| R6 tails / strip support | `tail26.py`: 8,320 endpoint tests and 3,744 concavity tests, margin ≥ 9.68e-8 | `support27.py`: 28,800 tests, margin ≥ 3.77e-7 | P + E | yes (8,319 and 28,794 fail) |
| R7 pole-4/5/6 table check (a25ber) | `ber26.py`: 2,007,720 integer comparisons, all pass (count matches the md) | not used (pole 4 is handled by chords, poles 5/6 by the support table) | E; the meaning of the test is A | yes |
| R8 fourth-angle clamp (a24clamp, a25clamp) | `clamp.py`: 12/12 cases pass, a24 and a26 ranges | not needed | P + E, given the radial estimates (A) | yes (P = .5: the x > 0 level-4 cases fail) |
| R10 c22low (d₂ > .10), e23bound (k < 1.25), e25third (r₃ > .8 G₃), l22right (v₊·v₋ < 0), c17baseline, c26four/c27four | not re-derived | — | A | — |
| R11 assignment logic, the (7, 4) transfer, combining the two arms | not re-derived. Our re-implementation reproduces every stored number, so the logic is consistently applied, but it is not proved | — | A | — |
| R12 quadrature six_weights | shared with lf66 (`../lf66/sixw.py`) | same | P + E | yes (lf66) |

Reproduction controls (these test our pipeline, not the authors'):

| Control | a26 (6 records) | a27 (82 records) |
|---|---|---|
| m + 2% | every Φ becomes ≈ +0.119; sc mismatched | sc mismatched in 82/82, still negative |
| m × 2 (a27 only) | — | 80/82 become positive |
| one trial plane moved by .02 | sc mismatched in 6/6, still negative | sc matched in only 18/82 |
| a24-style reference instead of 1.08 | Pareto count mismatched in 6/6 | — |

So the agreement in the main runs is not an accident of insensitive code.

### The √z ≥ .24 exclusions (goal 3)

| Item | What it proves | Our check | Label |
|---|---|---|---|
| Preliminary Q and R ranges for l23split, l24broad, l26region (mixed and square) and l26pivot | the box computations start from the claimed bounds on Q = min A_i/r_i and R | `prelim.py`: every computed range lies inside the claimed range (table below) | P + E, given the radius bounds and c17baseline (A) |
| a26turn: b₂ > B forces b₃ > the tabled value | Step 2 (b₃ > −.017 when b₂ > 1.4) | `prelim.py`: all 5 tabled ratios < .8, e.g. B = 1.4, b = −.017 gives < .799967 | P + E (r₃ > .8G₃ is A) |
| W = .7926 for c26four/c27four | 1.4/√2.96 > 1.3/√2.69 > .7926 | `prelim.py` | E (the c26four/c27four box runs themselves are A) |
| The box computations l23split, l23wide, l24broad (= l26primary), l24allsec, l26region, l26mixed (both orders), l26checked, l26pivot, l26second | for each box of (B₊, B₋, Q, R, s), that N/M > 1 (or > 1.024) | `logcover.py`: every logged ratio is strictly above its scale; the bands tile the stated ranges with no gaps; box totals equal the summary lines | E on the logs only; the per-box computation (C kernels, 10⁶–10⁷ boxes per run) is **A** |

`prelim.py` ranges against the claims:

| Piece | Q (ours) | Q (claimed) | R (ours) | R (claimed) |
|---|---|---|---|---|
| l23split [0, 1]² | [1.5396, 2.4000] | [1.5, 2.4] | ≤ 1.8513 | 1.86 |
| l24broad [.1, 1.2]² | [1.5396, 2.1937] | [1.5, 2.2] | ≤ 1.4842 | 1.5 |
| l26region mixed | [1.5396, 2.2766] | [1.5, 2.3] | ≤ 1.5403 | 1.55 |
| l26region square [1.2, 1.4]² | [1.7668, 2.2766] | [1.5, 2.3] | ≤ 1.3422 | 1.4 |
| l26pivot, types 2/3 | [1.3700, 2.3714] | [1.37, 2.4] | ≤ 1.7310 | 1.76 |

Notes on the logs:

- The least logged ratios are tight: l23split has 1.000000004, l24allsec has 1.024000002, against scales 1 and 1.024. Both are strict.
- The l26primary run's 24 band results are identical to l24broad.txt (`logs/l24_vs_primary.log`).

### Domain cover (goal 4)

`domain.py` checks the authors' case tree (a27full.md:26-66) as a cover by closed cells. Shared faces are allowed; gaps are not. The tree has three steps.

**Step 1: both arms at pivot 2, b₂ ∈ [.10, 1.40].**

- **s ≤ .24.** The records cover b ∈ [.10, 1] (a24, 19 nodes) and b ∈ [1, 1.40] (a26, 9 nodes). They also cover the 13 s-bands tiling [0, .24] and k ∈ [1, 1.255]. All three were checked against the stored record grids.
- **s ∈ [.24, .708].** The rectangles of l23split [0, 1]², l24broad, the l26region square and l26mixed (both orders) cover [.1, 1.4]² in (B₊, B₋).
- **s > .708.** This case is empty: v₊·v₋ < 0 (l22right, A) gives s² < 1/2.

**Step 2.** If b₂ > 1.40 on one arm, then b₃ ∈ (−.017, 1.30) on that arm (a26turn, checked P + E; c26four/c27four, A).

**Step 3: pivots chosen per arm, s recomputed.**

- **s ≤ .24.** Records a24/a26 for pivot-2 arms, and a27 for pivot-3 arms. The a27 grid [−.02, 1.30] (41 nodes) contains the open interval (−.017, 1.30).
- **s ∈ [.24, .50].** l26pivot and l26second, types 23, 32 and 33 (logs tiled).
- **s ∈ [.50, 1].** a27angle and l26angle (A, not checked).

**Verdict.** PASS: no gaps. The control that drops the reversed l26mixed order fails with the gap (B₊, B₋) ∈ [1.2, 1.4] × [.1, 1.0].

**Cross-check against `../lonefacet_reproof` DOM66** (lflib.py:1000). DOM66 is b_L, b_S ∈ [.1, 1.4], k ∈ [1, 5/4], z = s² ∈ [0, 1], pivot 2. It equals the authors' Step 1 box:

- z ≤ .0576 is covered by the records;
- .0576 ≤ z ≤ .708² = .501264 is covered by the large-alignment logs;
- z > .5 is empty by l22right.

DOM66 does **not** contain the b₂ > 1.4 / pivot-3 branch (Steps 2 and 3). `../lonefacet_reproof/README.md` already lists that branch as open, and here it is covered by a27 plus l26pivot/l26second/a27angle. The records use κ ≤ 1.255 (a scale-normalised quantity), and DOM66 uses k ≤ 1.25. These are different quantities, so the cover statement above is about b and z only.

**What the cover means.** In the s ≤ .24 parts, everything is E or P + E except the A items listed in the checks table. In the s ≥ .24 parts, only the tiling and the logged ratios are E; the computations themselves are A.

## Files

| Script | Purpose | Log(s) |
|---|---|---|
| `geo26.py` | a26 rows and entries: X grid −.55 .. .80 (26 nodes), B = 1.00 .. 1.40 (9 nodes), tie y = .645, pole-6 reference chord to the constant 1.08 at t = 1.20 | — |
| `geo24.py` | the a24 range through the same interface (regression only) | — |
| `rec26.py` | rebuilds and scores the a26 records; reuses `../lf66/rec66.py` | `logs/rec26_all.*`, `logs/rec24_regress.*`, `logs/rec26_ctl_*` |
| `geo27.py`, `rec27.py` | the a27 scale (H\* minorant, e27scale), rows and 18 strips × 19 entries; rebuilds the 82 records | `logs/rec27_all.*`, `logs/rec27_ctl_*` |
| `summ.py`, `grule.py` | verdict counts and per-record TSV; the archive's cube-root rule for g | `logs/summ2?.log`, `logs/records2?.tsv`, `logs/grule2?.log` |
| `pos26.py`, `pos27.py` | m ≥ M | `logs/pos2?*.log` |
| `tail26.py`, `support27.py` | tails and strip support | `logs/tail26*`, `logs/support27*` |
| `ber26.py` | a25ber table check | `logs/ber26*.log` |
| `fixed26.py`, `fixed27.py` | R1, R2, R4, R5, Rcap | `logs/fixed2?*.log` |
| `flip26.py`, `flip27.py` | R3 and the flip contradiction | `logs/flip2?*.log` |
| `clamp.py` | R8 | `logs/clamp*.log` |
| `prelim.py` | Q/R ranges, a26turn, W | `logs/prelim*.log` |
| `logcover.py` | large-alignment logs: tiling and ratios | `logs/logcover*.log`, `logs/l24_vs_primary.log` |
| `domain.py` | case-tree cover | `logs/domain*.log` |
| `cite.py` | SHA-256 prefixes of the cited archive members | `logs/cite.log` |

Run any script with `cd /tmp && python3 -IB <this folder>/<script> <args>`; each docstring gives its usage. The archive paths used were `.../ext/lfdata/proof-data.zip`, `proof-extra.zip` and `.../ext/lfsrc/Lone_Facet_sources.zip`.

Run time: everything here finishes in under about 15 minutes on one core. Most of that is `rec26.py`.

## Derivations of the items new in this folder

R2b, R4, R6, R7 and R9 follow `../lf66/README.md`, with the grids changed. Only the new pieces are written out here.

**R1 for a27 (P).**

H\*(b) is the angular lower bound on √(1+b²)/r at the pivot, with b = cot θ, g = √(1+b²) and z = cos(θ/3). It has two forms:

- For b ≤ .74, the cap form H\* = C(1+b²)/(1+Lb), with L = 1.4 and C = 2(1+L²)/(√(1+L²)+L). Its second derivative is exactly 2C(1+L²)/(1+Lb)³ > 0.
- For b ≥ .74, H\* = g/z³. Differentiating twice in b (with dθ/db = −1/g²) gives exactly **H″ = 4/(3 g³ z⁵)**. This was checked numerically to 8 digits at b = −.02, .3, .8 and 1.3. Since g ≥ 1 and z > .85 for b ≥ −.02, H″ ≤ 4/(3·.85⁵).

The switch point is b\* = cot(3α/2) with α = arccot 1.4. `fixed27.py` encloses it in (.745, .746) through cos 2θ against cos 3α. So every knot ≤ .74 is on the cap side.

The piecewise-linear P lies below H\* − .001 at the knots. The chord error M h²/8 < .001 on every interval then gives P ≤ H\* everywhere. Finally, 1.255 P > 1.25(P + .001001) turns the radius theorem's k < 1.25 into κ ≤ 1.255.

> **Superseded (2026-12-19):** this H\* sketch missed a junction subtlety at knot .74; the corrected argument is in `paths/lf66c` (audit record item 65).

**R5 variants (P).**

- a26: pole 5 with fifth cotangent y ≥ .645 is never the reference. This needs g(u) C₃(arg(l)) < .97 √(1+y²) on each b-interval [l, u], where arg = (1 − by)/(g√(1+y²)) decreases in b because 1 − 1.4y > 0. It also uses C₃ ≤ z³ whenever T₃(z) ≥ arg. No convexity is used. Each interval is bisected up to 8 times until the inequality passes; 9 leaves were needed.
- a27, y ≥ .40: the inequality is 1 − by + g√(1+y²) < 1.94(1+y²). It is convex in b, so it is checked at b = −.02 and b = 1.30, on y-cells of width .001 up to y = 1 and .01 up to y = 10. For y ≥ 10 it follows from (1 + .02y)/(1+y²) ≤ .0012 and g/√(1+y²) ≤ g/10.

**Rcap (P + E).** This is the a26 pole-6 reference height. Claim: if Q₆·D > 0 and Q₆·D ≥ Q₅·D, then k q₆·(−1.2J + 1.08D) < 1. It is the same conic-support estimate as R6, with three changes:

- the tangent point of G₃ is fixed at z = .92, with D₀ = z²/(4z²−1) and A = 2zD₀;
- the AM-GM multiplier is μ = .385 + .01i on the i-th b-interval;
- the reference condition enters through a comparison height ν = 1.28 and the factor .97.

The test is

    A g + μ E + N < 2√(2μ P(b))

where:

- E = |(h + ν, 1.2√(1 + β²s²))|;
- N² = (D₀b − 1.2μ)² + D₀² + μ²(ν − h)² − 1.94 D₀ μ(ν − h) + max(0, s² μw(μw − 2D₀)).

It is checked at both ends of each b-interval. The left side is convex in b and the right side is concave in b, as in R6.

**R3 / flip (P + E).**

- The archive's a25flip.json stores tangent points (a, d) of G_j ≤ a + dx and lower ordinates.
- The envelope test on a b-cell [l, u] is rhs = k Hmin − d(p − bt) > 0 and rhs² > a²(1+b²)(h² + t²(1 + β²S²)), at b = l and b = u.
- N is the exact integral of 12t² times the piecewise-linear ordinate. M is bounded by (4kH_hi − 3(b + βS²))/.97 at the worse end.
- Pass/fail rule: the contradiction needs min(N − 8M) over the j = 3 cells plus the same minimum over the j = 5 cells to be > 0.
- For a27 the archive stores no flip data. `flip27.py` proposes ordinates and tangents by its own float search and then verifies them exactly. Its mixed pivot-2/pivot-3 total is 7.20959 > 0.

**support27 (P + E).**

For the pivot-3 arm, write Q = kq and Z = −tJ + hD. The fifth pole lies in the strip y ∈ [y₀, y₁]. The test is

    g/2 + (j − 1)μ|Z| + max_y (ay + W)/√(1+y²) < 2√(jμP(b))

with a = μt − b/2 and W² ≥ (1/2 + μh)² + max(0, S²((μv)² − μv − μh/1.97)), where v = .36t. It gives k q₅·Z < 1 for j = 1, at t = 0 and t = 2.32. It gives k q₆·Z < 1 for j = 2, at the 18 time knots.

**pos27 (P + E).** This replays the e27upper cut tree. A node value of 10⁶ is a direct leaf that uses the third-pole line alone. A value 0 ≤ j < 10⁶ is a cut with ρ = j/10⁶, using the predecessor cut of synarms.tex:73-82. A value of −3 splits k. Square roots are enclosed outward at 2⁻⁶⁰.

> **Note (2026-12-19, from `../lf66r` PROOF §3 "Exterior x"):** this section does not justify the clamp for poles 5/6 below the x-grid, and `clamp.py` checks R₄ only for x < 0. The missing argument is c23clamp.md:43-56, re-derived in lf66r; no number changes. The radial estimates are now P (lf66r Lemma 2).

**R8 clamp (P + E).** This uses c23clamp.md, re-typed. Write w = g − b, z = √(1+x²) − |x| and U = 1 + z². Then L = w + z for x > 0, and L = 1 + wz for x < 0. With these:

- A = L²/(2wz);
- H₄ = PwU²/(zL²);
- R₄ = H₄(1 + δ/A);
- R₅ = H₄(1+y²)/u · (1 + δ/(A + u)).

The clamp is valid if R₄ − Tx (for x > 0), R₄ (for x < 0) and R₅ (for x > 0, y ∈ [0, 1.2]) are decreasing in z on the tail boxes. Each is a quotient N/D, so this is N D′ − N′D > 0. That expression is affine in δ, so δ ∈ {0, 2} suffices.

`clamp.py` expands N D′ − N′D as an exact polynomial in (w, z, y). It then checks that every tensor Bernstein coefficient is > 0, bisecting (w, z) up to 9 times; one leaf sufficed in each of the 12 cases. A sanity check (z − .1 gives a negative coefficient) confirms that the Bernstein conversion behaves correctly.

## Ties

- **Deciding comparisons are all strict:**
  - Φ_hi < 0;
  - every row test L < R;
  - N − 8M > 0;
  - logged ratios > scale (the least is 1.000000004);
  - the a26turn ratios < .8.
- **Hypothesis-side inequalities** (bounds that are assumed rather than excluded) use weak comparisons, as they should.
- **The tie node y = .645 (a26)** belongs to both sides. Pole 5 at y ≥ .645 may be assigned (R5 is checked including y = .645), and the strip below it is closed at .645.
- **The a27 strips** share no node with the tie at y = .40: TIE = 400 is a strip end, and R5 is checked at y ≥ .40 inclusive.
- **The tightest margins** are R1 for a26 (4.46e-9) and the tail margin (9.68e-8). Both come from exact rational arithmetic, so they are strict.

## What remains

| Item | What is needed | Estimate |
|---|---|---|
| R10: c22low, e23bound, e25third, l22right, c17baseline, c26four/c27four | re-derive and re-run each preliminary theorem (several are their own box computations) | about 1 week |
| R11 | a written proof of the assignment, the masks, the (7, 4) transfer (synarms.tex:119-136) and combining the arms by convexity | about 1–2 days |
| The √z ≥ .24 box computations themselves | an independent kernel for 10⁶–10⁷ boxes per run, about 3·10⁷ boxes in total | weeks of work, then days of CPU time |
| a27angle / l26angle (s ≥ .50 after re-pivoting) | not looked at beyond the case tree | 2–3 days |
| The validity of a27's H\* as a minorant (angular and predecessor restrictions) | a written proof; only a sketch here | about 1 day |

## Archive citations (member:line; SHA-256 first 12 hex digits)

All members are in `proof-data.zip` unless marked otherwise. `logs/cite.log` has the full list.

| Member | SHA-256 | Used for |
|---|---|---|
| tmp/a27full.md | 4eb3941d0ba3 | case tree, lines 26-66 |
| tmp/a26domain.md | d2ba4f10bd56 | a26 range |
| tmp/a26main.py | 1b0b5d1dde5e | — |
| tmp/a26lines.py | fd1a753f15a5 | — |
| tmp/a25grid.py | 1b1d43f780b7 | — |
| tmp/a25ber.py | 9eb1bebc0b18 | — |
| tmp/a25tails.py | 120450f0331c | — |
| tmp/a26positive.py | be70111426e9 | — |
| tmp/a25clamp.py | cb560ecbe171 | — |
| tmp/c25tailcheck.py | dce5080d2b39 | — |
| tmp/a26replay.py | 70e49febb3e6 | — |
| tmp/a26turn.py | e9a06b904f78 | — |
| tmp/c25flip.md | c86e6ecb3a31 | — |
| tmp/a25flip.py | c1c61b5990cf | — |
| tmp/a25flip.json | c85bae0138a2 | — |
| tmp/c26lines.md | b56c3db67adf | — |
| tmp/e26ref.md | 52bdaf1258da | — |
| tmp/e26ref.py | e59e464ebe84 | — |
| tmp/a27domain.md | f25633c04ffa | — |
| tmp/a27main.py | cf36881428bb | — |
| tmp/a27lines.py | 7a0e3d02d5fe | — |
| tmp/a27support.py | 39de1a10d3a2 | — |
| tmp/a27support.json | 8db673d581af | — |
| tmp/a27replay.py | a55f25fcf1f1 | — |
| tmp/a27close.py | c6ee1f5fc69e | — |
| tmp/a27neg.json | 55160acdbf47 | — |
| tmp/e27scale.py | bf54589dddd9 | — |
| tmp/e27check.md | 498adf5350d8 | — |
| tmp/e27check.py | f38ea847c27d | — |
| tmp/e27upper.py | 3225308f4cba | — |
| tmp/e27upper.json | 57ae9b0a07f4 | — |
| tmp/a27flip.py | 3eb623a1025e | — |
| tmp/l23split.md | 5eaa05e1204f | — |
| tmp/l24broad.md | 4fade5620623 | — |
| tmp/l24next.md | c1baf947ccd8 | — |
| tmp/l24pos.md | ba6bf28491d2 | — |
| tmp/l26region.md | 5c9cf6c7d0f7 | — |
| tmp/l26pivot.md | b3d15aa34955 | — |
| tmp/l26cover.md | 7ecd589bf4ea | — |
| tmp/l26azwide.md | 8fce33cbbdf7 | — |
| tmp/l26short.md | d927419cd109 | — |
| tmp/l26eps57.md | 035c71e73f8e | — |
| tmp/c22low.md | ff73ceaab000 | — |
| tmp/c23clamp.md | 72752ab83aa0 | — |
| tmp/a16cross.py | 5327b67fb0c2 | rd() |
| article/synarms.tex (Lone_Facet_sources.zip) | b22b5015114b | lines 102-136, the six-and-six procedure |

No personal details from the archive are recorded here.
