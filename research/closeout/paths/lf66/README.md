# lf66: clean-room check of the 6+6 (T7719) records: the sc term, row validity, ties

Scope: the 741 terminal records of the Lone Facet archive's first 6+6 range (pivot 2,
.10 ≤ b₂ ≤ 1, √z = s ≤ .24): `tmp/a24neg<s>.json` (13 s-bands × 19 b-nodes × 3 k-nodes), with
their inputs `tmp/a24z<s>.npz`, `tmp/a24tailcert.json` and `tmp/a24pos.json` in `proof-data.zip`.
The archive was treated as untrusted data. Members were read with `zipfile` (npz with
`allow_pickle=False`); nothing from it was executed, imported or compiled. Every script here is
ours and was run as `python3 -IB SCRIPT ZIP ...` from /tmp.

Our convention throughout: boundary contact is unstable (links ≥ 1, i.e. weak comparisons
q·p ≥ |q|² in the tree), and the tie Φ = 0 is excluded (a record must be strictly negative).

Labels: **P** = derived here from the geometry (the derivation is written below), **E** = exact
computation by our own code (Fractions or outward-rounded integers), **A** = taken from the paper
or the archive without re-derivation.

## Verdicts

| Item | Verdict | Label |
|---|---|---|
| sc reproduced | **741/741** bit for bit (with n 741/741, g 741/741, Pareto count 741/741, worst entry (mask, j, x, y, jrow) 741/741) | E |
| All 741 records negative with our exact bound | **yes**: Φ_hi < 0 for 741/741; largest Φ_hi = −2.5728e-4 at (s-band [.23, .24], b = .10, k = 1.255), where the stored g + sc = −2568e-7 | E (quadrature lower bound P; the trial inequality and Theorem 6.1 A) |
| Validity of the stored m (m ≥ M) | checked: 468/468 rectangles of tmp/a24pos.json pass our exact replay (221 k-splits, 187 direct and 502 cap leaves) | P + E |
| R1 scale P(b), k ∈ [1, 1.255] | pass | P + E (upper k bound from the radius theorem: A) |
| R2 first-pole row; R2b second-pole row | pass; identity | P + E; P |
| R3 opposite-arm row 2.04 − .10t | pass (72 tests, slack ≥ .00146) | P + E |
| R4 third() chords | pass: 3,276 intervals, independent Bernstein test, no subdivision | P + E |
| R5 pole 5 at y ≥ .52 never the reference | pass | P + E |
| R6 tail certificates (a24tailcert) | pass: 18,720 endpoint tests, margin ≥ 6.38e-8 | P + E |
| R7 a24ber table check (poles 4, 5, 6) | pass: 6,194,760 integer comparisons on all 247 stored tables | E (meaning of the test A) |
| R8 fourth-angle clamp (a24clamp) | not re-run | A |
| R9 a24positive rational inequalities | pass (as above) | P + E |
| R10 domain tests (d₂ > .10, √z ≥ .24 excluded, radius theorem) | not re-run; the 13 × 19 × 3 parameter cover and the rectangle tiling are checked | A; cover E |
| R11 assignment and arm-combination logic | not re-derived; our re-implementation reproduces every stored number | A |
| R12 six_weights quadrature (cells, ranks, jumps, nodes) | rebuilt exactly; counts and identities match the authors' spec; all jumps > 0 | P + E |
| Ties | every deciding comparison is strict (Φ < 0); every geometric input uses weak comparisons; the only strictness used is at zero rows, where Lemma Z/W apply (all cutoffs ≤ 2.32 < 2.35741) | P (+ A for Lemma Z/W) |
| Scope | these 741 records are only the first 6+6 range (pivot 2, .10 ≤ b₂ ≤ 1, √z ≤ .24). The a26 (pivot 2, 1 ≤ b₂ ≤ 1.4) and a27 (pivot 3) records, the √z ≥ .24 part and the e24 companion integration are not covered here | — |

**Bottom line:** within its range, the 6+6 arm's records are reproduced exactly by our own code,
and each one has an exact upper bound Φ_hi < 0. The rows the records use are valid on every cell
by our own derivation for poles 1-3, the opposite-arm row, the tails and the positive budget (P + E).
For the pole-4/5/6 tables we have only an exact replay of the stored inequality (E), and the
clamp and preliminary domain tests remain A.

## 1. The sc term (goal 1)

### What a record is

A record is per arm and per node (s-band, b, k): (m, b-bound n, and a list of entries
(n₊, l₊, n₋, l₋)), all in units 10⁻⁷. Its score is

  Φ = max over entries [ F(n₊/m, l₊/m) + F(n₋/m, l₋/m) ] + G((n/m)^{1/3}),

with F(u,v) = 3 + 2u^{−1/3} − v^{2/3} and G(a) = (3/16)(2 − a)₊²(1 + 3/a² + 2/a³)². The stored
`g` is the integer upper bound of G, `sc` that of the max of the F-sums (a19fast.c `bound` with a
zero second list, so sc = x + y of the worst entry). Records of the two arms are combined
afterwards by convexity in the normalised record (synarms.tex 132-136, A); the per-arm records
are what is stored and what we check.

The entries are built (a24main.py:25-67 [6833cb78]) as follows; we re-implemented every step.

- Rows: 16 common rows (3 fixed rows and 13 chords of `third`) plus 3 rows per entry (pole 4,
  pole 5, one of 19 pole-6 chords); 1216 grid/tail points × 19 = 23,104 entries
  (`../lfread/proto66.py`, reused unchanged).
- For each mask (bit 1: pole 5 assigned to this sign, only for y > .52; bit 2: pole 6 assigned,
  only for the 17 time chords) and each j ∈ {0,1}: n_σ is the axial quadrature on [0, end of
  plan i] of the row minimum with unassigned rows dropped, and l_σ is the mixed-trial quadrature
  with unassigned rows in the reference form h + d t − R ℓ (R ≥ the reference intercept), where
  plan i = j + (mask >> 1). The tie row y = .52 is kept on both sides with ℓ-coefficient
  max(R, h).
- The four columns are (n, l) of (mask, j) and of (3 − mask, 1 − j), plus the transfer
  j·(−7, −4, +7, +4) (in units), then a Pareto reduction (minimal elements; the score is
  nonincreasing in all four, so this keeps the maximum).

### The six_weights partitions (`sixw.py`)

Our own exact construction of the three trial partitions from the written specification
(Lone_Facet_sources.zip `reproduction/replay/six_weights.md` [sha below]), with the archive's
algorithmic choices re-typed from tmp/a23weights.py [60d2f7ef] and tmp/a16weights.py:
the 25 sums of two single-arm lists plus the cutting row 2320 − 1000t − 2320ℓ, clipping of the
triangle (0,0), (2.44,0), (0,1), one cell per plane where it is minimal, cells ordered by
(b, h, a), cumulative masses of dμ = 24tℓ dt dℓ, rank weights w = (v^{3/2} − u^{3/2})/(v − u)
and the terminal weight 3√R/2 enclosed with isqrt at 2⁻¹⁰⁰, jump edges (each interior edge
twice, roof once), the n = 8 lattice fan from the first vertex of each cell, 25 Simpson
pieces per jump edge, 80 axial pieces. Everything is in Fractions.

| Plan | Cells | Jump edges (all > 0) | Axis end | Mixed nodes | Exact identities f = 1, t, ℓ; axial 4d³, 3d⁴ |
|---|---:|---:|---|---:|---|
| 0 | 5 | 8 | 58/25 | 509 | all hold |
| 1 | 8 | 12 | 58/25 | 669 | all hold |
| 2 | 4 | 5 | 3386297/1586407 | 337 | all hold |

These match the md's table (six_weights.md:81-85) and its identities (lines 49-56), which our
weights satisfy exactly within the √ enclosures (`logs/sixw_selfcheck.log`). Negative controls
(`ctl_sixw.py`, `logs/ctl_sixw.log`): ordering cells by decreasing b gives a nonpositive jump in
all three plans; a perturbed plane changes the packed rows; dropping the roof edges trips the
edge check.

Why the quadrature is a lower bound (P, given the paper's trial inequality, eq. (trial) and
(trial-parts), A):
1. The row minimum f is concave in (t, ℓ) (a minimum of affine rows).
2. Integrating (trial-parts) by parts in ℓ on each cell gives Σ_C w_C ∫_C 24t f +
   Σ_E Δw_E ∫_E 24tℓ f dt, with Δw = w_above − w_below on interior edges, 3√R/2 − w_top on the
   roof and zero at ℓ = 0. We check every Δw > 0 (exactly, with the enclosures).
3. On each lattice triangle the linear interpolant of f is ≤ f; the edge-midpoint rule
   integrates 24t × (affine) exactly (degree 2). On each edge piece Simpson integrates
   24tℓ × (affine) exactly (cubic). The axial rule is Simpson for 12t² × (affine). All weights
   are positive, so the quadrature of the interpolant is ≤ the integral of f.
4. Packing: (⌊Sw_lo⌋, ⌊Stw_lo⌋, ⌈Stw_hi⌉, ⌈Sℓw_hi⌉) with S = 10¹⁰; the h-coefficient is > 0 and
   the ℓ-coefficient ≥ 0 (asserted for every row), the t column is chosen by the sign of d, so
   every node value is ≤ S·w·row(node) for each row, hence min ≤ S·w·f(node). The sum is exact
   (Python integers) and floored to 10⁻⁷.

### Results

`rec66.py` (one job at a time; `logs/rec66_all.jsonl`, one JSON line per record;
`logs/records66.tsv`, the per-record table; `logs/summ66.log`):

| Check | Result |
|---|---|
| b-bound n (axial, 2.13, all rows) | 741/741 equal to the stored n |
| Pareto front size | 741/741 equal to the stored count (123,922 entries in total) |
| sc (archive-style integer F bounds, re-implemented from a19fast.c) | **741/741 equal to the stored sc** |
| worst entry (mask, j, x, y, jrow) | 741/741 equal to the stored one |
| g = ⌈10⁷ G_hi(root_lo(n/m))⌉ | 741/741 equal to the stored g |
| exact Φ_hi = max over the front of lflib.score_hi pieces (F_hi(n₊/m, l₊/m) + F_hi(n₋/m, l₋/m) + G_hi(root_lo(n/m, 3))) | **741/741 negative**; the maximizing entry is the archive's worst entry in 741/741 |
| largest Φ_hi | −2.5728296e-4 at (s-band [.23, .24], b = .10, k = 1.255) (stored g + sc = −2568e-7, the stored maximum) |
| Φ_hi − (g + sc)/10⁷ | between −6.67e-7 and −1.09e-7 (the exact bound is slightly below the integer one) |

No record has Φ_hi ≥ 0, so there is nothing to report in full. Every per-record value
(stored sc, our sc, exact Φ_hi as a fraction and as a float, the sign) is in
`logs/records66.tsv`.

Implementation notes. The first 151 records (`logs/rec66_all_part1.log`) were computed with the plain integrator, the rest
with `integrate19`, which forms min(common, pole 4, pole 5) once per grid point (an assertion
checks that these rows coincide within each group of 19). The run was stopped and resumed
twice (once to switch to the faster integrator, once after a background time limit); finished
records are skipped by key, and the 741 keys are distinct. `--slow` on 6 records of bands
.145 and .23 gives identical output (`logs/rec66_slowcheck_cmp.log`). Node values are checked
to fit in int64 (|row| < 5·10⁷ and the maximal column sum < 2⁶²/5·10⁷); sums are exact Python integers.

Negative controls: raising m by 2% makes every tested record positive (Φ_hi ≈ +.119;
`logs/rec66_ctl_m.log`); shifting one trial plane by .02 (a wrong partition) changes sc and
the Pareto counts in all 6 tested records and makes them positive (`logs/rec66_ctl_plan.log`).

### Validity of m

Theorem 6.1 needs m ≥ M for the arm, M = 12∫₀¹ x² W(x,0) dx (the arm's share of the positive
axial moment; x ≤ 1 because e·J = 1). The stored m is a float bisection minus 4,000
(a24main.py:68-78), i.e. only a choice; nothing in the record proves it. Validity is
established separately, on every (b, k) rectangle and s-band, by the positive budget
tmp/a24pos.json against the stored corner m. The stored data do let us check this, and we did:
`pos66.py` replays all 468 rectangles exactly (item R9 below: P + E).

## 2. Row validity (goal 2)

The frame (lflib's 6+6 frame; a24domain.md §1; c24replay.md): root e, |e| = 1, root intercept 1;
for each arm the second pole is q₂ = r(be + v)/g with g = √(1+b²), b = cot θ₂ ∈ [.10, 1],
v = cD + sw ⊥ e, c = √(1 − s²), s ≤ .24 (D points to the arm's own side, w ⊥ e, D);
J = e + βsw with β = .36, K = D (τ = 0). A pole q bounds the arm's end at x = −t by the
ordinate (1 + t q·J)/(q·D); a row h₀ + d t is valid for q if q·(−tJ + hD) ≤ 1 for every h below
it, i.e. if the row is ≤ the ordinate. Every row of a record must be valid for every body
in the record's (s-band, b-interval, k-interval) cell after the bilinear interpolation of the
corner rows (Lemma records, A). k := g/(P(b) r).

| Item | What it bounds | Label | Check (ours) | Result |
|---|---|---|---|---|
| R1 | scale P(b) and k ∈ [1, 1.255] | P + E; upper k bound A | `fixed66.py` | pass (19 nodes, slack ≥ 1.2e-7) |
| R2 | first-pole row 1.99 + .70t | P + E | `fixed66.py` | pass |
| R2b | second-pole row kP + bt | P | none needed | exact identity, see below |
| R3 | opposite-arm row 2.04 − .10t (poles 2-6 of the other arm) | P + E | `fixed66.py` | pass (72 tests) |
| R4 | third-pole chords (13 per band) | P + E (independent Bernstein test) | `fixed66.py` | pass (3,276 intervals) |
| R5 | pole 5 with y ≥ .52 never the reference (licenses its assignment) | P + E | `fixed66.py` | pass |
| R6 | front/rear tails of poles 5, 6 (y ≤ 0, y ≥ 1.2) | P + E | `tail66.py` | pass (18,720 + 7,904 tests) |
| R7 | pole-4/5/6 tables on the 38 × 30 grid (a24ber) | E (inequality); A (its geometric meaning and the x, y interpolation losses) | `ber66.py` | pass (6,194,760 tests) |
| R8 | fourth cotangent outside [−.45, 1.55] (a24clamp) | A | not re-run | — |
| R9 | positive budget m ≥ M (a24positive) | P + E | `pos66.py` | pass (468 rectangles) |
| R10 | domain: d₂ > .10 (c22low), √z ≥ .24 excluded (l23split), g/r < 1.25H (e23bound) | A | not re-run | — |
| R10b | parameter cover: 13 s-bands tile [0, .24], B × K tile [.10, 1] × [1, 1.255]; the 468 rectangles' corner m are the records' m | E | `pos66.py` asserts; ../lfread/a24poscheck.py | pass |
| R11 | assignment logic: which rows are assignable, masks, reflection, the (7,4) transfer, combining the two arms by convexity | A (paper); our re-implementation reproduces every number | `rec66.py` | — |
| R12 | quadrature rule (six_weights) | P (lower bound) + E (construction, jumps > 0, identities) given the trial inequality (A) | `sixw.py`, `ctl_sixw.py` | pass |

### R1 scale and k (P + E)

H(b) = 2g²/(g + b) = 2(1 + b²)(g − b) since g² − b² = 1. Then H′ = (g − b)(4b − 2g) and
H″ = 6(g − b)²/g ∈ (0, 6) on [.1, 1] (g − b ≤ 1 ≤ g). The node values P = `scale(b)` satisfy
.001876 ≤ H − P ≤ .001878 at all 19 nodes (exact, √ enclosed at 2⁻⁶⁴; smallest slack 1.2e-7);
P is affine between nodes and the chord of H exceeds H by at most 6(.05)²/8 = .001875, so
P < H ≤ P + .001878 on [.1, 1]; also P ≥ 1.535 and 1.25(P + .001878) < 1.255P.
Lower bound k ≥ 1: q₂·q₁ ≥ r² and q₁ in the ball on [0, e] (from q₁·e ≥ |q₁|²) give
r² ≤ r n·q₁ ≤ r(1 + n·e)/2, so r ≤ (1 + b/g)/2 and g/r ≥ 2g²/(g + b) = H > P. Upper bound:
g/r < 1.25H is the radius theorem (e23bound.md, A), then k < 1.25(P + .001878)/P < 1.255.

### R2 first pole (P + E)

q₁ = (e + p)/2 with |p| ≤ 1 (weak comparison). For X = −tJ + hD:
q₁·X ≤ (−t + |X|)/2 and |X|² = t²(1 + β²s²) + h². So q₁·X ≤ 1 iff h² ≤ 4 + 4t − β²s²t², whose
root is concave in t; a line below it at t = 0 and t = 2.32 (with s = .24 worst) is below it on
[0, 2.32]. Checked exactly. The same holds for the other arm's first pole.

### R2b second pole (P)

q₂·J = r(b + βs²)/g, q₂·D = rc/g, so the ordinate is (g/r + t(b + βs²))/c ≥ kP + bt for t ≥ 0
(c ≤ 1, numerator > 0). kP(b) + bt is bilinear in (b, k) on each cell, so it equals its own
bilinear interpolation; the integer row (k·P//1000, b·1000) is rounded down.

### R3 opposite-arm row (P + E)

For the arm's poles q_j, j = 2..6, the angular envelope after the pivot gives
q·V ≤ r|V| C_{j−1}(n·V̂) (weak comparisons, Lemma 2.3/lem:cos, A as in item 51/53), and
C_1 ≤ C_2 ≤ … ≤ C_5 (k log cos(θ/k) increases in k because log cos(u)/u decreases; C₁ = c₊ ≤
(1 + c)/2 = C₂). C₅ is concave on [−1, 1]: with v = T₅(z), z ∈ (cos π/5, 1],
dC₅/dv = z⁴/(16z⁴ − 12z² + 1) and its z-derivative is 4z³(1 − 6z²)/(…)² < 0 while dv/dz > 0. So
the tangent A + d·v at v = T₅(z) (z > .81) is a global upper bound. With X = −tJ − hD (the other
end), |X| g C₅(n·X̂) ≤ A g|X| + d(−bt − βs²t − hc), and r = g/(kP) ≤ g/P, so the row is valid if
A g √(h² + t²(1 + β²s²)) + d(−bt − βs²t − hc) < P. The s-dependence is convex in s², so the
endpoints s = 0, .24 suffice, and √(1 − .24²) ≥ 1 − .24²/1.97 gives the archive's form. The left
side is convex in b and P is affine, so the b-interval endpoints suffice; t = 0, 2.32 suffice
because the row is linear and the exact bound is concave in t. Our check recomputes A and d
from the stored tangent points z (a24lines.py:17 [c9eabefb]) and verifies concavity of the
branch; smallest slack .00146.

### R4 third pole (P + E)

q₃·q₂ ≥ |q₃|² puts q₃ in the ball on [0, q₂], so q₃·X ≤ (q₂·X + r|X|)/2. With X = −tJ + hD the
condition q₃·X ≤ 1 reads hc − t(b + βs²) + g√(h² + E_s t²) ≤ 2g/r = 2kP (E_s = 1 + β²s²).
Writing h = k h′, t = k t′ this is the k = 1 condition at (t′, h′), so the ordinate is
≥ k h₁(t/k), where h₁ is the k = 1 bound. h₁ is concave (the feasible set is convex), so the
chord of lower knot values on [Z_i, Z_{i+1}] (Z = 0, .1, …, 2.32) is below h₁ on that interval
and the minimum over all chords is ≤ h₁ on [0, 2.32] ⊇ [0, t/k]; the row k·a + d·t is then
≤ k h₁(t/k). For the cell: the worst s is s₀ in hc (h > 0) and in −t(b + βs²), s₁ in E_s. We
check, for every band, knot and b-interval, with h(b) the affine interpolation of the knot
heights (proto66.third, our code), that A(b) = 2P(b) + (b + βs₀²)t − Ch(b) > 0 and that all 5
Bernstein coefficients of A² − (1 + b²)(h² + E t²) are > 0 (C ≥ √(1 − s₀²)). This does not use the
archive's own interpolation-gap rule. 3,276 intervals pass with no subdivision (smallest
Bernstein coefficient 9.4e-5), matching c24replay.md:66.

### R5 fifth pole at y ≥ .52 (P + E)

For the fifth direction u = (−ye + v′)/√(1 + y²), the three turns after the pivot give
|q₅| ≤ r C₃(n·u) ≤ r C₃((1 − by)/(g√(1 + y²))) (C₃ nondecreasing), and q₅·D ≤ |q₅|/√(1 + y²). If
g C₃(·) < .97√(1 + y²), the fifth intercept 1/(q₅·D) exceeds kP/.97 > kP/c, the second pole's
intercept, so pole 5 cannot be the reference and may be assigned. The argument of C₃ decreases
in y ((1 − by)/√(1 + y²) has derivative −(b + y)/(…)^{3/2}), so y = .52 suffices; the left side is
convex in b (sup over intervening unit vectors of products of positive parts of linear forms in
be + v), so b = .10, 1 suffice; a tangent point z with T₃(z) above the argument gives C₃ ≤ z³.
Both exact tests pass. The archive applies this only for y > .52 and keeps the node y = .52 on
both sides (a24main.py:37-42), which is what the cell [.49, .52] needs.

### R6 tails (P + E)

For y ≤ 0 (front) and y ≥ 1.2 (rear), with u the fifth direction, Z = −tJ + hD = −te + Y and
λ = k: λ|q₅| ≤ g C₃(n·u)/P (three turns), C₃ ≤ A + D₀x globally (tangent at T₃(z), z ∈ (1/2, 1),
C₃ concave there; D₀ = z²/(4z² − 1), A = 2zD₀), and 2q₆·Z ≤ q₅·Z + |q₅||Z| (diameter ball). It
suffices that [Ag + D₀(be + v₂)·u][u·Z + (m − 1)|Z|] < mP (m = 1: pole 5, m = 2: pole 6); if the
second factor is ≤ 0 the pole does not cut. AM-GM with any μ > 0 gives the test
Ag + (m − 1)μ|Z| + [(μt − D₀b)y + |D₀v₂ + μY|]/√(1 + y²) < 2√(μmP). Expanding,
|D₀v₂ + μY|² = (D₀ + μh)² + s²((μv)² − 2D₀μv − 2D₀μh/(1 + c)), v = βt (exact). Its maximum over
s is at an endpoint (for h ≥ 0 it is nonincreasing in s² when μv² ≤ D₀(2v + h), which we check;
for h < 0 it is convex). The maximum over y ≤ 0 is |(min(a,0), d)|; over y ≥ 1.2 any Lagrange
multiplier λ ≥ 0 for 5u − 6v ≥ 0 gives the bound |(a + 5λ, d − 6λ)|. The left side is convex in
(b, h) and 2√(μmP) concave in b, so each (z, μ) pair is checked at both ends of its b-interval
with the stored node heights. Our check: 18,720 endpoint tests and 7,904 knot-concavity tests
pass; smallest margin 6.38e-8, equal to c24replay.md:102-103 (63807122647e-18).

### R7 pole-4/5/6 tables (E; A)

`ber66.py` rebuilds the radial lower bounds h, H (with their integer Bernstein interpolation
losses) and the offsets o, p from scale(b) and the grids, requires the stored columns 0, 1 to
equal o, p, and replays the integer test
(m − 1)√((1 + u²)(t² + y² + (βt)²s₁²)) + √((y + O)² + max_s s²f) < mA + O − ut − loss
(squared exactly) for every ordinate: 2 times for pole 4, 2 for pole 5 and 18 for pole 6
(with the neighbour loss in y) at all 38 × 30 nodes of all 247 tables. This is the same shape
as the R6 conic estimate (O plays D₀, the grid cotangent u is the fixed direction), but we did
not derive the choice of h, H and the x, y interpolation losses from the geometry, so the
meaning of the test is A.

### R9 positive budget m ≥ M (P + E)

On the arm's end at x ∈ [0, 1] the second pole gives y ≤ y₂(x) = (kP − (b + βs²)x)/c > 0. With
only this row, 12∫₀¹ x²y₂ = (4kP − 3(b + βs²))/c. This increases with s² because its z-derivative
has the sign of N/2 − 3β(1 − z) with N = 4kP − 3b − 3βz > 6β − 3βz (from 4P > 3b + 6β, asserted).
So s = s₁ is the worst case. The bound is bilinear in (b, k) on the rectangle and m is the
bilinear interpolation of the corner m, so the 4 corners suffice (`direct` leaves).
Otherwise (`cap` leaves) the first pole is used on [ρ, 1]: q₁ = (e + p)/2 with |p| ≤ 1 and
p·n ≥ τ = 2g/(kP) − b/g (from q₂·q₁ ≥ |q₂|²); the min of p·D over {|p| ≤ 1, p·n ≥ τ} is
τw − √((1 − τ²)(1 − w²)) with w = n·D = c/g, and > .101 is checked, so y₁ ≥ 0 and q₁·D > 0. A
linear y₁ integrates against 12x² on [ρ, 1] to 4(1 − ρ³)y₁(f) with f the centroid. If
q₁·(fJ + yD) ≥ 1 then y ≥ y₁(f). Sufficient: |fJ + yD − Lgn| ≤ f − 2 + Lgτ for a multiplier
L > 0 (from p·X ≥ Lgτ − |X − Lgn|), i.e. y = Lc − √(V² − U² − W²) with U = f − Lb,
W = s(L − βf), V = LV₀ + f − 2, where V₀ = 2Q(b)/k − b ≤ gτ (Q the midpoint tangent of the convex
(1 + b²)/P(b)). Over s, −√(V² − U² − s²W′) is convex in s² and L√(1 − s²) is concave, with chord
error ≤ (Δs²)²/(32(1 − s²)^{3/2}) ≤ (Δs²)²/28. The bound is convex in b (negative Lorentz norm of
affine data) and is Ck + B(1/k) in k with B convex in 1/k. Multiplying by k, the endpoint and
middle Bernstein conditions of the quadratic k(m − Ck − B̃) are exactly the archive's tests.
`pos66.py` replays the stored cover tree exactly: 468 rectangles, 221 k-splits, 187 direct and
502 cap leaves, all pass (the counts of a24domain.md:68). Negative control: lowering every
corner m by 1% fails 196 of 468 rectangles.

### Completeness of the row list

A record must contain a valid row for every pole that can cut the arm's end. The 13 poles are:
this arm's poles 1 (R2), 2 (R2b), 3 (R4), and 4, 5, 6 (R7 tables, R6 tails, R8 clamp, with the R5
assignment licence); the other arm's pole 1 (R2) and poles 2-6 (R3); and the root, which is a
zero row (τ = 0). Extra rows only lower the minimum, so rows for poles that do not cut this end
are harmless.

### Negative controls

Each control is a perturbed input that must fail:
- `pos66.py --perturb` (every corner m − 1%): 196/468 rectangles fail;
- `fixed66.py --perturb` (rows R2, R3 and the third() heights + 1%): both R2 tests and every R4
  interval fail, and the R3 minimum slack becomes −.0054;
- `tail66.py --perturb` (tail heights + 2%): 18,716/18,720 fail;
- `ber66.py 0 --perturb` (pole-6 ordinates + 2·10⁻³): 389,880/476,520 fail;
- `ctl_sixw.py` and `rec66.py --perturb / --perturb-plan`: see §1.


## 3. Ties (goal 3)

**Comparisons that decide an exclusion (all strict).** In our code the only deciding comparison
is Φ_hi < 0 per record (`rec66.py`; the tie Φ = 0 counts as a failure), matching the archive's
`assert g+sc<0` (a24main.py:112) and a24replay.py:17. Everything else is a hypothesis-side
check, where a weak or strict form is equally valid:
- row validity tests (R2-R7): strict `<` on q·X ≤ 1 (strict is stronger than needed);
- the positive budget (R9): `≤` for "bound ≤ m" (M ≤ m is all Theorem 6.1 needs), strict `>`
  for the first-pole precondition p·D > .101;
- quadrature: jumps Δw > 0 and node weights > 0 (positivity is what the lower bound needs;
  zero would also be valid);
- the Pareto reduction keeps minimal entries with weak dominance (an equal entry has equal
  score);
- the fifth-pole non-reference test (R5) is strict, so no tie between pole 5 and the pivot
  intercept can occur for y ≥ .52; the node y = .52 itself is kept on both sides.

**No step assumes strict monostability.** Every geometric input used above comes from a weak
comparison q·p ≥ |q|² (closed balls on [0, p], p·n ≥ τ, r ≤ (1 + d)/2) or from the angular
envelope C_k, which item 51 and nonstrict13 (STRICT_core.md) confirm under weak links. The
paper's statement assumes strict comparisons and general position (synarms.tex:8-11); the only
place this is used is the zero rows:
- the root row (q·K = 0 exactly, τ = 0) is the parallel-facet case with strict margin
  1 + t ≥ 1 and the cutoff t ≤ 2.32(1 − ℓ) on the mixed trial. Our weights assert
  t + 2.32ℓ ≤ 2.32 at every node, and every axial end used is ≤ 2.32 (58/25, 3386297/1586407 ≈
  2.135, 2.13);
- other zero rows (q·D = 0 for a pole 2-6) are the case Lemma Z/W of nonstrict13 replace: the
  6+6 wall times are ≥ 2.35741 (poles 3-6 after pivot 2), strictly above every cutoff above, so
  Lemma Z applies to these records unchanged (A as in audit record item 53).
No other stored step we re-implemented needs strictness. Not re-checked for ties here: the
stored steps we did not re-run (R7's geometric meaning, R8, R10).


## What remains

1. **The other 6+6 ranges.** Pivot 2 with 1 ≤ b₂ ≤ 1.4 (tmp/a26*, e26*) and pivot 3 with
   −.02 ≤ b₃ ≤ 1.3 (tmp/a27*, e27*), plus the √z ≥ .24 exclusions (l23split, l26*). The a26 data
   have the same layout (a26neg<s>.json, a25z<s>.npz, a25tailcert.json, a26pos.json), so
   `rec66.py`, `ber66.py`, `tail66.py` and `pos66.py` should port with new grids and rows:
   about 1-2 days. a27 has a different structure (a27support.json, a27ledger.json): about 3-5 days.
2. **R7 meaning.** Derive the pole-4/5/6 table test from the geometry: the choice of the radial
   bounds h, H, the offsets o, p, the Bernstein losses for interpolation in the fourth and fifth
   cotangents, and the pole-6 neighbour loss (c23replay.md, a23domain.md). About 3-5 days.
3. **R8 clamp** (a24clamp, c24clamptest, c23clamp.md): re-derive the exterior reduction for
   x ∉ [−.45, 1.55] and replay its six Bernstein certificates. About 1-2 days.
4. **R10 preliminary tests**: c22low (d₂ > .10), e23bound (radius theorem, the upper k bound),
   l23split (√z ≥ .24). About 1 week together.
5. **R11 assignment logic**: an independent written proof that the masks, the reference chords
   (jrow 17, 18), the (7, 4) transfer and the convexity combination of the two arms cover every
   simultaneous assignment (synarms.tex 119-136). About 1-2 days.
6. **Second integration** (e24quad, companion grid 10, 32, 100, no Pareto reduction): an optional
   cross-check of the first. `sixw.weights(m, n=10, l=32)` and the axial r = 100 already exist; the
   e24 driver's own rounding (10⁸, 10¹²) would need re-typing. About 1 day.

Total for a complete clean-room 6+6 arm: about 3-4 weeks beyond this folder.

## Files

All scripts are ours. Run from /tmp with `OMP/OPENBLAS/MKL_NUM_THREADS=1`.

| File | What it does | Command (Z = proof-data.zip, P = ../) | Time |
|---|---|---|---|
| `sixw.py` | exact six_weights partitions, node weights, packing, self-checks (library) | imported | < 1 s |
| `ctl_sixw.py` | negative controls for sixw | `python3 -IB ctl_sixw.py P/lf66` | 2 s |
| `rec66.py` | rebuilds every record: n, n_σ, l_σ, Pareto front, sc, g, exact Φ_hi | `python3 -IB rec66.py Z P/lonefacet_reproof P/lfread OUT.jsonl [s ...] [--first N] [--slow] [--perturb] [--perturb-plan]` | about 3-8 s per record (about 45 min alone; longer on a loaded machine) |
| `summ66.py` | the verdict counts and `records66.tsv` | `python3 -IB summ66.py logs/rec66_all.jsonl logs/records66.tsv` | 1 s |
| `pos66.py` | R9: positive budget replay | `python3 -IB pos66.py Z [--perturb]` | 1 s |
| `fixed66.py` | R1-R5 | `python3 -IB fixed66.py P/lfread [--perturb]` | 2 s (control: about 2 min) |
| `tail66.py` | R6 | `python3 -IB tail66.py Z [--perturb]` | 3 s |
| `ber66.py` | R7 | `python3 -IB ber66.py Z P/lfread [s ...] [--perturb]` | 20 s |
| `logs/` | the output of every run above, including the controls (`*_perturb.log`, `rec66_ctl_*`) | | |
| `SHA256SUMS` | digests of every file here | | |

Archive members cited (SHA-256 prefixes): a24main.py 6833cb78, a23weights.py 60d2f7ef,
a16weights.py 6bf019a7, a16small.py ff7ca035, a19fast.c 790d066f, a24lines.py c9eabefb,
a24grid.py dcaeb1fa, a24ber.py 64f6d88d, a24tails.py 0ef75640, a24positive.py d2c67690,
a24pos.json e547b923, a24tailcert.json 26465d3b, a24domain.md bfe0efc1, c24replay.md 8e1cc151,
c24tailcheck.py d62d2151, c23tails.md f00a6396, a24clamp.py dcaafac4, a24replay.py 3f6dd395
(all in proof-data.zip, under tmp/); in Lone_Facet_sources.zip: reproduction/replay/six_weights.md
9ca688ac, article/volume.tex 4f1e8790, article/synarms.tex b22b5015.

Reused (unchanged) from our own folders: `../lfread/proto66.py` (rows, entries, third),
`../lonefacet_reproof/lflib.py` (score_hi pieces F_hi, G_hi, root_lo; G_hi(1) = 27/4 checked).
