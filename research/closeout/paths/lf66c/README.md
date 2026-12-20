# lf66c: the remaining 6+6 "A" items of tree T7719 — R10, R11, a27angle/l26angle, H\*

This folder continues `../lf66` and `../lf66b`. It takes the items those READMEs still list as A
(taken on trust) and either moves them to P / P + E or says exactly what is still open.

Labels as in `../lf66b/README.md`: **E** = exact computation by our own code; **P** = derivation by
hand (here or in `../lf66`, `../lf66b`); **A** = taken on trust from the authors.
Convention: boundary contact counts as unstable (links ≥ 1; ties excluded). See "Ties" below.

## Verdict table

| Item | Verdict | Certificate change? | Where |
|---|---|---|---|
| **R11** assignment, plans, (7,4) transfer, combination of the two arms (all three ranges and mixed pairs) | **P** (given Theorem 6.1, A) + E (`r11check.py`, 16/16 global assignments) | none | §R11 |
| **H\*** validity of the a27 scale minorant (H\*″ = 4/(3g³z⁵)) | **P + E** | none (lf66b's sketch has a junction subtlety at knot .74; the corrected argument uses the same numbers) | §H\* |
| **a27angle = l26angle** (γ < −1/2 when a third pole is a pivot; the s ≥ .50 part) | **P + E**, conditional on the R10 radius inputs r₂/G₂ > .8 (e23bound) and r₃/G₃ > .8 (e25third) | none | §a27angle |
| **R10 c17baseline** (max ρ₂ > 833334/10⁶) | **P + E** — both modes re-run with our own kernel and closed | none | §R10.1 |
| **R10 c26four / c27four, lower endpoints** (b₂ ≥ 1.3 ⇒ b₃ > −.2, −.064; b₂ ≥ 1.4 ⇒ b₃ > −.017) | **P + E** (given e25third for c27four) | none | §R10.2 |
| R10 c26four / c27four, upper end (u₂ ≥ .7926 ⇒ u₃ < .7926) | analytic set-up read; box cover **A** | — | §R10.2 |
| **R10 e23bound** (2r/(1+u) > 4/5 on both arms) | reductions **P**; mode 5 cover **P + E** (our kernel, no first-pole correction, PASS 562,027 nodes); mode 2 cover **sampled** (120/120 random sub-boxes close), full cover still **A** | none | §R10.3 |
| R10 c22low (u₂ > 1/10 on each arm) | analytic part (1)–(2) **P**; box cover **A** | — | §R10.4 |
| R10 e25third (cot θ₂ ≥ 1.2 ⇒ r₃ > .8 G₃(u₃)) | inequality (1) **P**; box cover **A** | — | §R10.4 |
| R10 l22right (v₂ᴬ·v₂ᴮ < 0) | statement and support bound (1) read; box cover **A** | — | §R10.4 |
| R10 dependencies (e17prefix, c17high, c17both, c17angles, c18proof, a17joint, l22quarter) | **A** (statements read only) | — | §Remaining |
| Item 5: independent kernel for the √z ≥ .24 box runs (l23split, l24broad, l26\*) | **not done**; the archive stores only band-level rows (no per-box records), so only random-box sampling would be possible | — | §Remaining |

No GAP was found. Every negative control failed as required; two of them (c17base, e23b) fail by node budget rather than at a narrow box (§Controls).

**How the archive was handled.** The archive is untrusted third-party data. Members were read only
as data with Python's `zipfile` (`show.py` prints a member with line numbers and its SHA-256
prefix). Nothing from it was executed, imported, compiled or built. All our scripts live in this
folder and were run as `python3 -IB script args` from `/tmp`, with OMP/OPENBLAS/MKL_NUM_THREADS=1 and
one CPU-heavy job at a time. Citations are `member:line [SHA-256 prefix]`; members are in
`proof-data.zip` (prefix `tmp/`) or `Lone_Facet_sources.zip` (prefix `article/`).

## Files

| File | Purpose |
|---|---|
| `show.py` | print an archive member with line numbers and SHA-256 prefix (read-only) |
| `tpk.py` | our exact two-pivot kernel library (integers at scale 2⁴⁰, outward rounding, Chebyshev G tables, meridian test with opposite cut, 3-D volume test, bisection cover) |
| `r11check.py` | R11: exhaustive check of the 16 global assignments |
| `hstar27.py` | H\*: high-precision and exact checks (imports `../lf66b/geo27.py`, unmodified) |
| `a27ang.py` | a27angle / l26angle cover |
| `c17base.py` | c17baseline cover (modes 0 and 1) |
| `e23b.py` | e23bound covers (mode 2 sampled, mode 5) |
| `r10exact.py` | exact elementary inequalities of c26four, c27four, e23bound, and the a27 box ranges |
| `logs/` | all run logs (each ends with `rc=`) |
| `SHA256SUMS` | checksums of everything above |

## Kernel (`tpk.py`) — what each exclusion test proves

Notation: root e; a pivot is a pole p = r n, n = d e + w a (w = √(1−d²), a ⊥ e unit), at depth j
(index 2 or 3). G_k(c) = cos^k(arccos(c)/k), concave and increasing on [−1, 1].

* **Support bound (item 51, P).** Every pole of the pivot's arm from the pivot on has support
  q·Y ≤ r|Y| G_{7−j}(n·Y/|Y|) (spherical triangle inequality + concavity of log cos over the ≤ 6−j
  remaining turns, zero turns allowed). Every earlier pole q and the root satisfy q·e ≥ |q|²/κ', i.e.
  lie in the ball with diameter [0, κe], when r_i/d_i ≤ κ; then q·Y ≤ (κ/2)(e·Y + |Y|).
  κ = 1 for second-pole pivots (q₁·e ≥ |q₁|²); for a third-pole pivot κ = (1 + 1/d₂)/2 bounds
  r₂/d₂ from r₂ ≤ G₂(d₂) = (1 + d₂)/2. The bound H(Y) is the max of the three, and λ = 1/H(Y) puts
  λY in the body (H(Y) ≥ 1/8 by the cap λ ≤ 8; any λ ≤ 1/H is valid).
  n·Y is bounded above on the cosine interval by an exact arc maximum (`Arc.up`); G is bounded above
  by bisection on Chebyshev polynomials (T_k(t) = c), exact integers.
* **Axial test (Minkowski–Radon, P).** For a body with centroid 0, the negative axial ray leaves the
  body by distance 3, so some pole has −q·e ≥ 1/3. Poles before a pivot have positive axial
  component, so the box is excluded if every pivot has 3 r G_{7−j}(−d) < 1 (strict).
* **Meridian test (P; c17baseline.md:41-118 [c12e2211]).** In the plane spanned by e and a, put
  F(x, y) = x + t y. The section quotient (Lemma 5.2, P in `../../centring_ineq`) gives
  N = 12∫F₋² ≤ 8M = 96∫F₊² over the section. M is bounded above by the region cut out by the root
  (x ≤ 1) and the pivot half-plane: M ≤ (1+T)(h + 1/t)(1 + th)², h = (1/r − d)/w,
  T = t/(r(w − td)) (requires w > td). If γ < 0 the other pivot (coordinates (P, −B) in this
  plane, P = R f, B = −R z γ) removes the triangle f(P, B)/t with
  f(P, B) = (tP + B − t)₊⁴ / ((tP + B)B³), nondecreasing in P ≤ 1 and B ≥ 0 (∂/∂P and ∂/∂B checked
  by hand); lower bounds of P and B are inserted. N is bounded below by the fan of triangles
  (0, λ_iP_i, λ_{i+1}P_{i+1}) inside the body:
  N ≥ Σ |det(λ_iP_i, λ_{i+1}P_{i+1})| (m_i² + m_im_{i+1} + m_{i+1}²), m = −F(λP) ≥ 0 (exact for a
  linear F on a triangle with vertex at 0; dropping triangles where some m < 0 only lowers N).
  The fan is the rational half circle P_u = (−(N²−u²), 2Nu), |P_u| = N² + u², extended past (0, −1).
  The box is excluded if N > 8M strictly for some tilt t.
* **Volume test (P; a27angle.md:24-30 [163e4a1c]).** With T = (e + p + q)·X and
  Δ = rRwz√(1−γ²) > 0, the simplex cut out by the root and the two pivot planes gives
  24∫T₊ ≤ 81/Δ; the tetrahedra (0, λY_i, λY_j, λY_k) over the triangulated cube surface |Y|∞ = Z lie
  in the body and are disjoint, and Jensen over each tetrahedron gives
  24∫T₋ ≥ Σ |det(Y_i, Y_j, Y_k)| λ_iλ_jλ_k (Σm)₊. Centroid zero means ∫T₊ = ∫T₋, so
  (lower bound of 24∫T₋)·(lower bound of Δ) > 81 excludes the box (strict).
* **Cover.** Depth-first bisection of the closed box at the midpoint of the widest weighted side;
  both closed halves are kept; a box narrower than 10⁻⁷ in every side, or the node budget, fails the
  run. Every passing run asserts nodes + 1 = 2·leaves.

Arithmetic: Python integers at S = 2⁴⁰ with every rounding outward (lower bounds floored, upper
bounds ceiled), integer square roots, no floating point in any deciding comparison. The kernel was
checked against a float model (meridian test at a corner: N 157.04 vs float 157.23; volume test
total 788.15 vs float 788.20; ours is always the smaller, as it must be).

## R11

Archive members: `tmp/a24main.py:32-66` [6833cb78], `tmp/a26main.py:32-66` [1b0b5d1d],
`tmp/a27main.py:32-64` [cf368814] (the same code in all three ranges, except the pole-5 threshold),
`tmp/a22separate.md:45-64` [a91319f3], `tmp/a23domain.md:90-110` [7af98e1c],
`tmp/a27domain.md:85` [f25633c0], `article/synarms.tex:119-136` [b22b5015],
`article/volume.tex:67-101, 277-315` [4f1e8790] (Lone_Facet_sources.zip).

**What is taken from the paper (A).** Theorem 6.1 (`thm:coupling`, volume.tex:79-90) for one
*fixed* simultaneous assignment σ: for m ≥ M, 0 < b ≤ N (all rows), 0 < n_σ ≤ N_σ
(eq. relax-axis) and 0 ≤ l_σ ≤ (L₁ + L₂)₊ (any trial, eq. trial), the score
Σ_σ F(n_σ/m, l_σ/m) + G((b/m)^{1/3}) is ≥ 0. Its proof (volume.tex:92-275) was read and no
issue was found, but it is not re-derived here. Everything below is derived.

### Step 1. What a row contributes, for a fixed assignment

Fix an end i of the chord and a sign σ. Let j_i be the reference (the row of least intercept
H*_i at that end). By the definition of the assignment, every other row j at end i is assigned
to the sign σ' with σ'(s_j − s_{j_i}) ≥ 0.

* **Axial bound N_σ.** I_{i,σ} must contain the reference and every row assigned to σ, and may
  contain any further rows (volume.tex:71-72). A row assigned to −σ may be dropped: on the
  vertical ray z → σ∞ it satisfies H_j − σs_j z ≥ H*_i − σs_{j_i} z, because H_j ≥ H*_i and
  σ(s_{j_i} − s_j) ≥ 0, so it is never active there. Keeping any row only lowers the minimum,
  so a lower bound stays a lower bound.
* **Mixed bound (trial).** For every row the *basic* form (1 − ℓ)H_j + d_j t is valid,
  whatever the assignment. Proof: if k is the row active in P_i(t, Bℓy), then
  ψ_i(By) ≤ H_k − σs_k By, so P_i(t, Bℓy) − ℓψ_i(By) ≥ (1 − ℓ)H_k + d_k t ≥ min_j[(1 − ℓ)H_j + d_j t].
  For a row j assigned to −σ, bound ψ_i by the reference instead:
  P_i − ℓψ_i ≥ H_j + d_j t − H*_i ℓ + σ(s_{j_i} − s_j)Bℓy ≥ H_j + d_j t − H*_i ℓ
  (the *unassigned* form, eq. unassigned, with its last term dropped). Replacing H*_i by any
  R ≥ H*_i keeps a lower bound.
* Every row-level bound is used only for t ∈ [0, 2.32]. The basic form is needed at time
  t/(1 − ℓ), which lies in [0, 2.32] because the trial domain is t ≤ 2.32(1 − ℓ) (common to all
  three plans). The unassigned form is needed at time t ≤ 2.32. Both hold (volume.tex:311-315).

**The code implements exactly this** (a24main.py:32-44). For `mask` bit 1 (pole 5) and bit 2
(pole 6), a set bit means "assigned to this sign". The row is then kept in the axial rows and
its mixed row is basic (ℓ-coefficient = its own intercept). A clear bit means "assigned to the
other sign". The row is then replaced in the axial list by a copy of the common row 0 (i.e.
dropped), and its ℓ-coefficient becomes R = ⌈kP(b)/√(1 − s₁²)⌉ (rounded down √). R is an upper
bound of the second pole's intercept g/(rc) in the κ-scaled units, hence R ≥ H*_i, whatever row
is the reference. At the a24 tie node y = .52 (a26: .645), the ℓ-coefficient is max(R, h) ≥ both
forms and the row is never dropped, so the entry is valid for both neighbouring cells. In one
cell pole 5 may be the reference (it must then be on both sides); in the other it is assignable.
Rows that are never assigned are always kept with the basic form: the common rows (including
the opposite-arm rows 2.04 − .10t and the first, second and third pole rows), pole 4, pole 5
below the tie, and the two pole-6 reference chords (jrow 17, 18). This is valid for any
assignment.

**Which rows may be assigned.** Only rows that cannot be the reference may be dropped or put in
the unassigned form:

* Pole 5 above the tie is never the reference (R5: its intercept exceeds kP/.97 > kP/c, the second
  pole's; lf66, lf66b).
* Pole 6: either it is not the reference, and then its row is a convex combination of two adjacent
  time chords, both with the same assignment; or it is the reference, and then the entries jrow 17
  and 18 are used, which keep it on both sides.
* If a pole cuts the opposite end, it is carried there by the common opposite-arm row (kept on both
  sides). Its row in its own arm's record is then fictitious. A fictitious extra row in a minimum
  only lowers the bound, in any form.

### Step 2. The plans

Each of the three trial plans is a valid trial on the common domain Ω = {0 ≤ t, 0 ≤ ℓ,
t ≤ 2.32(1 − ℓ)} with the common measure 24tℓ dt dℓ (lf66 R12: partitions rebuilt and identities
checked). The paper allows the cell order to be chosen independently at each end
(volume.tex:124-125). So the two ends of one sign may use different plans as far as the trial is
concerned.

The axial integral is different. N_σ ≥ 12∫₀^T t²(h₁ + h₂) for any T ≤ 2.32 and any lower bounds h_i
of the two end minima, because (x)₊ ≥ x and the integrand is ≥ 0 beyond T. **This needs the same
T at both ends.** The archive's axial end depends on the plan (58/25, 58/25 and 3386297/1586407 for
plans 0, 1 and 2; lf66 table). So both arms must use the same plan on a given sign. The rule (both
ends: "trial = the number of pole-6 rows assigned to this sign") provides exactly this. It is
checked in Step 4.

### Step 3. One arm's entries and the sign swap

For each node, an arm's record holds four blocks (mask, j), mask, j ∈ {0, 1}. The '+' column uses
the assignment `mask` and the '−' column uses `3 − mask` (a24main.py:56-58). Bit 2 is clear in
`mask` and set in `3 − mask`. So **in every stored entry the arm's own pole 6 is on its local
'−' sign**. Bit 1 runs over both placements of its own pole 5. The index j is the other arm's
pole-6 bit on the local '+' sign. The plan on local '+' is j + (mask ≫ 1) = j, and on local '−' it
is (1 − j) + 1 = 2 − j. Both are the number of pole-6 rows (own + other's) on that sign. The
transfer added to (n₊, l₊, n₋, l₋) is j·(−7, −4, +7, +4).

The score Σ_σ F(n_σ/m, l_σ/m) + G is symmetric under exchanging the two sign columns. The record
computation does not use the out-of-plane orientation: the rows are in-plane, and the assignment
is only enumerated. So an arm whose own pole 6 is on global '+' uses its entries with the columns
swapped. This is the "swap signs so that the own last row is on the negative side" of
a22separate.md:64. Under this map, the transfer received on a global sign σ by an arm is
**(own₆(σ) − other₆(σ))·(7, 4)**, where own₆(σ), other₆(σ) ∈ {0, 1} indicate pole-6 rows on σ.
To check: own on σ and other on −σ gives +1; own on −σ and other on σ gives −1; both on the same
side gives 0. This is the paper's rule (synarms.tex:127-130) and a22separate.md:64.

### Step 4. Combining the two arms (exhaustive check `r11check.py`)

For a global assignment of the four assignable rows (p5, p6 of each arm), pick for each arm the
block and the column map from Step 3. Then, on each global sign:

* (i) both arms use the plan "number of pole-6 rows on this sign", the same for both;
* (ii) the two transfers are (a − b)(7, 4) and (b − a)(7, 4), with a, b the two pole-6 bits.
  They sum to zero.

`r11check.py` enumerates all 16 global assignments and finds, for each, blocks and maps
satisfying (i) and (ii), with matching own p5/p6 placement and j. Result: 0 failures. Negative
controls:

* `--control sign` (transfer with the same sign on both columns) gives 8 failures;
* `--control plan` (plan j on both signs) gives 8 failures.

The paper's literal form (`--control own`: transfer (own − other) with all four masks and no swap)
also gives 0 failures. So the archive's swapped encoding is the same rule (`logs/r11check.log`).

**The sum of the two arms is a valid record.** Fix the true assignment. For arm k let
(m_k, b_k, n_{kσ}, l_{kσ}) be its entry for that assignment (after interpolation, below), adjusted
by its transfer. Then:

* Σ_k m_k ≥ M. The width at x ∈ [0, 1] is ≤ U₁(x) + U₂(x), with U_k ≥ 0 the end-k upper lines, and
  m_k ≥ 12∫₀¹ x²U_k (R9, lf66/lf66b). Also x ≤ 1 from the root.
* Σ_k b_k ≤ N. Same cut 2.13 at both ends, all rows, and b_k is the minimum over the arm's entries.
* Σ_k n_{kσ} ≤ N_σ. Same T on σ by (i), the transfers cancel by (ii), and Step 1 applies.
* Σ_k l_{kσ} ≤ L₁ + L₂ ≤ (L₁ + L₂)₊. Same reasoning as the previous item.

Positivity is required by Theorem 6.1. Every adjusted entry is > 0: asserted before the Pareto
reduction in the archive (a24main.py:60) and in our reproductions (`../lf66/rec66.py:220`,
`../lf66b/rec27.py:78`).

**Jensen.** The score 𝒯(m, n₊, l₊, n₋, l₋, b) is a function of the five ratios to m. It is
nonincreasing and jointly convex in them:

* u^{−1/3} and −v^{2/3} are convex;
* (2 − a)₊ and 1 + 3/a² + 2/a³ are nonnegative, nonincreasing and convex, so their product is
  too ((fg)″ = f″g + 2f′g′ + fg″ ≥ 0, with the kink of (2 − a)₊ convex);
* the square of a nonnegative nonincreasing convex function is convex;
* G ∘ (cube root) is convex, because G is nonincreasing convex and the cube root is concave.

For the sum of two records, every ratio is the convex combination of the two arms' ratios with
weights m_k/Σm. Hence (Σm)·𝒯(sum) ≤ Σ_k m_k 𝒯_k. Each 𝒯_k is at most the arm's record score
Φ_k = max over entries, which is < 0 (lf66, lf66b: 741 + 351 + 82 records, exact).

Two replacements are allowed because 𝒯 is nonincreasing in every lower bound:

* An entry removed by the Pareto reduction may be replaced by a kept entry that is ≤ it in all
  four components.
* The interpolation over the parameter cell (s band, b, k, and the pole-4/5 grid and the two pole-6
  chords) is a convex combination of node entries with one set of product weights, also used for m
  and b. The minimum of rows is concave and the quadratures are positive linear functionals, so the
  combined lower bounds hold.

Jensen then applies once more (Lemma `lem:records`, volume.tex:281-293, whose proof is the
convexity just shown). So Theorem 6.1 would give 𝒯(sum) ≥ 0 while the right side is < 0. This is
a contradiction for every assignment.

**Cross-range combination.** A pivot-2 arm (a24/a26 records) can be combined with a pivot-3 arm
(a27 records). The three drivers share:

* the same J = e + .36Y, recomputed from the chosen pivots;
* the same three plans, `weights()` = `quadrature(i, 8, 25, 80)` and `axial(2.13, 80)`;
* the same units V = 10⁷, the same mask code and the same transfer;
* the cut-off 2.32 (a24main.py:22-24, a26main.py:22-24, a27main.py:22-24).

The only difference is the pole-5 threshold: y > .52, y > .645 and y ≥ .40, each licensed by its
own R5 check. So Step 4 applies verbatim to mixed pairs.

**Ties.** The deciding comparison is Φ_k < 0 strictly for every record (lf66, lf66b). Assignment at
equality σ(s_j − s_{j_i}) = 0 is allowed to either side. Both are enumerated. No strictness of the
body is used.

**Verdict: P** (given Theorem 6.1, A). No certificate changes.

## H\*

Archive: `tmp/e27scale.py` [bf54589d]; our reproduction `../lf66b/geo27.py` (unmodified; its
`scale()` reproduces all 82 a27 records). In the a27 range (pivot 3, b₂ = cot θ₂ ≥ 1.4,
b = b₃ = cot θ₃ ∈ [−.02, 1.30]) the records use a scale P(b), the piecewise linear interpolant of
41 knots b = −.020, …, 1.300. Claim: P(b) < H_true(b) on the whole range, where H_true is the
exact lower bound of the relevant height (so P is a valid scale minorant H\*); in addition
H_true < P + .001001 and 1.255P > 1.25(P + .001001) at every knot, which is what lets the k-range
[1, 1.255] of the records absorb the rounding (lf66b R1).

**Derivation (P).** Put α = arccot 1.4 (so θ₂ ≤ α), g = √(1 + b²). The comparison chain gives
r₃ ≤ cos²(θ₂/2) cos(θ₃ − θ₂), so H_true(b) = g / max_{0 ≤ θ₂ ≤ α} cos²(θ₂/2) cos(θ₃ − θ₂). The
θ₂-log-derivative tan(θ₃ − θ₂) − tan(θ₂/2) vanishes at θ₂ = 2θ₃/3 and is positive below, so the
maximiser is θ₂ = min(α, 2θ₃/3):
* b ≤ b\* = cot(3α/2) ≈ .745200 (θ₃ ≥ 3α/2): θ₂ = α, and with s = √(1 + L²), L = 1.4,
  cos²(α/2) = (1 + L/s)/2, cos(θ₃ − α) = (1 + Lb)/(gs), the "cap" form
  H = C(1 + b²)/(1 + Lb), C = 2(1 + L²)/(s + L), with H″ = 2C(1 + L²)/(1 + Lb)³ > 0;
* b ≥ b\*: θ₂ = 2θ₃/3 and cos²(θ₃/3)cos(θ₃/3) = z³, z = cos(θ₃/3), so H = g/z³. Differentiating in
  the z-parametrisation (cos θ₃ = T₃(z)) gives dH/db = cos4φ/cos⁴φ (φ = θ₃/3) and
  H″ = 4/(3g³z⁵) > 0, bounded by 4/(3z_min⁵), z_min = .85 (T₃(.85) < −.02/√1.0004).
H_true is the maximum of a smooth family over a fixed interval, so it is C¹ at b\* (envelope
theorem), and both pieces are convex. On each knot interval [l, h], H_true − (chord of H_true)
≥ −M_max (h − l)²/8 with M_max the larger of the two second-derivative bounds on [l, h] (this
needs only C¹ and the second-derivative bound on each side, wherever b\* lies). Since P is the
chord of its own knot values, P ≤ H_true − .001 at the knots and M_max (h − l)²/8 < .001 give
P(b) ≤ chord(H_true)(b) − .001 < H_true(b) on [l, h].

**Checks (E, `hstar27.py`, `logs/hstar27.log`).**
* 60-digit finite differences: dH/db − cos4φ/cos⁴φ ≤ 6e-34; relative error of H″ vs 4/(3g³z⁵)
  ≤ 6e-21; cap-form H″ difference 2e-12 (finite-difference noise).
* Junction b\* = .745200114…: one-sided derivatives differ by 7e-60, values by 0 (C¹).
* Exact (Fractions + isqrt enclosures) at all 41 knots (cap form at knots ≤ .740 < b\*, g/z³ above):
  P ≤ H_true − .001, H_true < P + .001001,
  1.255P > 1.25(P + .001001); b\* ∈ (.745, .746) and knot .74 < b\*. Minimum slack
  H_true − .001 − P = 1.2759e-9 at knot .740 (tight but strict); maximum chord error .000885 < .001.
* Controls: P + .0005 at knot .30 FAILS; asking for the cap form at .78 > b\* is rejected.

**Note on lf66b.** lf66b's sketch used a discontinuous H\* with the cap on one side of knot .74 and
g/z³ on the other; at .74 these differ by ≈ 6e-6 (cap(.74) − g/z³(.74)), so the sketch's
"convex on each piece" step needs the junction treated. The argument above (H_true is C¹ and
piecewise convex, junction at b\* ∈ (.745, .746) inside a knot interval) closes it with the same
numbers. **Verdict: P + E, no certificate change.**

## a27angle = l26angle (item 3)

Statement (`tmp/a27angle.md:5-18` [163e4a1c]): if at least one arm takes its third pole as pivot
(a27domain.md:85 [f25633c0]), the two pivots' transverse unit directions satisfy γ = a·b < −1/2
(s < 1/2). `tmp/l26angle.py` [43addaf6] / `l26angle.c` [f3396c48] run the same two cases (32: depth
3 + depth 2; 33: depth 3 + depth 3) with the c17 kernel; `a27angle.py` [5cfd0112] / `a27angle.c`
[fa670710] with a second kernel. It is one lemma; we check it once.

Box (closed): depth-3 arm cos d ∈ [−.021, .80], r/G₃(d) ∈ [.8, 1]; depth-2 arm cos ∈ [.09, .82],
r/G₂ ∈ [.8, 1]; γ ∈ [−.5, 1]; early poles in the ball of diameter [0, 1.12e].
Inputs and their status:
* cosine ranges: b₂ ∈ [.10, 1.4] gives d ∈ [.099504, .813733]; b₃ ∈ [−.02, 1.30] gives
  d ∈ [−.019996, .792624]; both inside our box (E, `r10exact.py`);
* ball factor: b₂ ≥ 1.4 gives d₂ ≥ 7/√74 and r₂/d₂ ≤ (1 + √74/7)/2 = 1.11445 ≤ 1.12 (P + E);
* radii: r₂/G₂ > .8 is e23bound (§R10.3), r₃/G₃ > .8 is e25third (§R10.4) — these are the
  conditions of the verdict.

Tests per box (our own, §Kernel): volume test (cube Z = 3, or Z = 4), then the meridian test in
either pivot plane (fan N = 30, 9 tilts, no cut). Results:

| Run | Result | Nodes | Leaves (volume / plane_A / plane_B) | Min plane gap | Log |
|---|---|---:|---|---:|---|
| case 32, Z 3, N 30 | PASS | 6,341 | 2198 / 580 / 393 | .00149 | `a27ang_32.log` |
| case 33, Z 3, N 30 | PASS | 3,851 | 1054 / 578 / 294 | .00838 | `a27ang_33.log` |
| case 32, Z 4, N 40 | PASS | 5,661 | 1860 / 577 / 394 | .00030 | `a27ang_32_Z4N40.log` |
| case 33, Z 4, N 40 | PASS | 3,671 | 964 / 579 / 293 | .01775 | `a27ang_33_Z4N40.log` |
| robustness: case 33 with r/G ≥ .70 | still PASS | 3,401 | 1040 / 419 / 242 | .00830 | `a27ang_33_r70.log` |
| control: case 32, γ from −1 | FAIL as required | 5,537 | unresolved at γ = −1 | — | `a27ang_32_ctl_glo-1.log` |
| control: case 33, γ from −1 | FAIL as required | 114 | unresolved at γ = −1 | — | `a27ang_33_ctl_glo-1.log` |

(The archive's own counts: case 32 4,349 / 5,233 nodes, case 33 1,309 / 1,681 nodes, for its two
kernels.) The robustness run shows the lemma does not hinge on the exact .8 radius bound.
**Verdict: P + E, conditional on e23bound and e25third (R10).**

## R10 — the preliminary theorems

### R10.1 c17baseline (P + E)

Statement (`tmp/c17baseline.md:11-15` [c12e2211]): max over the two arms of
|b₂|/G₂(e·b₂/|b₂|) > 833334/10⁶ > 5/6.
Derivation (P, c17baseline.md:28-124): assume both ρ ≤ .833334 (closed). Minkowski–Radon gives an
arm p with a pole of axial component ≤ −1/3. Mode 0: p's pivot is p₂ with u ∈ [−1, .95] (G₅ support).
Mode 1: u₂(p) ≥ .95, pivot p₃ (G₄), with the radius rule |p₃| ≤ d(.95u + .313√(1−u²)) for u < .95
(comparison p₃·p₂ ≥ |p₃|², the angle between n₃ and n₂ is ≥ θ₃ − θ₂, and .313² > 1 − .95²), and
κ = 1 because d(1 + u) ≤ 2u for u ≥ .714. The other arm's pivot is q₂ (G₅). Box exclusions:
axial, radius rule, meridian tests with the opposite cut.

| Run | Result | Nodes | Leaves | Min gap | Time | Log |
|---|---|---:|---|---:|---:|---|
| mode 0 | **PASS** | 756,203 | axial 10,758 / plane_p 281,330 / plane_q 86,014 | 5.06e-6 | 819 s | `c17base_0.log` |
| mode 1 | **PASS** | 26,247 | axial 2457 / radius 1591 / plane_p 7745 / plane_q 1331 | 2.18e-4 | 27 s | `c17base_1.log` |
| control: mode 1 with cap 1.0 | FAIL as required (budget 200,000 nodes, 7.6× the main run) | 200,001 | — | — | 105 s | `c17base_1_ctl.log` |

(Archive: mode 0 663,287 / 796,125 nodes, mode 1 20,429 / 18,229, `tmp/c17baseline.md` table.)
The control fails by exhausting the node budget, not by a single narrow box; it shows the cover
depends on the cap, but is weaker than a pointwise failure. **Verdict: P + E.**

### R10.2 c26four / c27four

Statements: `tmp/c26four.md:9-14` [be1a0e50] (both b₂ ≥ 1.3 ⇒ both −.2 < b₃ < 1.3; u₂ ≥ .7926 on both
⇒ u₃ < .7926 on both); `tmp/c27four.md:9-17` [ce9663fb] (b₂ ≥ 1.3 ⇒ −.064 < b₃ < 1.3; b₂ ≥ 1.4 ⇒
−.017 < b₃ < 1.3, on either arm).

**Lower endpoints (P + E).** r₂ ≤ cos²(θ₂/2) (= G₂) and r₃ ≤ r₂ cos∠(q₂, q₃) ≤ r₂ cos(θ₃ − θ₂)
(spherical triangle, positive comparison gives θ₃ − θ₂ < π/2). With θ₂ ≤ β = arccot x < π/4 and
θ₃ ≥ τ = arccot y > π/2: the log-partials of cos²(θ₂/2)cos(θ₃ − θ₂)/C₃(θ₃) are
tan(θ₃ − θ₂) − tan(θ₂/2) > 0 (θ₃ − θ₂ > π/4 > θ₂/2) and tan(θ₃/3) − tan(θ₃ − θ₂) < 0
(θ₃/3 < θ₃ − θ₂ since θ₂ < 2θ₃/3), so the maximum is at (β, τ) and equals
(1 + x/g)(1 + xy)/(2gh C₃(τ)), g = √(1+x²), h = √(1+y²). C₃(τ) > z³ when T₃(z) = 4z³ − 3z < y/h and
z ≥ 1/2. c26four compares with the prefix bound r₃ > (40/57)C₃(θ₃) (`tmp/e17prefix.md:3-10`
[eb4c32d4], A); c27four with e25third's r₃ > .8 G₃(u₃) (A/§R10.4). `r10exact.py` checks every
number exactly (all PASS, `logs/r10exact.log`); control (−.017 replaced by −.010) FAILS
(`logs/r10exact_ctl.log`). **Verdict: P + E** given e17prefix (c26four) and e25third (c27four).

**Upper end** (u₂ ≥ .7926 ⇒ u₃ < .7926; c26four.md:38-217, c27four.md:39-261): a joint
two-triangle correction plus a box cover; not re-run. **A.**

### R10.3 e23bound (four-fifths radius theorem)

Statement (`tmp/e23bound.md:8-11` [8ec2455f]): both arms satisfy 2r/(1+u) > 4/5 (r = |q₂|).
This is the radius theorem behind k ≤ 1.255 (G₂/r < 5/4) used by the records.
Reduction (P, e23bound.md:17-45): if a marked arm has ρ = 2r/(1+u) ≤ .8, the prefix bound gives
ρ > 40/57 > .701754; c22low and c17high give .10 < u < .999; c17baseline gives the other arm ρ > 5/6
(normalised). Mode 2: other arm second pivot, v ∈ [.10, .93], ρ_o ∈ [.833333, 1], γ ∈ [−1, 0] (l22right).
Mode 5: v₂ ≥ .93, third pivot, v ∈ [−1, 1], actual length p ∈ [0, 1], γ ∈ [−1, 1], with
57p ≥ 20(1 + v) (prefix + G₃ ≥ G₂), p ≤ .93v + .3676√(1 − v²) for v < .93 (comparison), early ball
factor (1 + .93)/(2·.93) = 193/186 (E, `r10exact.py`). We checked each of these steps by hand.

Our covers use the kernel of §Kernel (fan N = 24 extended by 40, 7 tilts, opposite cut, axial test
requiring both pivots < 1/3, the mode-5 rules) and **no** first-pole correction (the archive adds
the c22low correction on both sides, e23bound.md:49-51), so ours is a strictly weaker test: a pass
is a pass, an open box is not evidence of a gap.

| Run | Result | Nodes | Leaves | Min gap | Time | Log |
|---|---|---:|---|---:|---:|---|
| mode 5 (full) | **PASS** | 562,027 | plane_marked 103,920 / plane_other 119,192 / axial 29,917 / turn 27,559 / prefix 426 | 4.52e-5 | 555 s | `e23b_5.log` |
| mode 5 control, ρ up to .84 | FAIL as required (budget) | 800,001 | — | — | 1052 s | `e23b_5_ctl.log` |
| mode 2, 20 random 1/8⁵ sub-boxes (seed 1) | 20/20 closed | 13,252 | — | — | 25 s | `e23b_2_sample.log` |
| mode 2, 100 random 1/8⁵ sub-boxes (seed 2) | 99/100 closed at 200,000 nodes each | 289,956 | — | — | 458 s | `e23b_2_sample100.log` |
| mode 2, seed 2 sub-box 8 re-run (`--only 8`, budget 2,000,000) | closed | 248,399 | — | — | 362 s | `e23b_2_sample100_only8.log` |

(Archive: mode 5 78,459 / 93,793 nodes, mode 2 3,455,451 / 4,798,753 nodes, minimum gaps 5 / 41 and
1 / 1 millionths, e23bound.md:78-83.) The one sub-box that did not close at 200,000 nodes
(u ∈ [.774, .887], ρ ∈ [.7877, .80], v ∈ [.411, .515], ρ_o ∈ [.979, 1], γ ∈ [−.5, −.375], next to the
cap ρ = .8, where the archive's own minimum gap is 1e-6) closed on re-run with a larger budget. So
all 120 sampled sub-boxes close with our kernel. The sampled sub-boxes are 120 of 8⁵ = 32,768,
drawn uniformly; this is evidence, not a cover.

**Verdict.** Mode 5: **P + E** (given its inputs e17prefix, c22low, c17high, c17baseline, l22right).
Mode 2: **sampled only** (E on 120/120 random 1/8⁵ sub-boxes); the full cover stays **A**. So the
theorem as a whole stays **A** in its mode-2 half; this is the main open item of R10.

### R10.4 c22low, e25third, l22right

* **c22low** (`tmp/c22low.md:6-9` [ff73ceaa]): u₂ > 1/10 on each arm. We re-derived (P) the ball for
  ξ = Q/(1 − P) (centre wv/[2(r − u)], radius δ/[2(r − u)], from |Q|² ≤ P(1−P) and uP + wv·Q ≥ r),
  the identity w² − δ² = 4r(r − u), the three equal expressions for Y\* in (1), and in (2)
  x\* = (u + η)/(r(1 + uη)) via w²(|Z|² − 1/r²) = (x − u/r)² + (g⁻² − 1)(1/r − ux)², and the triangle
  integral (1 − x₀)(H₂(1) − Y)(A² + B² + C² + AB + AC + BC). The box cover (c22low.py [7b28dacd]) is
  **A**.
* **e25third** (`tmp/e25third.md:8-12` [3b332b73]): cot θ₂ ≥ 1.2 ⇒ r₃ > .8 G₃(u₃). Inequality (1)
  r ≤ au + hσ + d|z| (comparison q₃·q₂ ≥ |q₃|², Cauchy–Schwarz in the D⊥ part) and the sign argument
  for σ > 0 re-derived (P); the cover is **A**.
* **l22right** (`tmp/l22right.md:3-6` [a7bc3ee8]): v₂ᴬ·v₂ᴮ < 0. The support bound (1) is item 51
  (P); the pivot choice W = .9 and the cover are **A**.

## Ties

Every comparison that decides an exclusion is strict, and every hypothesis box is closed:
* meridian test N > 8M; volume test (lower 24∫T₋)·(lower Δ) > 81; axial 3·sup < 1;
  c17 radius rule r_lo > bound; e23 prefix rule 57p_hi < 20(1 + v_lo); e23 turn rule p_lo > bound;
* contrary hypotheses are weak (ρ ≤ .833334, ρ ≤ .80, γ ≥ −1/2, …) so the strict conclusions
  (> .833334, > 4/5, < −1/2) follow;
* H\*: P ≤ H_true − .001 is weak where a tie is harmless (a lower bound), and its minimum slack is
  1.28e-9 > 0 anyway; R11: Φ < 0 strictly for every record; assignment at σ(s_j − s_ref) = 0 is
  enumerated both ways;
* r10exact: every inequality strict, with outward square-root enclosures.

## Controls

| Checker | Control | Expected | Result |
|---|---|---|---|
| `r11check.py` | `--control sign` (transfer does not cancel) | failures > 0 | 8 / 16 fail |
| `r11check.py` | `--control plan` (ignores own pole 6) | failures > 0 | 8 / 16 fail |
| `r11check.py` | `--control own` (paper's literal rule; a positive form) | 0 failures | 0 / 16 |
| `hstar27.py` | P + .0005 at a knot; cap form beyond b\* | FAIL | FAIL, rejected |
| `a27ang.py` | γ from −1 (both cases) | cover fails | FAIL (unresolved at γ = −1) |
| `c17base.py` | cap 1.0 (mode 1) | cover fails | FAIL (node budget) |
| `r10exact.py` | c27four endpoint −.010 | some FAIL | FAIL |
| `e23b.py` | mode 5 with marked ρ up to .84 | cover fails | FAIL (node budget 800,000 = 1.42× the main run; unresolved box at ρ ∈ [.8098, .8119]) |

Two controls (`c17base.py`, `e23b.py`) fail by exhausting a node budget rather than at a single
narrow box. They show that the covers depend on the cap being tested, but they are weaker than a
pointwise failure (the e23b one in particular: 1.42× budget). A pointwise control would need an
explicit centred body with ρ slightly above the cap; we did not construct one.

## Remaining (with estimates)

What is still **A** after this folder, and what it would take (one person, this kernel; CPU
times at ≈ 1,000 nodes/s on one core):

| Item | What is missing | Estimate |
|---|---|---|
| e23bound mode 2 (full cover) | our kernel lacks the c22low two-sided first-pole correction; a full run without it is projected at 3·10⁷–10⁸ nodes (sample mean 910 nodes per 1/8⁵ sub-box without the one hard box, 3,380 with it, × 8⁵), i.e. 12–45 h CPU on one core; with the correction added to `tpk.plane_test` the archive needs 3.5–4.8 M nodes | ½–1 day to add the correction (formulas (1)–(2) already derived, §R10.4) + 1–2 h CPU |
| c22low box cover | same correction kernel, one pivot per arm | ½ day + < 1 h CPU |
| e25third box cover | third-pivot correction (2) with predecessor upper line V₂ | 1 day |
| l22right box cover | pivot orders 2,2 / 3,3 / 3,2, W = .9, azimuth limiter (§2 of l22right.md) | 1–2 days |
| c26four / c27four upper end | joint two-triangle correction and its cover | 1 day |
| e17prefix, c17high, c17both, c17angles, c18proof, a17joint, l22quarter | statements read only; global moment proofs and their covers | 3–4 days |
| item 5 (l23split, l24broad, l26\*) | 3-D volume test with fifth-azimuth and slab bounds; the archive keeps only band-level rows (`tmp/l23split.log`, `tmp/l23wide.log`, `tmp/l24broad.txt`: s band, Q band, box counts, least ratio), so the only possible comparison is random-box sampling against the per-band least ratio | 2 days + sampling |

Total ≈ 1½–2 weeks. Nothing here was found to fail; the open items are unchecked, not refuted.
