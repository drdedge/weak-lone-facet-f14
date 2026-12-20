# lf48s PROOF: S48l, the 4+8 meridian semantics, kernel meaning and quadrature

Scope: K. Jiang, *The Lone Facet Theorem*, 4+8 tree T7077, ledger row S48l. Sources were read as
text only (Python `zipfile`): `proof-data.zip` (members `tmp/…`), `Lone_Facet_sources.zip`
(`reproduction/arguments/arms.tex` = **arms**, `reproduction/arguments/principles.tex` = **pr**).
Nothing from them was executed, imported or compiled; no code was copied. Our own code:
`../lf48b/m41.py` (port of the two meridian kernels, unchanged), `../lf48/w48.py` (weights,
unchanged), and here `ablate48s.py`, `sem48s.py`, `quad48s.py`.

Labels: **P** proved here; **E** exact computation by our code; **A** taken from the archive as
stated; **C** credited elsewhere in the ledger (row named).

Convention: boundary contact is unstable, so every exclusion below must come from a *strict*
violation on a *closed* box; all integer tests are checked for direction of rounding.

---

## 1. Claim 1: meridian box semantics

### 1.1 The variables

- **Cotangents.** `b_L, b_S` are the cotangents of the polar angles of the two pivot poles about
  the root `e` (a43domain.md:6 "两支第二极点对 e 的极角余切"; arms:2036-2048 "cotangent rectangles";
  for `L_2,S_3` the short cotangent is that of the new pivot `S_3`, arms:2025-2026). Hence the
  pivot cosine is `d = b/√(1+b²)`, strictly increasing in `b` (derivative `(1+b²)^{-3/2}`). **P**
- **Lengths.** In 4+8 the angular scale is `a_i = r_i/C_i(d_i)` (arms:1852-1853, "including at
  S_3", and arms:2051-2052 "Even at S_3 we retain the angular scale"), and the cell length is
  `k_i = 1/a_i ∈ [1, 1.285]` (arms:2050; z43integral.md:41 "这里 a_L=1/k_L"). So a cell
  `k_L ∈ [k_0, k_1]` gives `a_L ∈ [1/k_1, 1/k_0]`. **P**
- **Azimuth.** From the two pivots' unit transverse directions form `D = (v_L−v_S)/|v_L−v_S|`,
  `Y = (v_L+v_S)/2` (pr:143-146), `s = |Y|`, `z = s²`, `c = √(1−z)`, and then
  `v_L = cD+Y`, `v_S = −cD+Y` (arms:155-160, pr:143-146). Because `|v_L| = |v_S| = 1`, `D·Y = 0` and
  `|v_L−v_S|/2 = √(1−z) = c`, so

  **`v_L·v_S = |Y|² − c² = 2z − 1`.** **P** (exact rational check `sem48s` S1, 622 pairs; control
  `1−2z` fails).

  The cell's `z` band `[z_0, z_1] ⊂ [0, .10]` (arms:2050 "z = 0, .04, .08, .10") therefore gives
  `γ := v_L·v_S ∈ [2z_0−1, 2z_1−1] ⊂ [−1, −.8]`. This `z` is recomputed for each pivot pair
  (arms:163-166), so it is the azimuth of exactly the pair (L_2,S_2) or (L_2,S_3) used by the box.

### 1.2 The kernel's box layout

The kernel box is five closed intervals, in this order (`z43radius.py:6-10`, re-typed as
`m41.zbound`; z43integral.md:41 spells out the same five ranges for plan (300,1165,0)):

| slot | meaning | z43radius.bound(h,k,z) | source of the bound in the archive |
|---|---|---|---|
| 1 | `d_2^L` (long pivot cosine) | `[.10, c]`, `c = ⌈cos(arccot h)⌉` | upper: the cell; lower: S48k (z41meridian.md:7, arms:1906-1913) |
| 2 | `a_2^L = r_2^L/C_2(d_2^L)` | `[.78, ⌈1000/k⌉]` | upper: the cell; lower: S48k (z41meridian.md:7, arms:1913) |
| 3 | `d_2^S` (`d_3^S` for a51) | `[0, .80]` (`[−.076, .80]`) | S2/S3 selection rule (arms:2037) and prefix `d_2^S > 0` (arms:1884, S48k) |
| 4 | `a_2^S` (`a_3^S`) | `[.78, 1]` | prefix `a_2^S, a_3^S > .78` (arms:1884, z41prefix, S48k) |
| 5 | `γ = v_L·v_S` | `[2z/1000 − 1, −.80]` | §1.1 identity and the azimuth theorem `s < .316/.300` (z41final.md:5-9, S48k) |

The kernel codes `da = 6` (L_2, suffix envelope `C_7`), `db = 4` (S_2, `C_3`) or `db = 3`
(S_3, `C_2`) match z41meridian.md:37 (`L_2,S_2,S_3 → 6,4,3 → G_7,G_3,G_2`). The slot pairing in
`m41.M41.recurse` (`define(v[0], v[1], da)`, `define(v[2], v[3], db)`, `γ = v[4]`) is the order above.
The predecessor-ball factor is `b = 1` for (L_2,S_2) and `9/8` for (L_2,S_3) (`M41.verify`,
z41meridian.md:33); see 2.2(c). **P** (read from our port; lf48b showed port = archive log 4/4, E)

### 1.3 Removing the S48k dependence

The question asked was whether `.78 ≤ a` and `.10 ≤ d_2^L` are justified by earlier credited
reductions. In the archive they come from S48k (two-meridian runs z41C/z41D in z41meridian.md:52-61,
arms:1906-1913; prefix theorem z41prefix; azimuth theorem z41final). **S48k is A, not credited.**
So we went around it. Define the **cell boxes**, which use only what the hole cells themselves say:

| slot | z43cell (L_2,S_2) | a51cell (L_2,S_3) | justification (all P, exact in `sem48s` S2) |
|---|---|---|---|
| `d_L` | `[.099503, .287348]` | `[.099503, .196117]` | `b_L ∈ [.10, .30]` (`[.10,.20]`), monotone map |
| `a_L` | `[.778210, .858370]` | same | `k_L ∈ [1.165, 1.285]` = K[14..16] |
| `d_S` | `[0, .800144]` | `[−.076, .800144]` | `b_S ∈ [0, 1.334]` (`[−.076, 1.334]`) |
| `a_S` | `[.778210, 1]` | same | `k_S ∈ [1, 1.285]` (the records' length range, arms:2050) |
| `γ` | `[−1, −.8]` | same | `z ∈ [0, .10]` and `γ = 2z − 1` |

Every endpoint is rounded outward (floors of `isqrt` for lower cosines, `+1` for upper cosines,
floors of `10⁹/1285`, ceilings of `10⁹/1165`), and `sem48s` S2 checks the containment of the 12
L_2S_2 hole-cell classes and the L_2S_3 hole class exactly. The archive boxes are contained in
the cell boxes; they are narrower only in `d_L lo`, `a_L lo`, `d_S hi`, `a_S lo` (`sem48s` S3).

**Both meridian kernels close both cell boxes** (E, `logs/ablate_full.jsonl`): z41M 4,017 nodes
(z43cell) and 37 (a51cell); z41N 4,221 and 45. The minimal proved kernel of §2 also closes them:
**44,713 and 1,303 nodes** (`logs/ablate_min.jsonl`).

Hence the inclusion "hole cell ⊂ box" needs **no S48k bound**: it is pure cell semantics (P + E).
What the cell grid itself covers (that every configuration of the reduced domain lies in some
cell with `k ≤ 1.285`, `z ≤ .10`, `b_S ≤ 1.334`, …) is the coverage statement S48j/S48g G6, which
does depend on S48k; S48l no longer adds a dependence of its own.

Hole lists (which cells are holes) are lf48d G8 and lf48b `assemble48` (E): 5,400 L_2S_2 slots with
`b_L ≤ .30`, `k_L ≥ 1.165`; 7 A51 entries (97 slots) and 15 H23 cells with `b_L ∈ [.10,.20]`,
`k_L ≥ 1.165`.

Negative controls: a cell `b_L ∈ [.20,.31]` is not in z43cell (`sem48s` N2); the box widened to
`b_L ≤ .40, k_L ≥ 1.000` stays open in the minimal kernel (`ablate_min`, `negbox`, open after
61 nodes) as in both full kernels (lf48b `--neg`).

**Verdict claim 1: P** (semantics) **+ E** (cell boxes close). Remaining assumption: none beyond
the cell definitions; the archive's own `.78`/`.10` bounds are S48k and are not used.

---

## 2. Claim 2: the cell tests imply the meridian inequality

### 2.1 The inequality to be violated

The paper's meridian inequality is the **central moment ratio**, pr:1328-1335 (Lemma `lem:eight`):
for every plane `E` through the centroid `0` and every nonzero linear `t` on `E`,
`∫_{E∩P}(−t)_+² ≤ 8∫_{E∩P} t_+²`. This is ledger **L12c** (Lemma 5.2, P) — **C**. Here
`P = {X : q·X ≤ 1}` over the 13 poles `e, L_1..L_8, S_1..S_4` with `q_{i−1}·q_i ≥ |q_i|²`
(a43domain.md:5-6), and `E` is a pivot meridian `span(e, v_a)` with `t = x + νy`, `ν = t_code/100`
(arms:397-412). A kernel leaf is accepted when an integer lower bound of `12∫(−t)_+²` exceeds 8 times
an integer upper bound of `12∫t_+²` — a strict violation.

### 2.2 Which parts of the kernels are needed (E)

The z41M kernel accepts a leaf by `compare(a,b)`, `compare(b,a)` or `cube`, after optional early
exits; `compare` uses `plane`, whose upper bound is reduced by four corrections (`saving`,
`second_gain` for each arm, from c22low/e25third/e28low) and by a cut-off piece of the other
arm's pole when `γ < 0`. `ablate48s.py` switches parts off (switching off can only weaken the
test). Results (nodes; `logs/ablate_full.jsonl`, `logs/ablate_min.jsonl`):

| configuration of z41M | z43 box | a51 box | z43cell | a51cell |
|---|---|---|---|---|
| full kernel | 4,299 | 37 | 4,017 | 37 |
| no cube | 4,301 | — | | |
| no savings | 26,059 | 575 | | |
| no γ-piece | 51,131 | 39 | | |
| no savings, no cube | 49,185 | 575 | | |
| **minimal**: no savings, no cube, no early exits | **49,185** | **1,425** | **44,713** | **1,303** |
| minimal and no γ-piece (control) | open | open | | |

So the exclusion needs only: **the fan lower bound, the triangle bound (a:meridian), the γ<0 cut
piece, and the bisection.** We prove exactly those; the savings, the cube test and the early exits
(and the whole z41N kernel, which closes everything too, E) are not needed and are not proved.

### 2.3 Proof that a minimal-kernel leaf violates the inequality

Fix a leaf box `B` (five closed intervals) and any configuration with parameters in `B`. Write
`a` for the pivot whose meridian is used, `b` for the other pivot (the code tries both orders),
`n_a = d_a e + w_a v_a`, `w_a = √(1−d_a²)`, `r_a = a_a C_{j}(d_a)`.

(a) **Interval data (P).** `define`: `w_lo = ⌊√(1−max d²)⌋`, `w_hi = ⌊√(1−min|d|²)⌋+1`;
`r = a(1+d)/2` for second points (`C_2`, increasing in both factors, floor/ceil); for `S_3`
`r = a·C_3(d)` with `C_3(d) = z³ = (d+3z)/4`, `4z³−3z = d`, `z ∈ [1/2,1]`, bracketed by the
bisection `cubic` (the cubic is increasing on `[1/2,1]`; the invariant `f(l) < d ≤ f(r)` holds at
the start since `f(1/2) = −1`, `f(1) = 1`); returns `(d+3r)/4` up / `(d+3l)/4` down. All
directions outward.

(b) **Support tables (P).** `caps(j,K)` stores, for `m = −K..K`, `1 + ⌊h^j/U^{j−1}⌋` where `h` is
the first grid value with `K·T_j(h) ≥ m·U^j`, starting above `cos(π/j)` (asserted: `2h=U`, `2h²>U²`,
`(4h−U)²>5U²`, `4h²>3U²`, and the `G_7` cubic test). On `[cos(π/j),1]`, `T_j` is increasing
(`T_j(cos φ) = cos jφ`, `jφ ∈ [0,π]`), so `h ≥ cos(arccos(m/K)/j)` and the entry is
`≥ U·C_j(m/K)`; `caps(2)` is `(1+m/K)/2` plus one unit. `value(z,E,j)` uses the index
`⌈K z/(U E)⌉` (clamped to `[−K,K]`, harmless because true cosines lie in `[−1,1]`), and `C_j` is
increasing, so `value` is an upper bound of `U·C_j(cos)` for every cosine `≤ z/(UE)`.

(c) **Support on a ray (P).** Ray `j` of the fan: `(X,Y,E) = (32²−u², 64u, 32²+u²)`,
`u = 32..−48`, unit direction `v = (−X e + Y v_a)/E` (so `e·v = −X/E`). Every pole's support is
bounded by `max(ball, r_a,hi·C_{9−i}, r_b,hi·C_{5−j})`:
  - root `e`, `L_1`, `S_1` (and `S_2` when `S_3` is the pivot) lie in the ball with diameter
    `[0, b e]`: `e·q_1 ≥ |q_1|²` gives the ball `[0,e]`; for `S_2` with `d_2^S ≥ .8`,
    `r_2^S ≤ C_2(d) = (1+d)/2 ≤ (9/8)d` (`(1+u)/(2u)` decreasing, `= 9/8` at `.8`; `sem48s` S4; control
    at `.79` fails) — this is z41meridian.md:33. A point of that ball has `X·v ≤ b(1+e·v)/2`, the
    code's `ball = ⌈b(E−X)/(2E)⌉`;
  - the pivot and its successors: Lemma `lem:cos` (pr:238-255, credited in S66i/S57j, **C**) with a
    path padded by repetition (pr:257-258) gives `q_{i+d}·v ≤ (q_{i+d}·v)_+ ≤ r_i C_{9−i}(n_i·v)` on
    the long arm and `≤ r_j C_{5−j}(n_j·v)` on the short arm;
  - `n_a·v = (−X d_a + Y w_a)/E` is bounded above with the correct endpoint for each sign of `X`
    and `Y`; for the other pole `n_b·v = (−X d_b + Y w_b γ)/E` (its out-of-plane part is orthogonal
    to `v`), and `w_bγ` is bounded by `p = ⌈γ_hi·(w_lo if γ_hi<0 else w_hi)⌉` above and
    `q = ⌊γ_lo·(w_lo if γ_lo>0 else w_hi)⌋` below, the extreme values of `wγ` on the box.
  So `support ≥ U·h(v)`, `h(v) = max_q q·v` over all 13 poles, and `ρ_j = ⌊U²/max(U/8, support)⌋ ≤ U·ρ_P(v_j)` (radial function
  `ρ_P = 1/h`); the clamp at `1/8` only lowers `ρ_j`.

(d) **Fan lower bound (P).** Consecutive rays have `det > 0` (asserted) and the fan turns through
about 202° < 360°, so the triangles `Δ_j = conv(0, ρ_{j−1}v_{j−1}, ρ_j v_j)` have disjoint
interiors and lie in `P∩E` (convexity, `0 ∈ P`). With `T = X − νY` on the fan (`= −t` in the
meridian coordinates `x = e·X`, `y = v_a·X`), the code keeps the triangles where both vertex
values `y_j = ⌊ρ_j(100X−tY)/(100E)⌋ ≥ 0`; such a triangle lies in `{−t ≥ 0}` and
`12∫_{Δ}(−t)² = |det|·ρρ'(y²+yy'+y'²)` (pr:1554-1561, `eq:triangle`, exact barycentric integration).
All factors are floors of nonnegative quantities, so `negative = ⌊Σ/U⁴⌋ ≤ U·12∫_{E∩P}(−t)_+²`.

(e) **Triangle upper bound (P).** `P∩E∩{t ≥ 0}` lies in the triangle cut out by `x ≤ 1` (root),
`r_a(d_a x + w_a y) ≤ 1` (pivot, which lies in `E`) and `t ≥ 0`, with vertices `(1,H)`,
`(1,−1/ν)`, `(−U',U'/ν)`, `H = (1/r_a − d_a)/w_a`, `U' = ν/(r_a(w_a − νd_a))`, valid when
`w_a > νd_a` (the code requires `100 w_lo > t d_hi`). On it `t` vanishes on one side and equals
`1+νH` at `(1,H)`, so `12∫t² = (1+U')(H+1/ν)(1+νH)²` exactly — this is `a:meridian`
(arms:407-411), here with equality on the triangle. The value increases in `H ≥ 0` and `U' ≥ 0`;
`H` is bounded above with `r_lo, d_lo, w_lo` (numerator `1/r − d ≥ 0`), `U'` with `r_lo, w_lo,
d_hi`, and the product with ceilings and `+1`. So `cost ≥ U·12∫_{triangle} t²`.

(f) **The γ<0 piece (P).** If `γ_hi < 0`, the other pole restricted to `E` reads
`P'x − Z'y ≤ 1` with `P' = r_b d_b ≥ p` and `Z' = r_b w_b|γ| ≥ z := ⌊|γ_hi|w_b,lo r_b,lo⌋`. When
`q = νp + z > ν`, the code removes the triangle with vertices `(1,−1/ν)`, `(1,(p−1)/z)`,
`(ν/(νp+z), −1/(νp+z))`. All three vertices have `x ≥ 0`, `y ≤ 0` (`p ≤ r_b ≤ 1`), so the piece
lies where `P'x − Z'y ≥ px − zy ≥ 1`, i.e. outside the interior of `P`. It lies in the meridian
triangle: its vertices are on the edges `x = 1` (since `−1/ν ≤ (p−1)/z ≤ 0 < H`, using `Vv > 0`) and
`t = 0` (since `0 < ν/(νp+z) ≤ 1`). On it `12∫t² = A·Vv·(νVv)²` with `A = 1 − ν/(νp+z)` and
`Vv = 1/ν − (1−p)/z`; the code uses floors of `A`, `Vv`, `νVv`, so it subtracts at most the true
piece. With savings and cube switched off this is the only subtraction, so there is no overlap
issue. Hence `M = cost − piece ≥ U·12∫_{E∩P} t_+²`.

(g) **Conclusion (P).** `negative > 8M` (strict, integers) gives
`∫_{E∩P}(−t)_+² > 8∫_{E∩P}t_+²`, contradicting `lem:eight` (L12c). Every bound in (a)–(f) holds for
every point of the closed leaf box. The bisection splits a box into two closed halves that cover
it, and a box fails (returns 0) when it reaches the width limit; closure means every leaf was
accepted. So a closed root box contains no centred polytope. With §1 this excludes the meridian
hole cells. **P + E.**

### 2.4 What is not covered

The `saving`/`second_gain` corrections (c22low, e25third, e28low), the `cube` first-moment test
(`a:simplex`/`a:tetra`), the early exits, and the z41N kernel. None is needed for S48l (2.2).
The z41N kernel remains an independent E confirmation (it closes both archive and cell boxes).

---

## 3. Claim 3: the quadrature is a lower bound of the transport integral

### 3.1 The integral

The transport trial (pr:1910-2036, Lemma `lem:transport`, `eq:trial`) is
`L_i = (3√R/2)∫24t∫_{Γ_i(t)} f_i d(ℓy) dt`. For rows independent of `y`, a finite partition into
convex cells with a fibre-monotone order, it is (thm61 PROOF Prop. 5.1/5.3, ledger **J6**, P — **C**)

`L_i = Σ_c w_c ∫_c 24 t f dt dℓ + Σ_E Δw_E ∫_E 24 t ℓ f dt`,

`w_c = (R_1^{3/2} − R_0^{3/2})/(R_1 − R_0)`, `Δw_E = w_above − w_below > 0` on interior crossings and
`3√R/2 − w_top` on the roof; edges on `ℓ = 0` carry nothing. This is the convention stated in
arms:327-349 ("Integrating a table of affine rows") and z43integral.md:11-17.

### 3.2 The properties that make the quadrature a lower bound

1. **Positivity of the measure.** `t ≥ 0`, `ℓ ≥ 0` on the domain; `w_c > 0`; `Δw_E > 0`. The last
   is fibre monotonicity, which both implementations assert on every subsegment (w48.nodes:
   `assert all(0 < Lw <= Hw …)`, using the *lower* end of the upper cell minus the *upper* end of the
   lower cell; z43weights `jumps` likewise, z43integral.md:15), together with "exactly one cell
   above and one below" on every subsegment.
2. **Concavity of the integrand.** `f = min_j(rows)` with affine rows `h(1−ℓ)+dt+gℓ`, hence concave
   on every triangle and every segment; its piecewise-affine interpolant at the **vertices** is
   `≤ f` (arms:331-333). The rule must be fed vertex values (thm61 Prop. 5.3 and its midpoint
   counterexample); both implementations evaluate at lattice vertices and subsegment endpoints.
3. **Exactness of the nodal weights for affine integrands** (so the rule computes the integral of
   the interpolant exactly):
   - triangle: `|det|(t_1+t_2+t_3+t_i)` against `24t` (arms:336-340, z43integral.md:17);
   - edge: `Δt(4t_iℓ_i + 2(t_1+t_2)(ℓ_1+ℓ_2))` against `24tℓ` (arms:345-349);
   - axis: `(b−a)(2t_i² + (a+b)²)` against `12t²` (arms:350-351).

   E: `quad48s` Q1-Q3, 2,000 random rational cases each, exact against an independent Green's-
   theorem integrator; control N1 (weight `Σt + 2t_i`) is never exact.
4. **The implementation is that rule.** `quad48s` Q5: for four first-calculation plans (a44 signs
   0/1, the h44wall plan, an a49 plan) the rational node weights of our `w48.nodes` satisfy,
   exactly, for `g ∈ {1, t, ℓ}` and both rounding ends,
   `Σ_v κ_v g(v) = Σ_c w_c T_c(g) + Σ_c (w_c Bot_c(g) − w_c' Top_c(g)) + roof·Roof(g)`, where the
   right side is computed independently from the cells' polygons. Controls N3 (roof omitted) and N4
   (wrong end of the jump interval) fail. Q6: the axial table brackets `∫12t²g`.
5. **Rounding.** First calculation: S48b (lf48 §3, P) proves that the stored columns
   `(⌊lo S⌋, ⌊lo x S⌋, ⌈hi x S⌉, ⌈hi y S⌉)` with `H ≥ G ≥ 0`, `0 ≤ ℓ ≤ 1` give lower bounds of each
   node term — **C**. Second calculation: columns `(w(1−ℓ), wt, wt, wℓ)` rounded down, down, up,
   down (z43weights.put/chunk; z43integral.md:19-23) and the value `h·w0 + d·w[d<0?2:1] + g·w3` is a
   lower bound of the node term because `h > 0` and `g ≥ 0` (asserted on every row in our
   `z48.pack`) and `d` picks the matching end. The `√` enclosures at `2^{−100}` give
   `w ∈ [lo, hi]`; splitting a large weight into nonnegative integer parts can only lower
   the result, since `min_j` of linear forms is superadditive (z43integral.md:23). **P**
6. **Monotone floors and interpolation in k** are S48b (lf48 §2, P) — **C**.

Consequently every computed quadrature value is `≤ L_i` (resp. `≤` the axial integral `n_σ`, `b`),
which is what Theorem 6.1 (J6) needs: lower bounds `n_σ`, `l_σ`, `b` may be decreased. Q4 checks
the concavity step directly: on 400 random concave cases the vertex rule never exceeds the exact
integral; on the thm61 example the vertex rule gives −12 ≤ −17/2 and the midpoint rule −8 > −17/2
(control N2 fails, as it must).

Rounding direction summary: lower weights on nonnegative-coefficient terms, the upper `wt` column on
negative slopes, everything floored before comparison; the axis and both arms are added before the
cube-root score, whose monotonicity (J6: "making m larger or any of b, n_σ, l_σ smaller can only
increase the left side", pr:1772-1773) makes the lower bounds safe.

**Verdict claim 3: P + E**, resting on J6 (Prop. 5.1-5.3 of thm61), S48b (rounding, k-interpolation)
and the assertions in our `w48`/`z48` code that ran on every plan used by the records.

---

## 4. Remaining assumptions (exact list)

- **C** L12c (`lem:eight`), J6 (transport lemma and cell/edge form), S66i/S57j (`lem:cos`), S48b
  (weight rounding and k-interpolation), lf48b C1d (our `m41.py` = archive log 4/4) and lf48d G8 /
  lf48b `assemble48` (which cells are holes).
- **Not used:** S48k's `.78`, `.10`, `d_2^S ≤ .8` box bounds, and the kernels' savings, cube and
  early exits.
- **Outside S48l:** the coverage of the reduced domain by the cell grid (S48j, S48g, S48k).
