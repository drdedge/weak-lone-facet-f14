# lf48d PROOF: the 4+8 cutoffs and domains (S48g)

Source: K. Jiang, *The Lone Facet Theorem*, Zenodo 10.5281/zenodo.25196536. Citations are
`member:line`: `arms` = `reproduction/arguments/arms.tex` (SHA-256 4ad5da2d…), `pr` =
`reproduction/arguments/principles.tex`, `setup` = `article/setup.tex`, all in the sources zip
(fe3381ae…). Program and note names (`a49group.py`, `h44short.md`, …) are members `tmp/…` of
`proof-data.zip` (1896f8d1…), read as text only.

Notation (arms:131-136, 156-171): `r_i = |q_i|`, `d_i = e·n_i = cos θ_i`, `b_i = cot θ_i`,
`g = sqrt(1+b²)`, `C_m(c) = cos^m(arccos(c)/m)` (setup:225-228), `C_1(c) = c_+`; angular scale
`a_i = r_i / C_i(d_i)`, length `k_i = 1/a_i`. Plane `J = e + .6Y`, `K = D − .16J`. A row on its
end at time `t ≥ 0` is `I − vt` with `I = 1/(εq·K)`, `v = −q·J/(εq·K)` (arms:183-186).
Heights are normalized by the arm's length: a line `a − vu` in unit time `u` becomes `ka − vt`
at `t = ku` (arms:285-291).

## 1. The two-cutoff lemma (arms:2301-2320; pr:2278-2287)

**Statement.** Let `0 ≤ ℓ ≤ 1`, `t ≥ 0`, `A > 0`. Suppose a row satisfies
`I ≥ I_0 + A(v − v_0)` and `v ≥ v_0`, and `H_* ≤ H < I_0`, where `H_*` is the true least
intercept on that end and `H` is a certified upper bound of it. Then

1. (assigned form) `I(1−ℓ) − vt ≥ I_0(1−ℓ) − v_0 t` for `t ≤ A(1−ℓ)`;
2. (unassigned form) `I − ℓH_* − vt ≥ I_0 − ℓH − v_0 t` for `t ≤ A`;
3. the row is not the reference (`I ≥ I_0 > H ≥ H_*`), so it may be assigned to sign zero by one
   global reflection of the two signs, and omitted from the sign-one axis estimate (pr:2263-2275);
4. the all-row correction (`b` in the score) is taken from sign zero, whose axis runs only to `A`
   (form 2 at `ℓ = 0`); beyond `A` no bound on this row is claimed anywhere.

**Proof.** Exact polynomial identities (checked in `tail48.py` T1 on {0,1,2}⁹, which proves them,
since each side has degree ≤ 2 in every variable):

    (I(1−ℓ) − vt) − (I_0(1−ℓ) − v_0t) = (1−ℓ)(I − I_0 − A(v−v_0)) + (v−v_0)(A(1−ℓ) − t)
    (I − ℓH_* − vt) − (I_0 − ℓH − v_0t) = (I − I_0 − A(v−v_0)) + ℓ(H − H_*) + (A − t)(v−v_0)

Every product on the right is of factors that are ≥ 0 under exactly the stated hypotheses. The
second identity is the text's "the second difference is at least (A−t)(v−v_0)". ∎

Both cutoffs are **closed**: at `t = A(1−ℓ)` and at `t = A` the last term vanishes and the
inequalities hold with `≥`. The only strict hypothesis is `I_0 > H` (item 3). Negative controls
(T1): the assigned form fails just above `A(1−ℓ)`; the unassigned form fails just above `A`;
the assigned form cannot be used on the sign-one domain `t ≤ A`; with `H < H_*` the unassigned form
fails at `v = v_0`.

**Consequence for the trials.** Sign zero carries the row in assigned form, so its trial domain must
lie in `{t ≤ min(A, T)(1−ℓ)}`. Sign one carries it in unassigned form, so its domain may be
`{t ≤ min(A, T(1−ℓ))}`, with `T` the cutoff of the other rows. The vertical side `t = A` has
`dt = 0`, so it contributes nothing to the boundary (terminal and jump) integrals of (6.11). The
polygon code skips vertical edges (`a49weights.py:106`, `x==t`). This is a finite-partition trial
in the sense of thm61 (T2), so Lemma 6.2 applies unchanged.

**Wording fix (F1).** The text states the sign-one domain but leaves the sign-zero domain
`t ≤ min(A,T)(1−ℓ)` and the range `0 ≤ ℓ ≤ 1` implicit. It also does not say that `A` is
normalized. The physical cutoff is `⌊1000·A·κ⌋/1000` with `κ = K[l] ≤ k_L` the left long-length
node (§3).

## 2. The device as implemented (code read as text)

`a49group.py:6-16` (and the same lines in `a49joint.py`, `a51pair.py:9-19`):
`large = min(2.32, ⌊2250K[l]/1000⌋/1000)`, `small = min(2.32, ⌊end·K[l]/1000⌋/1000)`, with
`end = 2030` (reversed `v ≥ 3`, zone 2), `2026` (same-side `v ≥ 18`, zone −4), a wall time `T_0`
(a49joint walls), or `2250`. Then `weights = [use(0, small, small), use(1, large, small)]`, and
the sign-one axis table is replaced by `use(1, large, large)[2]` when `small < large`.
In `a49weights.plan` (`a49weights.py:38-51`), `pair(v, sign, tags, cut)` with `T = tags[-1]` builds
the polygon `t + cut·ℓ ≤ cut` plus the wall `t ≤ T` when `T < cut`. It asserts both at every vertex.
- Sign zero: `cut = T = small`, so the domain is `t ≤ small(1−ℓ)`. This is form 1, and it lies
  inside the other rows' domain `t ≤ large(1−ℓ)`.
- Sign one: `cut = large`, wall `small`, so the domain is `t ≤ min(small, large(1−ℓ))`. This is
  form 2.
- Sign-one axis: to `large`, with the L8 row skipped because its gap is > 0 (`a46group.c` keeps
  zero-gap terminals only on the sign-one axis, lf48 §1). This is item 3.
- Sign-zero axis (all rows): to `small`. This is item 4.

`small·10⁶ ≤ end·K[l]` is asserted. A48 (`a48high.py:4-30`) uses the same pattern with
`h44wall.pair`, a cutoff `t = min(2320, ⌊edge·K[l]/1000⌋)`, `edge ∈ {2030, 2140}`, applied only
where `cap·K[l] ≥ 1000t` (cap = table derivative). It asserts `top > ref + 4`. **P.**

## 3. Same-side upper tail `v ≥ 18` (arms:2255-2258)

The archive tables `h43outer_*` (L2, 30 boxes) and `h44outer_*` (L3, 42 boxes) store per corner
`top` = a lower bound of `I/k` at `v = 18` and `slope` = a lower bound of `d(I/k)/dv`.
They come from the "direct" angular bound (`h43angular.py:156-176`, `plane`/`direct`). There the
test vector `(Y(1−sv), −Zv)` is affine in `v`, and the outer factor is checked positive with
positive `v`-derivative (`h43angular.md` "两尾及末行"). Hence the certified lower bound is affine
in `v` at each `(b, z)`. Its minimum over the box is concave, and for `v ≥ 18` it is
`≥ top + slope·(v − 18)`, because `v − 18 ≥ 0` multiplies a lower bound of the slope.
So `I ≥ k·top + (k·slope)(v − 18)`. This is the growth hypothesis of §1 with `v_0 = 18`,
`I_0 = k·top`, `A = k·slope`.

Exact data checks (`tail48.py` T4):
- min slope = 2.032170 (L2) ≥ 2.03 and 2.026295 (L3) ≥ 2.026;
- `min(top − ref)` = 33.455 (L2) and 33.741 (L3), all > 0. This gives `I_0 > H` with a large
  margin;
- for all 20 880 A48 records, `cap·K[l] ≥ 1000t`.

T3: `small ≤ end·K[l]/10⁶ ≤ slope·k_L` for all 17 nodes and every `end` in use, so the trial
cutoff never exceeds `A`. **P** (the table values themselves are certified by
`h43outer.verify`/`h44outer.verify`, not replayed here: **A**, S48i).

**Note (F2).** The text names 2.03 / 2.026. The programs use the per-table derivative, which is
2.14 on some A48 cells, and 2.026 for L2 in A51 zone −4. All of these are ≤ the certified
derivative, so this is not an error.

## 4. Reversed L8 (arms:2261-2297)

**Envelope.** The rows `a − vu` of the table are a certified lower envelope of every reversed L8
line on `0 ≤ u ≤ 2.03` (unit scale). For L2 this is the R8 rows of `h43outer.py:9-10`, guarded
by `a43guard` j = 7 and replayed exactly as lf48 G1 (E). For L3 it is `h44guard.py:9-10`, not
replayed (A).

At an intersection `(T, h)` of two consecutive active rows, `I − vT ≥ k_L·h` (scaled by `k_L`), so
`I ≥ k_L(h + vT) ≥ κ(h + vT)`, since `h + vT > 0` there.

Exact checks (T2):
- the archive rows equal the paper's tables;
- the slopes increase;
- the breakpoints are increasing in (0, 2.03]:
  - L2: 1/2, 1, 3/2, 9/5, 39/20, 2;
  - L3: 1/2, 25/24, 26/15, 37/20, 39/20, 2;
- every row is the minimum on its piece;
- the last row passes through (2.03, 1.20).

**Lemma (convex combination).** For `v ∈ [v_r, v_{r+1}]`, `h + vT` is the linear interpolation of
`a_r, a_{r+1}`. Write `v = λv_r + (1−λ)v_{r+1}`. Then

    (1−ℓ)I − vt ≥ λ((1−ℓ)κa_r − v_r t) + (1−λ)((1−ℓ)κa_{r+1} − v_{r+1} t)

for every `t ≥ 0` (and the same with `−ℓH` added). So the minimum of the two rows bounds the row
for all times, not only up to 2.03. This is checked on a grid in T2; it is linear in `v`, so the
endpoints suffice.

**Tails.**
- Left tail `v ≤ −.34`: `T = 0` and `I ≥ κ·a_1`, so `I − vt ≥ κa_1 + .34t`.
- Right tail `v ≥ 8`: `I ≥ κ(1.20 + 2.03v)`, which is §1 with `v_0 = 8`, `I_0 = 17.44κ`,
  `A = 2.03κ`. It is valid up to `t ≤ 2.03κ` inclusive. The negative control fails beyond 2.03.

**Zones** (`a49group.py:71-77`, `a51pair.py:99-106`; T2 checks the slices):

| zone | `v` range | rows used | cutoff | gap |
|---|---|---|---|---|
| 0 | `v ≤ 1` | the first five rows (−.34 … 1) | none | 0: the row is kept on both signs, as the text says |
| 1 | `[1, 3]` | rows 1, 3 | none | > 0 |
| 2 | `v ≥ 3` | rows 3, 8 | 2.03κ, two cutoffs (§1) | > 0 |

The a49joint walls replace zone 2 for `b_L ≤ .30, .40, .50, .60`. They use one point
`(T_0, 7.44 − 3T_0)`, so `I ≥ 7.44κ + T_0κ(v − 3)`: §1 with `v_0 = 3`, `A = T_0κ`. The point
supports are lf48 G2 and G3 (E).

**Non-reference margin (T5).**
- Max `ref` over the 45 S2 tables is 2.096054, and over the 45 S3 tables 1.710496.
- So `3.54 − 1.285·ref` is ≥ 0.84657061 (S2) and ≥ 1.34201264 (S3). These reproduce the paper's
  .846570 and 1.342012 exactly.
- The code (`term·1000 > ref·max(K)`) uses the left long length `κ = K[l]` for the intercept and
  the short length node for the deduction (`h − ⌈ref·k/1000⌉`), as arms:2282-2284 requires. **P.**

## 5. Other cutoffs (arms:2214-2216, 2232; a43domain.md; h43angular.md)

The single-cutoff rule pr:2278-2287 (iii) applies: a derivative bound `a` gives validity for
`t ≤ ka` (axis) and `t ≤ ka(1−ℓ)` (mixed). The text uses `a ≥ 2.32` for nonterminal rows and
`a ≥ 2.25` for L7. With `T = min(2.32, ⌊2250κ⌋/1000)` we have `T ≤ 2.25 k_L` and `T ≤ 2.32`.
`T = 2.32` from node 1.035 on, and `2.25·1.095 > 2.32` (T3). The left tail of the low and head
grids uses `I/k ≥ 1/(R_2|K|)`: since `r_8 ≤ r_2 = R_2/k`, `I = 1/(L_8·K) ≥ k/(R_2|K|)`, and the
slope is raised to the first node (`z44energy.md`). **P.** The derivative values are table data
(A, S48i). Zero rows: every cutoff is below its certified wall (J10, E).

## 6. Domain reduction: analytic steps (arms:1848-2056)

Each finite claim is checked in `dom48.py` (rational interval arithmetic: π by Machin, cos by
Taylor with remainder, arccos by bisection, sqrt by isqrt; 48 checks, 0 failures).

| step | text | re-derivation | check |
|---|---|---|---|
| `a_i` nonincreasing | 1851-1854 | `a_{i+1}/a_i ≤ cos φ·C_i(d_i)/C_{i+1}(d_{i+1})`, with `φ ≥ |θ_{i+1}−θ_i|` and concavity of `log cos` (all angles/(i+1) < π/2) | P |
| `B(u)` | 1864-1875 | `d/dy[yC_6(yu)] = cos⁵α sin7α/sin6α` with `yu = cos6α` (setup C_m′). Root at `α = π/7`, giving `B = C_7(−1)/(−u)` for `u < −cos(π/7)`, else `y = 1`. The bound itself: `r_8 ≤ r_2C_6(n_2·n_8)` (the last angle is 0), `n_2·n_8 = −y cos(θ_2+φ)` | D2 (grid sanity) |
| prefix short support | 1882-1890 | support `≤ max(C_3, .78C_5)` from `a` monotone. Late short support: the maximiser over `θ_3 ≤ arccos .8` is at the boundary iff `arccos .8 ≤ 3ψ/5`, true for `ψ ≥ 1.4` | D4 |
| long-radius failure | 1891-1903 | `−e/3 ∈ P°` forces some pole with `q·v ≥ cosδ/3`. Long poles: before `j`, `C_4(−cosδ)`. If `θ_j ≥ δ`, the angle to `v` is `π−θ_j+δ` and Jensen gives `.616cos^{m+1}((π+δ)/(m+1)) ≤ .616cos⁹((π+δ)/9)` (increasing in `m`). Otherwise `≤ .616C_7(−cosδ)` | D3 (6 + monotonicity) |
| `−.334` | 1906-1909 | `r_2 ≥ |L_j| ≥ −e·L_j ≥ 1/3` (marked `j ≥ 2`) and `r_2 ≤ (1+d_2)/2` give `d_2 ≥ −1/3` | D1 |
| order 4, 3, 2 | 1909-1913 | case logic with `a` monotone; gives `d_2^L > .10`, `a_2^L > .78` | P |
| balls `λ` | 1914-1925 | `C_i` concave with `C_i(0) > 0`, so `C_i(d)/d` is nonincreasing and `r ≤ (3/2)C_i(2/3)d`. `|q|² ≤ λe·q` ⇔ `r ≤ λd`. Values: 1.25 (=), 1.33108 ≤ 1.335, 1.37215 ≤ 1.374 | D5 |
| `d_6^L < .8` | 1934-1935 | if `d_5, d_6 ≥ .8`, then `−e·L_{7,8} ≤ r_6C_3(−d_6) ≤ C_3(−.8) = .30466 < 1/3` | D6 |
| `z` bounds | 1944-1947, 2041 | `.282² < .08`, `.300² ≤ .09`, `.316² ≤ .10` | D7 |
| lower angular limit | 1956-1966 | `r_i ≤ max_{θ′≤α} C_{i−1}(cosθ′)cos(θ_i−θ′)`; log-derivative `−tan(θ′/(i−1)) + tan(θ_i−θ′) ≥ 0` for `θ′ ≤ (i−1)θ_i/i`, so the maximum is at `θ′ = α` when `θ_i ≥ iα/(i−1)`. The ratio decreases in `θ_i` there. L4 at cot −.20: .79786 < .8, so `d_4 > −.19612 ≥ −.197`. S3 at cos −.20: .67217 < .78 | D8 |
| back to L3 | 2017-2027 | S3 at cot −.076: .779346 < .78. L3 at cot −.313: .799784 < .80, so `d_3^L > −.29871 > −.300` | D9 (thin but strict; negative control at −.050 fails) |
| domain table | 2037-2047 | cot ↔ cos of the cuts `d_2^L ∈ (.10, 2/3)`, `d_2^S ∈ (0, .8)`, `d_3^S < .8`, `d_3^L ∈ (−.05, .74)` (S2) or `(0, 2/3)` (S3): .1005, .8944, 4/3, −.05006, 1.10020, .8944 all inside | D10 |
| lengths | 2044 | `a > .78`, so `k < 50/39 < 1.285`; L3 `a > .8`, so `k < 1.25` | D11 |
| S3 length start | 2052-2056, h44short.md | `cot(3α/2) = 9/13` exactly (`cos α = 4/5`, `tan(α/2) = 1/3`). For `b ≤ .692 < 9/13`: `|S_3| ≤ C_2(.8)cos(θ−α) = (.54+.72b)/g`, so `k ≥ gC_3(b/g)/(.54+.72b)`, decreasing in `b`, so the right end binds. Start nodes 14, 13, 11, 9, 7, 4, 1 for `r = 0 … .6`; the archive rule gives the same nodes, each ≤ the bound. Negative control: the left end would drop lengths | D12 |

## 7. Coverage of the reduced domain by the first calculation (E)

`cover48.py` forms, from lf48's regenerated records (561 680, all with exact bound < 0, 8 corners
each), the union per (pivot pair, z band, L8 case, slope cell, b_L cell, b_S cell) of the
long-length bands.

L8 cases:
- same side: L2 `low` (31 cells of [−.65, 2.25] plus the left tail) or L3 `head` + `mid`;
  `main` (25 cells of [2.25, 18]); `top` (v ≥ 18);
- reversed: `rev0`, `rev1`, `rev2`.

Short lengths are inside each record: all 17 nodes, or from the D12 start node for S3.

Every cell is covered for `k_L ∈ [1, 1.285]`, except two meridian hole sets:
- 5 400 cell-slots with `k_L ≥ 1.165`, `b_L ≤ .30` (L2S2), closed by `z43radius` (arms:2362-2368);
- the 7 archive entries (97 cell-slots) with `k_L ≥ 1.165`, `b_L ∈ [.10, .20]` (L2S3), closed by
  `a51radius` (arms:2371-2389).

The a51radius box constants are exact: `cos(arccot .2) ≤ .196117` and `1/1.165 ≤ .858370`.
Negative control: removing one A49.2 band leaves 450 cells uncovered.

## 8. Ties and strictness

Boundary contact counts as unstable. Every step above uses only weak comparisons
`q_{i−1}·q_i ≥ |q_i|²` and weak `e·L_j ≤ −1/3`, as `a52domain.md` states. The Proposition's
"strict comparisons" (arms:99-102) is therefore not needed (F3, wording).

All cutoffs are valid at their closed boundary (§1, §4).

Strict inequalities are needed only in these places:
- `I_0 > H`: margins 33.46 (top) and 0.8466 (reversed);
- the record scores `< 0` (lf48);
- the strict exclusions of the closed boxes in the computer tests (h42M/h42Q sums 6 … 1781 > 0);
- zero-row walls strictly above cutoffs (J10).
