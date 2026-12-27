# pricing3: the three pricing items still at A (C5, SHARE, levels fallback)

19 December 2026. A check of the third group of internal pricing lemmas that were taken as stated. The readers
are `research/f13_final` at commit **423da1f6**, extracted with `git archive 423da1f6 research/f13_final` into scratch.
No reader is imported by any script here.

> **About this note.** A working review, kept as the record of a check. Commit names refer to the development history,
> not to this repository, and the readers under `research/f13_final` are not part of this release. Where the note calls
> something open or taken as stated, the current status is the one in `../publish_ready/CLAIMS_LEDGER.md`.

## Verdicts

| # | Item (as the code uses it) | Code | Verdict | Certificates changed? |
|---|---|---|---|---|
| 1 | **C5: sector integration with integer outward rounding.** Negative side: exact fans; inner triangles 0, W_k/u_k, W_{k+1}/u_{k+1}; tangent lower bound of the convex, decreasing F(u,v) at any c > 0; base floored, weights rounded up. Positive side: exact outer triangles over the winner intervals of W(t) = (1−t, tT/τ) (`squareprice`), plus two tail integrals. | `paths/price.py:4-21`; `turns/anchor39.py:11-29`; `turns/third39.py` (same `reprice`); `forks/late_direct.py:5-28,74-85,127-132,133-146`; fans `tilted.py:103-105`, `first39.py:84-86`, `late_direct.py:74-85` | **P** | no |
| 2 | **SHARE pricing rule** λ = (.068,.083,.125,.136) at tilts (.04,.07,.15,.40) on each sign, remaining weight .176, ordinary weight .588 = .176 + .412, valid for every actual split r ∈ [0,1] at R ≥ 6.80 (`turns/SHARE.md:25`). | `turns/SHARE.md:3-80`; used at `turns/pen39.rs:92`, `turns/third39.rs:153,261`, `paths/short3.rs:80`, `leaf.rs:92` | **P** | no |
| 3 | **DP fallback ("levels")**: predecessor bound D = ρ_b(aligned_b − d·sine_b) with d ∈ {0,.210,.290}, d ≤ tan(b−a) by integer cross/dot test; penultimate fee on x > 0 probes when the penultimate beats the last (`pen39`); in `third39` also the payment of the row at a on probes in [a,b), the uncharged ≤5-inclination transition, and the rank-j radius caps. | `turns/pen39.rs:27-124,140-146`; `turns/third39.rs:68-70,97-186,187-304,320-328`; `turns/anchor39.py:31-78`, `turns/third39.py:188`; design text `turns/ANCHOR39.md:108-236` | **P** | no |

All three hold under the weak convention (boundary contact counts as unstable; a weak link is q_j·q_p ≥ |q_j|²).
None uses general position. No GAP, no fix, no certificate change.

**Restated pricing2 verdicts** (details in s.4):

| pricing2 # | Was | Now |
|---|---|---|
| 2b SHORT3 physical option | P, conditional on C7/SHARE | **P** (SHARE is item 2 here; SORTED/VERTICAL are pricing1 items 2-3) |
| 2d LEAF physical shift | composition P, conditional on C7 | **P** (`leaf.rs:92` carries exactly the SHARE weights) |
| 3 six39 composition | P, conditional on C5, C6, C7 (gm > 0), gain39 | **P**. C5 is item 1 here; C6 is pricing1 item 1; the physical mode of six39 runs through `first39.table(..., pen=0)` → `tilted.rs` with the BALANCED weights (pricing1 item 3), so it never depended on SHARE; gain39 was already P. |

Also covered as a consequence: `first39.py` with `pen=1` uses `turns/pen39.rs` (items 2 and 3), and T6597's upper
readers `turns/anchor39.py`, `turns/third39.py` (pricing1's stated scope limit) now have their SHARE coefficients and
their extra DP branch proved.

Labels: **P** = proof checked here, and the code checked to implement exactly the proved statement (outward rounding,
strict/weak comparisons). File:line references are to the pinned tree.

---

## 0. Conventions and inputs

- T = 64·10⁹. `up(a,b)` is the exact ceiling. Rust `/` truncates toward zero; `div_euclid` is the floor. Every `/`
  with a possibly negative dividend was checked sign by sign.
- Polar rows satisfy |q| ≤ 1. The factor-eight section test is N_lower > 8P_upper, with the readers' scaling
  N = T·4∫(−H)₊², P = T·32∫H₊² (ties5888 C4, P).
- Cited as P: ties5888 C0–C4; pricing1 items 1–3 (signed-walk DP skeleton incl. sorted saturated radii, the
  "aligned predecessor dominates" lemma s.1(b), one common signed fraction s.1(c), the SORTED pair bound and fee
  lower bound s.3.6–3.8, the BALANCE constants s.3.2–3.4); pricing2 items 1–3 (geometry of the six39 cuts and
  of the points fed to `squareprice`).

## 1. C5 — sector integration with outward rounding

### 1.1 Statement as used

*Negative side* (`paths/price.py:4-21`; `turns/anchor39.py:11-29`, identical body; `turns/third39.py` likewise).
Rays (z,x,f,·) form a fan with x_l = l·T/N, z_l = |x_l| − T − τx_l//T, τ = t·T/1000 (`tilted.py:103-105`,
`first39.py:84-86`, N = 100; `late_direct.py:74-85`, N = 80). The third field f is an upper bound on the gauge of the
body K at W_l. With a = T − |x|, b = T − |y|, q = a² + ab + b² and any c > 0 (here c = max((f+d)//2, h(W_k+W_{k+1})//2T)
from trial points; `assert c>0`):

  base = Σ ⌊5qT³/(3Nc⁴)⌋,  w_k += ⌈(q + a(2a+b))T⁴/(3Nc⁵)⌉,  w_{k+1} += ⌈(q + b(2b+a))T⁴/(3Nc⁵)⌉,

and the returned lower bound is base − ⌈Σ f_l w_l / T⌉, linear in the supports with the returned weights.
`late_direct.negative` (127-132) uses the exact inner-triangle value ⌊T³(a²v² + abuv + b²u²)/(3N(uv)³)⌋ instead.

*Positive side* (`late_direct.py:5-28,133-146`). `squareprice(τ, pts)` sums, over each pair p that wins on a
t-interval of W(t) = (1−t, tT/τ), the value ⌈8T⁶τ³·det·(u² + uv + v²)/(3(AB)³)⌉. `pos` adds the left tail
⌈8T²/(3τ)⌉ and the right tail ⌈8T³τ³/(3a_x³(a_xT − τ⌈LC/T⌉))⌉.

### 1.2 Proof, negative side

1. **Fans are exact.** T % (1000N) = 0 for N ∈ {80, 100}, so τx_l/T is an integer and H(W_l) = z_l + τx_l/T =
   |x_l| − T = −a_l exactly. Consecutive rays lie on one linear piece of |x| − T (the vertex is l = 0), so
   det(W_l, W_{l+1}) = −T²/N exactly. The end rays x = ±T lie on H = 0, so the sectors tile {H < 0}.
2. **Inner triangle.** 0 is interior to K, and W_l/u_l ∈ K whenever u_l ≥ G(W_l). By convexity the triangle
   0, W_k/u, W_{k+1}/v lies in K ∩ sector. H is linear, vanishing at 0, with H = −a/u, −b/v at the other vertices,
   so ∫H² = area·(H₁² + H₁H₂ + H₂²)/6 = T²(a²v² + abuv + b²u²)/(12N u³v³). Times 4T this is exactly the
   `negative` summand; flooring is outward.
3. **Any tangent is valid.** F(u,v) = a²u⁻³v⁻¹ + ab u⁻²v⁻² + b²u⁻¹v⁻³ is a positive sum of monomials with negative
   exponents, hence decreasing in each argument (so the upper bounds f ≥ G may replace the gauges) and convex
   (each monomial is log-convex). Its tangent plane at (c,c) is
   F ≥ 5q/c⁴ − [(q + a(2a+b))u + (q + b(2b+a))v]/c⁵ (∂_uF(c,c) = −(3a² + 2ab + b²)/c⁵ = −(q + a(2a+b))/c⁵ and
   q + 4q = 5q). This holds for every c > 0, so the float-free, trial-point choice of c only affects tightness.
4. **Rounding.** base is floored; the weights are rounded up and multiply supports f ≥ 0 and are subtracted with a
   ceiling. Every step lowers the bound. The third return value Σ(⌊|W|⌋+1)w is an upper bound on Σ|W|w and is used
   only as a Lipschitz allowance.

### 1.3 Proof, positive side

The body is contained in {X : p·X ≤ 1 for the given points} (which points are fed in is pricing2 item 3, P). On the
first quadrant every ray meets H = 1 at a unique W(t), and the radial boundary on a winner interval [t₁,t₂] of p is
W(t)/(p·W(t)). So the region in that sector is **exactly** the outer triangle 0, W(t₁)/s₁, W(t₂)/s₂ (s = p·W).
With H = 1/s at those vertices, 32T∫H² = 8T⁶τ³det(u² + uv + v²)/(3(AB)³) in the code's integer normalisation
(A, B are the scaled s₁, s₂; u = Ad, v = Bb). The winner intervals are found by all pairwise comparisons with exact
integer cross-multiplication; pairs with det ≤ 0 contribute nothing; `assert A>0 and B>0`. Each summand is rounded
up, so the total is ≥ exact and ≤ exact + #pairs. The two tails are the exact integrals of their regions
(8T²/(3τ) for the left tail; for the right tail the region bounded by the point L·u on the segment from 0 to the
anchor), rounded up.

### 1.4 Code check (`c5_check.py`, `c5_check.log`)

- The pinned functions are **not imported**: the script reads the source text from the archive, cuts out the single
  function definitions with `ast`, and executes each alone in a namespace holding only T, up, isqrt and a stub
  `cover` whose `trial()` returns the test's trial points. No module-level reader code runs.
- **F**: fans exact for every t = 1..999 (H = −(T − |x|), det = −T²/N, ends on H = 0).
- **N**: 300 random polar sections per seed (bounded polygons, checked exactly by angular gaps < π), random upper
  supports u_l ≥ G(W_l), random trial points. Every pinned lower bound (`price`, `anchor39`, `third39`, `negative`)
  is ≤ T·4∫_{K∩{H<0}} H² computed exactly. Max ratios ≈ .97–.98.
- **P**: 300 `squareprice` instances ≥ T·32∫ (exact) and within #pairs units (min ratio 1.000000000000); both tail
  formulas equal the exact integrals rounded up.
- **C**: negative controls (constant 3N/2 instead of 3N; supports ×0.9) are detected.
- Seeds 1 and 2: **PASS**, rc = 0.

## 2. SHARE — the pricing rule λ = (.068,.083,.125,.136)

### 2.1 Statement as used

At R ≥ 6.80, for **every** actual split r = J₊/(J₊ + J₋) ∈ [0,1], with tilts t = (.04,.07,.15,.40) and the same
λ on both signs,

  R + Σ_{σ,i} λ_i (G(a − t_iℓ_σ)^{−3} − R) ≤ 8   (`turns/SHARE.md:9-13`, row `SHARE.md:25`).

In the kernels this is the blend .176·(ordinary) + Σ_i λ_i·(two copies at tilt t_i): one undiminished copy per tilt
is merged with the ordinary weight, 588 = 176 + 412 with 412 = 68 + 83 + 125 + 136, and the diminished copy pays
2·t_i·ht·gain (`pen39.rs:92-94`, `third39.rs:153,261-264`, `short3.rs:80` with 2t_i = 80,140,300,800 thousandths
over M, `leaf.rs:92`). Since .176 + 2·.412 = 1, the copies are a convex combination.

### 2.2 Reduction (re-derived)

Let b = R^{−1/3} ∈ [½, B], B³·6.8 ≥ 1 (B = .527834 rounded up), S = (2b−1)(1+b)², ν = σe, p = (1−ν)/2,
W_i = (1+ν)t_i/b, deficits d_i, d = d₄, h = d/b, q_i = d_i/d, X_i = 1 + W_i − hq_i, g(x,y) = (x+y)/(x²y²),
H(z) = Σ_{k=1}^{3}(1−z)^{−k}, P = p(2b³ + Σ(q_i − q_{i−1})g(X_{i−1},X_i)), and
L = (1+b)²/(4b² + 2b + 1)·Σλ_i q_i H(hq_i).

1. **Gain per sign.** By pricing1 s.3.3, Δ_σ(t_i) ≤ d_iF(b,d_i) with F(b,s) = ((b−s)^{−3} − b^{−3})/s. Since
   (1−z)^{−3} − 1 = zH(z), F(b, b·hq) = b^{−4}H(hq). And 8 − R = S·(4b² + 2b + 1)/(b³(1+b)²). Hence
   Σ_iλ_iΔ_σ(t_i)/(8 − R) ≤ hL_σ/S.
2. **Budgets with the actual split.** Per sign J_σ ≥ dP_σ^{BLEND}/(6b²k_σp_σ) (pricing1 s.3.4(i)); k_σp_σ = (1−e²)/2
   for both signs and J = S/(3b²(1−e²)), so J_σ ≥ (dP_σ^{BLEND}/S)·J, i.e. hP_σ ≤ r_σS with P = bP^{BLEND}, r₊ = r,
   r₋ = 1 − r.
3. **Imbalance.** The BALANCE proof (pricing1 s.3.4) uses only J₊ ≥ rJ, which holds with equality for the actual r.
   So e ≤ min(E(b), .076 − .032r − .19d), E(b) = (4b² + 4b − 3)/3, with the actual r and any lower bounds on r, d.
4. **Multipliers.** If γ_± ≥ 0 with rγ₊ + (1−r)γ₋ ≤ 1 and L_σ ≤ γ_σP_σ on each sign, then
   gain/(8 − R) ≤ Σ_σ hγ_σP_σ/S ≤ rγ₊ + (1−r)γ₋ ≤ 1. Zero deficit gives zero gain; S = 0 forces zero deficits.
5. **Simplex.** q lies in the hull of v^{(j)}_i = min(1, t_i/t_j) (pricing1 s.3.3).

### 2.3 Branch-and-bound devices (all proved)

- P increases in b and in h (X decreases, g decreases in each argument, 2b³ increases) and, on the plus sign,
  decreases in e. On the minus sign P increases in e (p up, W down), so e = 0 is worst. L does not involve e.
- The L coefficient (1+b)²/(4b² + 2b + 1) decreases in b (derivative numerator −6b(1+b)).
- **Convexity of P in q** (`SHARE.md:74-80`, re-derived): for h > 0,
  h(P/p − 2b³) = Σ(W_i − W_{i−1})g(X_{i−1},X_i) + X₄^{−2} − 1, by substituting hΔq_i = ΔW_i − ΔX_i; g(x,y) is twice
  the integral of the inverse cube along the chord, so the right side is convex in q. A tangent plane at the vertex
  average bounds P below on the whole cell. W may be rounded **up** to W'' in the tangent because Δq ≥ 0 and g
  decreases. L is convex in q, so its vertex values bound it.
- **Lagrangian test**: on a cell, L ≤ γP + μ(hP − rS) for some μ ≥ 0 suffices (the budget term is ≤ 0 where the
  budget holds); cells with hP > rS everywhere are cut.
- h_max from P ≥ p(2b³ + g(1, 1 + W₄)) (Abel summation, `SHARE.md:54-61`) and the budget.

### 2.4 Exact check (`share_check.py`, `share_check.log`)

Independent integer branch and bound: scale 2⁶⁴ with explicit outward rounding, exact simplex coordinates at
lcm(t)·2⁵⁶, split on the coordinate of largest normalised width (40Δb, 7Δh, simplex edge). Multiplier plan
(r-interval, γ₊, γ₋), each satisfying rγ₊ + (1−r)γ₋ ≤ 1 at both interval ends exactly:

| r | γ₊ | γ₋ | nodes + | nodes − |
|---|---|---|---|---|
| [0,.5] | 1.0200 | .9750 | 1,007 | 10,501 |
| [.5,.8] | 1.0150 | .9300 | 9,137 | 13,537 |
| [.8,.9] | 1.0080 | .9250 | 34,583 | 3,925 |
| [.9,.95] | 1.0035 | .9250 | 127,803 | 3,783 |
| [.95,.98] | 1.0015 | .9250 | 389,329 | 3,783 |
| [.98,1] | 1.0000 | .9250 | 1,677,727 (depth 46) | 3,783 |

- selftest: 300 random cells, tangent lower bound ≤ P and L upper bound ≥ L exactly at every vertex.
- **PASS**: 2,278,898 nodes, 472 s.
- Exact witness that the margin is real but thin: at the SHARE λ the best scanned L/P is .998380 (margin .16%).
  With λ₄ = .150 the statement is **false**: b = .52783, h = 69/500, vertex 3, r = 1 gives hP ≤ rS and
  L/P = 1.041522 (exact).
- **Negative control** (λ₄ = .150, r ∈ [.9,1], γ₊ = 1): the search gets stuck, as required.
- The pinned receipt `turns/share.txt` (19,754,097 cells) used a different splitting rule; the conclusion agrees.

### 2.5 Code check

The kernels carry exactly λ·1000 = 68, 83, 125, 136 at tilts 40, 70, 150, 400 and ordinary 588
(`pen39.rs:92`, `third39.rs:153,261`, `short3.rs:80`, `leaf.rs:92`; `leaf.rs` adds its ordinary part separately).
Per-copy weights are rounded **up** (`up(weight·w,1000)`), so Σ ≥ w; fees ht = ray.ht·gain·2·tilt/10⁶ are floored
(nonnegative), i.e. payments are lower bounds. The fee sides are as SORTED requires (pricing1 s.3.7–3.8).

## 3. The DP fallback ("levels")

### 3.1 Statement as used

Walk labels are sorted by inclination; a < b < c are the last three distinct inclinations, B, C the penultimate and
final signed scores at sorted upper radii, A the row at a. For a probe (ray) at inclination γ with transverse sign x:

- `pen39.rs:52-58`: per ray, mid = B₀ (score at the penultimate tent breakpoint ξ₀ = mi/1000, rounded up) and
  sine = ⌊(|x|c − zs − |x| − |z|)/T⌋₊.
- `pen39.rs:59-61,81-85`: for each level d ∈ {0, .210, .290} a separate last-step table. On rays with
  s1 > s2 (B beats C), x > 0, gain bi > 0 and d > 0, replace (base, winner, gain) by
  (max(s2, r·max(B₀, prev))₊, s1, bi), prev = aligned_B − ⌊sine·d⌋, i.e. charge B's fee.
- `pen39.rs:140-146`: at the two-turn stage the child table is `last[sel]` with sel the largest index such that
  1000·cross ≥ d·dot for the incoming edge a → b, i.e. d ≤ tan(b − a) when dot > 0, all levels when dot ≤ 0.
- `third39.rs:97-186`: the same one-turn stage with B's gain from `midloss`.
- `third39.rs:187-217`: an **uncharged** transition to an aligned stop on the next row, separate from the physical
  options.
- `third39.rs:219-303`: on probes in [a, b) (`first[i]..first[j]`), winner s2 = aligned A, runner
  s1 = r·max(A₀, prev_A, ⌈f·aligned_B⌉)₊, fee from `priorloss`, no fee when s1 ≥ s2, ga = 0, d = 0 or x < 0
  (line 255); child table `last[sel]` for the edge a → b.
- `third39.rs:320-328`: at three turns the child table is `before[sel]` for the edge entering a.
- `anchor39.py:31-78` and `third39.py:188`: terminal radius caps U·cos^j(d₀/j) at rank j = 6 (anchor39) and
  j ∈ {6, 5, 4} for c, b, a (third39); callers pass k = 6.

### 3.2 Target objective

By pricing1 s.3.6–3.8 the physical test needs, per ray with weight w and floor f,
.176(M − f)₊ + Σ_c λ_c(Φ_c − 2f), where M is the maximum score and Φ_c bounds the **sum of the two signs' maxima**
at tilt c. With payments of total at least F_X on the two signs for a charged label X:

  Φ = max(2D, 2B − F_B, 2C − F_C, B + C, B + D, C + D)   (ANCHOR39.md:131-140)

Proof: on each sign the maximum is attained by D (earlier rows; zero and the floor are included by raising D), B or
C, minus that label's payment on that sign (≥ 0). If both signs choose the same label X the payments sum to ≥ F_X;
otherwise drop the payments. Signed scores are affine in the fractions on each tent piece, so the bound is convex
jointly in them and the fraction of C may be kept common (tested at −1, ξ₀, +1) while that of B is maximised per
probe. On [a, b) the same argument with one payer gives Φ_A = max(2O, O + A, 2A − F_A) (pricing1 s.3.7).

The DP value on a ray is .588(M' − f)₊ + Σλ_c(copy_c − f)₊ (two-slope event form, pricing1 s.1, s.3.7). Since
.588 = .176 + .412 it suffices that **M' ≥ M and M' + copy_c ≥ Φ_c** on every ray and copy.

### 3.3 Lemmas

**F1 (predecessor bound).** With saturated sorted radii (pricing1 s.1(a)), every row P earlier than b satisfies
ρ_P ≤ ρ_b/cos(b − θ_P) when b − θ_P < π/2 (Π cos d_i ≥ cos Σd_i for acute steps). Write
g(θ) = z cos θ + |x| sin θ, so g' = |x|cos θ − z sin θ. On rays at or beyond b (γ ≥ b, i.e. `t ≥ first[b]`),
g'(b) ≥ 0. If g(θ_P) ≥ 0 then ρ_Pg(θ_P) ≤ ρ_b g(b − Δ)/cos Δ = ρ_b(g(b) − tan Δ·g'(b)) ≤ ρ_b(g(b) − d·g'(b)) for
Δ = b − θ_P ≥ b − a and 0 ≤ d ≤ tan(b − a). If Δ ≥ π/2 then, for x > 0 (ray angle ψ ∈ (0, π), θ_P ≥ 0,
ψ − θ_P ∈ [π/2, π]), g(θ_P) ≤ 0, below the floor. So D ≤ max(ρ_b(aligned_b − d·sine_b), f).

**F2 (rounding of F1).** a.c, a.s are truncated toward zero, so |x|·a.c − z·a.s exceeds T·g'(b) by less than
|x| + |z|; subtracting |x| + |z| and flooring gives a lower bound; `.max(0)` keeps sine ≥ 0 (valid since g' ≥ 0).
aligned is rounded up (`pen39.rs:22-25`), sv·step/1000 is floored with nonnegative operands, so prev ≥ the bound.
The test 1000·cross ≥ d·dot is exact on the integer grid vectors (`pen39.rs:141-144`); levels[0] = 0 always passes
since cross > 0 for j > i, so `unwrap` cannot fail. The DP radius at b is ≥ the true ρ_b (edge factors rounded up,
`pen39.rs:36`); where the bound is ≥ 0 a larger radius only enlarges it, where it is < 0 the predecessors are below
zero anyway.

**F3 (case C ≥ B_*).** Charge C with runner-up B_* = aligned B: this is the unmodified branch (`pen39.rs:85`), covered
by pricing1 s.1 and s.3.7.

**F4 (case B_* > C, x > 0, the levels branch).** Take M' = B_* (ordinary winner; ≥ D by F1 with d = 0, ≥ C) and
copy = max(R, B_* − F_B(1)) with runner R = max(C, B₀, D_bound, f). Then M' + copy ≥ each term of Φ:
2D, B + D, C + D, B + C ≤ B_* + R; 2C − F_C ≤ B_* + C; and 2B(ξ) − F_B(ξ) ≤ B_* + B₀ for ξ ≤ ξ₀ (B increasing in ξ,
F_B = 0), while on [ξ₀, 1] it is affine in ξ, so ≤ max(2B₀, 2B_* − F_B(1)) ≤ B_* + copy. C enters through s2 at
the side tested; endpoints in ξ_C suffice by convexity. The kernel's swapped triple (base = max(s2, r·max(B₀, prev))₊,
winner = s1, gain = bi) yields exactly this copy in the two-slope event form, and F_B(1) = 2·tilt·ht·gain/10⁶ is
floored, a lower bound. Probes with x < 0 or bi = 0 or d = 0 keep the unmodified branch, which is already valid
(F3 / pricing1), so the extra option only lowers a valid bound where it is valid.

**F5 (payment at a, third39).** On γ ∈ [a, b) aligned saturation makes A_* = aligned A the maximum: later rows are
bounded by aligned B at ρ_b ≤ f·ρ_a, because ρ_a cos(b−a)cos(b−γ) ≤ ρ_a cos(γ−a) for γ ≤ b; predecessors of a are
bounded as in F1 with the gap entering a (selected at three turns by `before[sel]`). So M' = s2 is valid even when
the runner bound s1 ≥ s2 (line 255 then uses slope s2 with full weight, ≥ .176(M−f) + Σλ(Φ − 2f) since Φ ≤ 2A_*).
Otherwise copy = max(s1, A_* − F_A(1)) gives M' + copy ≥ Φ_A exactly as in F4. These probes are disjoint from those
at b onwards, so no common fraction is needed; each payment uses the same actual slacks.

**F6 (radius caps and the uncharged stop).** With six distinct positive inclinations after rounding, the label of
rank j has radius ≤ U·cos^j(d₀/j) (stop the original path on first reaching d₀; it has ≤ j edges; spherical triangle
inequality and the product bound; ties5888 C2). With ≤ 5 distinct inclinations, the uncharged transition at two
turns (`third39.rs:187-217`) inserts the aligned stop; the "previous" array there holds the plain aligned stopping
prices because the physical one-turn values are stored separately in `last`. Extra options are harmless because the
DP takes a maximum.

**F7 (continuation).** Every fixed-continuation objective is convex and nondecreasing in the incoming radius: the
event slopes s1, s2 are ≥ 0 after `.max(0)` and the positive parts are taken before the nonnegative charges. So the
Q-chord interpolation (`third39.rs:203-216,286-301`, with `assert!(delta>=0)`) and the angular curvature costs of
pricing1 s.1 apply unchanged.

### 3.4 Brute force (`levels_brute.py`, `levels_brute.log`)

The pinned `pen39.rs` and `third39.rs` were compiled with `rustc --edition 2021 -O -C overflow-checks=yes` into
scratch (rustc 1.97.0). For random small instances the script enumerates **every** strictly increasing grid walk
with acute exact gaps and exact saturated radii and evaluates the target of s.3.2 in exact Fractions, scoring every
row explicitly (no domination shortcut). ξ_C is sampled at −1, ξ₀, 1 and 11 interior points; ξ_B, ξ_A are
maximised per probe. The DP must be ≥ T·H·brute at every radius index. Mutants (copies with levels [0,0,0]) measure
how often the fallback actually lowers the price.

| run | instances | positive radius points | DP ≥ brute | max brute/DP | fallback active (points / instances) |
|---|---|---|---|---|---|
| pen39, seed 1 | 200 | 838 | everywhere | 1.000000 | 47 / 19 |
| third39, seed 1 | 200 | 859 | everywhere | 1.000000 | 58 / 29 |
| pen39, seed 2 focus | 300 | 1,064 | everywhere | 1.000000 | 103 / 44 |
| third39, seed 2 focus | 300 | 1,065 | everywhere | 1.000000 | 81 / 38 |

A ratio of 1.000000 means the bound is attained on some instances (it never exceeds 1). All runs rc = 0. Controls:

- **negative control**: binaries fed gain tables ×3 must fall below the true-gain brute force somewhere (detected);
- **remark k1**: `pen39` with k = 1 and `third39` with k = 2 drop the terminal edges from their output and are not
  valid in that mode; the callers always pass k = 6 (`anchor39.py:70-78`, `third39.py`), so this is not used.

Weight rounding (`up(weight·w,1000)` summing to ≥ w) can make the pinned DP a few units *larger* than the mutant
without levels; this only loosens the bound and is not a soundness issue.

## 4. Restated pricing2 verdicts

- **2b SHORT3 physical option** (`paths/short3.rs:60-82`): the blend at line 80 is exactly SHARE (item 2) with the
  SORTED/VERTICAL steps of pricing1 items 2–3. **P**, unconditional.
- **2d LEAF physical shift** (`leaf.rs:91-92`): exactly the SHARE weights. **P**, unconditional. (Second readers
  only.)
- **3 six39 composition**: C5 is item 1 here; C6 is pricing1 item 1. In physical mode (gm > 0) `six39.py:40` calls
  `first39.table` with pen = 0, and `first39.py:56` then selects `tilted`, whose weights are BALANCED (pricing1
  item 3, P), not SHARE. gain39 was P. **P**, unconditional.

## 5. Files and replay

| File | What |
|---|---|
| `README.md` | this note |
| `c5_check.py`, `c5_check.log` | item 1 (seeds 1, 2; 300 each) |
| `share_check.py`, `share_check.log` | item 2 (`all`: selftest, main, witness, control) |
| `levels_brute.py`, `levels_brute.log` | item 3 (seed 1 × 200, seed 2 focus × 300, control, k1 remark) |
| `SHA256SUMS` | checksums of the above |

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
S=/tmp/scratch; mkdir -p $S/arch $S/bin
git archive 423da1f6 research/f13_final | tar -x -C $S/arch
for k in pen39 third39; do
  rustc --edition 2021 -O -C overflow-checks=yes $S/arch/research/f13_final/turns/$k.rs -o $S/bin/$k
  # mutant used only to measure how often the fallback is active
  sed -E 's/levels ?= ?\[0i128, ?210, ?290\]/levels=[0i128,0,0]/' $S/arch/research/f13_final/turns/$k.rs > $S/bin/${k}_nolevels.rs
  rustc --edition 2021 -O -C overflow-checks=yes $S/bin/${k}_nolevels.rs -o $S/bin/${k}_nolevels
done
P=research/closeout/paths/pricing3; cd /tmp
python3 -IBS $OLDPWD/$P/c5_check.py $S/arch 300 1          # and seed 2
python3 -IBS $OLDPWD/$P/share_check.py all                 # ~8 min
python3 -IBS $OLDPWD/$P/levels_brute.py $S/bin/pen39 $S/bin/third39 200 1 --mutants $S/bin/pen39_nolevels $S/bin/third39_nolevels
python3 -IBS $OLDPWD/$P/levels_brute.py $S/bin/pen39 $S/bin/third39 300 2 focus --mutants $S/bin/pen39_nolevels $S/bin/third39_nolevels
python3 -IBS $OLDPWD/$P/levels_brute.py control $S/bin/pen39 $S/bin/third39
python3 -IBS $OLDPWD/$P/levels_brute.py k1 $S/bin/pen39 $S/bin/third39
~~~
