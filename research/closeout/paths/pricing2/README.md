# Pricing lemmas, group 2: lens bounds, short credits, six39

This folder re-derives the second group of the taken-as-stated (A) internal pricing lemmas that the T5888 (2+10) and
T6597 (3+9) closures rely on. The readers are `research/f13_final` at commit **423da1f6**. All of them were read from
`git archive 423da1f6 research/f13_final`, extracted into scratch. No reader is imported by any script here.

> **About this note.** A working review, kept as the record of a check. Commit names refer to the development history,
> not to this repository, and the readers under `research/f13_final` are not part of this release. Where the note calls
> something open or taken as stated, the current status is the one in `../publish_ready/CLAIMS_LEDGER.md`.

The verdicts marked *conditional* below became unconditional with [pricing3](../pricing3/README.md), section 4.

Scalar lemmas cited as already proved (P) are those that `research/closeout/paths/ties5888` re-derived: C0–C4,
L1–L5b and the saving identity. Lemmas from the *other* pricing group that are still A are named explicitly where a
verdict depends on them: C5, C6, C7 (SORTED / VERTICAL / SHARE pricing rule).

## Verdicts

| # | Lemma (as the code uses it) | Code | Verdict | Conditions |
|---|---|---|---|---|
| 1a | CHART depth-3 ancestor lens (obtuse_lens): bounds on X, the w-cap and the anchor witness, plus the price ≥ 8P on every box | `paths/obtuse_lens.rs:8-41,45-91,100-121`; called from `tilted.py:123`, `turns/anchor39.py:146`, `turns/third39.py:146` | **P** | none |
| 1b | REACH depth-4/5 ancestor lens (s50, s50five): r and rmin bounds, tangent cap, spherical-cap witness `cap_support`, refined 6-sector price | `forks/s50.rs:8-66,70-130,136-160`, `forks/s50five.rs` (diff: lines 49, 85-87, 93, 95, 115) ; called from `first39.py:106`, `forks/s50gain.py:69-70` | **P** | none |
| 1c | Path lens (second T5888 upper reader) | `forks/path_lens.py:13-89`; `forks/tip_check.py:168` | **P** | none |
| 1d | Chebyshev caps cos^k(θ/k) and guards; early/anchor45 bins | `paths/anchor45.py:11-19,34-53`, `forks/late_direct.py:56-66`, `paths/early.py:12-26` | **P** | none |
| 2a | SHORT3 short credit, non-physical part (g = 0): left-tail charge, dual fee, box trimming | `paths/short3.rs:6-12,13-40,44-85,86-109`; `paths/short3.py:9-24`; `short3b.rs` (REFINE) | **P** | none |
| 2b | SHORT3 physical option (g > 0): fee and the SHARE blend (588; 68/83/125/136 at tilts .04/.07/.15/.40) | `paths/short3.rs:60-82` | **P, conditional** | C7 / SHARE rule (other group, A) |
| 2c | ANCHOR39 `rough` short credit | `turns/anchor39.py:82-104` | **P** | none |
| 2d | LEAF shared three-edge short price | `leaf.rs:11-38,40-110`; `leaf.py:8-22`; `construct/leaf39.py` | **P** for the bounds; composition **P, conditional** | physical shift needs C7; second readers only (multi39, EARLY39), not part of the replayed certificates |
| 3 | six39 composition: depth-6 floor, upper end, pre/pos cuts, raw-ratio test, width test | `six39.py:7-42`; `forks/late_direct.py:67-73,74-85,86-98,99-113,133-146`; called from `last39.py:83-85` | **P, conditional** | C5, C6 (other group, A); C7 in physical mode (gm > 0); gain39 (P) |

**No GAP was found. No fix is needed. No certificate changes.**

There is one robustness remark, which does not affect soundness. `leaf.rs:6` (`sqrt_up` asserts a non-negative
radicand) and Rust `isqrt` on a negative `i128` abort the kernel when a box with no feasible point is probed. The
callers use `subprocess.check_output`, so an abort raises and the run fails closed. The differential run below hit this
once (`leaf:abort`, on a synthetic fan), and the Python port aborted on the same input. The certificates completed, so
it did not occur in them.

## Conventions

- Polar rows q_i satisfy |q_i| ≤ 1. The root e is the unit max-norm row.
- A weak link p → q means q·p ≥ |q|², which is equivalent to |2q − p| ≤ |p|: q lies in the ball on diameter [0, p].
- Integers are scaled by T = 64·10⁹. Box coordinates in D = 10⁶ units are q = D·tan(θ/2) (the stereographic parameter
  of the direction), with `direction(q) = (cos θ, sin θ)·T` rounded down.
- `up(a, b)` is the exact ceiling. Rust `/` truncates toward zero. Every Rust `/` whose dividend can be negative was
  checked sign by sign; `div_euclid` is the floor.
- The 8P identity: the excluded-box price is 8P = 32∫_{H≥0} H² over the polar section with H = z + τx. It splits into:
  - the first-quadrant hull integral;
  - the left tail (root only), worth exactly 8/(3τ), in `fixed`;
  - the right tail (anchor only), worth 8τ³/(3u³v), in `tailprice`.

  The factor-eight inequality N_lower > 8P_upper excludes a box.

## 1. Lens bounds

### 1a. obtuse_lens (depth-3 anchor)

**Statement used.** For a chain e → a → b → anchor at depth 3 with anchor direction θ ∈ [θ_i, θ_j] and normalised norm
n ∈ [n, r]:
- if (Z, X) = a (in the (e, e⊥) frame) lies in the box [z, p] × [x, q], then the box survives the prunes;
- the pruned X range still contains X;
- the returned `price` is at least 32T²·∫_{H≥0} H² over the hull of {e, a, b-witness, anchor} plus both tails.

`prefix` reports success only if `price < budget` on every leaf of the box tree.

**Proof.**

1. a is weakly linked to e, so Z² + X² ≤ Z, that is |a − e/2| ≤ 1/2. Hence X ≤ √(Z(1−Z)) ≤ √(top(1−top)) with
   top = clamp(1/2, z, p). This is the `q` cut at line 63, rounded up by +1.
2. b is weakly linked to a: |2b − a|² ≤ |a|² ≤ Z. The anchor is linked to b, so n ≤ b·u, where u is the anchor
   direction.

   Write a·u = Z cos θ + X sin θ. Then

   2n ≤ 2b·u = (2b − a)·u + a·u ≤ √Z + a·u.

   This gives the `bottom` cut, sX ≥ 2n − √Z − cZ, at line 65. √(Tp) + 1 rounds √Z up. The division uses s1 (the
   largest sine) when the right side is ≥ 0 and s0 (the smallest) when it is < 0. This is the correct outward choice
   for a lower bound on X, and the floor `div_euclid` is the right direction there.
3. The w-cap. Let v be the unit normal to u in-plane, w = b·v and A = 2b − a. Then 2w = a·v + A·v, and
   |A·v| ≤ √(|A|² − (A·u)²) ≤ √(Z − (2n − a·u)₊²), because A·u = 2b·u − a·u ≥ 2n − a·u.

   The code bounds:
   - a·v from above by `cross`;
   - a·u from above by `along`, so (2n − along)₊ ≤ (2n − a·u)₊;
   - Z from above by p.

   Each of these is rounded outward with `up` and +1, so w ≤ w_code. The prune `w < −T` is valid since |w| ≤ |b| ≤ 1.
4. **The witness.** The segment from the anchor (n·u) to b lies in the convex hull of the rows. Its point with
   v-coordinate w_code (clamped to w ≤ 0) has coordinates bz = az − w·s0/T and bx = (l·s0 + w·c1)/T, both rounded down.
   - w ≤ 0 is the obtuse side, the only one these trees use (wmax = T).
   - On that side, replacing w by the upper bound w_code moves the point towards the anchor, along the segment.
   - Coordinate-wise lower bounds of a hull point are lower bounds on its support in every first-quadrant direction
     W ≥ 0.

   The same holds for (z, x), the lower corner of the box containing a, and for (az, ax), the anchor's lower corner.
   L1 states that any tiling of the quadrant into sectors, priced with one valid support lower bound per sector, gives
   an upper bound on 32∫_{quadrant, H ≥ 0} H². So the polygon (T,0), (z,x), (az,ax), (bz,bx) prices an upper bound.
5. `first` (lines 8-41) splits the quadrant at the witness directions and prices each sector's triangle by the exact
   formula for ∫H² over a triangle with one vertex at the origin. Each term is rounded up.
6. Tails. `ax·T − τ·up(l·c1, T)` is the H-value of the anchor's lower corner. If it is ≤ 0, the box is not excluded
   (`Err([0;6])`, fail closed). Otherwise `tailprice = up³(T·τ/ax)` bounds τ³/u³, and the tail is divided by the
   lower `tail`. Both are rounded up.

The tree. A box is bisected on its longer side. Rust `(p+z)/2` has p + z ≥ 0 here, and `(x+q).div_euclid(2)` is
the floor. Both halves are pushed. So the leaves tile the root box [0,1] × [−½, ½], and that box contains every
admissible a.

`run` tiles [qmin, qmax] × [nmin, upper]. On each tile the budget is the error base minus max(charge(v), charge(w)).
`charge` is the linear interpolation of the hi/lo tables with every division rounded up. Success requires `price <
budget` strictly; a tie is not accepted.

### 1b. s50 / s50five (depth-4/5 anchor, REACH)

The extra ingredients, each proved:

- **r bound.** Let b = (Z, X) be the row at depth m = j − 2 and R = |b|. The depth-m telescoping bound (L1–L5b)
  is mR² − (m−1)R ≤ Z. Solving it gives R ≤ ((m−1) + √((m−1)² + 4mZ))/(2m):
  - for m = 2 this is (1 + √(1+8Z))/4;
  - for m = 3 it is (1 + √(1+3Z))/3.

  The extra cap R ≤ 5Z/3 for m = 3 comes from the REACH lower-region hypothesis Q_3 ≤ 1/2, where Q_3 is the
  stereographic parameter of b. That hypothesis gives cos∠(b, e) ≥ (1 − 1/4)/(1 + 1/4) = 3/5, so Z ≥ 3R/5.

  The initial boxes follow from the same facts. c is weakly linked to b, so R ≥ |c| ≥ c·u ≥ L.
  - For j = 5 this gives Z ≥ 3R/5 ≥ 3L/5.
  - For j = 4 it gives Z ≥ 2R² − R ≥ 2L² − L, because 2R² − R is increasing for R ≥ 1/4 and L ≥ .333.
  - The X ranges ±.65 (j = 4) and ±1 (j = 5) are the region's angle hypotheses and |b| ≤ 1.

  The exact check asserts each of these against the true configuration. All bounds are rounded up with +1, and
  `min(T)` applies.
- **bottom.** B ≥ 2L − R₊ is the same argument as 1a.2, with |2c − b| ≤ |b| ≤ R.
- **rmin.** |c|² ≥ L² + w², and |c| ≥ |(2L − along)₊, (bottom2 − 2w)₊| from the two coordinate projections of 2c − b.
  Then rmin > r ⇒ the box is empty, so `continue` is valid.
- **Tangent cap.** For anchor angles past θ0 = 2·atan(.5) (j = 4) or 2·atan(.65) (j = 5), the witness satisfies
  c·v ≤ −L·tan(θ − θ0). This is the support line of the cone the shorter rows lie in.

  The code takes the min over the corners for the numerator and the max for the denominator. Both are directed
  correctly. `den ≤ 0` means c·u ≤ 0 < L, so the box is infeasible: returning `Ok((0, budget))` adds no leaf price.
  This is sound because it is an exclusion of an empty set.
- **Spherical-cap witness `cap_support` (lines 44-50).** Let V = (m·a − e)/(m − 1). Then |V| ≤ 1 by convexity of the
  weak-link chain, and V·b/R ≥ (mR² − Z)/((m−1)R) = p (the `lower` argument).

  For the direction W = (a', b') of a sector edge, and q = W·b/R:

  W·a ≥ [W_z + (m−1)(pq − √(1−p²)√(|W|² − q²))]/m.

  This holds because f(β, Q) = βQ − √(1−β²)√(|W|² − Q²) is increasing in both β and Q on β, Q ≥ 0.

  The code computes q rounded down, both square roots rounded up (+1), and a floor division. So the result is a lower
  bound on the support, which is what `sector` needs. The requirement z, x ≥ 0 is enforced by the guard at line 54.
- **Refined price (lines 51-66).** The six sectors with the seven interpolated edge vectors (the determinant of each
  consecutive pair is the same and equals the factor 6 passed as `det`) are a tiling of the quadrant. L1 gives
  `min(coarse, total)` as a valid upper bound.

  The early return `fixed + coarse < budget` returns the coarse price, which is itself valid.

The depth limits are 18 for the box tree and 15 / leaves > 150 for the region. On failure they report `Err` (fail
closed).

### 1c. path_lens

`squareprice` (lines 13-36) is the same sector integral in Python, with `ceil`. `circle` (38-47) bounds the
diameter-ball support. `lens` (48-89) is the 1a argument with the box given in (z, Z, x, X) form. The audit found the
same directions; L5 tests it.

### 1d. Caps and bins

`cap(k, v)` bisects the Chebyshev polynomial T_k to find h with T_k(h) ≥ v and returns up(h^k), so
cos^k(θ/k) ≤ cap when cos θ ≤ v. This is valid when the root of T_k(h) = v lies above the guard. The guards are:

- 1/2 = cos(π/3) exactly, with T_3 strictly increasing on (1/2, 1];
- .710 > cos(π/4);
- .850 > cos(π/5);
- the late_direct guards for k = 6..11.

L0 verifies each guard against a rigorous series upper bound for cos(π/k). The bins in early/anchor45 apply cap to
corner values that are rounded outward.

## 2. Short credits

### 2a. SHORT3, non-physical

**Lemma D.** For a short-side row A = (z, x), the exact left-tail saving against the root is

D(z, x) = p[x − t(1−z)]⁴ / (3t(x + tz)x³),

with p the price per mille. This follows from the saving identity. D is increasing in z and in x for z ≤ 1. The
derivative is

∂_x log D = 4/(x − t(1−z)) − 1/(x+tz) − 3/x > 0

when x > t(1−z) and z ≤ 1. That gives the two monotonicities, and `charge` (lines 6-12) evaluates D at the lower
corner (bz, bx). bz and bx are lower bounds: `c*hi_or_lo/M − 1`, where the −1 compensates for Rust truncation. A
test confirms that the expression parses as (c·ifexpr)/M − 1. The numerator r is rounded down and the denominator y up.

**Lemma V (dual fee, lines 13-40).** For λ = j/80 and η = 2r − c, P = c + λd:

A·(1, λ) ≥ V = (1 + Pη − √((1−η²)(1+λ²−P²)))/2.

V is increasing in P and in η, so it is evaluated at the lower corner. The minimum over x of the λ-tilted saving is
256 q³(V0−1)/(27V0⁴), attained at qx = 3tV0(V0−1)/(4 − 3V0). This is increasing in V0 up to 4/3, hence the clamp
`min(4M/3)`.

Every λ in the mesh gives a valid credit, so the max over the mesh (and over the REFINE neighbours in short3b) is
valid.

**Composition (lines 44-85).** `max(L, B·W, C·W) ≤ (L − F)₊ + max(min(H, F), B·W, C·W)`. Then:

- the terminal-arc value C·W ≤ (r/2)(W_z c + x d + W_z u + x√(1−u²)), split by the three cases on a.z;
- the trimming of the box (h[1] ≤ √(1 − c₊²), l[2] ≥ −h[0], l[0] ≥ −h[2]) only removes infeasible points;
- an empty box returns goal + 1, the exclusion of an empty set.

The final `div_euclid` floors a lower bound.

The solve loop bisects the coordinate chosen by max_by_key. That returns the **last** maximum, and the port
reproduces it. It accepts `z ≥ goal`. The tie is allowed because the caller's goal already contains the strict margin
of the factor-eight inequality, as `short3.py:19-24` passes `goal`.

### 2b. Physical option

The physical fee is b = K(1 − Y_C/Y_*)₊ with Y_* = max(t, Y_B). C_z ≥ −1/4 gives C·W ≤ h/4 when Y_C < 0 (the
`up(a.h, 4)` floor in `top`).

The blend is .588·max(J, V) + Σ λ·max(J, V − 2a·h·b) at the SHARE tilts. This is exactly the C7/SORTED/VERTICAL/SHARE
pricing rule of the other group. Given that rule, the code's arithmetic is directed correctly: `y·80/(M·1000)` is
truncated with y ≥ 0, which is a smaller deduction and therefore conservative. **Verdict P conditional on C7.**

### 2c. ANCHOR39 rough

For each Z-bin [p, q] and X-interval, the `gain` term is Lemma D at the lower corner (coefficient 6800). The `value`
term is the weighted floor deficit max(0, f − max(o, ·)), using the diameter-ball support with R from the telescoping
bound. All divisions are up in the subtracted terms. This was tested as S4.

### 2d. LEAF

`savings` (leaf.rs:11-38) is Lemmas D and V on the S = 2·10⁶ grid with λ = i/32, i = 17..88. `main` (40-110) is the
2a composition with the trimmed cell and the physical `shift`. The proofs are identical. The physical part needs C7. The
abort remark above applies only here.

## 3. six39

`six39.run` (lines 7-42) prices a depth-6 anchor:

- `normbound(6, i)` caps U. It is the telescoping bound on the depth-6 norm. Exact check X1.
- The early `return 1` is used when 3·U·cap(4, ·) < T². The anchor cannot then reach the required norm.
- The upper end of each grid ray is `U·cap(4, ·)`, using the cap of 1d. Exact check X3.
- The floor b is the max of the pre-cut bounds `pre(6, i, j, L)` (late_direct:99-113). Each is a diameter-ball support
  at depth k with outward rounding. Exact check X2.
- `pos` (133-146) is the anchor-side positive moment, with `den ≤ 0 ⇒ 0`. That is the infeasibility exit c·u ≤ 0 < L.
- The chord-interpolation error is err = up(scale·U·(j−i)²/(2·10¹²·T²)). It is valid because the chord second
  derivative satisfies |u''(Q)| = 4/(1+Q²)^{3/2} ≤ 4. Exact check X5 (curvature identity).
- The raw-ratio test is `20·raw + 17(extra − P) ≤ 0 ⇒ −99T`, a refusal (fail closed). It is conservative since the
  credit is ≥ 0.
- The width test is strict, because it uses the 8P bound.

The composition `base − err − paid + extra − P` is valid given:

- the cover tables (C5, C6, other group);
- in physical mode, the terminal factors (C7);
- `gain39.common` (6.7, P).

## Checks run

Every script is stdlib Python with exact integers and Fractions. Each was run as `python3 -IBS` from /tmp with
OMP/OPENBLAS/MKL_NUM_THREADS = 1, one job at a time. None of them imports the readers.

| Script | Arguments | Result | Log |
|---|---|---|---|
| `check_lens.py` | seed 1, 400 | L0 guards; L1 worst relative excess 1.2e-10 (always ≥ exact); L2 exact; L3, L5 400/400; L4 rank 4 and rank 5 400/400 (cap witness active 356 and 366); 4/4 negative controls detected; **PASS** | `check_lens.log` |
| `check_short.py` | seed 3, 200 | 200 short3, 400 physical, 800 leaf, 200 rough; y < 0 case 10×; S6 algebra exact; 2/2 controls detected; **PASS** | `check_short.log` |
| `check_six.py` | seed 1, 80 | 80 checked (15 early exits); X5 curvature identity; 2/2 controls detected; **PASS** | `check_six.log` |
| `diff_kernels.py` | archive, builddir, 60 (+ control) | compiles the pinned obtuse_lens.rs, s50.rs, s50five.rs, short3.rs, short3b.rs, leaf.rs (rustc --edition 2021 -O -C overflow-checks=yes). Full-loop outputs are identical to the ports on 60 inputs each: obtuse 27 pass / 33 fail, s50 49/11, s50five 43/17, short3 35/25, short3b 32/28, leaf 33/26 plus 1 abort on both sides. A perturbed port is detected; **PASS** | `diff_kernels.log` |

`diff_kernels.py` shows that the transliterations tested in the three exact checks are the kernels' own code. The
outputs match byte for byte, including failure records, max_by_key choosing the last maximum, push order, depth limits
and trimmed boxes.

## Dependencies on other-group A items

- **C5, C6** (cover tables): six39 composition.
- **C7 / SORTED / VERTICAL / SHARE**: SHORT3 physical option, LEAF shift, six39 in gm > 0 mode.
  - In T6597 this covers the 171 physical bands.
  - The 61 ordinary bands (rough) and the 4 non-physical short3 bands do not use C7.

