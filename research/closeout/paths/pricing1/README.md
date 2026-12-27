# pricing1: re-derivation of three A-labelled pricing lemmas (T5888 / T6597)

19 December 2026. A check of the first group of internal lemmas that [ties5888](../ties5888/README.md) left at **A** (taken as stated).

> **About this note.** A working review, kept as the record of a check. Commit names refer to the development history,
> not to this repository, and the readers under `research/f13_final` are not part of this release. Where the note calls
> something open or taken as stated, the current status is the one in `../publish_ready/CLAIMS_LEDGER.md`.

## Verdicts

| # | Lemma (as the code uses it) | Code | Verdict | Certificates changed? |
|---|---|---|---|---|
| 1 | **Signed-walk DP and angular rounding.** Sorted saturated-gap radii; the aligned "last preceding label wins" billing; one common signed fraction on the last sorted label (endpoints suffice); mean-preserving angular rounding loses at most k·n·Σw\|W\|/m²; Q-chord interpolation with n\|W\|sup\|u''\|ΔQ²/8; integer prices, edge factors and radius chords rounded outward. | `paths/walk.rs`, `tilted.rs`, `paths/cover.py:74-86`, `tilted.py:51-59,117-119` | **P** | no |
| 2 | **VERTICAL width lemma** (only the part that is used): with the extended gauge, the slacks ℓ_σ = c_σ(x_i) − σH_i are cost-free and ℓ₊ + ℓ₋ ≥ 2Mφ_i, M = ((1/L+1/R)/3)^{1/3}. With \|rows\| ≤ 1 and 8P ≤ 16/(3√(1+τ²)K³) this gives gM ≥ K and g(ℓ₊+ℓ₋) ≥ 2KΦ. | `sections/VERTICAL.md:13-49`; used at `SORTED.md:21-34`, `tilted.py:130-133`, `turns/anchor39.py:148-153` | **P** | no |
| 3 | **SORTED pricing with BALANCED tilts**: R + Σλ_iΔ(t_i) ≤ 8 for R ≥ 6.80 at tilts (.04,.07,.15,.40) with **λ = (.067,.081,.122,.134)**, remaining weight .192. Then the pair bound (.596 ordinary plus one diminished copy per tilt), the payment on the last sorted label, the fee lower bound (D₁, ξ₀), and the preliminary certificates R > 6.8 and gM ≥ K. | `SORTED.md`, `turns/BALANCED.md`, `turns/BLEND.md`, `lifting/BALANCE.md`, `turns/balance.py`; `tilted.py:12-49,61-81,124-135`; `tilted.rs:49-104` | **P** | no |

All three lemmas hold under the weak convention. Each is a closed inequality derived from centring and closed weak links, and none uses general position. Each exclusion that relies on them is decided by a strict integer surplus. Beyond the ties5888 reductions, the proofs use nothing except the Busemann-Ball gauge, its quantile sublinearity (re-proved in s.0) and the centred marginal.

**Scope limits.** The items below were not covered here. They were closed afterwards in [pricing2](../pricing2/README.md) and [pricing3](../pricing3/README.md).
- T6597's upper readers `turns/anchor39.py` and `turns/third39.py` use `turns/pen39.rs` and `third39.rs`, not `tilted.rs`. They carry the **SHARE** coefficients (.068,.083,.125,.136; remaining .176), not BALANCED (`turns/ANCHOR39.md:101-104`, `turns/SHARE.md:24-25`). They also add a "fallback/levels" mechanism to the DP (`pen39.rs`: `levels=[0,210,290]`).
- The DP proof in s.1 covers the common skeleton of `pen39.rs` and `third39.rs`. The SHARE theorem and the extra DP branch were **not** re-derived or brute-forced here.
- `first39.py` and the lower readers that call `walk`/`tilted` (through `cover.table`) are covered.
- What s.1 and s.3 call "check" is the ancestor-lens kernel `obtuse_lens.rs`/`lens.rs`. It is C8/C9 in ties5888 and is used here as stated.

**Restatements suggested (no mathematics or certificate changes):**
1. `tilted.py:35-37` encloses Y = rβ by [Mβ_lo, Mβ_hi] although r has no positive lower bound. This is valid **only** because of the cap `min(gm, …)`: when β keeps one sign, the corresponding tent term is ≥ 1 (s.3.8). A one-line comment would help a reader.
2. Only the section "Cost-free increases in a transverse profile" of `VERTICAL.md` is used by these closures. Its single-row obstruction, lag constants and matched directions are not used.

Labels as in ties5888: **P** = proof checked here; **A** = taken as stated. Sources are the pinned commit: `git show 423da1f6:research/f13_final/<path>`. File:line references are to that tree.

---

## 0. Inputs and two tools used throughout

From ties5888 (all P there):
- **C0**: all rows have norm ≤ 1 after scaling the unit root.
- **C2**: a weak link gives \|q\| ≤ \|p\|cos∠(q,p) with an acute turn. Chain caps F_k(φ) = cos^k(φ/k) increase in k and decrease in φ.
- **C4**: the factor-eight central section theorem.
- **C5**: the fan/sector integration with tangent lower bounds.

**Gauge.** Fix slopes x_i (the in-plane lateral coordinates of the rows in the chart used). For an intercept vector a let q_a(s) = max_i(a_i + s x_i) and G(a) = (∫ q_a^{-4} ds)^{-1/3} when q_a > 0 (linear growth at both ends). Extended convention (VERTICAL:17-22): G(a) = 0 if q_a ≤ 0 somewhere.

**Lemma 0.1 (sublinearity, any intercept vectors).** G is positively homogeneous and G(ua+vb) ≤ uG(a) + vG(b) for u+v = 1, u,v ≥ 0. This is the quantile proof of `sections/README.md:33-51`, re-checked:
- Normalise Q_j(s) = q_j(g_j s)/g_j, so that Q_j^{-4} are probability densities.
- Transport monotonically: Q₁(T)^{-4}T' = Q₀^{-4}.
- Termwise, q(ug₀s + vg₁T) ≤ ug₀Q₀(s) + vg₁Q₁(T) = g(UQ₀ + VQ₁), with g = ug₀+vg₁, U = ug₀/g and V = vg₁/g.
- Substitute σ = ug₀s + vg₁T(s), so that dσ = g(U + VT')ds. By convexity of x⁴, (U + Vy)^4 ≤ U + Vy⁴ with y = Q₁/Q₀. Hence ∫q^{-4} ≥ g^{-3}, that is G ≤ g.
- Extended case: if q_a(s₀) ≤ 0 then a_i ≤ −s₀x_i for all i. So q_{a+b}(s) ≤ q_b(s−s₀), and G(a+b) ≤ G(b) after translation (VERTICAL:19-22).

**Lemma 0.2 (centred marginal).** Rows (z_i, x_i, h_i) in coordinates (Z, X, Y), and B = {(Z,Y): G(Zz + Yh) ≤ 1}.
- Writing p = r(ω + sX̂) gives dV = r²dr ds dω, and ∫_K (Z,Y) = ¼∮ ω G(a(ω))^{-3}dω, against ⅓∮ω G^{-3} for B.
- So K centred ⇒ B centred. B is convex by 0.1.
- On the axis, G(±z)^{-3} are the two half-moments ∫_{K∩{Y=0}}(H_±)² up to the common factor 4 that the code omits. So R = N/P = b^{-3} with b = G(−z)/G(z).

In SORTED the height is H = Z + τX. Rows transform contragrediently, (z,x) ↦ (z, x − τz), so the slopes are Y_i = x_i − τz_i (SORTED:13-16).

**Normalised marginal** (`sections/README.md:55-60`):
- Coordinates (u,y) with (Z,Y) = (u/g + αy, βy) and g = G(z).
- α is chosen so that u ≤ 1 supports B at (1,0).
- β is chosen so that the gauges k_σ = G(σH) at (0,σ) satisfy k₊ + k₋ = 2, with k_± = 1 ± e and e ≥ 0 after reflection. H = αz + βh is a free intercept vector.
- B meets the axis in [−1/b, 1]. A "tail" u < −1/b is allowed, and b ≥ 1/2 by C4.

---

## 1. Signed-walk DP and angular rounding

### 1.1 Statement as used

The anchor is a = n·u (ℓ₃ on T5888), with k labels below it (k = 7: ℓ₄…ℓ₁₀). Fan rays W_t carry nonnegative weights w_t and floors f_t > 0. The floor f_t bounds every row that is not a label on ray t.

The DP returns, for each anchor-radius index u ≤ H, an integer ≥ T²H times

  max over admissible configurations of Σ_t w_t (max_{labels} score − f_t)₊,

after the angular rounding loss `err = ⌈k·n·Σw(|W|+c₀)/(T²m²)⌉ + ⌈6Σw/T⌉` is added (`paths/cover.py:78-79`, `tilted.py:57-58`) and, across a band, the Q-chord loss `⌈scale·U·curve·(j−i)²/(8T²(100D)²)⌉` (`tilted.py:117-119`, `cover.py:182`). In `tilted.rs` the objective is the BALANCED mixture of s.3.6. `walk.rs` is the special case with one copy and no fee.

### 1.2 Proof

**(a) Saturated-gap radii.**
- Measure inclinations d from u.
- Sort the labels: 0 = d₀ ≤ d₁ ≤ … ≤ d_k.
- Claim: the label with sorted inclination d_j has radius ≤ n·Π_{i≤j} cos(d_i − d_{i−1}) =: ρ_j.
- Its ancestral path a₀ = anchor, …, a_p = label passes only through labels, so every inclination on it is some d_i. Let φ_l be the edge turns and θ_l the inclinations along the path. Then \|θ_l − θ_{l−1}\| ≤ φ_l (spherical triangle inequality).
- The path runs from inclination 0 to d_j, so each gap (d_{i−1}, d_i] with i ≤ j is crossed upward. Charge each gap to the first edge that crosses it. The gaps charged to one edge are disjoint and lie between that edge's endpoint inclinations, so their sum σ_l is ≤ φ_l < π/2 (C2).
- For a,b ≥ 0 with a+b ≤ π, cos(a+b) = cos a cos b − sin a sin b ≤ cos a cos b. Hence cos φ_l ≤ cos σ_l ≤ Π(cos of the gaps charged to l). Each gap is charged once, and uncharged edges give a factor ≤ 1. ∎

**(b) Aligned scores and billing.**
- Take a label at d with transverse unit vector w ⊥ u, and write ξ = w·v ∈ [−1,1] for its in-plane part. Its score on ray W = \|W\|(cos ψ u + sin ψ v) is ρ(cos d·W_u + ξ sin d·W_v) ≤ ρ\|W\|cos(d − ψ'), where ψ' = atan2(\|W_v\|, W_u) ∈ [0,π] ("aligned").
- For sorted labels d_j ≤ ψ' < d_{j'}, (a) gives ρ_{j'} ≤ ρ_j cos(d_{j'} − d_j) ≤ ρ_j cos(ψ' − d_j)cos(d_{j'} − ψ'). Hence ρ_{j'}cos(d_{j'} − ψ') ≤ ρ_j cos(ψ' − d_j) whenever the right side is ≥ 0. If it is negative, both terms are below the floor.
- For d_{j''} ≤ d_j ≤ ψ', cos(ψ' − d_{j''}) ≤ cos(ψ' − d_j)cos(d_j − d_{j''}) gives the same conclusion.
- So on every ray the **last label with d ≤ ψ'** dominates all aligned labels, and the anchor (d = 0) always qualifies. This is exactly the billing `bill` over rays `cut..first[j]` (`walk.rs:94-107`; `tilted.rs:107-120`, the same code) and the stopping charge over `first[i]..` (`walk.rs:59-69`).
- `first[i]` is the number of rays with ψ' < θ_i. The sort comparator \|a.x\|·b.z < \|b.x\|·a.z is the cross-product order of angles in (0,π) (`walk.rs:33,41`).

**(c) One signed last label.** The last sorted label has one true ξ on all rays. For fixed angles and radii, Σ_t w_t(max(O_t, ρ(…+ξ…)) − f_t)₊ is a sum of positive parts of maxima of affine functions of ξ, so it is convex in ξ and maximal at ξ = ±1. The terminal step takes max(aligned penultimate, signed last) on every ray from `first[i]` on (`walk.rs:70-92`). A signed score never exceeds its aligned value, so (b) covers the rays before `first[i]`.

**(d) Angular rounding** (`paths/README.md:89-97`, `SORTED.md:65-77`).
- *Objective.* Round the true objective, not the sorted one. Give every label its true transverse unit vector w_j and its constant payments κ_{j,c} ≥ 0. Its radius bound is the clipped product of its real ancestral edges, n·Π max(0, dir_p·dir_j). Then F(d) = Σ_t w_t Σ_c a_c (max(anchor score, max_j ρ_j(d) W_t·dir_j − κ_{j,c}) − f_t)₊ with Σa_c = 1.
- *Bound on each term.* In one variable x = d_j, a term is n times at most two sinusoids of frequency 1 and amplitude ≤ 1: the edge into j and the edge out of j, or the edge into j and j's own score of amplitude ≤ \|W\|. All other factors are constants ≤ 1. A product of two such sinusoids is ½a₁a₂[cos(φ₁−φ₂) + cos(2x+φ₁+φ₂)], so its second derivative is ≥ −2n\|W\|.
- *Kinks.* Clipping a factor at 0 creates only upward derivative jumps where the product exceeds f_t > 0. Elsewhere the term vanishes locally. Maxima, positive parts and constant shifts keep the property "f + c x²/2 convex", so F is (2n\|W\|)-semiconcave in each variable, uniformly in the others.
- *Rounding loss.* For a mean-preserving two-point rounding X of x within a grid cell of length ℓ: E F(X) ≥ F(x) − (c/2)Var X ≥ F(x) − cℓ²/8. The grid is 2atan(i/m) and π − 2atan(i/m), so ℓ ≤ 2/m (dθ/dt = 2m/(m²+t²) ≤ 2/m). The loss is therefore ≤ n\|W\|/m² per variable and per ray.
- *Conclusion.* Rounding the k variables one at a time, independently, loses ≤ k·n·Σw\|W\|/m² in expectation. Some outcome attains at least the expectation.
- The true d lies between the two grid neighbours of its rounded value, which is what the fee of s.3.8 uses.

**(e) After rounding.** Apply (a) to the rounded angles. Pairs (i,j) with grid cos ≤ 0 clip the suffix: `if f>0`, with f ≥ T·cos (see (f)). The DP only walks strictly increasing indices, so repeated angles give zero gaps. Those labels are aligned and dominated, and the walk "stops early with no payment". The signed or fee step is reached only with k distinct positive angles, and then the last label is unique.

**(f) Integer bookkeeping.**
- **Grid.** c = ⌊T cos⌋ and s = ⌊T sin⌋ with errors < 1, toward −∞ for negative cos (`walk.rs:35-41`).
- **Edge factor.** `f = ⌈(a.c·b.c + a.s·b.s + 4T)/T⌉ ∧ T`. The product error is < T(\|cos_a\|+\|cos_b\|+sin_a+sin_b) + 2 ≤ 2√2T + 2 < 4T, so f ≥ T cos(gap) (`walk.rs:34`).
- **Price.** `price = ⌈(z·c + |z| + |x| ± |x|·s)/T⌉` ≥ the exact aligned or opposite score, because \|z(c−Tcos)\| + \|x(s−Tsin)\| < \|z\|+\|x\| (`walk.rs:43-46`).
- **Radius chords.** Each exact continuation V_j(ρ) is convex and nondecreasing in the incoming radius: it is a maximum of sums of (slope·ρ − cost)₊ terms and of V_child(ρ·cos) terms. The stored S_j[l] ≥ V_j(l), so the chord of S_j between ⌊x⌋ and ⌈x⌉ is ≥ V_j(x). The child index uses x = u·f/T ≥ the true radius, rounded up (`walk.rs:108-120`). `assert delta>=0` only checks monotonicity of the stored table.
- **Anchor radius.** (ρs − f)₊ is nondecreasing in ρ when f > 0, so the upper radius U may be used.
- **Q-chord.** For fixed relative angles a score is r\|W\|cos(2atanQ + c). Its second derivative is −cos(·)·4/(1+Q²)² + sin(·)·4Q/(1+Q²)², so \|·\| ≤ 4/(1+Q²)^{3/2}, which decreases in Q ≥ 0. The loop in `tilted.py:117-118` ends with curve ≥ 10⁴·4/(1+Q_i²)^{3/2}. By the semiconcavity argument, F(Q) ≤ chord + n\|W\|sup\|u''\|ΔQ²/8. Floors, rebate and fees are fixed over the band, so this applies before each endpoint DP (`paths/README.md:119-126`).
- **Score allowance.** The DP rotates rays into the anchor frame with floor arithmetic: c, s are floors of T cos, T sin. For fan rays (z = −(1−\|x\|) − τx, so \|z\| ≤ 1, and z ≤ 0 when x > 0):
  - the first rotated coordinate is off by < 2 units, and the second by < 2 + τ < 3 units, which confirms `paths/README.md:116`;
  - so every score is off by ≤ ρ(\|Δz\| + \|Δx\|) < 6 units, which the `6Σw/T` covers.
- **Rounding-loss \|W\|.** The two readers apply the two steps in different orders, and each order is valid.
  - `cover.table` applies the score allowance first, then rounds the objective defined with the DP's own integer ray. Its \|W\| is that ray's norm, and `isqrt+1` bounds it.
  - `tilted.table` rounds the objective with the exact ray first (\|W\| ≤ `isqrt(z²+x²)+1` ≤ `+4`), then applies the score allowance at the rounded configuration.
- **Skips.** All skips drop terms that are exactly 0: `slope*hh>cost`, `s1.max(s2)*hh<=cost`, `first[i]==p.len()`.

Ties: every step is a closed inequality, and no comparison decides an exclusion. **Verdict P.**

### 1.3 Independent checks

- `dp_brute.py` (exact Fractions; `dp_brute.log`).
  - Inputs: the pinned `paths/walk.rs` and `tilted.rs`, compiled with `-O -C overflow-checks=yes`. Random small instances: m ≤ 4, k ≤ 3, up to 7 rays, random floors, weights, heights, and (gain, mid) tables.
  - The brute force enumerates **every** increasing walk with exact rational grid cosines and saturated radii. It uses the max over **all** labels (no domination shortcut), so (b) is tested, not assumed.
  - For full walks it samples the common ξ at −1, ξ₀, 1 and 23 interior points, and uses the exact copy weights and fees. This tests (c) and the convexity reduction of s.3.8.
  - Result: 2 × 300 instances per binary. DP ≥ T·H·brute at every radius index. The max of brute/DP is 1.000000, so the bound is attained and the DP is not vacuous.
- `rounding_mc.py` (floats, tolerance 1e-9; `rounding_mc.log`). This is a stress test, not a proof.
  - Setup: random trees and chains of ≤ 7 labels in 3-D, random transverse vectors, payments and rays.
  - Checked: E[F(rounded)] ≥ F(true) − k·n·Σw\|W\|/m², exactly over all 2^k outcomes; and, at every outcome, F ≤ the sorted aligned bound, and ≤ the signed bound when the last angle is unique.
  - Result: 3,000 trials pass. The largest observed loss is .156 of the bound.

---

## 2. VERTICAL width lemma

### 2.1 Statement as used

In any chart where the slopes x_i take both signs, set R = max x_i, L = −min x_i, M = ((1/L+1/R)/3)^{1/3} and φ_i = min(1 − x_i/R, 1 + x_i/L). For the normalised labels with G(σH) = k_σ and k₊ + k₋ = 2 there are slacks ℓ_σ ≥ 0 such that
- G(σH + λℓ_σ) = k_σ for every 0 ≤ λ ≤ 1 componentwise (cost-free), and
- ℓ₊ᵢ + ℓ₋ᵢ ≥ 2Mφ_i (`VERTICAL.md:24-49`).

SORTED uses this with x = Y = x − τz:
- all \|Y_i\| ≤ √(1+τ²) (C0 and Cauchy-Schwarz);
- the anchor gives R ≥ B := L_n(s − τc) > 0, and the root gives L ≥ τ (`SORTED.md:25-34`).

### 2.2 Proof

- *Slacks.* Let q_σ(s) = max_j(σH_j + s x_j) and c_σ(x) = inf_s(q_σ(s) − sx). c_σ is concave as an infimum of affine functions, and c_σ(x_i) ≥ σH_i. Because c_σ(x_i) + s x_i ≤ q_σ(s) for every s, raising any subset of intercepts up to c_σ(x_i) leaves q_σ, and hence G, unchanged. Define ℓ_σi = c_σ(x_i) − σH_i ≥ 0.
- *Value at 0.* Let m = c_σ(0) = min q_σ > 0. Every slope of q_σ lies in [−L,R], so on either side of a minimiser q_σ ≤ m + R(s−s₀) and q_σ ≤ m + L(s₀−s). Integrating gives k_σ^{-3} = ∫q_σ^{-4} ≥ (1/R + 1/L)/(3m³), that is c_σ(0) ≥ k_σM.
- *Endpoints.* Let j attain x_j = R. Then c_σ(R) ≥ σH_j, so c₊(R) + c₋(R) ≥ 0. The same holds at −L.
- *Tent.* S = c₊ + c₋ is concave on [−L,R], with S(0) ≥ (k₊+k₋)M = 2M and S ≥ 0 at both ends. Hence S(x) ≥ 2Mφ(x). Finally ℓ₊ᵢ + ℓ₋ᵢ = S(x_i) − (H_i − H_i). ∎
- *Use in SORTED.*
  - (gM)³ = M³/P ≥ 2/(3√(1+τ²)P). Combined with 8P ≤ 16/(3√(1+τ²)K³), this gives gM ≥ K.
  - For Y ∈ [−L, R], φ ≥ Φ := max(0, min(1 − Y/B, 1 + Y/τ)), because R ≥ B and L ≥ τ make each term larger.
  - So g(ℓ₊+ℓ₋) ≥ 2KΦ.
- *Units.* Lowering a = −z/g by tℓ_σ is lowering −z by tgℓ_σ. On the fan point (H,X) = (−h, x) the row score is h(−z + (x/h)Y), so the payment in fan units is h·t·g·ℓ_σ (SORTED:38-40).

### 2.3 Code

- `tilted.py:130-133`:
  - `limit = ⌊16T²10⁹/(3(⌊√(T²+τ²)⌋+1)gm³)⌋` rounds the right side down.
  - `check(limit,[0,0],[0,0])` is the lens test of 8P_upper < limit with zero charges, which is strict (C9).
  - No side saving is used (`SORTED.md:152-154`).
- T6597 (`turns/anchor39.py:150-153`) uses the sharper 8P < 8(1/y₊ + 1/y₋)/(3K³), with upper bounds y_± on the lateral extremes. This is the same lemma with M³ ≥ (1/y₊ + 1/y₋)/3.

Ties: closed throughout, and the certificate is strict. **Verdict P.**

---

## 3. SORTED pricing with BALANCED tilts

### 3.1 First-moment inequality (SUFFIX (1), BLEND:51-77)

In the normalised marginal let Y_σ(u) be the width from the axis on side σ. On the whole u-range of B it is concave, and (0, σ/k_σ) and (1, 0) lie in B.
- Write d_σ(T) = G(a + σTH/k_σ), with a = −z/g, as a function of T ≥ 0. Subadditivity gives d_σ(t) ≤ d_σ(T) + (t−T) for t ≥ T.
- **Negative side.** The region {u<0, σy≥0}, parametrised as (−r, σrt/k_σ), has \|u\|-moment ∫₀^∞ d_σ(t)^{-3}dt/(3k_σ). The Jacobian is r/k_σ, and the tail is included.
- **Positive side.** The boundary point at tilt T and (0, 1/k_σ) give, by concavity, Y_σ(u) ≤ (1 + u(d_σ(T) − T))/k_σ on [0,1]. The moment is ≤ (3 + 2d_σ(T) − 2T)/(6k_σ).
- **Centring.** The u-centring weights are p_σ = (1/k_σ)/Σ(1/k) = (1−σe)/2.
- **Chords.** On a mesh T₁ < … < T_n, the chords of the convex function D give 2∫D^{-3} ≥ Σ(T_i − T_{i−1})(D_{i−1}+D_i)/(D_{i−1}²D_i²).
- **Telescoping.** With d_i = b + T_i − D_i (d₀ = 0, D₀ = b), multiplying by b² gives Σ_σ p_σ Σ_i(d_i − d_{i−1})K(D_{i−1},D_i) ≤ S, where K(y,z) = b²(2 + (y+z)/(y²z²)) and S = (2b−1)(1+b)² = 2b³ + 3b² − 1. The algebra was redone: Σ(D_i² − D_{i−1}²)/(D²D²) = 1/b² − 1/D_n², and 1 − 3b² − 2b³ = −S.
- **Increments.** d(T) is concave and ≥ 0 (subadditivity), so it is nondecreasing and every increment is ≥ 0. This licenses using lower bounds on K.

### 3.2 Imbalance e ≤ E(b) = (4b² + 4b − 3)/3 (`sections/README.md:109-129`)

- **Losses.** Let J = Σ_σ∫\|u\|\|Y_σ − L_σ\| + tail, with L_σ = (1+bu)/k_σ. Axial centring gives J = (S/(6b²))Σ1/k_σ = S/(3b²(1−e²)), since ∫uL_σ = S/(6b²k_σ).
- **Transverse centring.** It equates ∫Y₊² with ∫Y₋², tails included. The comparison integrals are T/k_σ² with T = (1+b)³/(3b). So 4eT/(1−e²)² is at most the helpful changes:
  - the plus side's negative-axial gains and tail, with factor 1+5b, resp. 2(1+b);
  - the minus side's positive-axial loss, with factor 3+2b.
  Both are bounded by ∫R ≤ (3/2)∫uR (R/u nondecreasing) and ∫R ≤ 3b∫vR (R/(1/b−v) nondecreasing).
- **Result.** 4eT/(1−e²)² ≤ (3+2b)J/(1−e) simplifies to e ≤ (1+e)c with c = 3E/(4b(1+b)), that is e ≤ c/(1−c) = E. The last identity is exact: c(1+E) = E ⇔ 3 + 4b² + 4b − 3 = 4b(1+b), checked in `balanced_check.py` Part A.

### 3.3 Conversion (BLEND:79-109; BALANCED:3-7)

- Subadditivity and cost-free slacks (s.2) give G(a + σtH) ≤ G(a − tℓ_σ) + t·G(σH + ℓ_σ) = G(a − tℓ_σ) + tk_σ, so G(a − tℓ_σ) ≥ b − d_σ(t).
- d < 1/2 ≤ b (s.3.5) keeps every lowered gauge positive. Under the extended convention a zero would force d ≥ b.
- Hence Δ_σ(t_i) = G(a − t_iℓ_σ)^{-3} − R ≤ d_σiF(b, d_σi), with F(b,s) = ((b−s)^{-3} − b^{-3})/s = (3b² − 3bs + s²)/(b³(b−s)³). F decreases in b and increases in s, being an average of 3(b−v)^{-4}.
- Also 8 − R = S·C(b) with C = (4b²+2b+1)/(b³(1+b)²), which decreases.
- **Reduction.** Write q_i = d_σi/d_σn and P_σ = p_σΣ(q_i − q_{i−1})K. Then R + Σλ_iΔ(t_i) ≤ 8 follows from the **per-sign** inequality Σ_iλ_iq_iF(b, q_id) ≤ C(b)P_σ: multiply by d_σ, sum over σ, and use Σ d_σP_σ ≤ S.
- **Simplex.** By concavity, q lies in the hull of v^{(j)}_i = min(1, t_i/t_j). Indeed q_i = Σ_j μ_j min(1, t_i/t_j) with μ_j = t_j(m_j − m_{j+1}) ≥ 0 and Σμ_j = q_n = 1 (BLEND:155-161, re-derived).

### 3.4 BALANCE refinement on the plus sign (`lifting/BALANCE.md`)

Claim: e ≤ .076 − .032r − .19d for R ≥ 6.80, where r = dP₊/S ∈ [0,1].
- **(i) Lower bound on J₊.** J₊ ≥ dP₊/(6b²k₊p₊) = rJ. This is the per-sign version of s.3.1: J_σ = A⁻ − A⁺ + S/(6b²k_σ).
- **(ii) Minus side.** The helpful change is ≤ N·J₋ with N = (3+2b)/(1−e).
- **(iii) Plus side, negative axis and tail.** Write V = Y₊(−v) − L₊(−v). Then:
  - ∫V ≤ 3b∫vV;
  - max V ≤ 6b²∫vV (tent, both peak positions checked);
  - 2y ≤ 12b³Jv on the tail, via the segment to (0, 1/k₊), which gives V(1/b) ≥ y/(bv).
  So the helpful change is ≤ A × (negative-axial loss incl. tail), for any A ≥ 4b + 18b³J (≥ 12b³J).
- **(iv) Plus side, positive axis.** Extrapolating the last chord gives Y₊ ≤ (1 + (b−d)u)/k₊. This is an axial loss ≥ d/(3k₊) and an adverse squared loss ≥ d(1 + 2b/3 − d/3)/k₊².
- **Combination.** 4eT/(1−e²)² ≤ J[(1−r)N + rA] − d(A/(3k₊) + (1+2b/3−d/3)/k₊²), using A ≤ N.
- **Coefficients.** Multiply by (1−e²)²/(4T):
  - coefficient of 1−r: (1+e)·3E(b)/(4b(1+b)) ≤ E(b) ≤ E(B);
  - coefficient of r: (1−e²)(2b−1)A/(4b(1+b)) ≤ (2B−1)A/(4B(1+B)), since (2b−1)/(b(1+b)) increases;
  - coefficient of d: ≥ (1−E²)²/(4T(B))·(A/(3(1+E)) + 7/(6(1+E)²)), using b ≥ ½, d ≤ ½ and T increasing.
- **Numbers.** With B = .52784 ≥ 6.8^{-1/3} = .527834 and A = 2.53, the exact values are: E = .075273, 4B + 18B³J = 2.52534, the r-coefficient = .043670, the d-coefficient = .196814 (Part A). So e ≤ (1−r)(.076) + r(.044) − .19d = .076 − .032r − .19d. Any lower bounds r₀ ≤ r and d₀ ≤ d may be substituted.

### 3.5 The coefficients: independent recomputation

`balanced_check.py` Part B is a new exact integer branch and bound. It uses fixed point with outward rounding at 2⁻⁶⁴, exact simplex coordinates, and its own splitting rule. It imports nothing.

- **Region.** It covers b ∈ [½, B↑] with B↑³·6.8 ≥ 1, d ∈ [0, d_max], and the q-simplex.
- **d_max.** d_max = S(B)/((1−E(B))B²(1 + A^{-3})) with A = B + 1.4·(1+E) ≥ every D_i, giving .235944 < ½. It follows from dP ≤ S, p ≥ (1−E)/2, K ≥ 2b²(1 + A^{-3}), and S/b² increasing.
- **Per-cell bounds.** On each cell it bounds:
  - D_i above by b₁ + k_σt_i − min_vertex(q_i)·d₀;
  - K below at b₀;
  - P below as an affine function of q, with p₊ = (1−e)/2 and k₊ = 1+e for the plus sign, or p ≥ ½ and k ≤ 1 for the minus sign.
- **Plus-sign iteration.** It refines e ≤ min(E(b₁), .076 − .032r₀ − .19d₀) four times, with r₀ = d₀·minP/S(b₁).
- **Acceptance.** The cell is discarded if d₀·minP > S(b₁). Otherwise it is accepted if Σλ_iq_iF(b₀, q_id₁) ≤ C(b₁)P(q) at all four vertices. The left side is convex in q and the right side affine, so vertices suffice.
- **Result** (`balanced_check.log`):
  - minus sign: 5,243 nodes, 900 infeasible;
  - plus sign: 206,351 nodes, 19,625 infeasible;
  - both **PASS** for λ = (.067,.081,.122,.134) at (.04,.07,.15,.40), in about 16 s.
  - Negative control: with the last coefficient set to .200 the search gets stuck, as required.

The pinned receipts report 117,735 / 3,161 nodes for the plus / minus signs (`turns/plus6800.txt`, `minus6800.txt`). The counts differ because the splitting rules differ. The conclusion is the same.

### 3.6 From the inequality to the fan test (`SORTED.md:37-61`)

- **Mixture inequality.** R + Σλ_iΔ(t_i) ≤ 8 times P reads .192N + Σ_tλ_t(N₊(t) + N₋(t)) ≤ 8P, with 1 − 2·.404 = .192. Here N_σ(t) is the negative fan integral of the profile whose row scores are lowered by h·t·g·ℓ_σ (s.2.2, units).
- **Lower bound for the left side.**
  - On each fan interval one common tangent of s^{-4}, valid for every s > 0 and trivially when s ≤ 0 (the integral is then +∞), gives an affine, decreasing lower bound A − Bs.
  - On a half fan, h = 1 − \|x\| and W(x) are affine, so every modified support is convex and lies below its endpoint chord. Hence each weighted integral is ≥ base − Σ_rays w·support, with the same nonnegative endpoint weights for every copy (C5; `paths/price.py`).
- **Pair bound.** On a ray, for a chosen row D and the dominating other value O ≥ floor, Σ_σmax(O, D − cℓ_σ) ≤ max(O,D) + max(O, D − c(ℓ₊+ℓ₋)) ≤ max(O,D) + max(O, D − 2htKΦ). The proof uses min(a,x) + min(a,y) ≥ min(a, x+y). It is used only inside the common tangent, where the bound is affine in s₊ + s₋.
- **Weights.** This leaves weight .192 + .404 = .596 on the ordinary support and λ_t on one diminished copy per tilt. These are exactly the weights `[(596,0),(67,40),(81,70),(122,150),(134,400)]` in `tilted.rs:74`.

### 3.7 Payment on the last sorted label (`SORTED.md:63-86`)

- The pair bound holds for any choice of D on each ray. The rounding of s.1.2(d) is applied to the true diminished objective, with every label carrying its own constant slacks, so the choice can be made **after** rounding and sorting.
- After sorting, choose D = the unique last sorted label (s.1.2(e)). Its fee uses its **true** slacks and hence its true (r, d, ξ), with d in the neighbour interval of its grid angle.
- Walks that stop early carry no fee. Fees enter the DP only at `turns==1`, after k distinct indices.

### 3.8 Fee lower bound (`tilted.py:12-49`; `SORTED.md:88-107`)

- **Formula.** Y = r[(s−τc)cos d + ξ(c+τs)sin d], with v = (−s,c) and ξ = w·v, the same orientation as the DP's rotated x.
- **Enclosures.** The code encloses (s−τc), (c+τs), cos d and sin d by outward corners:
  - the sin maximum is T when π/2 ∈ [θ_{k−1}, θ_{k+1}];
  - r ≤ M = ⌈U·cap(7, C₁+1)⌉ ≥ U cos⁷(d₀/7) (C2; the guards in `late_direct.py:36-39` are ≥ cos(π/k)).
- **Validity of the capped enclosure.** `width(w)` = ⌊gm·min(1, 1 − Y_hi/B, 1 + Y_lo/τ)⌋ uses Y_hi = Mβ_hi and Y_lo = Mβ_lo. With Y = rβ and 0 ≤ r ≤ M, one has 1 − Y/B ≥ min(1, 1 − Mβ_hi/B) and 1 + Y/τ ≥ min(1, 1 + Mβ_lo/τ). The tent min(1 − Y/B, 1 + Y/τ) is ≤ 1, so the cap is harmless, and the bound is valid even though r has no lower bound (restatement 1).
- **The fee.** gain = D₁ ≥ 0 at ξ = 1. The bisection keeps width(mid) ≥ 0, so at ξ₀ = mid/1000 the unclipped tent is ≥ 0 for every admissible configuration.
- **Interpolation.** For fixed (r, d) the tent is concave in ξ, so KΦ ≥ D₁(ξ − ξ₀)₊/(1 − ξ₀).
- **Endpoints.** On each of [−1, ξ₀] and [ξ₀, 1] the fee is affine, so every copy's excess is convex in ξ and the three points {−1, ξ₀, 1} suffice. These are sides −1, 0, +1 in `tilted.rs:51-63`, with `mid==-1000` giving one piece and `mid==1000` giving gain = 0.
- **Implementation** (`tilted.rs:68-96`). The fee F = ⌊2·h·t·gain⌋ is rounded down, the copy weights ⌈weight·w/1000⌉ are rounded up, and the switch point is ⌊F/(s₂−s₁)⌋. The excess is max(0, us₁ − C, us₂ − C − F). This was brute-forced in s.1.3.

**Exact sampled check** (`terminal_check.py`; `terminal.json` was produced by running the pinned `terminal()` through `dump_terminal.py`).
- Bands: 13 physical-mode bands of `tilted.txt`.
- Exact rational draws: anchor Q in the band, n ∈ [L,U], tan(d/2) between the grid neighbours, r ∈ [0, n cos⁷(d/7)), ξ ∈ [−1,1], corners included.
- Result: **2,016,000** comparisons, pay ≤ K·max(0, tent) with B = n(s−τc), and tent ≥ 0 at ξ₀. The least slack where pay > 0 is .000416, so the fee is close to sharp.

### 3.9 Preliminary certificates and the rebate (`tilted.py:124-135`; `SORTED.md:135-155`)

- **Raw ratio.** `check(base*20//17+gain, ⌈20·chords/17⌉)` certifies 8P_root − saving < (20/17)(N_lower − δ) + δ ≤ (20/17)N. Since δ ≥ 0, this gives R > 6.8 strictly, which covers the hypothesis R ≥ 6.80 of s.3.4–3.5. Here N_lower is the ordinary DP bound, which is valid by s.1.
- **Width.** `cap` certifies gM ≥ K (s.2.3).
- **Final test.** 8P_root − saving < N_mix_lower + δ ≤ N_mix. This contradicts N_mix ≤ 8P.
- **Rebate** (`tilted.py:61-81`).
  - The floor reduction δ = Σw·(f − max(o, cb))₊ uses o, which bounds every row except s₂ (root, root diameter ball, ancestor bins, the eight-factor cap from the anchor), and the conditional child bound cb = (W_zp − W_xX + \|W\|√p)/2 (C3). It is evaluated at the upper X of each bin and the upper √p, so it is a lower bound.
  - On those rays no label has positive excess, so δ adds to the DP charge. The same reduction holds for every diminished copy.
  - The saving term (ties5888 5.6, P) is evaluated at lower bin ends.
  - The descending-X break and the bin skips only discard values ≥ the incumbent.
  - The minimum over bins of δ + saving is a valid joint lower bound.

Ties: the theorem is a closed inequality, both preliminaries are strict, and the final acceptance is strict (C9). **Verdict P.**

---

## 4. What this check did not cover (closed in pricing2 and pricing3)

- CHART/REACH lens code (C8).
- LEAF/SHORT3/ANCHOR39 short credits.
- six39.
- **For T6597's upper readers:** the SHARE coefficient theorem, and the `pen39.rs`/`third39.rs` extensions of the DP (fallback levels, last-two-labels). These extensions sit on top of the s.1 skeleton.

---

## Files and replay

| File | What |
|---|---|
| `README.md` | this file |
| `balanced_check.py`, `balanced_check.log` | Part A: BALANCE constants (Fractions). Part B: independent B&B for the BALANCED 6.80 coefficients, both signs, plus a negative control. |
| `dp_brute.py`, `dp_brute.log` | exact brute force against the pinned `walk.rs`/`tilted.rs` (seeds 1, 2; 300 instances each) |
| `rounding_mc.py`, `rounding_mc.log` | float stress test of rounding loss and sorting (3,000 trials) |
| `terminal_check.py`, `terminal_check.log`, `terminal.json` | exact sampled check of the last-label fee |
| `dump_terminal.py` | generator of `terminal.json`. It runs the pinned reader and is not itself a check. |
| `SHA256SUMS` | checksums of the above |

```
git archive 423da1f6 research/f13_final | tar -x -C $W
rustc --edition 2021 -O -C overflow-checks=yes -o $B/walk   $W/research/f13_final/paths/walk.rs
rustc --edition 2021 -O -C overflow-checks=yes -o $B/tilted $W/research/f13_final/tilted.rs
cd /tmp
python3 -IBS $P/balanced_check.py
python3 -IBS $P/dp_brute.py $B/walk $B/tilted 300 1     # and seed 2
python3 -IBS $P/rounding_mc.py 3000 7
python3 -BS  $P/dump_terminal.py $W/research/f13_final $P/terminal.json   # optional regeneration
python3 -IBS $P/terminal_check.py $P/terminal.json 200 5
```

All runs were single-threaded (OMP/OPENBLAS/MKL = 1), from /tmp, and created no `__pycache__`.
