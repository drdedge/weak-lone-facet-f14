# COMMON_moment57: the scaled three-dimensional moment test for pivots of depth 2 or 3 on the 5+7 arms

Shared by `l26eps57.md` and `l26short.md` (middle alignment). This is `../spec66/COMMON_3d_moment.md` (archive `tmp/l23split.md`, `l23fan.md`, `l26pivot.md`) with the 5+7 changes of `tmp/l26eps57.md:39-100` and `l26short.md:51-72`. Everything not restated here is as in spec66 COMMON_3d_moment: §0 certificate meaning (N_low > M_up strict, N = M for a centred body), §3 inner tetrahedra and Jensen lower bound, §4 radii from support bounds, §5 arcs/slabs and the endpoint rule in B, §6 rounding table, §7 subdivision scheme, §8 meaning of "least ratio". Read it first. Statement only; no code reproduced. Citations: `member:line`, members `tmp/…` of `proof-data.zip`.

## 1. Pivots, parameters, radius ranges (DIFF)

The two **chosen poles** ("pivots") are one on the short arm S (second pole, depth 2, or third pole, depth 3) and one on the long arm L (second or third pole). Labels used below: S2, S3, L2, L3; archive codes 3 = S2, 1 = S3, 4 = L2, 2 = L3 (two-digit mode: first digit = the pivot placed at "+", second at "−"). Both placements are covered: the pivot with the smaller A/r is "+" (k = 1), the other "−" (k = R ≥ 1). Frame, v_± = ±cD + s w, c = √(1−s²), s = ½‖v_+ + v_−‖ (so v_+·v_− = 2s² − 1), B_± = cot θ_i (cotangent of the pivot's polar angle; may be negative), A = √(1+B²), d = B/A, pole = r(Be + v)/A, A/r = kQ with k_+ = 1, k_− = R.

Radius facts for a pivot of depth i ∈ {2,3} on arm X: H_i(B) := A/G_i(d) (so r ≤ G_i(d) ⇔ kQ ≥ H_i(B)), and by the radius theorem (`e28angle.md`): a = r/G_i(d) ≥ ρ_X, ρ_S = .77, ρ_L = .67. Hence

    H_i(B) ≤ kQ ≤ H_i(B)/ρ_X                                           (R1)

(l26eps57.md:20-25). Over a B-interval use the lower bound = lower bound of H_i on it, upper bound = (1/ρ) × upper bound. H_2(B) = 2(1+B²)/(√(1+B²)+B) (minimum 8/(3√3) at B = 1/√3, increasing after); H_3(B) = A/t³ with 4t³ − 3t = d, t ∈ [1/2,1] (minimum 24 − 16√2 ≈ 1.37258 at B = √2 − 1, decreasing before, increasing after); see spec66 `l26pivot.md` for monotonicity and the certified interval bounds. Extra lower bounds of kQ (turn loss; all outward):
* L3 with B ≤ .215: kQ ≥ 2(1+B²)/((1+d_*)(z_* + B d_*)), d_* = 4/√41 ∈ (.62469,.62470), z_* = 5/√41 < .78087 (use .78087 + 5·10⁻⁶ for negative B ≥ −.44; replay: separately rounded endpoint values valid because the minimiser d_*/(1+z_*) > .215) (tmp/l26eps57.md:27-31; l26azwide.md:20-24 gives r_3 ≤ (1+d_*)(d_* d + z_* √(1−d²))/2 for d ≤ .21).
* S3 with B ≤ .67 (predecessor cos ≥ .8): kQ ≥ (1+B²)/(.9(.6 + .8B)), minimiser B = .5 clamped to the interval (tmp/l26short.md:55-58).
Global ranges: 1.37 ≤ Q ≤ 2.45 (l26eps57; the upper bound uses S) or ≤ 2.8 (l26short), 1 ≤ R ≤ 2.8, kQ ≤ 3.8 for both pivots; the box is infeasible if Q_0 > Q_1 where, if A/r on the "+" pivot has bounds [a,b], on the "−" pivot [d′,f] and Q ∈ [q_0,q_1], R ∈ [R_0,R_1]:

    Q_0 = max(q_0, a, d′/R_1),  Q_1 = min(q_1, b, f/R_0)               (R2)

(tmp/l26eps57.md:33-37). Boxes with B_2^S ≥ 1.14 and B_3^L ≥ 1.30 are discarded in `l26eps57` by `c28extra` (these imply d_2^S > .75, d_3^L > .7926; l26eps57.md:33).

## 2. The positive moment with unequal slack weights (DIFF: ε, ν)

Choose rationals ν > 0 and 0 ≤ ε < 1 per box (any); put p = ν(1+ε)/2, q = ν(1−ε)/2, T(P) = x + ν(s z + ε c y) for P = x e + y D + z w (coordinates divided by Q), and u = 1 − pB_+ − qB_−, required > 0. The root slack l = 1/Q − x, the pivot slacks D_+ = 1 − B_+x − cy − sz, D_− = R − B_−x + cy − sz are ≥ 0 on the body, map (x,y,z) ↦ (l,D_+,D_−) has |Jacobian| = 2cs, and T = (u/Q + p + qR) − u l − p D_+ − q D_−. Integrating (·)_+ over the positive octant:

    M := ∫T_+ ≤ (u/Q + p + qR)⁴ / (48 c s u p q)                       (tmp/l26eps57.md:46-50)

(ε = 0 recovers spec66 §2; unequal weights help when R is large). N := ∫T_- = M for a centred body; the inner estimate of N is spec66 §3 with this T (lower bound of −T at a vertex: −x − ν(s z + εc y) with s, c chosen by the sign of the coefficient, and s_hi/s_lo resp. c endpoints).

**Simultaneous scale bounds (tmp/l26eps57.md:52-68).** Box ranges Q ∈ [Q_0,Q_1], R ∈ [R_0,R_1], 0 < u_0 ≤ u ≤ u_1. Put ℓ = (u/Q + p + qR)/(u/Q_0 + p + qR_1) ≤ 1 and divide all coordinates of the body by ℓ: the actual M is divided by ℓ⁴, so in the new body

    M_* = max over x ∈ {u_0,u_1} of (x/Q_0 + p + qR_1)⁴ / (48 · min(cs) · x p q),

(convexity after expanding the fourth power; min(cs) over the s-interval attained at an endpoint). In the rescaled body the supports are: early poles × Qℓ ≤ Q_* = (u_0 + (p + qR_1)Q_1)/(u_0/Q_0 + p + qR_1); pivot "+" normalised support × ℓ ≤ 1; pivot "−" normalised support × ℓ/R, i.e. divided by R_* ≤ R/ℓ, R_* = R_0 (u_1/Q_0 + p + qR_1)/(u_1/Q_0 + p + qR_0). (Q_* is rounded UP and R_* DOWN in the archive, the latter optionally weakened to 2.) Terminal test: N_low (in the rescaled body) > M_* strictly. (The simultaneous normalisation matters when a box has a wide Q range.)

## 3. Supports on the negative side (DIFF: arm lengths)

For a ray P with Z = ‖P‖ and for the pivots in units kQ:
* **Early poles** (root, first poles): (x + Z)/2 times Q_*; with an L3 pivot also the long second pole: for x > 0 use 1.301(x+Z)/2; for x ≤ 0 use max{(x+Z)/2, ((1+d_*)/2)(d_* x + z_*√(y²+z²))} (both (1+t)tx and (1+t)√(1−t²) decrease in t for t ≥ d_* > 1/2, x ≤ 0); for an S3 pivot also max with 1.125(x + Z)/2 (the short second pole, d_2 ≥ .8) (tmp/l26eps57.md:72-76; l26short.md:59-60).
* **Pivot and its successors up to pole n−2:** with m = n − 1 − i (m = 2 at S2, 1 at S3, 4 at L2, 3 at L3): A Z G_m((Bx + V)/(AZ)), V = v_σ·P = σ c y + s z (G_1(l) = l, G_2(l) = (1+l)/2). This covers poles i,…,n−2 (also the pivot).
* **Last two poles (n−1 and n) with the penultimate azimuth/last displacement** (replaces "poles 5 and 6" of spec66 §5): u_{n−1} = cosψ e + sinψ (C v_σ + S w′_σ), C² + S² = 1, ψ ∈ [0,π], w′_σ = −σ s D + c w, W = w′_σ·P; q_n = ½|q_{n−1}|(u_{n−1} + h), |h| ≤ 1, with a slab a_sl ≤ h·w ≤ b_sl [spec66 §5; the cover over arcs and slabs is a Cartesian product over the two arms, each pair tested once]. Define L_m(j) = A G_m((B cosψ + C sinψ)/A) · [j + x cosψ + (CV + SW) sinψ]_+/2 (for m = 1: L_1(j) = [B cosψ + C sinψ]_+ [j + x cosψ + (CV + SW) sinψ]_+/2). Then in units kQ: q_{n−1} support ≤ 2L_m(0), q_n support ≤ L_m(J(P)), both ≤ L_m(Z), J(P) = slab bound of h·P (clamp form or dual form of spec66 §5). Closed-form relaxations (any rational a > 0, t ∈ (1/2,1] or (0,1] as marked, verify the integer inequality):
  m = 1: L_1(j) ≤ (j + √((x + aB)² + [C(V + a) + SW]_+²))²/(8a) (tmp/l26short.md:66-69);
  m = 2: L_2(j) ≤ (j + pA + √(…))²/(16p) (spec66 l26pivot.md);
  m = 3: L_3(j) ≤ (j + 2ptA + √(…))²/(8p(4 − 1/t²)) (spec66 COMMON §5);
  m = 4: G_4(l) ≤ ((1+t)/(8t))(l + 1 + 2t) for 0 < t ≤ 1 (tangent at l = 2t² − 1), L_4(j) ≤ ((1+t)/(64 a t))(j + a(1+2t)A + √(…))², where √(…) = √((x + aB)² + [C(V + a) + SW]_+²). A nonpositive factor ⇒ the support is 0.
  All exact supports are convex in B (maximum over intermediate unit vectors of products of positive parts; spec66 COMMON §4 end); so over a B-interval take the larger of the two endpoint values (different multipliers a, t allowed per endpoint).

## 4. Meshes, bands, covers
Octahedral mesh (integer points of ‖P‖₁ = n, n = 8…13 here; first calculation) and cube mesh (second calculation), arcs and slabs, depth-first stack on (B-interval of "+", B-interval of "−", arc/slab node of "+", arc/slab node of "−") exactly as spec66 COMMON §7. The s-bands, Q-bands, R knots, B-grids are listed per file. The mesh/ν/ε choices are free; only coverage and strictness matter.

## 5. Common ambiguities
1. The relation of the factor Q ℓ ≤ Q_* with the lower bound Q_0: Q_* is rounded up and used on every ray (valid because the support grows with Q).
2. Which arm is "owner" of the larger A/r is decided by Q = min: both placements of S and L are separate runs (modes 23/32, 34/43, 12/21, 14/41); the empty-box rule R2 prunes impossible combinations.
3. The text gives the m = 2 and m = 3 relaxations by pointer to `l26pivot.md`/`l23split.md`; they are re-stated here and in spec66.
4. Quantities H_i(B) at B-interval endpoints must be enclosed outward at every knot (the archive guards the cubic inverse at all thousandth-grid B in `l26guard57.py`, `l26guardshort.py`; an exact interval arithmetic needs no guard).

## v1 additions
* Reported "scale" = floor(S · N_low / M_up) with S = 10⁹ (octahedron runs) or 1.024·10⁹ (cube runs and the independent replays); a leaf is accepted iff the integer floor strictly exceeds S, i.e. N_low > M_up on the rounded integers (as spec66 `COMMON_3d_moment.md` §0). The two scales are bookkeeping of the same strict comparison, not different tests.
* Weights: ν-dependent weights p = ν(1+ε)/2, q = ν(1−ε)/2 with ε ≥ 0 the tilt; ν and ε may be chosen freely per box (any choice is sound); the archive's rules are in `l26eps57.md`.
* The L_m relaxations: m = 1 is used for the S3 arm (`l26short.md`); L_1(j) ≤ (j + √((x + aB)² + [C(V + a) + SW]_+²))²/(8a) is a support relaxation evaluated by 10 bisection steps over an auxiliary angle ψ; any outward bound is acceptable.
* An axial/early term uses the larger of the plain support and the κ-scaled early ball; κ per file (1.125 or 1.301 for a long third pivot).
