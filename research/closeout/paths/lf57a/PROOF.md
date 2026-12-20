# lf57a: proofs of the three analytic inputs of lf57 (5+7, T7509)

This is a referee's write-up. Each statement is given in full, and each step of its proof is
re-derived. A step is marked **[W]** if it holds as written, **[R]** if it holds once the statement is
read or restated as shown here, and **[F]** if it fails. No step here is marked [F].

Sources are K. Jiang, *The Lone Facet Theorem* (Zenodo 10.5281/zenodo.25196536), cited as `member:line [hash prefix]`:
- `pr` = reproduction/arguments/principles.tex [d755717067d706e5]
- `set` = article/setup.tex [c797c91c282ba9ec]
- `arms` = reproduction/arguments/arms.tex [4ad5da2d023ddf38]
- proof-data.zip members under `tmp/`

Equation numbers follow principles.pdf, and the cross-reference table in arms.tex:67-73 confirms them:
- Lemma 4.6 = `lem:turncost`;
- (4.18) = `turn1`;
- (4.19) = `turn2`;
- (4.20) = `turn-dual`.

In the article (Lone_Facet_Theorem.pdf), the angular envelope is Lemma 2.3. In principles.pdf it is Lemma 1.5.

Throughout:
- G_k(c) = C_k(c) = cos^k(arccos(c)/k) for k ≥ 2, and C_1(c) = c₊.
- A *comparison* q → p means q·p ≥ |q|². This is weak: a tie counts, as the convention requires (boundary contact counts as unstable).

---

## 1. Angular envelope (set:99-116; Lemma 2.3)

**Statement.** Let d ≥ 1. Suppose q_0, …, q_d satisfy q_j·q_{j−1} ≥ |q_j|² (1 ≤ j ≤ d), and v, q_0 ≠ 0. Then

  (v·q_d)₊ ≤ |v||q_0| C_{d+1}(v·q_0/(|v||q_0|)).

**Proof.**
1. [W] If v·q_d ≤ 0, the left side is 0, and the right side is ≥ 0 because the angle arccos(c)/(d+1) ≤ π/2. So assume v·q_d > 0. Then q_d ≠ 0, and q_{j−1}·q_j ≥ |q_j|² > 0 gives q_{j−1} ≠ 0 by descending induction.
2. [W] Let θ_j = ∠(q_{j−1}, q_j) for j ≤ d, and θ_{d+1} = ∠(q_d, v). From |q_j|² ≤ q_j·q_{j−1} = |q_j||q_{j−1}| cos θ_j we get |q_j|/|q_{j−1}| ≤ cos θ_j. In particular cos θ_j > 0, so θ_j ∈ [0, π/2). Also θ_{d+1} < π/2, because v·q_d > 0.
3. [W] v·q_d/(|v||q_0|) = cos θ_{d+1} · Π_{j ≤ d} |q_j|/|q_{j−1}| ≤ Π_{j=1}^{d+1} cos θ_j.
4. [W] φ := ∠(q_0, v) ≤ Σθ_j by the triangle inequality for the angle metric on the sphere.
5. [W] log cos is concave and decreasing on [0, π/2). Let θ̄ = Σθ_j/(d+1) < π/2. Then Σ log cos θ_j ≤ (d+1) log cos θ̄ ≤ (d+1) log cos(φ/(d+1)), because φ/(d+1) ≤ θ̄ and φ/(d+1) ≤ π/(d+1) ≤ π/2. ∎

**Remarks.**
- Only weak comparisons are used. This is right for the tie convention.
- Padding by a repeated vector (set:118) is a tie, q·q = |q|², which the weak hypothesis allows. So a chain of length d' ≤ d can use C_{d+1}.
- The case d = 0, C_1(c) = c₊, is trivial, and arms.tex uses it (a:envelope with j = 0).
- The bound is sharp. Planar chains with d+1 equal turns and every comparison tight attain it (`envelope.py` E3, |margin| ≤ 5e-41).

**Depth values (set:119-127) [E].**
- C_3(−1) = cos³(π/3) = 1/8.
- C_4(−1) = cos⁴(π/4) = 1/4.
- C_5(−1) = ((1+√5)/4)⁵ = (11+5√5)/64 < 1733/5000. The last inequality is equivalent to 25000√5 < 55912, i.e. 3.125·10⁹ < 55912² = 3.1261·10⁹.

Since H ≥ 1/3 (Lemma 2.2), the marked pole has depth ≥ 4 (`envelope.py` E1).

**Diameter-ball step bound [W].** The identity

  q·p − |q|² = |p|²/4 − |q − p/2|²

shows that q → p if and only if q lies in the closed ball with diameter [0, p] (E2). Consequences used by the 5+7 inputs:
- (a) For a first pole (parent e) and Y·e = −t: q_1·Y = −t/2 + (q_1 − e/2)·Y ≤ (|Y| − t)/2 (h39domain.md:60).
- (b) r ≤ κ d is exactly the statement "q lies in the ball of diameter [0, κe]" (e28high.md:81-88, l26azwide.md:13). The constants 1.125, 1.17 and 1.301 are checked exactly in `domain57.py` X7.
- (c) Applied from the root, the envelope gives r_i ≤ C_i(d_i), so k_i = C_i(d_i)/r_i ≥ 1 (arms:141-146).
- (d) From a pivot q_i it gives q_{i+j}·X ≤ r_i|X|C_{j+1}(n_i·X̂) (arms:141-146).

## 2. Lemma 4.6, intermediate directions (pr:1609-1675), and its use (arms:1167-1240)

**Statement.**
- Hypotheses: a weak comparison chain q_0, …, q_{j−1} of nonzero vectors, j ≥ 2; Y with q_{j−1}·Y > 0; cut points 0 = t_0 < … < t_p = j with m_i = t_i − t_{i−1}; n_i = q_{t_i}/|q_{t_i}| (i < p) and n_p = Y/|Y|; 0 < θ < π/j.
- Put h = tanθ, c_m = cos mθ, d_m = h/sin mθ and T = q_{j−1}·Y/(|q_0||Y|cos^jθ).
- Put X_i = (sin((j−t_i)θ)n_0 + sin(t_iθ)n_p)/sin jθ and W_i = n_i − X_i.
- H is tridiagonal with H_ii = d_{m_i}c_{m_i} + d_{m_{i+1}}c_{m_{i+1}} and H_{i,i+1} = −d_{m_{i+1}}.

Then H ≻ 0, and

  (4.18) p(T^{1/p} − 1) ≤ d_j(n_0·n_p − c_j) − ½⟨W, HW⟩,
  (4.19) T^{−1} ≥ 1 − d_j(n_0·n_p − c_j) + ½⟨W, HW⟩,
  (4.20) ½⟨W, HW⟩ ≥ Σ z_i·X_i − ½ Σ (H^{−1})_{il} z_i·z_l   whenever z_i·n_i = 0.

**Proof.**
1. [W] *Concavity of C_m, m ≥ 2* (pr:1593-1607).
   - Put x = cos(mφ) with φ ∈ (0, π/m). Then C_m'(x) = cos^{m−1}φ sinφ / sin mφ (chain rule).
   - Also sin mφ/sinφ = U_{m−1}(cosφ) = m Π_{a=1}^{m−1}(cosφ − r_a)/(1 − r_a), with r_a = cos(aπ/m), because U_{m−1}(1) = m.
   - Pairing r with −r gives factors (1 − r²)/(1 − r²/cos²φ). These are positive and nondecreasing in φ, since cosφ > cos(π/m) ≥ |r|. The root r = 0 contributes 1.
   - So C_m' is nonincreasing in x, which is concavity on [−1, 1].
   - Checked: `envelope.py` E4 (600 points: product formula = derivative, C_m'' ≤ 0).
2. [W] *Tangent.* mθ < π, so arccos(c_m) = mθ and C_m(c_m) = cos^mθ. The tangent at c_m gives
   C_m(x) ≤ cos^mθ (1 + d_m(x − c_m)),
   because C_m'(c_m)/cos^mθ = tanθ/sin mθ = d_m. For m = 1 the right side is exactly x/cosθ = C_1(x)/cosθ when x > 0. Here x = n_{i−1}·n_i > 0, because the segment's scalar product is positive (pr:1605-1607). So the step is an equality, and C_1's convexity does not matter. [R: the m = 1 case is not "concavity" but an identity; the text says this.]
3. [W] *Segment bound.* Apply §1 to the segment q_{t_{i−1}}, …, q_{t_i − 1} (d = m_i − 1; trivial if m_i = 1), with v = q_{t_i} or v = Y for the last segment. This gives
   q_{t_i}·q_{t_i−1} ≤ |q_{t_i}||q_{t_{i−1}}| C_{m_i}(n_{i−1}·n_i).
   Combined with |q_{t_i}|² ≤ q_{t_i}·q_{t_i−1} (weak), it gives |q_{t_i}|/|q_{t_{i−1}}| ≤ C_{m_i}(n_{i−1}·n_i). The last segment gives q_{j−1}·Y ≤ |Y||q_{t_{p−1}}| C_{m_p}(n_{p−1}·n_p). Multiplying, and dividing by cos^jθ = Π cos^{m_i}θ:
   T ≤ Π C_{m_i}(·)/cos^{m_i}θ ≤ Π (1 + d_{m_i}(n_{i−1}·n_i − c_{m_i})).
4. [W] *Positivity, AM-GM.* T > 0, so every C_{m_i}(·) > 0. Each tangent factor is ≥ C/cos^m > 0. AM-GM gives
   T^{1/p} ≤ 1 + (1/p)Σ d_{m_i}(n_{i−1}·n_i − c_{m_i}) = 1 + E(n)/p,
   where E(z) = Σ d_{m_i}[z_{i−1}·z_i − (c_{m_i}/2)(|z_{i−1}|² + |z_i|²)]. The unit vectors make the two forms agree.
5. [W] *Quadratic structure.* In the interior variables, E's quadratic part is −½⟨z, Hz⟩: the coefficient of |z_i|² is −H_ii/2 and the coefficient of z_i·z_{i+1} is d_{m_{i+1}}.
6. [W] *H ≻ 0.* The leading minors satisfy D_r = h^r sin(t_{r+1}θ)/Π_{ν≤r+1} sin(m_νθ). By induction:
   - D_0 = 1;
   - write D_r = H_rr D_{r−1} − H_{r−1,r}² D_{r−2}, with H_rr = h(cot m_rθ + cot m_{r+1}θ);
   - use sin(t_{r−1}θ) = sin t_rθ cos m_rθ − cos t_rθ sin m_rθ;
   - the bracket becomes sin(t_{r+1}θ)/sin(m_{r+1}θ).

   All sines are positive because jθ < π, so Sylvester's criterion applies. Checked exactly in Q(ρ), ρ² = 1+h²: 7,318 minors for h ∈ {1/10, 1/4, 1/3, 1/2, 3/4, 2/7} and every composition of every admissible j ≤ 9 (`turncost.py` A1).
7. [W] *Stationarity.* d_{m_i}X_{i−1} + d_{m_{i+1}}X_{i+1} = H_iiX_i, with X_0 = n_0 and X_p = n_p, by the same sine addition. Checked exactly (A2, 7,318 cases).
8. [W] *Value at X.* E is a quadratic form, homogeneous in all the z, and its interior gradient at X vanishes. By Euler's identity,
   E(X) = ½ n_0·∂_0E + ½ n_p·∂_pE = ½ d_{m_1} n_0·(X_1 − c_{m_1}n_0) + ½ d_{m_p} n_p·(X_{p−1} − c_{m_p}n_p).
   Using sin((j−m)θ) − cos mθ sin jθ = −cos jθ sin mθ, each half equals ½ h(n_0·n_p − c_j)/sin jθ. So E(X) = d_j(n_0·n_p − c_j). Checked exactly as an identity in a = n_0·n_p (A3, 4,232 cases).
9. [W] *Exact expansion.* E(n) = E(X) − ½⟨W, HW⟩, since E is quadratic and X is stationary. Together with step 4 this is (4.18).
10. [W] *(4.19).* x^{−p} ≥ 1 − p(x − 1) for x > 0 (convexity of x^{−p}, tangent at 1). Apply it at x = T^{1/p} > 0 and use (4.18).
11. [W] *(4.20).* Completing the square, ½⟨W, HW⟩ ≥ ⟨y, W⟩ − ½⟨y, H^{−1}y⟩ for every y (H ≻ 0). Take y = −z and use z_i·n_i = 0, so −z_i·W_i = z_i·X_i.
    - The right side is jointly concave in z.
    - For z_i = λ_i(J + v_iK) with fixed λ_i it is concave in v.
    - So the multilinear interpolation of corner values is a lower bound: it is a convex combination with barycentre equal to the point (pr:1687-1691). ∎

**Sharpness (new).** Take bent equal-turn chains: m_i equal turns of θ inside each segment, every comparison tight, and non-coplanar segment planes. These give T = 1 and equality in (4.18) and (4.19) with W ≠ 0. In 300 cases |margin| ≤ 1.5e-39 and |W_1| ≥ .0058. So the factor ½ and the matrix H cannot be improved: with H × 1.01, (4.18) fails in 100/100 cases (`turncost_neg.log`). Random weak chains with ~45 % ties pass (3,000 samples; least margins 1.1e-5, 5.0e-3 and 8.5e-3 for (4.18), (4.19) and (4.20)).

**Specialisation a:slopeformula (arms:1186-1240) [W].**
- Setting: p = 2 and t_1 = m = j − 2. The interior pole is the target's predecessor, which lies in the same orientation (q'·K_i > 0).
- Choice of directions: n_0 is the pivot direction and n_p = M_0 = (YD_i + ZE)/(g_X Q^{j/2}). |M_0| = 1 because Y² + Z² = (1+X²)(A_j² + B_j²).
- Hypotheses of the lemma:
  - θ = arctan h < π/j follows from jh < 6 (so jθ < 6 < 2π) and B_j > 0 (so sin jθ > 0, hence jθ < π).
  - q·M_0 = B(v)/(I g_X Q^{j/2}) > 0 follows from B(v) > 0.
  - z_1 ⊥ n_1 holds because V = J + uK_i is orthogonal to the predecessor exactly when u is its slope.
- Constants (checked exactly in `turncost.py` A4, 34 sets):
  - P_0 = H_11 = hB_j/(B_mB_2);
  - R_0 = X_1;
  - P_0α_1 = hQ^{m/2}/B_m;
  - P_0β_1 = hQ/B_2;
  - d_jc_j = hA_j/B_j;
  - d_j = hQ^{j/2}/B_j.
- The left side of (4.19) equals rIg_X/(kB(v)), because |q_0| = r/k by the definition of k. The test vector z_1 = P_0λ_0V gives the term P_0(λ_0R_0·V − λ_0²|V|²/2).
- The right side is affine in v and concave in u (B(v) > 0), so one λ certifies a (u, v) rectangle from its four corners.

**How lf57 meets the hypotheses.** lf57v's `ang.py` asserts
- 2 ≤ j ≤ 6 and 0 < hj < 6 (:455);
- B_j > 0 (:458);
- |M_0| = 1 (:463);
- for the conditional form, m ≥ 2 and B_m > 0 (:483-485);
- B(v) > 0 at both extremes of a (`Bpos`).

The chains are the arms' parent chains, which are weak comparisons. The one premise that is not a numerical assertion is that the predecessor's slope node really is the predecessor's slope, in the same orientation. That belongs to the meaning of a table cell, which lf57 §3a lists as A, and lf57v V7 reports as checked through the predecessor rectangles. It is not re-checked here.

## 3. The 5+7 domain reductions

### 3.1 What the lf57 records consume

| Parameter | Record grid (lf57) | Needed reduction | Source |
|---|---|---|---|
| long second pivot B_2^L (case B_2^L ≤ .8) | [.100, .800] (`lib57.A2`) | d_2^L > .10 ⇒ B > .100504 | e28high.md:13-15 (A) |
| long third pivot B_3^L (case B_2^L ≥ .8) | [−.140, 1.700] (`rec3.A3`, `T3`) | B_3^L > −.14; d_3^L < .86 ⇒ B < 1.6853 | h40lower.md (P+E here); c28four.md:10-15 (A) |
| short second pivot B_2^S (case d_2^S ≤ .8) | [.080, 1.334] (`lib57.B2`) | d_2^S > .08 ⇒ B > .080257; d_2^S ≤ .8 ⇔ B ≤ 4/3 | e28high.md:15 (A) |
| short third pivot B_3^S (case d_2^S ≥ .8) | [−.090, 1.620] (`lib57.BANDS`) | −.089 < d_3^S < .85 | l26short.md:9-17 (lower bound P+E here, upper A) |
| azimuth z = s² | [0, .08] (`Z2` = 0, 40) | s < .28 | l26azwide.md, l26eps57.md, l26short.md (A) |
| length k (all pivots) | K = [1.000, 1.285] (17 nodes) | k < 50/39 | e28high.md:15-18 (A); h39domain.md (P+E here) |
| turn counts j | L2 ≤ 6, L3 ≤ 5, S2 ≤ 4, S3 ≤ 3 | combinatorics | X2 (P) |
| B_2^L ≥ .8 (used by L3 budgets, V8 mode 4, V11, h39/h40) | — | case condition | l26cover.md:7-14 (P) |

### 3.2 Case split [W]

l26cover.md:7-16 and arms:1281-1291 make two choices:
- short arm: pivot S2 if d_2^S ≤ .8, pivot S3 if d_2^S ≥ .8;
- long arm: pivot L2 if B_2^L ≤ .8, pivot L3 if B_2^L ≥ .8.

Every configuration falls in at least one case on each arm. The equalities fall in both, and both are allowed ("At a common endpoint either choice is valid"). So every downstream use of "B_2 ≥ .8" in an L3 record is a valid case hypothesis:
- the L3 budget mode 4;
- the V11 floor;
- the predecessor cot ≥ 4/5 and d_2 ≥ 4/√41 in h39/h40.

The record grids are closed and include .800 on both sides. One discrepancy is harmless: arms:1287 gives the long L2 range as [.10, .80] and l26cover.md:13 as [.08, .8]. The grid's start .100 needs the sharper e28high bound d_2^L > .10, not l26cover's enclosing interval.

### 3.3 Thresholds, containment, j (`domain57.py` X1, X2, X9) [E]

The conversions are exact:
- B = d/√(1−d²), with square roots rounded outward;
- the image of every reduced interval lies inside the grid;
- a > .78 ⇒ k < 50/39 = 1.28205… < 1.283 ≤ 1.285;
- s < 7/25 ⇔ v_S·v_L < −527/625, and z < .0784.

Turn counts: an arm of length ℓ with pivot depth i has ℓ − i later poles. So the chain bound uses C_j with j = 1 + ℓ − i, after padding:
- L2: j = 6;
- L3: j = 5;
- S2: j = 4;
- S3: j = 3.

The slope targets lie 1, …, ℓ − i steps after the pivot, i.e. j ∈ [2, 1 + ℓ − i]. These agree with
- h39domain.md:19-23 (5, 4, 3);
- l26azwide.md:13 (4, 6, 5);
- l26short.md:28 (3, 6, 5);
- lf57v ang.py (j ≤ 6);
- the V9 guard rows (each j at most these maxima).

### 3.4 Long third radius (h39domain.md): k_L < 50/39 when B_2^L ≥ 4/5 [P + E]

*Claim.* Suppose B_2^L ≥ 4/5 and a_3^L ≤ .78. Then no body exists with the domain inputs:
- b ∈ [−.44, 1.70];
- k_L ∈ [1.28205, 1.493];
- short S2 b ∈ [.08, 1.334] or S3 b ∈ [−.09, 1.62], with k_S ∈ [1, 1.283];
- z ∈ [0, .08].

*Proof re-derived, step by step:*
1. [W] **Section criterion.** For the central section xJ + yD, N = 12∫t²W(−t) ≤ 8M = 96∫x²W(x) (h39domain.md:34-41).
   - K = {F ≥ 1} is convex, since F^{−1/3} is a supremum of linear functions: F(v) ≤ C⁴/E³ for every partition, with equality for the active one.
   - Polar integration gives ∫_K v = 4∫vW = 0 by the centroid.
   - A planar convex body with centroid 0 has −K/2 ⊂ K.
   - Taking opposite rays gives N ≤ 8M.
   - This is L12c in the ledger (P).
2. [W] **Negative side.** At each time node, Y = −tJ + hD_i lies in P:
   - the root: e·Y = −t;
   - first poles: (|Y| − t)/2 < 1 (§1(a));
   - second poles before a third pivot, by d_2 ≥ 4/√41 and r_2 ≤ (1+d_2)/2:
     q_2·Y ≤ ((1+d)/2)(−td + √(1−d²)√(h² + β²zt²)) ≤ (1.625/2)(−.624t + .781√(C(t)² + .0288t²)).
     This holds because d(1+d) increases and (1+d)√(1−d²) decreases for d ≥ .5, and .624 ≤ 4/√41 ≤ .625 and 5/√41 ≤ .781.
   - Both bounds are increasing in |h| and convex in t on each piece of C(t) = min(1.55 + t/2, 1.9). So it suffices to check t = 0, .7 and T_max (worst values .775 and .98357).
   - Pivot and successors: p q_ℓ·Y ≤ g|Y|C_j(B·Y/(g|Y|)) (§1, padded). Bound it by the tangent A + D_*X (v > cos(π/j), A ≥ 0, D_* > 0), with |Y| ≤ m = m_0 + β²zt²/(2m_0) and ch ≤ C_z(h).
   - Interpolation:
     - in z the test is affine;
     - in b, g is convex and m is convex and 1-Lipschitz in h, so gm ≤ lin(gm) + |Δg||Δh|/4. Also H'' ≤ 6 (H_2'' = 6(g−b)²/g with b ≥ 0; H_3'' = 4/(3g³u⁵) with u > .78), so H ≥ lin H − ¾Δb²;
     - in k, for a fixed actual chain w_ℓ = p q_ℓ, w·Y is linear in Y and the two k-end statements w·Y_{k_e} ≤ k_eH interpolate to w·Y_k ≤ kH = p.
   - The reverse rows h = −1.9 at t = 0 and T_max cover the other arm's ordinates, which are ≤ C(t) ≤ 1.9, because each row is affine in t and in h.
   - Convexity makes the segments between nodes and between the two arms feasible. So N ≥ N_L + N_S.

   H_3'' was derived here by hand. With w = 4u² − 1 and b/g = u(w − 2), g^{−2} = w²(3 − w)/4, it gives g³H_3'' = (4/3)u^{−3} + (3 − w)u^{−5}/3 = (4/3)u^{−5}.
3. [W] **Positive side.** The root gives x ≤ 1. On [0, ρ] the pivot row (p − (b+βz)x)/c is nonnegative, since p ≥ g > b + βz. Its moment ρ³(4p − 3ρ(b+βz))/c is quasi-convex in z: the derivative's sign is that of 4p − 3ρb − 6ρβ + 3ρβz, which is increasing. On [ρ, 1] use the predecessor's line, whose moment is ≤ 4(1 − ρ³)·(height at f = 3(1−ρ⁴)/(4(1−ρ³)) ≤ h).
   - Short second (j = 4):
     - R = 2q_1 − e has |R| ≤ 1 (diameter ball);
     - R·n ≥ 2r_2 − d ≥ τ = (1+d_*)/k_1 − d_* (decreasing in d and in k);
     - R·D_i ≥ τw_* − √((1−τ²)(1−w_*²)) > βs, so 2q_1·D_i > βs;
     - then 1 − q_1·e ≥ (q_1·D)² + (q_1·w)² ≥ βs|q_1·w|, so q_1·J ≤ 1;
     - and τP − √((1−τ²)(Q−P²)) ≥ 2 − f gives q_1·(fJ + hD_i) ≥ 1. Here P is quasi-concave in b and concave in z, so it is minimal at a vertex.
   - Third pivots (j = 5, 3):
     - a ≥ L√(u²+v²) with L = 4/5 or 4/3, and 1 − a ≥ ¾(u² + v²) (because 8(2+d) ≥ 3(1+d)³ on [0, 1]);
     - λ min g² ≥ k max H gives q_2·B ≥ g²/p ≥ 1/λ;
     - if q_2·J > 1, then (u, v) lies in the disk with centre (0, 2βs/3) and radius 2βs/3, where q_2·B ≤ max(b_1, 0) + (2/3)β(s + z) < 1/λ, a contradiction. So q_2·J ≤ 1;
     - Cauchy gives q_2·(fJ + yD_i − λB) ≥ 0 on |y − λc| ≤ √R_z, so u > 0 and the line at f is ≤ λ(1 − z/2) − √R_z ≤ h;
     - interpolation: the right side is convex in z, so endpoints suffice; it is convex in λ, because √(F² − v²) is concave on F > |v|, so λ and h interpolate in k.
4. [W] **Combination.** M ≤ M_L + M_S. Every quantity is (bi)linear in (b, k) or extremal at the z-ends, so N − 8M is at least the minimum over corners on each side. The long minimum plus the smaller short minimum is > 0, which contradicts step 1.
5. [W] **Coverage.** The closed boxes lie in the domain, have disjoint interiors, and their volumes add up to the domain volume. An uncovered point would have an uncovered neighbourhood of positive volume.

*Exact replay (ours, `h39check.py cert`, written from steps 1-5 and not from h39replay.py):*

| Branch | Boxes | Least N − 8M (ours) | Archive (h39domain.md:150-154) |
|---|---|---|---|
| long third (j = 5) | 76 | −1.97857887 | −1.97858606 |
| short second (j = 4) | 134 | 2.24571852 | 2.24571805 |
| short third (j = 3) | 43 | 7.13609879 | 7.13609186 |

- Combined gap ≥ .26713965 > 0.
- Least slack of the 34,408 negative-side row tests: 3.9e-7.
- 8/8 negative controls fail (`h39_neg.log`): a raised value, ordinates +1 %, a dropped box, and β = .62.

### 3.5 Long third floor (h40lower.md): B_3^L > −.14 [P + E]

1. [W] Let b ≤ −.14, so θ = arccot b > π/2 > 3α/2 (α = arctan(5/4), cos α = 4/√41 > 1/2).
   - The predecessor's polar angle is t ∈ [0, α], since B_2 ≥ .8.
   - r_3 ≤ r_2 cos∠(q_2, q_3) ≤ cos²(t/2)cos(θ − t). The angle is ≥ θ − t, and θ − t < π/2, otherwise r_3 ≤ 0.
   - The log-derivative in t is tan(θ−t) − tan(t/2) > 0 for t < 2θ/3, and α < 2θ/3. So r_3 ≤ cos²(α/2)cos(θ − α).
2. [W] Hence k_L = C_3(b/g)/r_3 ≥ 82gu³/((√41+4)(5+4b)), with u = cos(θ/3).
   - This uses cos²(α/2) = (√41+4)/(2√41) and cos(θ−α) = (4b+5)/(g√41), which is > 0 for b ≥ −.44.
   - The ratio increases in θ (log-derivative tan(θ−α) − tan(θ/3) > 0, since θ > 3α/2), so its minimum on [−.44, −.14] is at b = −.14.
   - Exact value: ≥ 1.06978138 > 1.06940 (`domain57.py` X3a, also in `h39check.py angle`).
3. [W] The section test of §3.4 is then re-run on the long box [−.44, −.14] × [1.06940, 1.283], with the new time grid. The upper end 1.283 comes from §3.4 (k < 50/39).

*Exact replay (`h39check.py angle`):*
- long 21 boxes, 5.53341471;
- short second 118 boxes, −4.37013236;
- short third 43 boxes, 2.10315630;
- combined ≥ 1.16328236 > 0 (archive 1.16328159).

### 3.6 Further analytic steps of the cited reductions [P + E]

- **l26eps57.md:15-19, d_3^L > −.40 (hence B_3^L > −.4365 > −.44).**
  - L1 and L2 have positive axial components, so the −1/3 support comes from L3, …, L7. Hence 1/3 ≤ r_3G_5(−d_3).
  - With r_3 ≤ ½(1+d_*)cos(θ − α) (as in §3.5.1, valid since θ ≥ arccos(−.4) > 3α/2), the right side at d_3 = −.4 is ≤ .330404 < 1/3 (X4a).
  - It decreases in θ: tan((π−θ)/5) < tan(θ−α) ⟸ θ > (π+5α)/6, and (π+5α)/6 < π/2 ⟸ α < 2π/5 (X4b).
  - Control: at −.38 the bound exceeds 1/3.
- **l26short.md:15-17, d_3^S > −.089.**
  - r_3 ≤ .9(.8d + .6√(1−d²)): the same turn argument with α' = arccos .8.
  - The ratio to G_3(d) increases in d for θ > 3α'/2. At d = −.089 it is ≤ .769313 < .77 (X5a).
  - This contradicts r_3/G_3 > .77 (radius theorem, A).
- **e28high.md:102-111.** 3(.78)G_4(.8)G_4(−.8) ≤ .962145 < 1 (X6).
- **e28high.md:23-26.** a_{j+1} ≤ a_j:
  - r_{j+1} ≤ r_j cos ψ, and θ_{j+1} ≤ θ_j + ψ;
  - cos^{j+1}((θ_j+ψ)/(j+1)) ≥ cos^j(θ_j/j)cos ψ by concavity of log cos, so G_{j+1}(u_{j+1}) ≥ G_j(u_j)cos ψ. [W]
- **c28four.md:14 and c28extra.md:18.** The constants are checked exactly (X8).

### 3.7 Ties and boundary

- Every archive reduction cited states weak comparisons (l26cover.md:5, h39domain.md:5, e28angle.md:5, e28high.md:9-10, c28four.md:6). Each one proves impossibility by a strict margin (N − 8M > 0, or a ratio < .77, or a support < 1/3) on *closed* boxes. So it holds at the boundary too.
- The "some long pole with e·q ≤ −1/3" hypothesis is weak, which matches H ≥ 1/3.
- Inside §3.4 the strict comparisons are:
  - q·Y < 1 is not needed: closed P suffices for integrals;
  - u > 0, F > 0, R_z > 0 and τ > 0 are derived strict quantities, needed only for division and orientation;
  - q_2·J ≤ 1 follows from a strict contradiction.
- Nothing requires a strict comparison q·p > |q|².
- The general-position perturbation (Lemma generic, set:37-71) is not used by these reductions. Nonzero D-coefficients are handled by the limit D' → D (h39domain.md:39-41).

### 3.8 Not checked here (A)

- radius theorem e28angle.md:10-16: r > .77G (short 2, 3), r > .67G (long 2, 3, 4), u_2^S > −.0199;
- prefix theorem e28high.md:13-18: d_2^L > .10, d_2^S > .08, a > .78 at S2, L2, S3 when d_2^S ≥ .8, and L3 when d_2^L ≥ .8;
- long third angle c28four.md + c28extra.md: d_3^L < .86;
- alignment l26azwide.md (s < .5), l26eps57.md (s ∉ [.28, .5]) and l26short.md (s < .28 and d_3^S < .85).

Each is a computer search: thousands to millions of moment leaves, with smallest margins down to 1 millionth. See README §5 for estimates.
