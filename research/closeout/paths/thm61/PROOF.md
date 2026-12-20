# The two-sided section test: a complete proof of Theorem 6.1 and of the trial inequality

This is a referee's write-up of K. Jiang, *The Lone Facet Theorem* (Zenodo
10.5281/zenodo.25196536), Section 6 (`article/volume.tex`, with the longer version in
`reproduction/arguments/principles.tex`). Every statement is restated in full, and every proof is
written out step by step, with the gaps filled. Each step is marked **[W]** (holds as written),
**[R]** (holds once the statement is restated as shown here) or **[F]** (fails). No step is
marked [F]. Citations are `member:line` in `Lone_Facet_sources.zip`; `vol` = `article/volume.tex`,
`pr` = `reproduction/arguments/principles.tex`, `syn` = `article/synarms.tex`. The numbering
(6.1)–(6.14), Theorem 6.1 and Lemmas 6.2–6.4 follows the PDF.

**Scope** *(revised 2026-12-19 after thm61review §4.6).* Trials are **finite partitions** of the
domain Ω (T2); the continuum-rank trial of the paper's §8.3 (the 2+10 case) is not covered. The 6+6
records use the zero-row form of the theorem (Section 9, Theorem 9.1), never Theorem 6.1 directly,
because the root row of every 6+6 record is a zero row.

Contents.
1. Setting: body, frame, chord, the body L (Ball's body), shear, centroid equations
2. Assignment, the relaxed axis integral N_σ and the positive bound
3. Trials and admissible bounds
4. Lemma 6.2 (transport)
5. The trial inequality in tabulation form: (6.11), the ordering lemma, cell/edge form, quadrature
6. Lemma 6.3 (the price of unequal heights)
7. Theorem 6.1 and the score (6.7)
8. Lemma 6.4 (interpolation of records) and the split form
9. Rows parallel to the chord direction (zero rows)
10. Step ledger
11. Hypotheses the records rely on (lf66, lf66b, lf57)

---

## 1. Setting

**1.1 Body and frame.** P ⊂ ℝ³ is a convex polytope (bounded, with non-empty interior) whose
volume centroid is 0. Its facet inequalities are q_j·X ≤ 1 (j = 1, …, F), the q_j are the
poles. A *frame* is any linear basis (J, K, E) of ℝ³ (orthonormality is never used). Write
X = xJ + yK + zE and

  u_j = q_j·J, b_j = q_j·K, c_j = q_j·E,  so  P = {(x, y, z) : u_j x + b_j y + c_j z ≤ 1}.

In coordinate space P is again a polytope with centroid 0, and Lebesgue measure dx dy dz is a
constant multiple of volume; every quantity below is a ratio in which that constant cancels.
Redundant rows are allowed throughout (they never change the chord inside the projection and only
lower minima elsewhere).

*Standing assumption of Sections 1–8:* b_j ≠ 0 for every j (`vol:11`, "initially with b_j ≠ 0").
Section 9 removes it.

Ends: I₁ = {j : b_j > 0}, I₂ = {j : b_j < 0}. Both are non-empty: if every b_j ≤ 0, then
X + tK ∈ P for all t ≥ 0, so P is unbounded. For j ∈ I_i put (H_j, d_j, s_j) = (1, u_j, c_j)/|b_j|.

**1.2 Chord.** For (x, z) in the plane put
  W(x, z) = ( Σ_{i=1,2} min_{j∈I_i} (H_j − d_j x − s_j z) )₊          (6.1)

*Lemma 1.1 [W].* W(x, z) is the length (in the y-coordinate) of the chord P ∩ {(x, ·, z)}. It is
concave on the projection D = {W > 0}‾ of P to the (x, z)-plane, continuous, and W = 0 on ∂D.
For every Borel g ≥ 0, ∫ g(x, z) W(x, z) dx dz = ∫_P g(x, z) dx dy dz.

*Proof.* Row j ∈ I₁ reads y ≤ H_j − d_j x − s_j z, row j ∈ I₂ reads −y ≤ H_j − d_j x − s_j z. So the
chord is the interval [−min_{I₂}, min_{I₁}], of length (Σ_i min_{I_i})₊ (the sum is taken before the
positive part, `vol:18`). A sum of two minima of affine functions is concave, so W is concave
where it is positive (Brunn's principle in dimension one). Continuity: W is the positive part of a
continuous function. W = 0 on ∂D: a point of ∂D whose chord had positive length would lie on a
supporting plane of P containing a segment parallel to K, hence on a face of P parallel to K,
hence on a facet or an edge parallel to K; a facet parallel to K has b_j = 0, and an edge parallel
to K is the intersection of two facets with b = 0. Both are excluded. Fubini gives the last
claim. ∎

**1.3 Radial integrals.** For v ∈ ℝ² \ {0} put 𝒥(v) = 12∫₀^∞ t² W(tv) dt, and
  M = 𝒥(1, 0),  N = 𝒥(−1, 0),  A = (N/M)^{1/3}.                     (6.2)
𝒥 is finite and positive (D is bounded and contains a neighbourhood of 0, since the centroid of
a convex body is interior), continuous on the unit circle (dominated convergence; a ray from 0
meets ∂D once), and homogeneous of degree −3: 𝒥(sv) = s⁻³𝒥(v).

*Remark [R].* `vol:22` writes "A = (N/M)^{1/3} ≤ 2 by Lemma 4.3 (lem:eight)". That bound is true
(Section 1.5) but **no step of Theorem 6.1 uses it**: Lemma 6.3 is proved below for every A > 0.

**1.4 Row-support inequality (6.3).** Fix v and let T_v ∈ (0, ∞] be the length of the ray
{tv} ∩ D. Partition [0, 1] into intervals I_k = [r_{k−1}, r_k] and choose on each one row j_{k,i}
from each end i. Put H_k = Σ_i H_{j_{k,i}}, d_k = Σ_i d_{j_{k,i}}, s_k = Σ_i s_{j_{k,i}}, and
  C = Σ_k H_k (r_k³ − r_{k−1}³),  D(v) = Σ_k (d_k v_x + s_k v_z)(r_k⁴ − r_{k−1}⁴).

*Lemma 1.2.* (a) [W] For every v with T_v < ∞: 𝒥(v) ≤ 4CT_v³ − 3D(v)T_v⁴. If D(v) > 0 then C > 0
and 𝒥(v) ≤ C⁴/D(v)³, i.e. D(v) ≤ C^{4/3}𝒥(v)^{−1/3}. If D(v) ≤ 0 the last inequality is trivial.
(b) [R] The same holds for any *subsystem* — any choice of non-empty row sets I_i′ ⊂ I_i
containing the chosen rows — with W, 𝒥, T_v replaced by those of the subsystem, and also when
T′_v = ∞: then D(v) ≤ 0 (and 𝒥′(v) may be +∞).
(c) [W] (equality) If on each I_k the chosen rows are minimisers of their ends along the ray
{T_v r v : r ∈ I_k} (an *active selection*; one exists, since along a ray each end's minimum is a
finite lower envelope of lines), then 𝒥(v) = 4CT_v³ − 3D(v)T_v⁴, C = T_v D(v), D(v) > 0 and
𝒥(v) = C⁴/D(v)³.

*Proof.* (a) For 0 ≤ r < 1, W(T_v r v) > 0, so W(T_v r v) = Σ_i min_{I_i} ≤ H_k − (d_k v_x + s_k v_z)T_v r
on I_k. Hence 𝒥(v) = 12T_v³∫₀¹ r² W(T_v r v) dr ≤ 12T_v³ Σ_k [H_k Δ(r³)/3 − (d_k v_x + s_k v_z)T_v Δ(r⁴)/4]
= 4CT_v³ − 3D(v)T_v⁴. For D > 0 write φ(T) = 4CT³ − 3DT⁴; with T = sC/D,
C⁴/D³ − φ(T) = (C⁴/D³)(3s⁴ − 4s³ + 1) = (C⁴/D³)(s − 1)²(3s² + 2s + 1) ≥ 0 when C > 0; if C ≤ 0,
φ(T_v) < 0 < 𝒥(v), impossible. (Polynomial identity: `t61_algebra.py`.)
(b) The same computation applies to the subsystem's chord W′ ≥ W, which is positive on
[0, T′_v). If T′_v = ∞ and D(v) > 0, apply the computation on [0, T] for every finite T: the
left side 12∫₀^T t² W′ is ≥ 0 and nondecreasing in T while 4CT³ − 3DT⁴ → −∞; contradiction. (The
paper states this as "On an infinite ray no pair decreases, so D ≤ 0", `vol:37`, and "also holds
for a subsystem retaining the chosen pairs", `vol:36`; the restatement makes both precise.)
(c) With an active selection, g(r) := Σ_i (chosen row at T_v r v) equals W(T_v r v) for r ∈ [0, 1]: it is
continuous (at a switch both ends' minima are continuous), affine on each I_k, and g(1) = 0 by
Lemma 1.1 (zero terminal width). So the inequality in (a) is an equality. Integration by parts:
∫₀¹ r³ g′(r) dr = [r³g]₀¹ − 3∫₀¹ r²g = −3∫r²g, while g′ = −T_v(d_k v_x + s_k v_z) on I_k gives
∫ r³g′ = −T_v D(v)/4 and ∫ r²g = C/3 − T_v D(v)/4. Hence −T_vD/4 = −C + 3T_vD/4, i.e. C = T_v D(v).
Then 𝒥 = 4CT³ − 3DT⁴ = C⁴/D³ with T = C/D, and D = 𝒥T⁻⁴ > 0. ∎

**1.5 The body L.** L = {0} ∪ {v ≠ 0 : 𝒥(v) ≥ M} (`vol:24`). By homogeneity L is star-shaped with
radial function ρ(θ) = (𝒥(θ)/M)^{1/3} in unit directions θ, and ρ(1, 0) = 1, ρ(−1, 0) = A.

*Lemma 1.3 [W].* L = ⋂ {v : D(v) ≤ C^{4/3} M^{−1/3}} over all selections; in particular L is a
compact convex set with 0 in its interior.
*Proof.* "⊂": for v ∈ L \ {0}, 𝒥(v) ≥ M and Lemma 1.2(a) give D(v) ≤ C^{4/3}𝒥(v)^{−1/3} ≤ C^{4/3}M^{−1/3}.
"⊃": let v = sθ with s > ρ(θ). Take an active selection for θ (Lemma 1.2(c)): D(θ) > 0 and
D(ρθ) = ρ D(θ) = ρ C^{4/3}𝒥(θ)^{−1/3} = C^{4/3}M^{−1/3}, so D(v) = (s/ρ)C^{4/3}M^{−1/3} > C^{4/3}M^{−1/3}.
ρ is continuous and positive, so L is compact with 0 interior. ∎
(This is K. Ball's theorem for the concave, hence log-concave, density W; the paper's argument
is the elementary proof above.) The *active halfplane* {D ≤ C^{4/3}M^{−1/3}} of a direction θ is a
supporting halfplane of L at ρ(θ)θ.

*Lemma 1.4 (cone moment (6.4)) [W].* For every Borel cone 𝒞 ⊂ ℝ² (union of rays from 0),
∫_𝒞 v W(v) dv = (M/4)∫_{L∩𝒞} v dv. *Proof.* Polar coordinates: both sides equal
∫_{θ∈𝒞} θ 𝒥(θ)/12 dθ, since ∫₀^{ρ(θ)} t·t dt = ρ³/3 = 𝒥(θ)/(3M). ∎
Consequences: L has centroid 0 (take 𝒞 = ℝ² and Lemma 1.1 with g = x, z); L ∩ (x-axis) = [−A, 1].
And A ≤ 2: for a planar convex body with centroid 0, −L/2 ⊂ L (Minkowski–Radon), applied at (1, 0).
(Not used below.)

**1.6 Shear (`vol:44-47`) [W].** Since (1, 0) ∈ ∂L and 0 ∈ int L, L has a supporting line at (1, 0)
of the form x + λz = 1 with L ⊂ {x + λz ≤ 1}. The admissible λ form a closed interval [λ₋, λ₊]
(the support cone). Put x′ = x + λz. The map (x, z) ↦ (x′, z) has determinant 1; in the new
coordinates the rows read u_j x′ + b_j y + (c_j − λu_j) z ≤ 1, so H_j, d_j are unchanged and
s_j ↦ s′_j = s_j − λd_j. The chord in the new coordinates is W′(x′, z) = W(x′ − λz, z), its radial
integrals are 𝒥′(v′) = 𝒥(S⁻¹v′), and L′ = S(L). The x-axis is fixed, so M, N, A are unchanged, and
L′ ⊂ {x′ ≤ 1}. **From now on all quantities are in sheared coordinates and primes are dropped;
s_j denotes the sheared slope.** Every statement below holds for *every* admissible λ (none is
special). In terms of the unsheared data, λ₋ = (1/M)∫₀^{T₊} 4t³ Σ_i min_{active} s_j dt and λ₊ the
same with max, where T₊ is the ray length in direction (1, 0) (one-sided derivatives of ρ at 0;
used by our scripts).

**1.7 Heights and halves.** Let the vertical chord of L at x = 0 be {0} × [−Z₋, Z₊]; Z_± > 0 since 0 is
interior to L, and Z_σ³ = 𝒥(0, σ)/M. For σ ∈ {+, −} let K_σ be the image of L ∩ {σz ≥ 0} under
(x, z) ↦ (x, u) = (x, σz/Z_σ). In the (x, u)-plane (`vol:49-55`):
  p_σ = 6∫_{K_σ} x₊, q_σ = 6∫_{K_σ} (−x)₊, S_σ = p_σ − q_σ, V_σ = 24∫_{K_σ} u.

*Lemma 1.5 [W].* (a) K_σ is compact convex, K_σ ⊂ {u ≥ 0, x ≤ 1}, it contains (−A, 0), (1, 0),
(0, 1), and (0, 1) is the top of its chord at x = 0. For every x ∈ [−A, 1] the vertical chord of
K_σ at x is [0, w(x)], with w concave on [−A, 1]; for x < −A the chord may start above 0.
(b) (6.5): Z₊S₊ + Z₋S₋ = 0 and Z₊²V₊ = Z₋²V₋.
*Proof.* (a) L is convex and contains the axis segment [−A, 1] × {0} and the points (0, ±Z_±), so
each half contains the axis segment and the half chord; the linear map preserves convexity.
(b) ∫_{L∩{σz≥0}} x dA = Z_σ S_σ/6 and ∫_{L∩{σz≥0}} σz dA = Z_σ² V_σ/24; the centroid of L is 0. ∎

---

## 2. Assignment, N_σ and the positive bound

**2.1 Assignment (`vol:68-77`, `pr:1863-1885`).** At each end i choose a reference j_i ∈ I_i with
H_{j_i} = min_{I_i} H =: H_i* (any minimiser). Every other row j ∈ I_i is assigned to a sign
τ(j) ∈ {+, −} with τ(j)(s_j − s_{j_i}) ≥ 0, either sign at equality. The *same* map τ is used for both
signs σ (a "simultaneous assignment"). For σ ∈ {±} let I_{i,σ} be any set with
{j_i} ∪ {j : τ(j) = σ} ⊂ I_{i,σ} ⊂ I_i, and
  N_σ = 12∫₀^∞ t² (Σ_i min_{j∈I_{i,σ}} (H_j + d_j t))₊ dt ∈ (0, ∞].        (6.6)

*Lemma 2.1 (domination on the vertical ray) [W].* On the ray {(0, σz) : z ≥ 0}, every row j with
τ(j) = −σ is ≥ the reference: (H_j − σs_j z) − (H_{j_i} − σs_{j_i}z) = (H_j − H_i*) − σ(s_j − s_{j_i})z
≥ 0, because H_j ≥ H_i* and −σ(s_j − s_{j_i}) = τ(j)(s_j − s_{j_i}) ≥ 0 for τ(j) = −σ. Hence on that ray
min_{I_i} = min_{I_{i,σ}} for every admissible I_{i,σ}. (Only weak inequalities are used.) ∎

*Lemma 2.2 (positive bound, `vol:92-101`, `pr:1886-1902`).* For every admissible λ, references,
assignment and choice of I_{i,σ}: p_σ ≤ 3 + 2(M/N_σ)^{1/3} (with (M/∞)^{1/3} := 0). **[W]**, with the
details below.
*Proof.* (1) Let B_σ be the ray length of D in direction (0, σ) (in sheared coordinates). Take an
active selection for that direction (Lemma 1.2(c)); by Lemma 2.1 it can be taken inside I_{1,σ},
I_{2,σ} (on each piece of the envelope some row of I_{i,σ} attains the minimum; refine the
partition). Its halfplane {D(v) ≤ C^{4/3}M^{−1/3}} supports L at ρ(0, σ)(0, σ) = (0, σZ_σ)
(Lemma 1.3).
(2) Write D(v) = αx + βz. Then βσZ_σ = C^{4/3}M^{−1/3} > 0, and D(−1, 0) = −α. On L ∩ {σz ≥ 0}, in
the coordinates of K_σ (z = σZ_σ u): αx + βσZ_σ u ≤ βσZ_σ, i.e.
  u ≤ 1 + x·D(−1, 0)·M^{1/3}/C^{4/3}.
(3) Apply Lemma 1.2(a)/(b) to the subsystem (I_{1,σ}, I_{2,σ}), which contains the selected rows,
in direction (−1, 0): its radial integral there is exactly N_σ (the x-axis is fixed by the shear).
So D(−1, 0) ≤ C^{4/3}N_σ^{−1/3} if N_σ < ∞, and D(−1, 0) ≤ 0 if N_σ = ∞ (then T′ = ∞; if T′ < ∞ the
integral is finite). Hence for x ≥ 0 on K_σ: u ≤ 1 + x(M/N_σ)^{1/3} =: 1 + kx.
(4) By Lemma 1.5(a) the part of K_σ over [0, 1] lies in {0 ≤ u ≤ 1 + kx}, so
p_σ ≤ 6∫₀¹ x(1 + kx) dx = 3 + 2k. ∎
Note: the partition in Lemma 1.2 is in the normalised radius r, so "the same selection applied to
(−1, 0)" (`vol:96`) means the same rows on the same r-intervals, scaled by that direction's own ray
length. This is how (3) uses it.

---

## 3. Trials and admissible bounds

Fix σ. For t, z ≥ 0 and i = 1, 2 put (all rows, `vol:104-107`)
  P_i(t, z) = min_{j∈I_i} (H_j + d_j t − σ s_j z),  ψ_i(z) = P_i(0, z).
So W(−t, σz) = (P₁ + P₂)(t, z)₊ (sheared coordinates). Let B = B_σ; then ψ₁(B) + ψ₂(B) = 0
(Lemma 1.1). ψ_i is concave and piecewise linear; h_i(y) := ψ_i(By) − Byψ_i′(By) (a.e. y ∈ (0, 1)) is
the intercept H_j of the active row at z = By, a nondecreasing step function (`vol:110-112`;
d/dy h = −B²yψ″ ≥ 0 as a measure). C_i := 3∫₀¹ y² h_i(y) dy.

*Lemma 3.1 ((6.8)) [W].* B³(C₁ + C₂) = MZ_σ³ and I := 24∫∫_{t,z≥0} t W(−t, σz) dt dz = MZ_σq_σ.
*Proof.* g(y) := ψ₁(By) + ψ₂(By) satisfies Σ_i h_i = g − yg′ and g(1) = 0, so
Σ_i C_i = 3∫y²g − 3∫y³g′ = 3∫y²g + 9∫y²g = 12∫₀¹ y²g(y) dy, and B³ΣC_i = 12∫₀^B z²W(0, σz) dz
= 𝒥(0, σ) = Mρ(0, σ)³ = MZ_σ³. The second identity is Lemma 1.4 for the quadrant
{x ≤ 0, σz ≥ 0}: ∫(−x)W = (M/4)∫_{L∩quadrant}(−x) = (M/4)Z_σ q_σ/6. ∎

**3.2 Trials (`vol:120-133`, `pr:1940-1957`).** A *trial on side σ* consists of
- (T1) a bounded domain Ω = {(t, ℓ) : 0 ≤ t ≤ T₀, 0 ≤ ℓ ≤ r(t)} with r Borel, 0 ≤ r ≤ 1 (r = 0 for
  t > T₀), with the measure dμ = 24tℓ dt dℓ and total mass R = μ(Ω) > 0;
- (T2) for each end i separately, a finite partition of Ω into Borel cells of positive μ-mass and a
  linear order of the cells. A cell c then occupies the rank interval [R₀(c), R₁(c)] ⊂ [0, R] of length
  μ(c), and the rank value on c is y_i = (R₁ − R₀)⁻¹∫_{R₀}^{R₁} √(p/R) dp ∈ (0, 1);
- (T3) *fibre monotonicity*: for a.e. t, ℓ ↦ y_i(t, ℓ) is ℓ-a.e. equal to a nondecreasing function
  on [0, r(t)] (we use that version). It takes finitely many values, so it is a step function with
  finitely many upward jumps b_{1} < … ; the path Γ_i(t) in the (ℓ, y)-plane consists of the
  horizontal segments {(ℓ, y_k) : a_k ≤ ℓ ≤ b_k} and the vertical segments {(b_k, y) : y_k ≤ y ≤ y_{k+1}},
  with a₀ = 0, a_{k+1} = b_k, b_last = r(t), y_{last+1} := 1 (the final jump, `vol:131-132`).
  For a function g on the path,
  ∫_{Γ_i(t)} g d(ℓy) := Σ_k ∫_{a_k}^{b_k} g(ℓ, y_k) y_k dℓ + Σ_k ∫_{y_k}^{y_{k+1}} g(b_k, y) b_k dy.
  The map Γ_i(t) → [0, r(t)], (ℓ, y) ↦ ℓy, is continuous, nondecreasing along the path and onto;
  for continuous g₀ on [0, r(t)], ∫_Γ g₀(ℓy) d(ℓy) = ∫₀^{r(t)} g₀(s) ds (change of variables for a
  monotone parametrisation).
- (T4) for each end a Borel function f_i(t, ℓ, y), bounded on Ω × [0, 1], with
  P_i(t, Bℓy) ≥ f_i(t, ℓ, y) + ℓψ_i(By) for (t, ℓ) ∈ Ω, y ∈ [0, 1].          (fi)
Then (6.10): L_i = (3√R/2)∫₀^∞ 24t ∫_{Γ_i(t)} f_i(t, ℓ, y) d(ℓy) dt (a real number, either sign).

*Restatement notes [R].* The paper's "cells of positive mass, initially in nondecreasing order
along almost every fixed-t fibre" (`vol:125-126`) is (T2)+(T3). We spell out that only the
monotone version along each fibre matters, so cells are not required to be intervals on fibres a
priori: a nondecreasing function with finitely many values has interval level sets. The paper's
"measurable integrable bounds" (`vol:135`) is (T4); boundedness makes every integral finite and
t ↦ ∫_Γ f d(ℓy) measurable (it is a finite sum of integrals of Borel functions over intervals with
Borel endpoints). The two ends share Ω (hence R) but not their partitions or orders
("At each end independently", `vol:124`; "the two paths can differ, but their endpoints in this
variable must agree", `pr:1956-1957`).

*Lemma 3.2 (admissible bounds, `vol:136-146`) [W].* (a) *Basic form.* For every row j ∈ I_i,
f = (1 − ℓ)H_j + d_j t satisfies P_j-wise H_j + d_j t − σs_jBℓy ≥ f + ℓψ_i(By). Hence
f_i = min_{j∈I_i}((1 − ℓ)H_j + d_j t) satisfies (fi), for all t ≥ 0, ℓ ∈ [0, 1], y ∈ [0, 1].
(b) *Unassigned form (6.9).* If σ(s_j − s_{j_i}) ≤ 0 (j assigned to −σ, or tied), then
H_j + d_j t − σs_jBℓy ≥ (1 − ℓ)H_j + d_j t + ℓ(H_j − H_i*) + B|s_j − s_{j_i}|ℓy + ℓψ_i(By). The last term is
≥ 0 and may be dropped. Any minimum, over j ∈ I_i, of admissible per-row forms satisfies (fi).
(c) *Activity bonus.* If, in addition, row j attains min_{I_i} on the opposite vertical ray at some
point z′ ∈ (0, B′], B′ = B_{−σ}, then B|s_j − s_{j_i}| ≥ (H_j − H_i*)/3, so the last term of (b) is
≥ ℓy(H_j − H_i*)/3.
*Proof.* (a) H_j + d_jt − σs_jBℓy = (1 − ℓ)H_j + d_jt + ℓ(H_j − σs_jBy) and ψ_i(By) ≤ H_j − σs_jBy,
ℓ ≥ 0. (b) Write H_j − σs_jBℓy = (1 − ℓ)H_j + ℓ(H_j − H_i*) + ℓ(H_i* − σs_{j_i}By) + ℓBy·σ(s_{j_i} − s_j)
and use ψ_i(By) ≤ H_i* − σs_{j_i}By and σ(s_{j_i} − s_j) = |s_j − s_{j_i}|. (c) Activity at z′ gives
H_j + σs_jz′ ≤ H_i* + σs_{j_i}z′ (the ray −σ), so H_j − H_i* ≤ σ(s_{j_i} − s_j)z′ ≤ |s_j − s_{j_i}|B′. The
projection D is the projection of P, and −P/3 ⊂ P for a convex body with centroid 0 in ℝ³
(Minkowski–Radon), so −D/3 ⊂ D and B ≥ B′/3. ∎
Part (c) is correct as stated but needs the activity hypothesis in the frame used; **no record
uses it** (Lemma A of `nonstrict13`; Section 11).

---

## 4. Lemma 6.2 (transport)

*Lemma 6.2 (`vol:152-178`, `pr:1994-2036`).* For every trial on side σ (3.2), with L₁, L₂ from
(6.10): q_σ ≥ ((L₁ + L₂)₊/M)^{2/3}. **[W]** (with (T1)–(T4) as the precise reading of "trial").

*Proof.* Step 1 (restriction, signed lower bound) [W]. W ≥ 0 and W(−t, σz) ≥ P₁(t, z) + P₂(t, z)
everywhere (W is the positive part of that sum). So, with Lemma 3.1,
  MZ_σq_σ = I ≥ 24∫₀^{T₀} t ∫₀^{B r(t)} (P₁ + P₂)(t, z) dz dt.
(The truncation z ≤ Br(t) only drops a nonnegative integrand; outside D the signed sum may be
negative, which is why the bound is used only where it is integrated; both P_i are continuous
and bounded on the bounded region.)
Step 2 (change of variables) [W]. For each i and each t, by (T3) with g₀ = P_i(t, ·):
∫₀^{Br} P_i(t, z) dz = B∫₀^{r} P_i(t, Bs) ds = B∫_{Γ_i(t)} P_i(t, Bℓy) d(ℓy). The measure d(ℓy) is
nonnegative on the path (ℓ, y ≥ 0 and both nondecreasing along it), so (fi) gives
  ∫_{Γ_i(t)} P_i(t, Bℓy) d(ℓy) ≥ ∫_{Γ_i(t)} f_i d(ℓy) + ∫_{Γ_i(t)} ℓψ_i(By) d(ℓy).
Step 3 (the ψ part; (pathparts), `vol:160-167`) [W]. With Φ(y) = ψ_i(By) (Lipschitz) and the path
notation of (T3):
  ∫_Γ ℓΦ(y) d(ℓy) = ½r²ψ_i(B) + Σ_k ½b_k² ∫_{y_k}^{y_{k+1}} h_i(v) dv = ½r²ψ_i(B) + ∫₀^r w ∫_{y_i(t,w)}^1 h_i dv dw.
Indeed, on horizontal segments ∫_{a_k}^{b_k} ℓ y_kΦ(y_k) dℓ = ½(b_k² − a_k²)y_kΦ(y_k); on vertical
segments b_k²∫Φ dy = ½b_k²[yΦ]_{y_k}^{y_{k+1}} + ½b_k²∫(Φ − yΦ′) dy and Φ − yΦ′ = h_i. The terms
½(b_k² − a_k²)y_kΦ(y_k) + ½b_k²[yΦ]_{y_k}^{y_{k+1}} telescope (a_{k+1} = b_k, a₀ = 0, y_{last+1} = 1) to
½r²Φ(1). For the last equality, if w ∈ (a_k, b_k) then ∫_{y_k}^1 h = Σ_{m≥k} J_m with J_m = ∫_{y_m}^{y_{m+1}} h,
so ∫₀^r w(∫_{y(w)}^1 h) dw = Σ_m J_m Σ_{k≤m} ½(b_k² − a_k²) = Σ_m ½b_m² J_m. (This is the paper's
"write ℓ²/2 = ∫₀^ℓ w dw and interchange", made explicit.)
Step 4 (terminal terms cancel) [W]. Σ_i ½r(t)²ψ_i(B) = 0 for every t, because both paths end at
ℓy = r(t) and ψ₁(B) + ψ₂(B) = 0. This is where the common domain is needed.
Step 5 (Jensen, `vol:168-173`) [W]. D_i(a) = ∫_a^1 h_i is concave on [0, 1] (D_i′ = −h_i is
nonincreasing). Integrating Step 3 against 24t dt: ∫24t∫₀^r ℓD_i(y_i(t, ℓ)) dℓ dt = ∫_Ω D_i(y_i) dμ.
On a cell c, y_i is the mean of √(p/R) over the uniform distribution on [R₀(c), R₁(c)], so by
Jensen μ(c)D_i(y_i) ≥ ∫_{R₀}^{R₁} D_i(√(p/R)) dp. The rank intervals tile [0, R], so
∫_Ω D_i(y_i) dμ ≥ ∫₀^R D_i(√(p/R)) dp = 2R∫₀¹ yD_i(y) dy = R[y²D_i]₀¹ + R∫₀¹ y²h_i = RC_i/3.
Step 6 (collect) [W]. With L_i = (3√R/2)∫24t∫_Γ f_i:
  I/B ≥ 2(L₁ + L₂)/(3√R) + R(C₁ + C₂)/3.                                      (★)
Step 7 (AM–GM, `vol:174-177`) [W]. Put X = L₁ + L₂, Y = C₁ + C₂ = MZ_σ³/B³ > 0. If X > 0, with
R = s²(X/Y)^{2/3}: 2X/(3√R) + RY/3 = X^{2/3}Y^{1/3}·(2/(3s) + s²/3) and
2/(3s) + s²/3 − 1 = (s − 1)²(s + 2)/(3s) ≥ 0. So I ≥ BX^{2/3}Y^{1/3} = X^{2/3}M^{1/3}Z_σ, and
q_σ = I/(MZ_σ) ≥ (X/M)^{2/3}. If X ≤ 0, q_σ ≥ 0 = (X₊/M)^{2/3}. ∎

Remarks. The individual L_i may be negative ("the two signs of the individual L_i are
unrestricted", `pr:2035`). (★) is the sharp form; equality in Steps 1, 2 and 5 holds e.g. when
each end has a single active row on the vertical ray and Ω covers exactly the region where W > 0
in the quadrant; this is why our stress tests find (★)-margins of order 10⁻⁶ on tetrahedra.

---

## 5. The trial inequality in tabulation form

This section is what `lf66` R12 and `lf57` V5 call "the trial inequality": the passage from
(6.10) to the quantities the records actually compute.

*Proposition 5.1 ((6.11), `vol:180-186`) [R].* Let f_i = f(t, ℓ) not depend on y and be
absolutely continuous in ℓ on [0, r(t)] for a.e. t (e.g. a minimum of finitely many affine
functions of (t, ℓ); the paper says "a minimum of affine functions of t, ℓ alone"). Then for
every admissible trial (fibre-monotone orders)
  L_i = (3√R/2)∫₀^∞ 24t r(t) f(t, r(t)) dt + ∫_Ω w_i (−∂_ℓ f) dμ,  w_i = (3√R/2)y_i = (R₁^{3/2} − R₀^{3/2})/(R₁ − R₀) on a cell.
*Proof.* On a fibre, Σ_k ∫_{a_k}^{b_k} f y_k dℓ = Σ_k y_k[ℓf]_{a_k}^{b_k} − ∫₀^r ℓy_i∂_ℓf dℓ, and the
vertical segments contribute Σ_k f(b_k)b_k(y_{k+1} − y_k). The boundary terms telescope to r f(t, r).
Multiply by (3√R/2)24t and integrate; (3√R/2)·mean(√(p/R)) = (R₁^{3/2} − R₀^{3/2})/(R₁ − R₀). ∎
(The restatement only widens the class of f; for the paper's class it is as written.)

*Proposition 5.2 (ordering lemma, `vol:187-196`, `pr:2055-2075`) [R].* Let f be as in 5.1 and,
in addition, concave in ℓ with −∂_ℓ f taking finitely many values (true for a minimum of finitely
many affine rows). For a partition of Ω into finitely many cells of positive mass in an *arbitrary*
order (not necessarily fibre monotone), let Λ be the right side of (6.11) computed with that order.
Then Λ ≤ L_i(Σ*), where Σ* is the trial on the same Ω whose cells are the (non-null) level sets of
g = −∂_ℓ f, ordered by increasing value of g. Σ* is admissible, so Λ may be used in place of L_i in
Lemma 6.2.
*Proof.* Let ω(p) = (3/2)√p; ω(0) = 0, ω′ ≥ 0, ω′ integrable. For a cell with rank interval
[R₀, R₁], w = (R₁ − R₀)⁻¹∫_{R₀}^{R₁} ω. Let φ(p) = μ(c)⁻¹∫_c g dμ for p in the rank interval of c. Then
Λ − (boundary term) = Σ_c w_c∫_c g dμ = ∫₀^R ω(p)φ(p) dp = ∫₀^R ω′(s)(∫_s^R φ(p) dp) ds. For each s,
∫_s^R φ = ∫_Ω gχ_s dμ where 0 ≤ χ_s ≤ 1 (1 on cells above rank s, a fraction on the cell containing
s, 0 below) and ∫χ_s dμ = R − s. By the bathtub principle ∫gχ_s dμ ≤ ∫_s^R g*(p) dp, g* the
nondecreasing rearrangement of g on ([0, R], dp). For Σ* the cell averages are the values of g and
the ranks sort them increasingly, so φ = g* and equality holds for every s. Hence Λ ≤ Λ(Σ*). Σ* is
fibre monotone because g(t, ·) is nondecreasing for a.e. t (concavity), and its boundary term is the
same (it depends on Ω and f only). By Proposition 5.1, Λ(Σ*) = L_i(Σ*). ∎
The paper's proof ("write b_i as a constant plus nonnegative multiples of indicators of its
upper level sets", `pr:2063-2066`) is the same argument in layer-cake form.
*Caution [R].* For a non-monotone order the right side of (6.11) is a signed linear functional of
f; a pointwise lower bound g ≤ f may increase it. So with a non-monotone order (a) one must use the
exact concave f (no lower interpolant), and (b) it must not be interpolated across parameter boxes
(`pr:2255-2259`). All records use fibre-monotone orders (Section 11), so neither issue arises.

*Proposition 5.3 (cell/edge form and quadrature) [W].* Let the cells be convex polygons, ordered
fibre-monotonically, and let f be Lipschitz. Integrating (6.11) by parts in ℓ on each cell,
  L_i = Σ_c w_c ∫_c 24t f dt dℓ + Σ_E Δw_E ∫_E 24tℓ f dt,
where E runs over the non-vertical cell edges crossed by fibres (Δw_E = w_above − w_below) and the
roof edges (Δw_E = (3/2)√R − w_top); edges on ℓ = 0 carry ℓ = 0. Fibre monotonicity is equivalent to
Δw_E > 0 on every interior crossing edge, since w is strictly increasing in rank; the roof jumps
are always > 0 because w_top < (3/2)√R. Consequently, if g ≤ f on Ω, then L_i(g) ≤ L_i(f). Let g be the piecewise affine interpolant of f on
a triangulation refining the cells (and, on edges, at the endpoints of the edge pieces); when f is
concave (a minimum of affine rows) g ≤ f. The nodal coefficients of g are the values of f at the
*vertices*, so L_i(g) = Σ_v κ_v f(v), where the κ_v are the positive weights obtained by
integrating the hat functions (for a midpoint rule, by distributing each midpoint weight to the two
endpoints). Thus the quadrature rule is a lower bound for L_i(f) **only when it is applied to the
vertex values of f**. The same positive rule fed with f at edge midpoints or Simpson midpoints is
not a lower bound: it can overestimate the integral of a concave f. Exact example (thm61review
`rv_trial.py` T5): the triangle with vertices (0,0), (2,0), (0,1), the weight 24t, and
f = min(0, 1 − t − 2ℓ); here ∫24t f = −17/2, the vertex-nodal rule gives −12 ≤ −17/2, and the
midpoint-evaluated rule gives −8 > −17/2. In one variable, for the concave tent on [0, 1] with
f(0) = f(1) = 0 and f(½) = 1, Simpson's rule with f at the midpoint gives 2/3 > ½. The record
code uses the correct form: lf66 `sixw.py` and lf57 `w57.py` distribute the midpoint weights to the
endpoints. Rounding each node term downward keeps a lower bound.
*(revised 2026-12-19 after thm61review §4.1)*
*Proof.* Per fibre, ∫_{a}^{b} w_c(−∂_ℓf)ℓ dℓ = w_c(∫_a^b f dℓ − [ℓf]_a^b); collect the boundary terms
at each crossing (−w_below + w_above) and at the roof (−w_top + (3/2)√R). g ≤ f gives
L_i(g) ≤ L_i(f) directly from (6.10) (positive measure on monotone paths), and g itself satisfies
(fi). ∎
The axial analogue (for n_σ and b): N_σ ≥ 12∫₀^T t²(Σ_i min_{I_{i,σ}})₊ ≥ 12∫₀^T t² Σ_i g_i for any
lower bounds g_i of the end minima on [0, T]; a positive-weight rule exact for the interpolant,
applied to the node values of the end minima, gives a valid n_σ (signed integrand, finite interval).

*Scope (T2) (revised 2026-12-19 after thm61review §4.6).* Section 3.2 (T2) and everything built on it
(Lemma 6.2 as proved here, Propositions 5.1–5.3) cover **finite partitions** of Ω only. The
continuum-rank trial of the paper's §8.3 (the 2+10 case) is not covered by this write-up.

---

## 6. Lemma 6.3 (the price of unequal heights)

*Lemma (6.13) (`vol:217-225`) [W].* If f is concave on [0, 1] with f(0) = 1 and d = 6∫₀¹ tf, then
12∫₀¹ f² ≥ d² + 3, with equality for affine f. (Nonnegativity is not needed.)
*Proof.* Let ℓ(t) = 1 + (d − 3)t/2 (the affine function with the same d) and g = f − ℓ; then
∫tg = 0 and g(t)/t = (f(t) − 1)/t − (d − 3)/2 is nonincreasing (concavity). So g ≥ 0 on [0, a] and
g ≤ 0 on [a, 1] for some a ∈ [0, 1]; (a − t)g(t) ≥ 0 gives a∫g ≥ ∫tg = 0, hence ∫g ≥ 0 (if a = 0 then
g ≤ 0 and ∫tg = 0 force g = 0 a.e.). 12∫f² = 12∫ℓ² + 24∫ℓg + 12∫g² ≥ (d² + 3) + 24∫g + 12(d − 3)∫tg ≥ d² + 3,
using 12∫ℓ² = (3 + 2c)² + 3 for ℓ = 1 + ct (polynomial identity, `t61_algebra.py`). ∎

*Lemma 6.3 (`vol:200-268`, `pr:2089-2186`).* In the normalisation of Section 1 (any admissible
λ), S₊ + S₋ ≥ −G(A) with G(a) = (3/16)(2 − a)₊²(1 + 3/a² + 2/a³)². **[W]** for every A > 0
(the paper's A ≤ 2 is not needed).

Fix one side and drop σ; K = K_σ as in Lemma 1.5; p, q, S, V as defined; V = V^R + V^L, the
contributions of x ≥ 0 and x ≤ 0. Put P* = 3 + 2/A, B₀ = P*² + 3 + 4A, C₀ = A⁴ + 3 + 4A.

*Claim (6.12).* V − S² ≥ C₀ + 2A²S if S ≥ 0; V ≤ B₀ + (−S)₊² for every S (so V − S² ≤ B₀ if S ≤ 0).

*Lower bound* [W]. (i) On [0, 1] the chord is [0, w(x)] with w concave, w(0) = 1, and p = 6∫₀¹xw;
(6.13) gives V^R = 12∫₀¹w² ≥ p² + 3. (ii) Let [−T, 1] be the x-projection of K (T ≥ A) and w(t) the
chord length at x = −t; w is concave on [0, T], w(0) = 1, q = 6∫₀^T tw. A chord [ℓ₀, ℓ₀ + w] ⊂ [0, ∞)
contributes 24∫u du = 12w(w + 2ℓ₀) ≥ 12w², so V^L ≥ 12∫₀^T w² = 12T∫₀¹ w(Ts)² ds ≥ T(d² + 3) with
d = 6∫₀¹ s w(Ts) ds = q/T² (by (6.13) for f(s) = w(Ts)); so V^L ≥ q²/T³ + 3T ≥ 4√q (with T = s√q,
q²/T³ + 3T − 4√q = √q(3s⁴ − 4s³ + 1)/s³ ≥ 0). (iii) w(t) ≥ 1 − t/A on [0, A] (concavity, w(A) ≥ 0), so
q ≥ 6∫₀^A t(1 − t/A) = A². (iv) With p = q + S, S ≥ 0: V − S² ≥ (q + S)² + 3 + 4√q − S² = q² + 2qS + 3 + 4√q,
nondecreasing in q ≥ 0, so ≥ A⁴ + 2A²S + 3 + 4A = C₀ + 2A²S.

*Upper bound* [W]. (i) K has a supporting line at (0, 1) of the form u ≤ 1 + δx; it is not vertical
because K contains points with x > 0 and x < 0. Put k = 1/A − δ. Since (−A, 0) ∈ K, 0 ≤ 1 − Aδ, so
k ≥ 0; since (1, 0) ∈ K, δ ≥ −1, so 1 + δx ≥ 0 on [0, 1]. Then p ≤ 6∫₀¹x(1 + δx) = P* − 2k and
V^R ≤ 12∫₀¹(1 + δx)² = (P* − 2k)² + 3. (ii) On [0, A] the chord is [0, w(t)] and
1 − t/A ≤ w(t) ≤ 1 − δt = 1 − t/A + kt; write w = 1 − t/A + h, 0 ≤ h ≤ kt. Then
12∫₀^A w² = 4A + 24∫₀^A(1 − t/A)h + 12∫₀^A h² ≤ 4A + 4kA² + 12k∫₀^A th (h ≤ kt in the cross term, where
1 − t/A ≥ 0; h² ≤ kth). (iii) For t ∈ [A, T], every point has u ≤ 1 − δt ≤ kt (as 1 − t/A ≤ 0), so a chord
of length w(t) inside [0, kt] contributes ≤ 24ktw(t). (iv) q − A² = 6∫₀^A th + 6∫_A^T tw, so
V^L ≤ 4A + 4kA² + 2k·6∫₀^A th + 4k·6∫_A^T tw ≤ 4A + 4kq. (v) V ≤ (P* − 2k)² + 3 + 4A + 4kq = B₀ + 4k(k − P* + q)
and, since q = p − S ≤ P* − 2k − S, B₀ + 4k(k − P* + q) ≤ B₀ + 4k(−S − k) = B₀ + S² − (2k + S)² ≤ B₀ + (−S)₊²
(for S ≥ 0 the term 4k(−S − k) is ≤ 0). The paper's step "12k∫th ≤ … 4k(q − A²)" uses 2k ≤ 4k on a
nonnegative integral, which the text leaves implicit; it is valid.

*Elimination* [W]. By (6.5), Z₊²(V₊ − S₊²) = Z₋²(V₋ − S₋²) (subtract Z₊²S₊² = Z₋²S₋²). If S₊ = 0 then
Z₋S₋ = 0 and S₋ = 0 (Z_± > 0), and conversely; then S₊ + S₋ = 0 ≥ −G(A). Otherwise S_h = t > 0 > S_l for
the two sides h, l. (6.12) gives Z_h²(C₀ + 2A²t) ≤ Z_h²(V_h − S_h²) = Z_l²(V_l − S_l²) ≤ Z_l²B₀, and
−S_l = tZ_h/Z_l, so −S_l − t = t(Z_h/Z_l − 1) ≤ t(√(B₀/(C₀ + 2A²t)) − 1). If B₀ ≤ C₀ + 2A²t this is ≤ 0.
Otherwise √u − 1 ≤ (u − 1)/2 gives ≤ t(B₀ − C₀ − 2A²t)/(2(C₀ + 2A²t)) ≤ t(B₀ − C₀ − 2A²t)/(2C₀) ≤
(B₀ − C₀)²/(16A²C₀) (maximum of the quadratic at t = (B₀ − C₀)/(4A²)). Finally
A²(B₀ − C₀) = (3A + 2)² − A⁶ = (2 − A)(A + 1)²(A³ + 3A + 2) and 3C₀ − (A + 1)⁴ = 2(A − 2)²(A + 1)² ≥ 0, so
C₀ ≥ (A + 1)⁴/3 and (B₀ − C₀)²/(16A²C₀) ≤ (3/16)(2 − A)²(A³ + 3A + 2)²/A⁶ = G(A) when A ≤ 2; when
A > 2, B₀ < C₀ < C₀ + 2A²t and −S_l − t ≤ 0 = G(A). ∎ (Identities: `t61_algebra.py`, exact.)

*G is nonincreasing and convex on (0, ∞) [W].* On (0, 2), G = (3/16)N(a)/a⁶ with
N = (2 − a)²(a³ + 3a + 2)²; aN′ − 6N < 0 and a²N″ − 12aN′ + 42N > 0 on (0, 2) (Sturm sequences, exact);
G′(2⁻) = 0 and G ≡ 0 on [2, ∞), so G is C¹, nonincreasing and convex on (0, ∞). Moreover
β ↦ G(β^{1/3}) is convex and nonincreasing on (0, ∞): its second derivative is
(G″(a) − 2G′(a)/a)/(9a⁴) ≥ 0 (also certified directly by Sturm).

---

## 7. Theorem 6.1 and the score (6.7)

*Theorem 6.1 (restated) [R].* Let P be a polytope with volume centroid 0 and (J, K, E) a frame
with b_j ≠ 0 for all j. Let λ be **any** slope of a supporting line x + λz = 1 of L at (1, 0), let
the references and the simultaneous assignment be **any** admissible choice for the sheared slopes
(Section 2.1), and let I_{i,σ} be admissible. Let m, b, n_±, l_± be real numbers with
  m ≥ M,  0 < b ≤ N,  0 < n_σ ≤ N_σ,  0 ≤ l_σ ≤ (L₁ + L₂)₊ for some trial on side σ (Section 3)
(one trial per side; the two sides may use different trials). Then
  Φ := Σ_{σ=±} F(n_σ/m, l_σ/m) + G((b/m)^{1/3}) ≥ 0,  F(u, v) = 3 + 2u^{−1/3} − v^{2/3}.      (6.7)

The restatement only makes the quantifiers explicit: the paper says "use this simultaneous
assignment" (`vol:80-81`) and "a contradiction requires a negative upper bound for every
simultaneous assignment" (`vol:92-93`). Logically, one admissible choice suffices for a
contradiction: Theorem 6.1 gives Φ ≥ 0 for every admissible choice, so a record with Φ < 0 for a
single admissible choice excludes the body. But the body's slopes s_j, and hence which assignments
are admissible, are unknown to a record. A record therefore gives Φ < 0 for the admissible choice,
which is unknown, hence for every sign map of the rows that are not certified references (with the
uncertified rows kept on both sides). All sign maps are covered only because the admissible one is
unknown; this is what the records do. *(revised 2026-12-19 after thm61review §4.4)*

*Proof.* Fix the choice. By Lemma 2.2 and Lemma 6.2 (applied to the trial chosen on side σ),
  S_σ = p_σ − q_σ ≤ 3 + 2(M/N_σ)^{1/3} − ((L₁ + L₂)₊/M)^{2/3}.
Monotonicity: M ≤ m and n_σ ≤ N_σ give (M/N_σ)^{1/3} ≤ (m/n_σ)^{1/3}; l_σ ≤ (L₁ + L₂)₊ and M ≤ m give
(l_σ/m)^{2/3} ≤ ((L₁ + L₂)₊/M)^{2/3}. So S_σ ≤ F(n_σ/m, l_σ/m). b ≤ N and m ≥ M give (b/m)^{1/3} ≤ A, and G
is nonincreasing (Section 6), so G((b/m)^{1/3}) ≥ G(A). By Lemma 6.3,
Φ ≥ S₊ + S₋ + G(A) ≥ 0. ∎

*Sharpness.* Theorem 6.1 has essentially no slack: the independent review found exactly centred
tetrahedra with Φ = 8.64e-4 at A = 1.9986 (`thm61review/logs/refine_phi_long.log`), and Φ appears
to tend to 0 as A → 2. *(revised 2026-12-19 after thm61review §4.5)*

*The score (6.7) [W].* Φ is continuous on {m, b, n_± > 0, l_± ≥ 0} (n = ∞ allowed, with F(∞, v) =
3 − v^{2/3}); it is nondecreasing in m and nonincreasing in b, n_±, l_± (each term is), so
replacing true values by valid bounds can only raise it (`pr:1762-1765`). It is homogeneous of
degree 0 in (m, b, n, l).

---

## 8. Lemma 6.4 (interpolation of records)

*Lemma 6.4 (`vol:281-293`, `pr:2210-2244`) [R].* Fix a choice (support slope, references,
assignment) and one trial per side. Let r_k = (m_k, b_k, n_{±,k}, l_{±,k}), k = 1..K, be records with
m_k, b_k, n_{±,k} > 0, l_{±,k} ≥ 0, and α_k ≥ 0 (not all zero). If the combined record r = Σ α_k r_k satisfies
the hypotheses of Theorem 6.1, then max_{k: α_k > 0} Φ(r_k) ≥ 0. (Convex combinations are the
special case Σα_k = 1; nonnegative sums, e.g. the sum of the two arms' contributions, are covered
too, since Φ is homogeneous of degree 0.)
*Proof.* Φ(r) = Ψ(b/m, n₊/m, n₋/m, l₊/m, l₋/m) with Ψ a sum of functions of one variable each:
β ↦ G(β^{1/3}), ν ↦ 2ν^{−1/3}, λ ↦ −λ^{2/3}, each convex on its domain (Section 6 for the first;
the others are elementary). So Ψ is jointly convex. Every combined ratio is
Σα_k a_k/Σα_k m_k = Σ_k ω_k (a_k/m_k), ω_k = α_k m_k/Σα_i m_i, with the same convex weights ω for all five ratios.
Jensen: 0 ≤ Φ(r) = Ψ(Σω_k x_k) ≤ Σω_k Ψ(x_k) = Σω_k Φ(r_k), so some Φ(r_k) with ω_k > 0 is ≥ 0. ∎
*Restatement.* The paper justifies the convexity of G by "products of nonnegative decreasing convex
functions are convex" (`vol:289`). That is true in one variable (it is all that is used:
(fg)″ = f″g + 2f′g′ + fg″ ≥ 0, or by multiplying chord inequalities), and false in several variables
((1 − x)₊(1 − y)₊ is not convex), as `lonefacet_audit` noted. Here convexity of β ↦ G(β^{1/3}) is
certified exactly (Section 6).

*Split and transfer form [R].* (`pr:2238-2246`; `syn:121-136`.) If the record of a body is a sum of
branch records (e.g. the two arms of a 6+6 tree), any transfers between the branches that cancel
in the sum may be added, provided every branch record keeps m, b, n > 0 and l ≥ 0; Lemma 6.4 with
α = (1, 1) then shows that negative branch scores exclude the body. The (a − b)(7, 4) transfer of the
6+6 records (`syn:127-131`) is of this kind; it cancels exactly also after interpolation, because the
interpolation weights of each branch sum to one.

*How interpolated bounds become a combined record (`vol:295-315`, `pr:2248-2286`) [W].* For a body
whose parameters are a convex combination Σα_kθ_k of box corners: (i) a row that is a lower bound at
the body by bilinear (or other positive) interpolation of corner rows gives, at each (t, ℓ),
min_j(Σα_k row_{j,k}) ≥ Σα_k min_j row_{j,k}; integration against a positive measure (monotone paths;
positive quadrature weights) preserves this; so L(body) ≥ Σα_k L_k with *signed* corner values, and
l = (Σα_k L_k)₊; each corner's l_k may be taken as the signed corner value provided all corner values
used are ≥ 0 ("All adjusted entries used in the interpolation are positive", `syn:132`); clipping a
negative corner value to 0 is not allowed. (ii) The same for n_σ and b with signed axial integrals on
a fixed interval. (iii) m: the combined m must be ≥ M at the body; the records establish this by a
positive budget that is itself bilinear in the cell (lf66 R9). (iv) The assignment and the trials must
be the same at all corners of the box.

---

## 9. Rows parallel to the chord direction (zero rows)

Theorem 6.1 assumes b_j ≠ 0. A row with b_j = q_j·K = 0 (a facet parallel to K) cuts the (x, z)-plane
by u_j x + c_j z ≤ 1, and Lemma 1.1 fails on the cut (the chord need not vanish there). The paper's
§6.6 (`vol:317-342`) handles this by perturbing K only; `lonefacet_audit` found its uniformity
asserted but not shown. Two closed restatements exist and were reviewed (`nsreview` items 1-2:
CONFIRMED): Lemma Z (`nonstrict13/README.md`) and Theorem 6.1′ (`twosided/README.md` §8.3). We
re-checked the argument; its structure, and the hypotheses it imposes, are:

*Theorem 9.1 (= Lemma Z / Theorem 6.1′) [R].* Let Z₀ = {j : b_j = 0} ≠ ∅. Define M, N with the zero
rows as cuts of the plane (true chord), and N_σ, the trial rows and the references from the nonzero
rows only. For j ∈ Z₀ let t_j = −1/u_j if u_j < 0, else ∞ (the *wall time* on the negative axis).
Let ς : Z₀ → {+, −} be a *side map* (the side on which each zero row is kept in the basic form; its
value in the limit is unknown). Suppose that a record gives, **for every** choice of references j_i
(**every** minimiser of H over the nonzero rows of end i), every sign map of the other nonzero rows
and **every** side map ς, numbers m ≥ M, 0 < b, 0 < n_σ, 0 ≤ l_σ bounded by the corresponding
functionals of the nonzero rows only, with axis cutoffs T_b, T_σ and trial domains Ω_σ. For each
j ∈ Z₀ with σ_j = ς(j) suppose: (Z1) T_b ≤ t_j and T_{σ_j} ≤ t_j (b is computed with all rows, or with
the cuts); (Z2) Ω_{σ_j} lies in {t ≤ T_Ω(1 − ℓ)} for some **finite** T_Ω ≤ t_j (finite even when
there is no wall, i.e. t_j = ∞); (Z3) Ω_{−σ_j} lies in {t ≤ t_j}. Then (6.7) ≥ 0 holds for some
admissible choice of the nonzero rows' references and assignment (the limit choice), hence a record
must cover every such choice, and Φ < 0 for all of them excludes the body.
*(revised 2026-12-19 after thm61review §4.2; hypotheses copied from Lemma Z, `nonstrict13/README.md`)*
*Proof structure* [W, as reviewed]. (1) K_ε = K + εE with q_j·E ≠ 0 on Z₀; for small ε no row is zero,
nonzero rows keep their ends, zero rows get H_j^ε = 1/(ε|q_j·E|) → ∞ and H_j^ε + d_j^ε t = (1 + u_jt)H_j^ε.
(2) Theorem 6.1 holds at K_ε (any basis). Finitely many choices: pass to a subsequence with constant
references (eventually nonzero rows) and assignment; weak inequalities pass to the limit.
(3) Contract each trial (t, ℓ) ↦ (ρt, ℓ), 0 < ρ < 1: masses scale by ρ², ranks and fibre order are
unchanged. On the contracted trial a zero row's basic mixed row is ≥ (1 − ρ)(1 − ℓ)H_j^ε (by (Z2)) while
the reference's is ≤ C(1 − ℓ); its unassigned row is ≥ (1 − ρ)H_j^ε − C (by (Z3)); so for small ε no zero
row is active and f_i^ε → f_i uniformly; (6.10) is continuous under uniform convergence on monotone
paths. (4) M_ε → M, N_ε → N by dominated convergence (the boundary has area 0); on [0, T_σ) the axis
integrand converges (Fatou, or dominated convergence), so lim inf N_σ^ε ≥ the cut integral. (5) Records
with slack pass to the limit; continuity of Φ removes the slack; ρ ↑ 1. ∎
The activity bonus (Lemma 3.2(c)) is the one ingredient that does not pass to this limit (activity at
K need not hold at K_ε); it is not used (Section 11). The certified wall times of the live arms
(Lemma W, `nonstrict13` table, re-certified by `nonstrict13_audit` and `nsreview`) exceed every cutoff
used (smallest margin +.00124, 4+8; 6+6: 2.35741 > 2.32; 5+7: 2.14729 > 2.14λ). The 6+6 root row at
τ = 0 has u = e·J = 1 > 0, so t_j = ∞; (Z1)–(Z3) hold for it because every 6+6 trial lies in the cone
t ≤ 2.32(1 − ℓ) (asserted at every node in lf66 `sixw.py`), which supplies the finite T_Ω = 2.32 of
(Z2); with t_j = ∞ the cone condition is still needed. Its cut x ≤ 1 enters M only.
*(revised 2026-12-19 after thm61review §4.2)*
*Numerical check* (`t61_bodies.py zero`): along K_ε → K on bodies with several parallel facets, every
margin stays ≥ 0 and converges (README).

---

## 10. Step ledger

| # | Step (source) | Verdict | Note |
|---|---|---|---|
| 1 | chord formula (6.1), sum before positive part (vol:13-18) | W | Lemma 1.1; W = 0 on ∂D needs b_j ≠ 0 |
| 2 | 𝒥, M, N, A (6.2) (vol:19-23) | W/R | "A ≤ 2 by lem:eight": true, not needed anywhere in Thm 6.1 |
| 3 | row-support inequality (6.3), max C⁴/D³ (vol:26-34) | W | Lemma 1.2(a); polynomial identity |
| 4 | equality for active pairs, C = TD (vol:34-35) | W | Lemma 1.2(c); needs zero terminal width |
| 5 | subsystems; D ≤ 0 on infinite rays (vol:36-37) | R | Lemma 1.2(b): precise form |
| 6 | L convex, L = ⋂ halfplanes (vol:24-30) | W | Lemma 1.3 (Ball's theorem) |
| 7 | cone moment (6.4), centroid of L, axial interval (vol:39-44) | W | Lemma 1.4 |
| 8 | shear and its invariances (vol:44-47) | W | every admissible λ |
| 9 | K_σ, p, q, S, V, centroid equations (6.5) (vol:49-59) | W | Lemma 1.5 |
| 10 | reference and assignment, ties either way (vol:68-73) | W | weak inequalities only |
| 11 | domination on the other vertical ray (vol:71) | W | Lemma 2.1 |
| 12 | N_σ, possibly infinite (6.6) (vol:74-77) | W | |
| 13 | positive bound p_σ ≤ 3 + 2(M/N_σ)^{1/3} (vol:92-101) | W | Lemma 2.2; "same selection" = same r-intervals |
| 14 | P_i, ψ_i, B, h_i, C_i (vol:104-113) | W | |
| 15 | (6.8): B³ΣC = MZ³, I = MZq (vol:113-118) | W | Lemma 3.1 |
| 16 | trials: Ω, μ, cells, ranks, y_i, paths (vol:120-133) | R | (T1)-(T3) |
| 17 | admissible f_i, basic form (vol:135-138) | W | Lemma 3.2(a) |
| 18 | unassigned form (6.9) (vol:138-142) | W | Lemma 3.2(b) |
| 19 | activity bonus ℓy(H_j − H*)/3 (vol:142-146) | W, conditional | Lemma 3.2(c); unused; does not survive the zero-row limit |
| 20 | (6.10) (vol:147-150) | R | (T4): bounded Borel f_i |
| 21 | Lemma 6.2 step: restrict I, signed lower bound (vol:156-157) | W | |
| 22 | change of variables z = Bℓy along the path (vol:157-158) | W | monotone parametrisation |
| 23 | path identity (pathparts) (vol:159-167) | W | written out in Step 3 |
| 24 | terminal terms cancel (vol:167-168) | W | needs the common Ω and ψ₁(B) + ψ₂(B) = 0 |
| 25 | Jensen on cells (vol:168-173) | W | D_i concave |
| 26 | AM–GM (vol:174-177) | W | identity (s − 1)²(s + 2) |
| 27 | (6.11) integration by parts (vol:180-186) | R | holds for f absolutely continuous in ℓ |
| 28 | "any fixed cell order is an admissible lower estimate" (vol:187-196) | R | Prop. 5.2: needs f concave in ℓ with finitely many slopes; not for interpolated or lower-interpolated f |
| 29 | (6.13) (vol:217-225) | W | nonnegativity not needed |
| 30 | (6.12) lower bound (vol:227-238) | W | |
| 31 | (6.12) upper bound (vol:240-254) | W | implicit 2k ≤ 4k step made explicit |
| 32 | elimination and the constant G (vol:256-267) | W | exact identities; holds for every A > 0 |
| 33 | proof of Theorem 6.1 (vol:270-275) | W | G nonincreasing (Sturm) |
| 34 | Theorem 6.1 statement (vol:79-90) | R | quantifiers explicit (every λ, every admissible choice) |
| 35 | Lemma 6.4 (vol:281-293) | R | one-variable product rule; G∘cbrt convex certified |
| 36 | interpolation rules: signed sums, no clipping, omission at positive corners, cutoffs (vol:295-315; pr:2248-2286) | W | Section 8 |
| 37 | parallel facets §6.6 (vol:317-342) | R | replaced by Theorem 9.1 (Lemma Z / 6.1′) |

No step fails.

---

## 11. Hypotheses the records rely on

What Theorem 6.1, Lemma 6.2/(6.10)–(6.11) and Lemma 6.4 require of a record, and how `lf66`,
`lf66b` and `lf57` meet each requirement (as those folders document them; their code was not
re-run here).

| Hypothesis | Required by | Strict or weak? | lf66 / lf66b (6+6) | lf57 (5+7) |
|---|---|---|---|---|
| m ≥ M (true M, zero rows as cuts) | Thm 6.1 | weak (≤) | R9 positive budget, exact, bilinear in the cell (468, 208, 40 rectangles) | V1/V3 budgets exact; L3 budgets A |
| 0 < b ≤ N with **all** rows | Thm 6.1 | weak | axial, all rows, to 2.13 | stored budgets |
| 0 < n_σ ≤ N_σ (rows assigned to −σ may be dropped; reference and assigned rows kept) | Lemma 2.2 | weak | axial quadrature on [0, end of plan], unassigned rows dropped | sign maps "dropped (axial)" |
| l_σ ≤ (L₁ + L₂)₊ for an admissible trial | Lemma 6.2 | weak | six_weights plans; every jump > 0 asserted (= fibre monotone); Ω ⊂ {t ≤ 2.32(1 − ℓ)} asserted; signed sums | w57 weights; every jump weight > 0 asserted |
| f_i valid on Ω × [0, 1]: basic form for rows assigned to σ, unassigned form h + dt − Rℓ (R ≥ H_i*) only for rows assigned to −σ (or tied) | Lemma 3.2 | — | reference form h + dt − Rℓ; tie row kept on both sides with coefficient max(R, h) | "replaced by its reference form"; flag only if intercept > reference |
| relaxed rows valid where integrated: axis row valid on [0, T] ⇒ basic mixed row valid on t ≤ T(1 − ℓ), unassigned row valid on t ≤ T | (fi) | — | cutoff 2.32, rows validated on [0, 2.32] (R2-R7) | cutoffs 2.32, 2.14λ; V7-V9 partly A |
| no y-dependent term (activity bonus) | Lemma 3.2(c) not needed | — | none (Lemma A; rows h + dt − cℓ) | none |
| fibre-monotone cell order (for lower interpolants and for interpolation across boxes) | Prop. 5.2 caution, 5.3 | strict Δw > 0 asserted (≥ 0 suffices) | yes | yes |
| quadrature of a lower interpolant with positive weights, rounded down | Prop. 5.3 | — | R12 (exact construction, identities) | V5, V6 |
| every admissible assignment covered (sign maps of non-reference rows; uncertified rows on both sides; simultaneous at both ends) | Thm 6.1 (restated) | weak ("either at equality") | masks per pole; R5 certifies non-reference strictly; R11 (logic) A | sign maps; flags strict; logic A |
| support slope λ: not needed by records (every λ is covered because every sign map is) | Thm 6.1 | — | yes | yes |
| zero rows: walls beyond cutoffs | Thm 9.1 | strict margin not needed (weak suffices after contraction) | root u = 1 (no wall); other walls ≥ 2.35741 > 2.32 | walls ≥ 2.14729 > 2.14λ, 2.32945 > 2.32 |
| combination: same choice and trials at all corners; nonnegative corner l used signed; arm sums and cancelling transfers | Lemma 6.4 (split form) | — | bilinear corners; (7, 4) transfer cancels; "all adjusted entries positive" (syn:132) | grouped corners |
| decision Φ < 0 | contradiction with Φ ≥ 0 | **strict** | Φ_hi < 0 on 741 + 351 + 82 records | Φ_hi < 0 on 235,696 records |

Compatibility. Every hypothesis of Theorem 6.1 and Lemma 6.2 is a weak inequality, and the
conclusion is the weak Φ ≥ 0; so ties (boundary contact, equal intercepts, equal slopes) need no
strictness anywhere in Section 6 itself. Two comparisons are strict: the deciding comparison Φ < 0,
and, when zero rows are present (Section 9), the certification that a row may be treated as
assignable: a row may be assigned (and so dropped from the other side) only if it is certified
*strictly* above the reference, or else every minimiser of H is covered as reference. Everything
else is weak. The records comply: lf66 R5 certifies non-reference rows strictly, and lf57 flags a
row only if v0 > ref. *(revised 2026-12-19 after thm61review §4.3)* The records apply the
theorem exactly in the restated form: they never use the activity bonus, never use a non-monotone
order, use signed corner values, and keep their trials inside the cutoffs that the zero rows and the
relaxed rows require. **No record or certificate needs to change.** What remains labelled A in those
folders (lf66 R7 meaning, R10, R11; lf57 V7–V11) concerns the *inputs* of the records (row
validity, domains, assignment bookkeeping), not Theorem 6.1 or the trial inequality.
