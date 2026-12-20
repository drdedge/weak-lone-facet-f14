# lf66r PROOF: the angular envelope, the radial estimates, the pole-4/5/6 tables, the opposite-arm flip, and the radius-theorem translations (6+6, tree T7719)

Source: K. Jiang, *The Lone Facet Theorem*, Zenodo 10.5281/zenodo.25196536, read as data only.
Citations: `member:line [SHA-256 prefix]`. `setup` = article/setup.tex [c797c91c], `syn` =
article/synarms.tex [b22b5015] (both in Lone_Facet_sources.zip); `tmp/…` members are in proof-data.zip.

Notation (lf66 §2). Root e, |e| = 1. On an arm, q₂ = r n₂, n₂ = (b e + v)/g, b = cot θ₂, g = √(1+b²),
v ⊥ e unit, v = cD + s w, c = √(1−s²); J = e + βs w (β = .36), Z = −tJ + hD, Y = hD − βst w (so Z = −te + Y).
The other arm has D replaced by −D. P(b) is the piecewise-affine scale, λ = g/(P(b) r) (= the record
parameter k or κ). C_k(c) = cos^k(arccos(c)/k) for k ≥ 2, C₁(c) = c₊ (setup:93-97; the archive also
writes G_k). For a pole q_i ≠ 0 write n_i = q_i/|q_i|, x = −cot θ₄, y = −cot θ₅, v_i the transverse unit
direction of q_i, δ_i = 1 − v·v_i ∈ [0, 2].

All comparisons are **weak**: q_j·q_{j−1} ≥ |q_j|² (boundary contact counts as unstable, so a tie
link is allowed). Nothing below uses strict comparisons or general position.

---------------------------------------------------------------------------------------------------

## 1. The angular envelope (setup:99-116, `lem:cos`)

**Lemma 1 (angular envelope).** Let q₀, …, q_d (d ≥ 1) satisfy q_j·q_{j−1} ≥ |q_j|² (1 ≤ j ≤ d), and
let v, q₀ ≠ 0. Then (v·q_d)₊ ≤ |v||q₀| C_{d+1}(v·q₀/(|v||q₀|)).

*Proof (re-derived; verdict P).* If v·q_d ≤ 0 there is nothing to prove. Otherwise q_d ≠ 0, and
q_j ≠ 0 forces q_{j−1}·q_j ≥ |q_j|² > 0, so q_{j−1} ≠ 0: all vectors are nonzero. Let φ_j = ∠(q_{j−1}, q_j)
(1 ≤ j ≤ d) and φ_{d+1} = ∠(q_d, v). The comparison gives |q_j| ≤ |q_{j−1}| cos φ_j with cos φ_j > 0, and
v·q_d > 0 gives cos φ_{d+1} > 0; so every φ_j ∈ [0, π/2) and
  v·q_d/(|v||q₀|) = cos φ_{d+1} ∏_{j≤d} |q_j|/|q_{j−1}| ≤ ∏_{j=1}^{d+1} cos φ_j.
By the triangle inequality of the spherical metric, Σφ_j ≥ Θ := ∠(q₀, v) ∈ [0, π]. Since log cos is
concave on [0, π/2), Jensen gives ∏cos φ_j ≤ cos^{d+1}(Σφ_j/(d+1)), and Σφ_j/(d+1) < π/2. As cos is
decreasing on [0, π/2) and Θ/(d+1) ≤ Σφ_j/(d+1), this is ≤ cos^{d+1}(Θ/(d+1)) = C_{d+1}(cos Θ). ∎

Every step holds with equality allowed; the bound is attained by the planar chain with d+1 equal
turns of Θ/(d+1) and every comparison an equality (`envelope.py` part B: ratio 1 to 50 digits).

**Corollary 1a (radius form).** For d ≥ 2, |q_d| ≤ |q₀| C_d(n₀·n_d); for d = 1, |q₁| ≤ |q₀| n₀·n₁.
*Proof.* Apply Lemma 1 to q₀, …, q_{d−1} and v = q_d: |q_d|² ≤ q_d·q_{d−1} ≤ |q_d||q₀|C_d(n₀·n_d). ∎
(Two turns from the pivot q₂ give |q₄| ≤ r C₂(n₂·n₄), three give |q₅| ≤ r C₃(n₂·n₅): the "radius"
bounds used in lf66 R5, R6 and §2 below. The *support* bound at a vector V after j−2 steps is C_{j−1}.)

**Corollary 1b (padding).** C_k ≤ C_{k+1} on [−1, 1]: repeat a vector (q·q = |q|² is a weak comparison)
and apply Lemma 1 to the extremal chain of C_k. So a bound by C_{j} for poles up to depth j+1 after
the pivot covers every earlier pole of the arm (used by the "poles 2 through j+1" form of tmp/c25flip.md:24-29).

**Lemma 1c (concavity; P + E).** C₃, C₄, C₅ are concave on [−1, 1]. *Proof.* Put v = T_k(z), z = cos φ,
φ = arccos(v)/k ∈ [0, π/k]; z ∈ [cos(π/k), 1] and T_k′(cos φ) = k sin(kφ)/sin φ > 0 on (0, π/k), so v
increases with z. dC_k/dv = d(z^k)/dv = k z^{k−1}/T_k′(z), whose z-derivative has the sign of
N_k = (k−1)z^{k−2}T_k′ − z^{k−1}T_k″. Exactly (`envelope.py` part A): N₃ = −6z, N₄ = −32z³,
N₅ = 20z³(1 − 6z²); all are < 0 on (cos(π/k), 1] (for k = 5 because 6cos²(π/5) = 3.927 > 1). So
dC_k/dv decreases in v. ∎ Consequently any tangent line A + D·v of C_k at an interior point is a
**global** upper bound on [−1, 1]; D > 0 since C_k increases. (C₂(v) = (1+v)/2 is affine.)
These are exactly the "tangent at T_k(z)" majorants used in lf66 R3 (C₅), R6 (C₃), lf66b flip26
(G₃, G₄, G₅) and Rcap (G₃); lf66 and lf66b verified the tangent points and the branch but took
global concavity from the paper; it is now P for every k they use.

---------------------------------------------------------------------------------------------------

## 2. The radial estimates (tmp/a23domain.md:62-73 [7af98e1c]; tmp/c23clamp.md:11-19 [72752ab8])

Put A = 1 − bx + g√(1+x²), u = 1 + xy, H₄ = 2P(1+x²)/A, H₅ = H₄(1+y²)/u, Σ₄ = A, Σ₅ = A + u.

**Lemma 2 (radial estimates).** For a chain q₂ → q₃ → q₄ → q₅ of weak comparisons on one arm, with
x, y finite (θ₄, θ₅ ∈ (0, π)) and λ = g/(P r):
  (R4) √(1+x²)/(λ|q₄|) ≥ H₄ (1 + δ₄/Σ₄),   (R5) √(1+y²)/(λ|q₅|) ≥ H₅ (1 + δ₅/Σ₅),
and A − δ₄ > 0, u > 1 − v₄·v₅ ≥ 0.

*Proof (P).* n₄ = (−x e + v₄)/√(1+x²), so n₂·n₄ = (v·v₄ − bx)/(g√(1+x²)) and
  1 + n₂·n₄ = (A − δ₄)/(g√(1+x²))   (identity: g√(1+x²) + v·v₄ − bx = A − (1 − v·v₄)).
Corollary 1a (two turns from q₂) gives |q₄| ≤ r(1 + n₂·n₄)/2 = r(A − δ₄)/(2g√(1+x²)); in particular
A − δ₄ > 0 (q₄ ≠ 0). Hence √(1+x²)/(λ|q₄|) ≥ 2P(1+x²)/(A − δ₄) = H₄/(1 − a), a = δ₄/A ∈ [0, 1).
For q₅: q₅·q₄ ≥ |q₅|² gives |q₅| ≤ |q₄| n₄·n₅ = |q₄|(xy + v₄·v₅)/(√(1+x²)√(1+y²)) = |q₄|(u − δ₄₅)/(…),
δ₄₅ = 1 − v₄·v₅, and u − δ₄₅ > 0. So √(1+y²)/(λ|q₅|) ≥ H₅ / ((1 − a)(1 − b′)), b′ = δ₄₅/u ∈ [0, 1).
Now 1/((1−a)(1−b′)) ≥ 1 + a + b′, because (1−a)(1−b′)(1+a+b′) − 1 = −a²(1−b′) − b′²(1−a) − ab′ ≤ 0;
this gives (R4) with b′ = 0. And δ_i = |v − v_i|²/2, so by the triangle inequality and the weighted
Cauchy inequality (α+β)² ≤ (α²/A + β²/u)(A + u):
  δ₅ ≤ (|v − v₄| + |v₄ − v₅|)²/2 ≤ (δ₄/A + δ₄₅/u)(A + u),  i.e. a + b′ ≥ δ₅/Σ₅. ∎

This is exactly the text's derivation ("两步链比较及下一步比较 … 取倒数后在两个向量差上用加权 Cauchy
不等式", a23domain.md:68-73). Stress test (`envelope.py` part C): 0 violations on random weak chains
(half of the links on the boundary sphere), the bound is attained (relative slack 0) by the planar
equal-turn chain with δ = 0, and the control (1 + 2δ₄/A) fails. The forms R₄ = H₄(1 + δ/A),
R₅ = H₅(1 + δ/(A+u)) used by the clamp (lf66b R8: A = L²/(2wz), H₄ = PwU²/(zL²)) are the same
functions: with w = g − b (so g = (1+w²)/(2w), b = (1−w²)/(2w)) and z = √(1+x²) − |x|,
1 − bx + g√(1+x²) = 1 + (w² + z²)/(2wz) = (w+z)²/(2wz) for x > 0 and (1 + wz)²/(2wz) for x < 0, and
1 + x² = U²/(4z²). **So lf66b's R8 (P + E "given the radial estimates") is now P + E.**

**Axial limits (tmp/c23clamp.md:101-116; P).** If n₄ = −e then |q₄| ≤ r(1 − b/g)/2 = rw/(2g), so
λ|q₄| ≤ w/(2P) and λq₄·Z = λ|q₄|t ≤ Tw/(2P) < 1 (a24: w ≤ .905, P ≥ 1.535: .684; a26: w ≤ .4143,
P ≥ 1.654): pole 4 does not cut. A fifth pole with n₄·n₅ > 0 then has e·n₅ < 0, i.e. y > 0, and
|q₅| ≤ |q₄| y/√(1+y²) gives √(1+y²)/(λ|q₅|) ≥ 2P(1+y²)/(wy) = lim_{x→+∞} R₅(x, y, δ) (any δ), which is
≥ R₅ at the right clamp end because R₅ decreases in z there (lf66b R8). If n₄ = +e, λq₄·Z = −λ|q₄|t ≤ 0
and a fifth pole with n₄·n₅ > 0 has y < 0 (tails, lf66 R6). If n₅ = ±e the tails apply (y = ∓∞ is in
the tail ranges, lf66 R6 / tmp/c23tails.md).

---------------------------------------------------------------------------------------------------

## 3. What the pole-4/5/6 tables mean (R7; S66l)

Tables (lf66 `ber66.py`, lf66b `ber26.py`): on the grid b ∈ B (a24: .10, .15, …, 1.00; a26: 1.00, …, 1.40),
x ∈ X (a24: 38 nodes in [−.45, 1.55]; a26: 26 nodes in [−.55, .80]), y ∈ Y (30 nodes in [0, 1.2]) and
each s-band [s₀, s₁], a record entry carries the pole-4 row (ordinates at t = 0, T), the pole-5 row
(t = 0, T) and the pole-6 ordinates at 18 time knots, together with h (pole-4 bound), l (pole-5 bound),
o, p (offsets) at the node. The node test, replayed exactly in lf66/lf66b (6,194,760 + 2,007,720
comparisons, E), is, with O = j·(offset) and ordinate h at time t,

  (N_j)  (j−1)√(1+y_*²)|Z|_{s₁} + √((h + O)² + max_{s∈[s₀,s₁]} s² f) < j·H_* + O − y_* t − loss,
         f = (βt)² − 2Oβt − 2Oh/(1+c),

with (y_*, H_*) = (x, h) for pole 4 (j = 1), (y, l) for pole 5 (j = 1) and pole 6 (j = 2); loss = 0
except for pole 6, where it is max over the y-neighbours of |Δy||Δh|/4.

**Lemma 3 (meaning).** Suppose, on every grid box, the multilinear interpolants I[·] satisfy
  (F1) I[h]·Ā ≤ 2P(1+x²),   (F2) I[l]·Ā·u ≤ 2P(1+x²)(1+y²),   (F3) I[o]·Ā ≤ I[h],   (F4) I[p]·(Ā+u) ≤ I[l],
where Ā is the multilinear interpolant of node values A_up ≥ A, and h, l, o, p > 0 at the nodes.
Then for every body whose (s, b, x, y) lies in the cell and box, the multilinearly interpolated rows
(same product weights in b, x, y as for m and the other entries) are valid lower rows of poles 4, 5
and 6 at this arm's end in the λ-normalised frame, for t ∈ [0, T]: if q·D > 0 then the boundary
ordinate of q at time t is ≥ the row; if q·D ≤ 0 the row is a fictitious extra row (harmless).

*Proof (P).*
1. *A ≤ Ā.* ∂²A/∂b² = √(1+x²)/g³ > 0 and ∂²A/∂x² = g/(1+x²)^{3/2} > 0: A is separately convex, so it
   is below its multilinear interpolant on a box (interpolate in x, then in b, with nonnegative
   weights); the node values are rounded up (asserted in `bertab.py`).
2. *Interpolated bounds are true bounds.* With I[h] > 0, (F1) gives I[h]A ≤ I[h]Ā ≤ 2P(1+x²), i.e.
   I[h] ≤ H₄. (F2) gives I[l] ≤ H₅ (u > 0 on the grid: u ≥ 1 − .55·1.2 > 0). (F3) gives
   I[o] ≤ I[h]/A ≤ H₄/Σ₄ and (F4) I[p] ≤ I[l]/(A+u) ≤ H₅/Σ₅.
3. *A row condition that suffices.* λq₄·Z = ρ(xt + v₄·Y), ρ = λ|q₄|/√(1+x²) ≤ 1/(H₄(1+δ₄/Σ₄)) by (R4).
   If xt + v₄·(Y + ov) ≤ H + o with H ≤ H₄ and 0 ≤ o ≤ H₄/Σ₄, then
   xt + v₄·Y ≤ H + o(1 − v·v₄) = H + oδ₄ ≤ H₄(1 + δ₄/Σ₄), so λq₄·Z ≤ 1; and v₄·(Y + ov) ≤ |Y + ov| for
   every transverse unit v₄. Pole 5 is identical with (R5), y, H₅, Σ₅. Pole 6: q₆ lies in the ball on
   [0, q₅], so 2λq₆·Z ≤ λq₅·Z + λ|q₅||Z| = ρ₅(yt + v₅·Y + √(1+y²)|Z|), and the same argument with
   2(H + p) gives yt + √(1+y²)|Z| + |Y + 2pv| ≤ 2(H + p) ⇒ λq₆·Z ≤ 1.
   |Y + Ov|² = (h + O)² + s²f exactly (c − 1 = −s²/(1+c)), and |Z|² = t² + h² + β²s²t²; the node test
   takes the worst s in the band (f is affine in s², the 1/(1+c) bound is chosen by the sign of h·O,
   |Z| uses s₁).
4. *Interpolation in (b, x, y).* Fix t and the actual s, v, v₄, v₅. For pole 4 and pole 5 the left side
   xt + |Y(h) + ov| (resp. yt + …) is affine in x (resp. y) and convex in (h, o), so its value at the
   interpolated (h, o) is ≤ the same convex combination of node left sides, each < node right side
   H_node + o_node (minus x_node t, which interpolates exactly). The interpolated right side is
   I[h] + I[o] ≤ H₄ + I[o] with I[o] ≤ H₄/Σ₄ (step 2), so step 3 applies. For pole 6 the term
   √(1+y²)|Z(h)| is a product of two convex functions; along y (at fixed b, x node) the product of
   the two chords exceeds the chord of the products by λ(1−λ)ΔfΔg ≤ |Δy||Δh|/4 (√(1+y²) and h ↦ |Z(h)|
   are 1-Lipschitz), which is the node loss (taken as the max over both y-neighbours, so it covers
   both intervals at the node). After that, at fixed actual y, the left side is const·|Z(h)| +
   |Y(h) + 2pv| + yt: convex in (h, p), and the (b, x) interpolation is as for poles 4, 5.
5. *Interpolation in t.* Poles 4, 5: the row is the chord of its t = 0 and t = T ordinates; the left
   side is convex along the chord and the right side is constant, so the two endpoint tests suffice.
   Pole 6: every knot ordinate h_k is ≤ the true affine ordinate ℓ(t) (by steps 3–4 at the knot,
   when q₆·D > 0). The record uses the 17 adjacent time chords c_k: if the slope σ of ℓ is ≥ the
   slope of c₁, then ℓ − c₁ is nondecreasing and ≥ 0 at t = 0; if σ ≤ the slope of c₁₇, ℓ − c₁₇ is
   nonincreasing and ≥ 0 at T; otherwise σ lies between two adjacent chord slopes (discrete
   intermediate value), and the convex combination of those two chords with slope σ passes through
   their common knot, where it is ≤ ℓ, hence is ≤ ℓ everywhere (tmp/a23domain.md:98). The
   convex combination enters the record as a convex combination of two entries (min of rows is
   concave, the quadratures are positive), which is what the record's max over entries covers.
6. *Pole 6 as the reference* (jrow 17, 18; a23domain.md:100-104, a24domain.md:77): its true
   normalised intercept d satisfies I[min(z₀, H)] ≤ d ≤ H (H ≥ P/c, the second pole's intercept, is an
   upper bound for the minimal intercept; z₀ is the certified t = 0 ordinate) and its ordinate at
   t = 1.20 is ≥ z₁; the line through (0, d) and (1.20, z₁) is ≤ the true line on t ≥ 0 (equal at 0,
   smaller slope), and it is the convex combination of the two atoms (0, min(z₀,H))–(1.2, z₁) and
   (0, H)–(1.2, z₁) with the weight that recovers d. In a26 the two atoms both take 1.08 at t = 1.20,
   the reference height proved by Rcap (lf66b, P + E). ∎

**Exterior x and tails.** For x outside the grid, rows are taken from the nearest end node (R8):
for x > x_max, R₄(x) − xt = [R₄(x) − xT] + x(T − t) ≥ [R₄(x_max) − x_maxT] + x_max(T − t) because
R₄ − Tx decreases in z (lf66b `clamp.py`) and x ≥ x_max, T ≥ t; for x < x_min, xt ≤ x_min t and R₄
decreases in z (lf66b). For pole 5/6 with x > x_max, R₅ decreases in z (lf66b). **For pole 5/6 with
x < x_min, lf66b's README does not give the argument** (its clamp.py checks R₄ only for x < 0). It is
c23clamp.md:43-56, re-derived here: for x < 0, A = 1 + (wz + 1/(wz))/2 decreases in z (wz < 1); at fixed
u ≥ 0, d/dz log[H₄(1 + δ/(A+u))] = H₄′/H₄ − δA′/((A+u)(A+u+δ)) ≤ H₄′/H₄ − δA′/(A(A+δ)) = d/dz log R₄ < 0
(−δA′ ≥ 0, (A+u)(A+u+δ) ≥ A(A+δ)); and as x decreases (z decreases), u = 1 + xy decreases (y ≥ 0), which
increases both 1/u and 1 + δ/(A+u). So R₅(x, y, δ) ≥ R₅(x_min, y, δ) for x ≤ x_min (every δ, since lf66b's
R₄ check holds at δ ∈ {0, 2} and is affine in δ). y ∉ [0, 1.2] uses the tails (lf66 R6, P + E).

**Exact check of (F1)–(F4) (`bertab.py`, E).** Our own polynomial code builds, on every box, the
multilinear interpolants from the rebuilt node tables (the same h, l, o, p that the replayed node test
uses; the stored o, p columns of every band file are asserted equal to them) and verifies
nonnegativity by exact tensor-Bernstein coefficients (degree-elevated to (2,2) for F1/F3, (2,3,3) for
F2, (2,2,2) for F4). Results in README §S66l: all boxes pass, none needs bisection; the tightest
coefficients are ~10⁻¹⁴ (F1/F2: the archive's loss rule makes these coefficients ≥ 0 with almost no
slack), so (F1)–(F2) hold but are essentially sharp in Bernstein form. Controls: h, l raised by 0.2%
fail on almost every box.

---------------------------------------------------------------------------------------------------

## 4. The opposite-arm row and the flip contradiction (R3; S66i)

**Claim (tmp/c25flip.md:14-19 [c86e6ecb]).** For .10 ≤ b ≤ 1.4 on both arms and s ≤ S = .24, every
pole q of an arm satisfies q·[−tJ − (2.04 − .10t)D] ≤ 1 for 0 ≤ t ≤ T = 2.32 (D pointing to that arm).

*a24 (b ≤ 1; lf66 R3).* Poles 2–6: Lemma 1 (support form, C_{j−1} ≤ C₅ by 1b) and Lemma 1c (tangent of
C₅ is global); r = g/(kP) ≤ g/P uses only k ≥ 1. Pole 1 by the root ball (lf66 R2). So R3 is **P + E**
with no radius theorem.

*a26 (b ≤ 1.4; lf66b flip26).* Proof (P, re-derived from c25flip.md):
1. *Envelope tests.* With k = g/(rH), H = 2g²/(g+b), k ≥ 1 (r ≤ C₂(d₂), §1 with d = 1). For poles 2…j+1
   and Z = −tJ + h′D: q·Z ≤ r|Z|C_j(n₂·Ẑ) (Lemma 1, padding), and ≤ 1 iff g|Z|C_j(·) ≤ kH. With the
   global tangent A + D·x (Lemma 1c, A, D > 0): g|Z|C_j ≤ A g|Z| + D(be+v)·Z, (be+v)·Z = −t(b + βs²) + h′c.
   On this arm's own side, h′c − βs²t ≤ p := h′ − .03 min(h′, 0) (c ≥ .97); on the opposite point
   h′ = −h < 0, −hc − βs²t = −h + s²(h/(1+c) − βt) ≤ −h + S² max(0, h/1.97 − βt). |Z|² ≤ h′² + t²(1+β²S²).
   The majorant is convex in b (A > 0, g convex), kH ≥ k·Hmin on the cell (H′ has the sign of 2b − g,
   min 8/(3√3)), so the b-cell endpoints suffice; time interpolation is valid because the actual pole
   inequality is affine in t.
2. *What is verified (lf66b flip26, E):* (1) at t = T with j = 5 for all b; at t = 0 with j = 5 for
   b ≤ 1 and j = 4 for b > 1; the constant opposite ordinate 1.75 with j = 5 at t = 0, 2.28.
   *Pole 1 (P + E, `consts.py`):* at t = T by the root ball (1.808² + (βST)² < 4(1+T)); at t = 0: a
   failure means q₁·D < −1/2.04 < −.49; the root ball then gives (q₁·e − ½)² + (q₁·E)² ≤ ¼ − .49² < .1²,
   so q₁·e < .60 and |q₁·E| < .10, hence q₁·(be+v) < .60·1.4 − .97·.49 + .24·.10 = .3887 < .4, while
   q₂·q₁ ≥ |q₂|² gives q₁·(be+v) ≥ rg > .4(g+b) > .4 (**radius theorem e23bound**). Contradiction.
3. *The only possible failure* is then pole 6 at t = 0 with b > 1: q₆·D < −1/2.04. By the ball on
   [0, q₅], q₅·D ≤ 2q₆·D + |q₅| and |q₅| ≤ r ≤ C₂(d₂) ≤ (1 + 1.4/√2.96)/2, so q₅·D < −.0735 < 0
   (`consts.py`). So poles 5, 6 of this arm bound only the opposite side.
4. *Widths.* At x = −t the section {xJ + hD} ∩ body is an interval [L, U]; U = min over q·D > 0 of the
   boundary ordinates, L = max over q·D < 0; q·D = 0 poles do not depend on h and are satisfied by the
   constant test. This side: poles 2–4 of this arm by j = 3 envelope ordinates capped at ≤ 1.75; the
   first poles (ball, ≥ 1.75) and the other arm's poles (constant test, ≥ 1.75) do not lower U below
   the cap; poles 5, 6 of this arm do not bound U (step 3); the root does not depend on h. The opposite
   side symmetrically with j = 5 for the other arm's poles 2–6. So width ≥ max(0, U − L) ≥ u(t) + l(t)
   (true even if the sum is negative), and N = 12∫ t² width ≥ 12∫₀^{2.28} t²(u + l) with the exact
   chord integral (t−v)[(3v²+2vt+t²)f + (v²+2vt+3t²)h] (`consts.py`). On x ∈ [0, 1] (x ≤ 1 by the root)
   the width is ≤ the sum of the two second-pole lines (kH − (b+βs²)x)/c > 0 (kH ≥ 8/(3√3) > 1.4 + βS²),
   so M = 12∫x₊² width ≤ Σ(4kH − 3(b + βs²))/c, increasing in s² because 4H > 3b + 6β on [.10, 1.40]
   (`consts.py`, 130 cells) and therefore ≤ (4kH − 3(b + βS²))/.97; it is linear in k, and the
   ordinates are interpolated linearly in k (the envelope condition is convex in (h, k)), so
   k ∈ {1, 1.25} suffices **given k < 1.25 (radius theorem e23bound)**.
5. *Contradiction.* The section plane span(J, D) passes through the centroid 0 and x is linear on it;
   Lemma 5.2 (the section quotient ∫(−x)₊² ≤ 8∫x₊², claims-ledger row L12c, P via Ball's theorem in
   `../centring_ineq`) gives N ≤ 8M, while lf66b flip26 computes N − 8M ≥ 21.78421 − 15.42093 =
   6.36328 > 0 (strict). Both coordinates measure area with the same Jacobian |J × D|, so the
   ratio is frame-free. ∎

So S66i is **P + E given e23bound** (k < 1.25 and rg > .4(g+b)); a24's R3 needs no radius theorem.
(For a27, lf66b flip27 proposes its own ordinates; the same argument applies with pivot-3 radius
inputs, κ ≤ 1.255 via e25third; not re-derived here.)

---------------------------------------------------------------------------------------------------

## 5. The radius theorems and how the records use them (S66m, S66g)

Statements (all for the two six-step weak chains of a centred body; no maximality, no symmetry):
* **c22low** (tmp/c22low.md:6-9 [ff73ceaa]): u₂ = q₂·e/|q₂| > 1/10 on each arm.
* **e23bound** (tmp/e23bound.md:8-12 [8ec2455f]): 2r₂/(1+u₂) > 4/5 on both arms, i.e. G₂(u₂)/r₂ < 5/4.
* **e25third** (tmp/e25third.md:8-12 [3b332b73]; tmp/a26domain.md:10-12): if cot θ₂ ≥ 6/5 then
  r₃ > (4/5)G₃(u₃).
* **e17prefix** (tmp/e17prefix.md:3-10 [eb4c32d4]): the marked ratio exceeds 40/57; **c17baseline**
  (P + E, lf66c): max over the arms of r₂/G₂(u₂) > .833334.
The paper's summary is syn:103-105: "d₂ > .10, k₂ < 1.25 and, when b₂ ≥ 1.2, k₃ < 1.25".

**Translations (P; constants in `consts.py`).**
* u₂ > 1/10 ⇔ b₂ = u/√(1−u²) > 1/√99 > .10: the records' lower end b = .10 (closed) is covered.
* With u = b/g: G₂(u) = (1+u)/2 = (g+b)/(2g), so G₂/r = (g/r)/H(b), H = 2g²/(g+b). Hence
  e23bound ⇔ g/r < 1.25H(b) (a24domain.md:19-20 "H ≤ g/r < 1.25H"), and with H ≤ P + ε,
  κ = g/(rP) < 1.25(P + ε)/P < 1.255 (a24: ε = .001878, P ≥ 1.535; a26: lf66b R1, slack 4.46e-9).
  The lower end κ ≥ 1 needs no radius theorem: q₁ in the ball on [0, e] gives r ≤ (1+u)/2, g/r ≥ H > P.
* a27 (pivot 3, b₂ ≥ 1.4 ⇒ cot θ₂ ≥ 6/5): e25third gives g/r₃ < 1.25 g/G₃(u₃) = 1.25 g/z³ (z = cos(θ₃/3)),
  and g/z³ ≤ H_true(b₃) because H_true = g/max_{θ₂≤α} cos²(θ₂/2)cos(θ₃−θ₂) and the unconstrained max
  is z³ (lf66c §H\*). So κ₃ < 1.25 H_true/P ≤ 1.25(P + .001001)/P < 1.255. Lower end: r₃ ≤ cos²(θ₂/2)cos(θ₃−θ₂)
  (Corollary 1a and the comparison), so g/r₃ ≥ H_true > P.
* √z ≥ .24 runs (lf66b prelim.py): l23split uses the radius constant 1.4251 > 57/40, i.e. only
  e17prefix (+ c17baseline for Q ≤ (6/5)max H); l24broad, l26region use 5/4 (e23bound); l26pivot types
  2/3 use H₃ and e25third.

**Consumers and what they need** (statement match checked; every consumer uses the theorem in
exactly its stated, strict form, and only as a hypothesis on a closed box):

| Consumer | Radius input used | Form used | Matches statement? |
|---|---|---|---|
| R1 a24/a26 κ ≤ 1.255 (lf66, lf66b) | e23bound | g/r < 1.25H | yes |
| R9 positive budget k-range [1, 1.255] (lf66, lf66b) | e23bound (via κ range) | closed k-cover | yes |
| R7 tables, R8 clamp, R6 tails | none (only λ = g/(Pr) as a normalisation, k ≥ 1) | — | — |
| a26 flip (S66i) | e23bound | k < 1.25 in M; rg > .4(g+b) for pole 1 | yes |
| a24 R3 | none | — | — |
| domain lower end b ≥ .10 (S66e) | c22low | b > 1/√99 | yes |
| a26turn, c27four (b₂ > 1.4 ⇒ b₃ > −.017) | e25third | r₃ > .8G₃ | yes |
| a27 κ₃ ≤ 1.255, H\* (S66r) | e25third | g/r₃ < 1.25 g/z³ ≤ 1.25H_true | yes |
| a27angle (S66s) | e23bound, e25third | r₂/G₂ > .8, r₃/G₃ > .8 | yes |
| prelim Q, R ranges (S66n) | e17prefix, c17baseline, e23bound, e25third | constants 57/40 ≤ 1.4251, 6/5, 5/4 | yes |
| e23bound's own reduction | e17prefix, c22low, c17high, c17baseline, l22right | lf66c R10.3 | (lf66c) |

The theorems themselves rest on box covers (c22low.py, e23bound mode 2, e25third, l22right) that are
**not** re-run here (agent lf66d's scope); e23bound mode 5 and c17baseline are P + E in lf66c.

---------------------------------------------------------------------------------------------------

## 6. Ties

* Lemma 1, Corollaries 1a-1c, Lemma 2 and Lemma 3 use only weak comparisons and weak inequalities;
  they are attained (Lemma 1, Lemma 2 at δ = 0) by equality chains, so no strictness is hidden.
* Hypothesis-side checks may be weak: (F1)–(F4) are ≥ 0 (they are, with coefficients ≥ 7e-15); A_up ≥ A.
* Deciding comparisons are strict: the node tests (N_j) are strict (<) (lf66/lf66b); the flip needs
  N − 8M > 0 strictly (6.36328) because Lemma 5.2 is the closed statement N ≤ 8M; a failure of the
  opposite-arm row is a strict q·X > 1, and its negation (the row) is weak, which is what a lower row
  needs (boundary contact allowed).
* The radius theorems are strict (> 4/5, > 1/10, > .8G₃); the records only need the closed ranges
  κ ≤ 1.255, b ≥ .10, so even a non-strict version would do.
