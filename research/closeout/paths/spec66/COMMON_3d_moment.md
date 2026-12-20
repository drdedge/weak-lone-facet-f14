# COMMON_3d_moment: the three-dimensional moment test behind S66u

Shared by `l23split.md`, `l24broad.md`, `l26region.md`, `l26pivot.md`. Mathematical statement only; no archive code is reproduced. Citations are `member:line` in `proof-data.zip` (prefix `tmp/`) unless marked `src:` (`Lone_Facet_sources.zip`).

## 0. What a box certificate proves

A **hypothetical body** is a bounded convex solid K = {X : q·X ≤ 1 for the 13 poles} given by a unit root e and two chains of six nonzero poles q_i^σ (σ = ±, q_0 = e), with the weak comparisons q_i·q_{i-1} ≥ |q_i|² (ties allowed, i.e. boundary contact is NOT excluded), whose uniform volume centroid is 0. Each computation in S66u shows that no such body exists whose parameters lie in a given closed region. (src:article/synarms.tex:119-120: "volume tests in the 66 calculation exclude √z ≥ .24"; tmp/a27full.md:38, 62-63.)

A certificate for one **box** 𝔅 (closed ranges of the parameters below) and one **cell** (data of the unknown fifth/sixth poles, §5) is a pair of rationals (N_low, M_up) with

    N_low  ≤  N := ∫_K (−T)_+ dV,        M := ∫_K T_+ dV  ≤  M_up,        N_low > M_up   (STRICT).

Because T is linear (no constant term) and the centroid is 0, ∫_K T dV = 0, so N = M; hence N_low > M_up is a contradiction (tmp/l23fan.md:100: "The strict inequality N>M contradicts the centroid hypothesis"). The reported "ratio" of an archive leaf is floor(S·N_low/M_up) with S = 10⁹ (octahedral runs) or 1,024,000,000 (cube/replay runs); a leaf is accepted iff this floor exceeds S, which is the same as N_low > M_up on the rounded integers (tmp/l23split.md:66: "reported ratios compare those integer bounds after rounding").

## 1. Frame and parameters

* e, d, w orthonormal. Unit transverse directions of the two second poles: v_σ = σ c d + s w, with s = ½|v_+ + v_−| ∈ [0,1], c = √(1−s²). (So v_+·v_− = 2s² − 1; s ≥ .24 ⇔ v_+·v_− ≥ −.8848.)
* B_σ = cot θ_2^σ (arm σ, pivot = second pole), A_σ = √(1+B_σ²), q_2^σ = r_σ (B_σ e + v_σ)/A_σ (tmp/l23fan.md:5-7).
* H(B) = 2A²/(A+B) = 2(1+B²)/(√(1+B²)+B). H′/H = (2B−A)/A²; unique minimum at B = 1/√3, H = 8/(3√3) > 1.5396 (use 1.5396 or exact 8/(3√3)); H(0) = 2; H is increasing for B > 1/√3. On [0,1]: 1.5396 < H ≤ 2 (tmp/l23split.md:20).
* Q = min_σ A_σ/r_σ; k_σ = A_σ/(Q r_σ) ≥ 1; arms are labelled so that k_+ = 1, k_− = R := max k ≥ 1.
* Radius facts (consequences of the comparisons, A-labelled in the archive's chain): r_σ ≤ (1 + B_σ/A_σ)/2, hence A_σ/r_σ ≥ H(B_σ), i.e. Q k_σ ≥ H(B_σ). Upper facts differ per computation (`ρ_max`): Q k_σ ≤ ρ_max·H(B_σ), with ρ_max = 1.4251 (l23split; from the prefix bound 57/40, tmp/e17prefix.md) or 5/4 (l24broad, l26region, l26pivot; from the four-fifths radius theorem tmp/e23bound.md:10-12). For the pivot-3 variant H is replaced by H_3 (l26pivot.md). Also (tmp/c17baseline.md): Q k_i ≤ 1.20 H(B_i) for at least one i (used only to bound Q ≤ 1.2·max H).

All five numbers (s, Q, R, B_+, B_−) are free in a box subject to the **feasibility predicate** Feas(box): the ranges are non-empty after intersecting with
(i) H(B_+) ≤ Q ≤ ρ_max H(B_+),  (ii) H(B_−) ≤ Q R ≤ ρ_max H(B_−),  (iii) the outer ranges of Q and R stated per computation.
A box with Feas empty is **infeasible** and is skipped (counted in the "infeasible" column of the logs). A sound infeasibility test uses interval bounds: Q_lo := max(lower bound of H(B_+) over its interval, lower bound of H(B_−) over its interval divided by R_hi, band lower limit of Q); skip if Q_lo > Q_hi(band), or if R_lo·Q_lo > ρ_max·(upper bound of H over the B_− interval) (tmp/l23split.md:20; l24broad.md:18). (Optional sharper pruning, valid but unused by the archive: Q ≤ 1.2·max H(B_i).)

## 2. Scaled coordinates and the positive moment M

Write points as P = x e + y d + z w and divide coordinates by Q: the scaled body K′ = {P : Q q·P ≤ 1}. Root: Q x ≤ 1, i.e. l := 1/Q − x ≥ 0. Second poles: Q q_2^σ = (B_σ e + v_σ)/k_σ, so the constraint is D_σ := k_σ − B_σ x − σ c y − s z ≥ 0. The map (x,y,z) ↦ (l, D_+, D_−) has |Jacobian| = 2cs, so dV = dl dD_+ dD_− /(2cs).

Test function T(P) = x + ν s z, with a rational slope ν > 0 chosen freely per box (the same ν for M and N; need u > 0 below). Set

    u = 1 − ν(B_+ + B_−)/2,    h = (1 + R)/2,
    T = u/Q + νh − u·l − ν(D_+ + D_−)/2.

The body lies inside the cone {l, D_+, D_− ≥ 0}; integrating (U_0 − u l − (ν/2)(D_++D_−))_+ over the positive octant gives U_0⁴/(24 u (ν/2)²), hence

    M ≤ (u/Q + νh)⁴ / (12 c s u ν²)        (tmp/l23split.md:22-26; l23fan.md:22-30).

Bounding M_up for a box (all outward):
* Q: M decreases in Q ⇒ use Q_lo (≥ the strengthened lower bound of §1).
* R: M increases in R ⇒ use R_hi in h.
* c·s: use the lower bound of c s = s√(1−s²) on [s_lo, s_hi]; it is concave in s, so the minimum is at an endpoint.
* u: u ranges over [1−ν(B_+hi+B_−hi)/2, 1−ν(B_+lo+B_−lo)/2]; require the lower end > 0. The function u ↦ (u/Q+νh)⁴/u is convex, so M_up = max of its two end values (rounding the u-interval outward is sound).

## 3. The negative moment N: inner tetrahedra

Pick a finite set of integer **rays** P_i ≠ 0 and a triangulation Δ of a closed polyhedral surface around 0 whose vertices are the rays (star-shaped w.r.t. 0, so the cones over distinct triangles have disjoint interiors). For each ray choose a radius ρ_i > 0 with ρ_i P_i ∈ K′ (see §4). For a triangle (P_1,P_2,P_3) the tetrahedron 0,ρ_1P_1,ρ_2P_2,ρ_3P_3 lies in K′ (convexity). Since T is linear with T(0)=0 and (·)_+ is convex, Jensen gives

    ∫_tetra (−T)_+  ≥  |det(P_1,P_2,P_3)| ρ_1ρ_2ρ_3 / 24 · [ Σ_i ρ_i (−T(P_i)) ]_+

(tmp/l23fan.md:81-84; l26pivot.md:78-83). Then N_low = Σ over triangles (omitting any triangles is allowed).
* Rounding: ρ_i rounded DOWN; −T(P_i) bounded BELOW: −T = −x − νs z, so use s_hi when z > 0 and s_lo when z < 0 (equivalently −T ≥ −x − ν·max(s_lo z, s_hi z)). det is an exact integer.
* Archive meshes: (a) octahedron: integer points of the sphere |P|_1 = n, each octant face divided barycentrically into n² small triangles (two orientations), every elementary triangle has |det| = n; (b) cube |P|_∞ = n with alternating face diagonals, |det| verified per triangle. Radii n = 5…32 (octa), ≤ 10 (cube). Mesh symmetric under y ↦ −y so that arm − at P equals arm + at (x,−y,z): the table for one arm serves both (second arm: multiply the admissible length by R_lo, see §4).

## 4. Radii from support bounds (the heart of the test)

ρ(P) must satisfy Qq·(ρP) ≤ 1 for all 13 poles, i.e. ρ ≤ 1/σ_max(P) where σ_max(P) is an UPPER bound for max over poles of the scaled supports Q q·P. Nonpositive projections impose nothing. Let Z = |P|, V_σ = v_σ·P = σ c y + s z, W_σ = w′_σ·P = −σ s y + c z with w′_σ = −σ s d + c w.

1. **Root and both first poles:** Q(x+Z)/2 (q_1 lies in the ball with diameter [0,e]: q_1·P ≤ (x+Z)/2; root Q x ≤ Q(x+Z)/2). Use Q_hi (support grows with Q). For pivot-3 arms the early poles lie in the ball with diameter [0, 1.115 e] (l26pivot.md:54), so use 1.115·Q_hi(x+Z)/2.
2. **Poles 2–4 of arm σ (pivot 2):** unscaled bound k Q q_i·P ≤ A Z F_3((Bx+V)/(AZ)), F_3(l) = cos³(arccos(l)/3), l ∈ [−1,1] (tmp/l23fan.md:45-48). This single bound covers i = 2,3,4 because F_j is increasing in j; sharper per-pole forms are valid: pole 2 is exact, kQ q_2·P = Bx + V; pole 3 satisfies ≤ (A Z + Bx + V)/2 = A Z F_2 (tmp/l26region.md:30, l26pivot.md:60). The scaled support is this divided by k_σ. Equivalent: the admissible radius for arm − is R × (that of arm +) (tmp/l23fan.md:86: "multiplied by the lower endpoint of R").
3. **Poles 5 and 6 (fifth azimuth + last-displacement slab):** see §5.
4. ρ(P) = 1 / max{ items 1, 2/k, 3/k }, with every constituent rounded UP before inverting, then rounded down. Any cap on a support bound (the archive clamps at 1000) must be ≥ the true possible value; A_σ ≤ √2 (B ≤ 1) or < 1.57 (B ≤ 1.2) or < 1.8 (B ≤ 1.4) and |P| ≤ 5√3…10 make caps ≥ 10√6 harmless (tmp/l23split.md:62; l24broad.md:20; l26region.md:85; l26pivot.md:95).

F_j facts: F_j(l) = t^j where T_j(t) = l, t ∈ [cos(π/j), 1] (T_j Chebyshev); F_j is increasing and concave on [−1,1] (so tangents are upper bounds). Tangent of F_3 at l_0 = 4t³−3t (1/2 < t ≤ 1): F_3(l) ≤ (l + 2t)/(4 − 1/t²) for all l ∈ [−1,1] (tmp/l23fan.md:39-43). Three-turn support identity: |U|F_3(U·P/(|U|Z))Z = max_{|v|=|w|=1}(U·v)_+(v·w)_+(w·P)_+ is convex in U; with U = B e + v_σ affine in B, A·Z·F_3((Bx+V)/(AZ)) is convex in B.

## 5. Fifth azimuth and last displacement (poles 5, 6)

Unknowns per arm (one set for the whole body, NOT per ray): the unit direction u_5 = q_5/|q_5| = cosψ e + sinψ (C v_σ + S w′_σ), C²+S²=1, ψ ∈ [0,π] (free, maximised per ray); and the last displacement q_6 = ½|q_5|(u_5 + h), |h| ≤ 1 (comparison q_6·q_5 ≥ |q_6|²), with a **slab** a ≤ h·w ≤ b, [a,b] ⊆ [−1,1].

* Cover requirement: the arms' circles (C,S) and slabs are covered by finite lists of **arcs** and **slabs**; the certificate must hold for every pair (arc_+, slab_+) × (arc_−, slab_−) (independent choices on the two arms; every combination exactly once; tmp/l23split.md:66).
* Slab bound of h·P (J(P) ≥ 0): two equivalent sound forms. (i) clamp: max_{a≤p≤b}(p z + √((1−p²)(x²+y²)))_+, attained by clamping z/|P| to [a,b]. (ii) dual: for any rational μ, J(P) = [√(x²+y²+(z−μ)²) + max(μa, μb)]_+ (tmp/l23split.md:35-43). Always J ≤ Z may be imposed.
* With L(j) := A F_3((B cosψ + C sinψ)/A) · [ j + x cosψ + (CV+SW) sinψ ]_+ / 2:
  k Q q_5·P ≤ 2 L(0),  k Q q_6·P ≤ L(J(P)),  and both ≤ L(Z) (tmp/l23split.md:50-55).
* Closed-form relaxation (any t ∈ (1/2,1], p > 0, rational): L(j) ≤ ( j + 2 p t A + √((x+pB)² + [C(V+p) + S W]_+²) )² / (8 p (4 − 1/t²)) (tmp/l23split.md:57-62). Proof: tangent for F_3, then ab ≤ (pa+b)²/(4p), then max over ψ ∈ [0,π] of α cosψ + β sinψ equal to √(α²+β_+²). If the pre-square bracket is ≤ 0 the support is 0 (use 0). t, p may be chosen independently per ray, per endpoint of B and per j (floating guesses are allowed; the integer inequality must be verified).
* Over an arc, [C(V+p)+SW]_+ is bounded above by the maximum of a linear form over the arc (maximum is at the arc endpoint unless the form's direction lies inside the arc, then √((V+p)²+W²)); V, W depend on s, c (use outward intervals of s ∈ [s_lo,s_hi]: independent endpoint bounds, signs chosen by the sign of the coefficient) (tmp/l23fan.md:69-77). The replay uses a rational chart C = ±(1−i²)/(1+i²), S = 2i/(1+i²), −1 ≤ i ≤ 1; for an arc of chart parameters [a,b] of one sign, multiply the larger endpoint positive part by √(1+((b−a)/(1+ab))²) ≤ 1+(b−a)².
* **Interval in B (endpoint rule).** For fixed ray, arc, slab, ν, the bounds above are convex in B ⇒ the support over a B-interval is at most the maximum of the bounds at the two endpoints. Relaxations may differ between the two endpoints, EXCEPT where a multiplier enters the convex function itself (the fourth-pole multiplier λ in `l26region.md`): then one λ must be used at both endpoints (tmp/l24next.md:43; l26region.md:70).
* Aggregation: internal nodes of the arc/slab list tree store pointwise MIN radius (or MAX support) over all descendants, so one test per node pair is sound for all descendant pairs; leaves of the list = single arc × single slab.

## 6. Rounding summary (what needs which bound)

| quantity | direction | why |
|---|---|---|
| Q in M | lower bound | M decreasing in Q |
| Q in root/first-pole support | upper bound (Q_hi of band) | support increasing in Q |
| R in M (h=(1+R)/2) | upper bound R_hi | M increasing |
| R as arm-minus radius multiplier | lower bound R_lo | smaller radii are sound |
| c·s in M | lower bound (endpoints of s) | M ∝ 1/(cs) |
| u in M | evaluate at both ends of outward-rounded interval; need u>0 | convexity |
| supports (all) | upper (A up, Z up, F_3 by upper tangent, V/W by interval upper) | radii must be ≤ 1/support |
| ρ_i | down | inner tetrahedra |
| −T(P_i) | lower (choice s_hi/s_lo by sign of z) | lower bound of N |
| M_up, N_low | M_up rounded up, N_low rounded down, then compare strictly | |

## 7. Subdivision rule as used by the archive

Depth-first stack of tuples (B_+ interval, B_− interval, arc/slab node of arm +, arc/slab node of arm −) for each R-interval [R_lo,R_hi] (the R-interval list is a fixed grid; M and N use R_hi / R_lo respectively). For a tuple: (1) infeasible ⇒ drop; (2) compute M_up and N_low; (3) if N_low > M_up accept; (4) else split: if max(ΔB_+, ΔB_−)·2 ≥ max(arc/slab widths of the two arms) bisect the wider B-interval at an integer grid midpoint (B-grid knots are fixed integers in thousandths, no splitting below the knot spacing), otherwise descend one level in the arc/slab tree of the arm with the larger remaining width (2 children). (5) A tuple that is a single arc × single slab on both arms with single B-grid cells and still fails ⇒ the run FAILS (raised error). Q is not subdivided inside a run; the Q-band list is part of the outer loop. s-bands are outer loop too (each band uses its own mesh and fixed s_lo, s_hi). For a new implementation the order and the grid are free; only the covering and strictness matter.

## 8. Meaning of the "least ratio" check values

The least ratio ≈ 1.000000004 (l23split) is NOT a measure of tightness of the inequality: the search accepts a leaf as soon as N_low > M_up, and the first leaf reaching the criterion can have ratio barely above 1; the least over millions of leaves is therefore always close to 1 for any stopping rule of this kind. A different subdivision yields different leaf counts and a different least ratio. The sharp check values are the *domain bounds* (the min ratios are all > 1) and, loosely, the order of magnitude of box counts (see per-computation tables).

## 9. Common ambiguities

1. "Multiply subsequent supports by k within each arm" (tmp/l26region.md:30) versus "divide": the mathematically correct statement is scaled support = (kQq·P)/k (smaller than the kQq·P bound); using the undivided bound is also valid but weaker. The archive effectively multiplies the arm-minus admissible length by R_lo (tmp/l23fan.md:86), i.e. divides the support by R.
2. The slope ν and the mesh are chosen heuristically per box (archive: ν between ≈ .42 and ≈ .61, decreasing as B_++B_− grows; values `.57/.565` for the base theorem l23fan, `.42` square and `.46` mixed in l26region). Not determinable beyond the text; any ν with u > 0 is sound.
3. The convexity-in-B step: the text says "the maximum of the two exact upper supports 2L(0), L(J(P)) is convex in B", while implementations bound each endpoint separately; the sound reading is: bound at each endpoint by ANY valid relaxation, then take the max.
4. Whether first poles of BOTH arms must lie in the ball with diameter [0,e] (true by the comparison q_1·e ≥ |q_1|²) is used without comment.
5. The facts r ≤ (1+B/A)/2 and the ρ_max bounds are inputs from the R10 chain (e17prefix, e23bound, e25third, c17baseline, c22low, l22right); this spec does not re-derive them.
