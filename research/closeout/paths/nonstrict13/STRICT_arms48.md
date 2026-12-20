# Ledger: the 4+8 exclusion (T7077) against non-strict bodies

Scope. Jiang, "The Lone Facet Theorem", Appendix "Four and eight" (arms.tex 1848-2393), common
tests (arms.tex 1-419), slope estimate (1167-1274), synarms.tex, volume.tex (Section 6, score (6.7)),
plus principles.tex (lem:generic, lem:turncost, sec:parallel) and the archive programs as text
(a52close/a52audit/a52pre/a52geometry/a44run/a44group/z43close/a50guard/a43guard, a52domain.md).
Nothing was executed. Line numbers are those of the files named. "Not read" means exactly that.

Target: no 13-facet body with weak arms S_0=L_0=e, S_1..S_4, L_1..L_8, q_i.q_{i-1} >= |q_i|^2
(equalities allowed), volume centroid 0, no perturbation of the body.

Status key. CLOSED-OK = holds verbatim for weak comparisons. NEW ARG = needs a new argument.
RECOMP = needs recomputation. Class key: W weak chain bound only; S needs a strict comparison;
G genericity (lem:generic); O open conclusion from a closed exclusion; C closed condition or closed
box; M strict negative margin on a closed box.

## 1. Ledger

| # | Location | Step or inequality | Class | Status | Reason |
|---|---|---|---|---|---|
| A1 | arms.tex 96-123 | Hypothesis "arms consist of strict comparisons" | S (statement only) | CLOSED-OK | No computation in the text read needs q.p > |q|^2. Line 121 says many estimates use only the weak comparison, but it does not say which do not, and it adds "We prove just the stated version". a52domain.md (para 1) states the replay uses only weak comparisons and allows other comparison edges. The 4+8 exclusion can be restated for weak arms; I found no strict use. Only the wording changes. |
| A2 | setup.tex 12-22 | Tree exists: each non-root pole has a parent with q.p > |q|^2 | S | CLOSED-OK (upstream) | With weak arms: a non-stable pole has m_i >= 0, so some j != i has q_i.q_j >= |q_i|^2. Distinct poles give |p| > |q| by Cauchy-Schwarz, so lengths still increase strictly and there are no cycles. Exactly one stable pole means a unique longest pole, the root e, |e|=1, all others |q|<1. |
| A3 | setup.tex 99-116 (lem:cos), arms.tex 141-144 | q_{i+j}.X <= r_i \|X\| C_{j+1}(n_i.X^), r_i <= C_i(d_i) | W | CLOSED-OK | Hypothesis is q_j.q_{j-1} >= |q_j|^2. Turning angles lie in [0, pi/2) because cos(theta_j) >= |q_j|/|q_{j-1}| > 0. Equality cases (poles on the diameter ball) are inside the inequality. This is the owner's weak chain bound. |
| A4 | arms.tex 1851-1854 | k_i = C_i(d_i)/r_i >= 1, a_i = 1/k_i nonincreasing along an arm | W | CLOSED-OK | Same angle triangle inequality; closed. Box lower end is k = 1 (K[0]=1000 in z43close.py), so k = 1 is inside. |
| A5 | arms.tex 108-111, 1850; setup.tex 74-91 | Extra condition: some e.L_i <= -1/3 | C | CLOSED-OK (this step) | H >= 1/3 holds for any convex body with centroid 0 (Lemma radial, from e.Z <= 1 and E Z = -O/3). Closed. Upstream dependency: that the minimiser lies on the long arm (marks L_7, L_8 = poles 11, 12 of T7077) comes from the reduction (Corollary maximum4, theorem endpoint, prop second), not from this appendix. |
| B1 | principles.tex 147-161 (i); setup.tex 37-44 | Simple polytope, independent triples, p_i != 0 and pairwise independent | G | CLOSED-OK (not needed) | No use found. Pivot non-axial (p_i != 0) follows from the boxes (|d| < 1 in every box). D is defined because |v_L - v_S|^2 = 2 - 2 v_L.v_S >= 3.6 for z <= .10. z = 0 (v_L = -v_S) is allowed and is a node of the first band. Triple determinants occur only in (a:simplex), which arms.tex 377-379 restricts to where a lower bound on the determinant is proved. |
| B2 | principles.tex 155-156 (ii) | Distinct q_i.q_j, unique maximum tree and mark | G | CLOSED-OK (not used) | arms.tex 120 says no maximisation along a path is assumed. The reference row of the assignment can be any minimiser of H_j; ties are allowed (D4). |
| B3 | principles.tex 157-160 (iii), arms.tex 199-208 | q.D != 0 | G | n/a | Only the tau = 0 frame needs it. 4+8 has tau = .16. |
| B4 | principles.tex 158-159; arms.tex 199-208 | q.K != 0 for every pole, K = D - .16(e + .6 Y). Divisions by \|q.K\| in (a:height)/(eq:armrow); Thm coupling needs b_j != 0 | G | **NEW ARG** | The only genericity step that matters. arms.tex 207 relies on it ("legitimate after the initial perturbation"). sec:parallel (volume.tex 317-342; principles.tex 2302-2351) gives the limit only for tau = 0, where the root row is the parallel one and 1 + t e.J = 1 + t. For tau = .16, any of the ten non-root, non-pivot poles can have q.K = 0 in an unperturbed body (e.K = -.16 for the root; pivots have n.K > 0 from g-b > .38, c > .94, .16(b+.6z) < .19, arms.tex 2199-2201). Route: perturb the frame only (J, P fixed, K -> K'), require the cutoff condition 1 + t q.J >= 0 for t <= the cutoff of each estimate, contract t by rho, pass K' -> K then rho -> 1. The cutoff condition is not automatic: |q.J| <= 1.03 only gives t <= .97, against T = 2.32 (and 2.25, 2.03 on tails). It has to be derived per row from the tail inequalities (D16), or the zero row kept as a vertical wall, which would force recomputation of the affected cells. The audit (README s.4) already marks sec:parallel as thin. |
| B5 | arms.tex 199-200 | Frames used: Table a:coord lists only (beta,tau) = (.60,.16) for 4+8, but the temporary fourth-pivot tests use (.85,.24) and (1,.25) (lines 1967-1968) | G | NEW ARG (same as B4) | These two extra frames are not in the table, so they are probably missing from the finite list of lem:generic even in the strict paper (trivial fix there). In a weak body q.K' = 0 must be handled by the same limit argument for each frame. |
| B6 | arms.tex 199-200; setup.tex 40-41 | Finite cosine thresholds avoided (2/3, .8, .74, .10, ...) | G | CLOSED-OK | Pivot choice is by closed, overlapping boxes. L_2 box has b_L <= .895 > .8944 (d = 2/3). S_2 box has b_S <= 1.334 > 1.3333 (d = .8). A tie d = threshold lies in both boxes. |
| C1 | arms.tex 1882-1904 | Prefix bounds d_2^S > 0, d_3^S < .8, a_2^S, a_3^S > .78, a_{2,3,4}^L > .616 | O | CLOSED-OK in form; leaves unread | Each is the open complement of a closed exclusion; later boxes are closed supersets (d >= .10, a >= .78, b >= .10). The "below cos(delta)/3" inequalities (1899-1901) are strict numerical margins on closed parameter sets. Programs z41prefix, z41short, a52pre JOBS (z41A-F, G, H, I, J, L, MN, guard, lower) were not read. |
| C2 | arms.tex 1906-1912 | Exclude -.334 <= d_2^L <= .10, then a_i^L in [.616,.78] (i = 4,3,2) | C, O | CLOSED-OK | Closed intervals. The tie d_2^L = -1/3 (where r_2^L <= (1+d)/2 equals 1/3) is inside [-.334, .10]. The source of r_2^L >= 1/3 is not in the lines read; if it is a closed inequality there is no issue. |
| C3 | arms.tex 1914-1951 | d_2^L, d_3^L >= 2/3 cases; L_4 temporary pivot; a_3^L > .8, a_4^L > .8, d_4^L < 2/3 | C, O | CLOSED-OK in form | Hypotheses are "<=" or ">=" on closed boxes ((d,a) ranges at 1954-1956). Conclusions are open complements, enclosed by the later closed boxes. Programs z41MN, h42radius, h42bridge not read. |
| C4 | arms.tex 1967-2019 | Temporary L_4/S_3 and L_4/S_2 tests: strip, prefix ball 1.335(sqrt(...)+x) < 2, four z bands, sums (373, 293, 1229, 210) and (6, 322, 209, 1781) x 1e-6 > 0 | C, M | CLOSED-OK | Ball test shows poles do not cut, so the points are in the closed polyhedron; "<2" has margin and "<=2" suffices. Sums are strictly positive violations of (eq:eight), N <= 8M; smallest is 6e-6. Frames (.85,.24), (1,.25): see B5. |
| C5 | arms.tex 2021-2035 | Return to L_3: new cotangent box [.894,1.101] x [0,1.334], s in [.316,.5]; d_3^L > -.300 from a_3^L < .80 at b = -.313 | C, O | CLOSED-OK in form | Strict "a_3^L < .80" against open "a_3^L > .8" gives the contradiction. Both are consequences of closed exclusions. z41extension, z41lower not read. |
| C6 | arms.tex 2037-2047, 2049 | Four domains (L_2,S_2), (L_2,S_3), (L_3,S_2), (L_3,S_3); z = 0, .04, .08, .10; k in [1,1.285]; 150/150/210/165 cotangent rectangles per z band | C | CLOSED-OK | Closed boxes, "enlarged outwards". Cells are verified at all 8 corners of (b_L, b_S, z) with the same length nodes, so shared edges belong to both neighbours. z = .10 (s = .3162) is covered because the azimuth test excludes only s >= .316 and the box top is .10. a_i > .78 gives k < 1.2821 <= 1.285. |
| D1 | arms.tex 168-176 | Frame J = e + .6 Y, K = D - .16 J, X = xJ + hD = TJ + hK, T = x + tau h | C | CLOSED-OK | Algebra only. Root row: e.X = x <= 1. |
| D2 | bounds.tex 71-87 (lem:eight) | N <= 8M for any central plane | C | CLOSED-OK | General convex body, no strictness. |
| D3 | volume.tex 79-90, 270-275 | Two-sided test: sum_sigma F(n/m, l/m) + G((b/m)^{1/3}) >= 0 | C | CLOSED-OK given B4 | Needs volume centroid 0, convexity, b_j != 0; conclusion is "<=" chains. Hypotheses 0 < b <= N, 0 < n_sigma <= N_sigma are positivity of the supplied bounds, not of the body. |
| D4 | volume.tex 67-77; a44group.py hits() | Assignment sigma(s_j - s_ref) >= 0, "choosing either at equality" | C | CLOSED-OK | Both choices are available at ties, and hits() requires all 8 sign/assignment combinations per cell (x,y in {p,p+2}, u%2 == v%2) to be negative. Reference = any minimiser of H_j. Equal rows or equal H_j are covered. |
| D5 | arms.tex 2139-2163; volume.tex 301-309 | Unassigned row: (1-l)I + l(I-H_*) - vt; drop the row from the unassigned axis test only if a verified lower bound on H_j - H_ref is > 0 at every positive-weight corner | C | CLOSED-OK | A verified strict positive lower bound on the body's difference means strictly H_j > H_ref, so the row cannot be a minimiser. Ties (difference 0) keep the row on both sides. The "bonus from activity" (volume.tex 143-146) is not used here (arms.tex 2147-2150 omits only on positive difference). |
| D6 | volume.tex 103-196 | Transport, trials, (eq:trial), (eq:trial-parts) | C | CLOSED-OK | No strictness. |
| D7 | volume.tex 198-268 | Height lemma S_+ + S_- >= -G(A), A <= 2 | C | CLOSED-OK | Weak; equality cases allowed. |
| D8 | volume.tex 281-309; a52domain.md "Jensen" | Interpolation: a nonnegative combination of records has some record of nonnegative score | M | CLOSED-OK | Closure of a cell needs every corner and every assignment strictly negative. That is what the integer score gives (E1). |
| D9 | arms.tex 130-135, 210-235; synarms.tex 51-62 | Row (1 + t q.J)/(eps q.K), eps = sign(q.K); reverse rows kept on both ends | C | CLOSED-OK given B4 | Sign reversal inside a box is already covered ("Reversals of the sign of a row ... still have to be covered", line 207). q.K = 0 exactly is B4. |
| D10 | arms.tex 1167-1273; principles.tex 1609-1675 | Slope estimate (a:slopeformula) from lem:turncost; needs q.K_i > 0, B(v) > 0, B_j > 0, jh < 6 | W, C | CLOSED-OK | Chain hypotheses weak; positivity conditions are verified on closed rectangles (compact). Rows with q.K_i <= 0 take the "conditional" test. |
| D11 | arms.tex 2066-2111 (lem:joint) | Joint intercept bound | W | CLOSED-OK | Uses P_{i-1}.P_i >= \|P_i\|^2 and positive definiteness of a verified matrix. |
| D12 | arms.tex 365-419, 2185-2205, 2238-2243 | Cone bounds (a:simplex, a:tetra, a:meridian), upper budget, "r^2 > (d_i)_+^2 + z(1-d_i^2)", "R > sqrt(z)\|W\|", ".2704 sqrt(1.036) + .1(2.85) < 1" | C, M | CLOSED-OK | Strict inequalities are numerical conditions verified on closed boxes by subdivision, not conditions on the body. |
| D13 | arms.tex 1266-1273, 2165-2181, 2245-2320 | Unbounded slopes: v <= 2.25, [2.25,18], >= 18; tail rows to 2.03; "two cutoffs" t <= A(1-l) and t <= A; reflection of both ends | C | CLOSED-OK except B4 | Closed inequalities; "I_0 > H >= H_*" is again a verified strict lower bound. The tails are the v = +-infinity ends of the slope line, so rows with q.K = 0 live here (B4). |
| D14 | arms.tex 2218-2243 | Permanent rows (2.03+.47t, ...), reversed L_7 rows | C | CLOSED-OK | Closed envelopes; endpoint projections as before. |
| E1 | arms.tex 2337-2360 (Table a:48scores); synarms.tex 153; README s.6 | Terminal scores <= -1e-7 x (1 ... 2379441) on all terminal groups | M | CLOSED-OK | Strictly negative integer margins (largest -31 and -1, units 1e-7), outward-rounded; established by README s.6 (minimum slack 2.07 units). Margin is thin (1e-7) but strict. |
| E2 | a52audit.py audit(), z43close.py check() | Coverage by index sets: covered == [need]*v, cover == product(...), tally == 15000 | C | CLOSED-OK | Exact set equalities; cells are closed boxes with shared faces, so boundaries are covered. Not a leaf count. |
| E3 | arms.tex 2362-2392; a52domain.md | Residual boxes: z43radius (k_L >= 1.095 for b_L <= .20; >= 1.165 for b_L <= .30, .40); seven and fifteen meridian boxes; a51radius (37, 43 nodes); h44finish (indices 12-14) | C | CLOSED-OK in form; unread | Closed boxes, e.g. b_L in [.10,.20], k_L in [1.165,1.285], v_L.v_S in [-1,-.80] (= z in [0,.10]). z43radius and a51radius not read. |
| F1 | arms.tex 1950-2035, 2185-2216 | Strict inequalities between parameters (d_3^L < .74, a_i > .78, s < .316) | O | CLOSED-OK | Each is an open complement of a closed exclusion; the closed enclosure used downstream contains the boundary value. |

## 2. Where strictness is used (the full list found)

1. A1: wording of the hypothesis of Proposition 3.1 (arms.tex 101). Not used in any estimate read.
2. A2: tree existence in the strict case (setup.tex 18-22). The weak case needs m_i >= 0, and works as in A2.
3. lem:generic (principles.tex 147-190, setup.tex 37-68): the whole proof perturbs the body and keeps
   foot decisions "strict". It is unavailable for us. Only item (iii) with K (B4, B5) is used by
   the 4+8 argument.
4. Open conclusions (C1, C3, C5, F1): they are strict only as complements of closed exclusions,
   so every closed box downstream contains its boundary.
5. M-rows (D8, E1): strictness required and present: every leaf is strictly negative on a closed box
   with a strict integer margin.

## 3. Verdict

Does the 4+8 exclusion hold verbatim for weak bodies with ties?

The numerics and the boxes do. No cotangent box, z band, length node, slope cell, trial, assignment,
integer rule or terminal score changes, because every inequality used is one of: the weak chain bound
(A3), a general inequality for convex bodies with centroid 0 (lem:eight, lem:radial, Thm coupling),
or an exclusion of a closed box with a strictly negative margin. I found no recomputation need with
weak comparisons. Pivot thresholds are covered by overlapping closed boxes.

It does not hold verbatim in one respect: the paper removes parallel rows by perturbing the body
(lem:generic, "legitimate after the initial perturbation", arms.tex 207), and sec:parallel treats only
tau = 0. For tau = .16 (frames (.6,.16), also (.85,.24) and (1,.25) in the temporary L_4 tests) a new
argument is required for poles with q.K = 0 (B4, B5): a frame-only limit, with the cutoff
1 + t q.J >= 0 shown for each affected row up to its trial cutoff, or the zero row kept as a wall
and the affected cells recomputed. If the cutoff fails for some row, the boxes that change are
exactly the slope tails (v >= 18 on the long end, v >= 3 and v >= 8 on the short end, the L_7/L_8
rows with v >= 2.25) in the cells where that row is active.

Unread: the preliminary programs z41*, h42* (h42radius, h42chord, h42bridge, h42seal, h42bundle),
a42ref, z46interface, the grids h43/h44, and a49joint guardproof. They should be checked for closed
boxes and for any use of q.p > |q|^2 as a premise.

## 4. Pole data to domain parameters (to recompute with our own code)

Labelling (tree 7077, archive parents [-1,0,1,2,3,0,5,6,7,8,9,10,11]): root 0; short arm S_i = pole i
(1..4); long arm L_i = pole 4+i (5..12); marks 11, 12 = L_7, L_8.

1. From the body, take poles q_i = n_i/(a_i - n_i.g) with g the volume centroid. Scale so that the
   unique stable pole e has |e| = 1 (divide all poles by |q_root|).
2. For each arm pole: r_i = |q_i|, n_i = q_i/r_i, d_i = e.n_i = cos theta_i, b_i = cot theta_i =
   d_i/sqrt(1-d_i^2), g_i = sqrt(1+b_i^2), C_i(c) = cos^i(arccos(c)/i) (C_1(c) = c_+),
   k_i = C_i(d_i)/r_i >= 1, a_i = 1/k_i. i is the depth on the arm. Transverse: p_i = q_i - (e.q_i)e,
   v_i = p_i/|p_i|.
3. Pivots: long L_2 if d_2^L < 2/3, else L_3; short S_2 if d_2^S < .8, else S_3 (ties may use either).
   Then b_L, k_L from the long pivot and b_S, k_S from the short pivot.
4. D = (v_L - v_S)/|v_L - v_S|, Y = (v_L + v_S)/2, z = |Y|^2 = (1 + v_L.v_S)/2 in [0,.10],
   s = sqrt(z), c = sqrt(1-z). J = e + .6 Y, K = D - .16 J (long end uses K, short end -K).
   Domain: b_L in [.10,.895] (L_2) or [-.051,1.101] / [0,.90] (L_3); b_S in [0,1.334] (S_2) or
   [-.076,1.334] (S_3); k_L, k_S in [1,1.285]; z in [0,.04], [.04,.08], [.08,.10].
5. Slope of any other pole q: eps = sign(q.K) (short-end poles use -K), I = 1/(eps q.K),
   v = -I q.J, so that its row at x = -t is I - v t = (1 + t q.J)/(eps q.K). For L_8,
   v = -L_8.J/|L_8.K_L|. Tail cuts at v = 2.25, 18 (long end) and 1, 3, 8 (short end).
6. The cell is the closed box containing (b_L, b_S, z, k_L, k_S) and the slope tuple; the terminal
   score is (6.7) with records (m, b, n_sigma, l_sigma) built from the rows.
7. Check on the body: the chain inequalities q_i.q_{i-1} >= |q_i|^2 (weak), some e.L_i <= -1/3, and
   the preliminary ranges (d_2^S > 0, d_3^S < .8, a_i^S > .78, a_i^L > .616 ...). For q.K = 0 up to
   floating tolerance, flag the pole (B4).
