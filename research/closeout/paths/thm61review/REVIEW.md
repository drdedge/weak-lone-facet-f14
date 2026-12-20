# thm61review: adversarial referee report on `../thm61/PROOF.md`

Object reviewed: `research/closeout/paths/thm61/PROOF.md` (sha256 `c4bf8d2e…ead883`), a write-up of
Theorem 6.1, Lemmas 6.2–6.4, the score (6.7) and the trial inequality (6.10)/(6.11) of K. Jiang,
*The Lone Facet Theorem* (Zenodo 10.5281/zenodo.25196536).

Primary source, read as data only (nothing from it was executed): `Lone_Facet_Theorem.pdf`
(sha256 `3f05bd71…a9002d`) and `Lone_Facet_sources.zip` (sha256 `fe3381ae…953bcd`), members
`article/volume.tex` (sha256 `4f1e8790…`, the same prefix lf66 cites), `article/synarms.tex`,
`reproduction/arguments/principles.tex`, `reproduction/replay/six_weights.md`. Citations below are
`vol:line` for `article/volume.tex` and `PROOF §n` for PROOF.md.

Method. I read §6 of the paper first and re-derived every step by hand before opening PROOF.md.
I then went through PROOF.md line by line. Every finite-dimensional identity was re-verified
with my own code (exact Fractions, own polynomial arithmetic and Sturm sequences; no sympy on this
machine). The geometric statements were tested end to end on exactly centred polytopes with my own
geometry (`rv_geom.py`); nothing is imported from `../thm61`, and I did not run the author's
scripts.

## 1. Verdicts

| Item | Verdict | Caveat / reason |
|---|---|---|
| **Theorem 6.1** (`thm:coupling`, vol:79-90, 270-275; PROOF §7) | **AGREE-WITH-CAVEAT** | The proof is complete and correct for b_j ≠ 0, with weak hypotheses (m ≥ M, 0 < b ≤ N, 0 < n_σ ≤ N_σ, 0 ≤ l_σ ≤ (L₁+L₂)₊) and the weak conclusion Φ ≥ 0. Caveats, none of which is a gap: (a) the theorem has **no slack**: my search finds exactly centred tetrahedra with Φ = 8.6e-4 (true M, N, N_σ, optimised trial), and Φ appears to tend to 0 as A → 2. The remark in `../thm61/README.md` that "Φ stays ≥ 0.06 because the equality cases are incompatible" is wrong (it is not used in the proof). (b) PROOF §7 says a record "must give Φ < 0 for every admissible choice"; logically one admissible choice suffices, and all sign maps are covered only because the admissible one is unknown. (c) Every 6+6 record has a zero row (the root), so the records never use Theorem 6.1 itself, only its zero-row extension (PROOF §9); see the last row. |
| **Lemma 6.2** (transport, vol:152-178; PROOF §3–4) | **AGREE** | Every step re-derived: restriction with the signed sum, change of variables on monotone paths, path identity, cancellation of terminal terms, Jensen (direction correct: D_i concave, value at the mean ≥ mean of values), AM–GM (direction correct, holds for every R). The reading (T1)–(T4) of "trial" is sufficient. (★) holds on all 360 exactly centred bodies tested, with margins down to 5.4e-9 and never negative; three invalid controls go negative. |
| **Lemma 6.3** (heights, vol:200-268; PROOF §6) | **AGREE** | All identities exact. (6.12) and the lemma hold exactly (Fractions) on 3,000 random centred polygons, special families and adversarial searches; both halves of (6.12) are attained with equality (so they cannot be improved), and S₊ + S₋ + G(A) ≥ 0 has smallest relative slack 0.0216 at A = 1.9997. "Holds for every A > 0" is true but moot (½ ≤ A ≤ 2 always). |
| **Lemma 6.4** (interpolation, vol:281-293; PROOF §8) | **AGREE** | Separable convexity of the score in the five ratios, with the common weights α_k m_k / Σ α_i m_i. β ↦ G(β^{1/3}) is convex and nonincreasing (my own Sturm certificate). The paper's sentence on products of nonnegative decreasing convex functions is applied to functions of one variable and is correct there; PROOF's restatement is a clarification, not a repair. The split/transfer form is a correct corollary. |
| **Score (6.7)** | **AGREE** | Nondecreasing in m, nonincreasing in b, n_±, l_±; G nonincreasing and C¹ at a = 2; homogeneous of degree 0. |
| **(6.10)/(6.11)** and PROOF Prop. 5.1–5.3 | **AGREE-WITH-CAVEAT** | (6.11) equals (6.10) evaluated from its definition (40-digit agreement on random trials). The ordering lemma (Prop. 5.2) and the cell/edge form (Prop. 5.3) are correct, and "every jump weight > 0" is equivalent to fibre monotonicity for a conforming polygonal partition. Caveat on wording in Prop. 5.3: "a quadrature rule with positive weights that is exact for the interpolant" is a lower bound only if the rule is applied to the **vertex values** of f (nodal coefficients of the interpolant). The same rule fed with f at edge midpoints or Simpson midpoints can overestimate a concave f (exact example in `rv_trial.py` T5: −8 against the true −17/2). lf66 and lf57 do it the right way (verified in `sixw.py` and `w57.py`). Scope: (T2) covers finite partitions only; the continuum-rank trial of the paper's §8.3 (2+10) is not covered by PROOF.md. |
| **Record compatibility** (PROOF §11, §9) | **AGREE-WITH-CAVEAT** | What the records use is what the proof proves: weak hypotheses, strict decision Φ < 0, no activity bonus, fibre-monotone orders, vertex-nodal positive rules, signed and positive entries, trials inside t ≤ 2.32(1 − ℓ). I confirmed these in the lf66 and lf57 code, not only in their READMEs. Caveats: (1) because of the root row, compatibility rests on PROOF §9 (Lemma Z / Theorem 6.1′), which I checked for consistency but did not re-derive in full; its statement in PROOF §9 should carry Lemma Z's exact hypotheses (finite T_Ω, T_b ≤ t_j, every side map of the zero rows, **every** H-minimiser as reference). (2) With zero rows the non-reference certification must be strict (or every minimiser covered); "only the decision Φ < 0 is strict" is therefore slightly too strong as a summary. The records satisfy it (lf66 R5 strict, lf57 flag `v0 > ref`). (3) The per-arm sums need a common axis endpoint and a common Ω per sign; this is the "plan a+b" rule and stays labelled A (lf66 R11). (4) Record counts (741 + 351 + 82; 235,696) were not re-run here. |

No DISAGREE and no UNCLEAR. I could not break any step. No counterexample was found in more than
10,000 exact body evaluations and about 30,000 exact polygon evaluations.

## 2. Line-by-line findings

Notation: W = holds as written in PROOF.md, C = holds with the comment given.

### PROOF §1 (setting; vol:9-59)

| PROOF step | Source | Finding |
|---|---|---|
| Lemma 1.1 (chord, W = 0 on ∂D) | vol:13-18 | W. The argument for W = 0 on ∂D (a boundary chord of positive length forces a face parallel to K, hence a zero row) is right; this is the only place b_j ≠ 0 enters §1. |
| §1.3 (𝒥, M, N, A) | vol:19-23 | W. Homogeneity of degree −3 checked. |
| Lemma 1.2 (a)(b)(c) (row support) | vol:26-37 | W. C > 0 always (H_j > 0), so the case distinction "C ≤ 0" is vacuous but harmless. C = T·D re-derived and tested exactly on 300 random continuous selections (`rv_algebra.py`). The subsystem form (b), including T′ = ∞ ⇒ D ≤ 0, is the correct precise reading of vol:36-37. |
| Lemma 1.3 (L convex) | vol:24-30 | W. |
| Lemma 1.4 (cone moment) | vol:39-44 | W. Both sides are ∫ θ 𝒥(θ)/12 dθ. In my test the exact section centroid (∫xW, ∫zW over the four quadrants) is 0 in Fractions on every body. |
| §1.6 (shear) | vol:44-47 | W. Numerically, M − 𝒥(1, m) ≥ 0 exactly for eight slopes m on every body (the line x = 1 supports L after my shear). C: the closed formula for λ₋, λ₊ ("min/max over active rows") is not needed by the proof or by any record, and I did not verify it. |
| §1.7, Lemma 1.5 | vol:49-59 | W. (6.5) verified to 1e-46 on all bodies and exactly on all polygons. |

### PROOF §2 (assignment, positive bound; vol:67-101)

| PROOF step | Source | Finding |
|---|---|---|
| Lemma 2.1 (domination) | vol:68-71 | W. Uses H_j ≥ H_i* and τ(j)(s_j − s_{j_i}) ≥ 0, both weak. |
| Lemma 2.2, steps (1)–(4) | vol:92-101 | W. The point I tried to break: the same selection gives the same C in both directions, the full-system halfplane is tight at (0, σZ_σ) because the selection lies in I_{i,σ} (Lemma 2.1), and the subsystem bound in direction (−1, 0) uses N_σ. All correct. Numerically pos ≥ 3.1e-8 > 0 on all bodies, including an adversarial search; the control "N_σ from the references only" fails (−3.7), so the test can detect a wrong N_σ. |

### PROOF §3–4 (trials, Lemma 6.2; vol:103-178)

| PROOF step | Source | Finding |
|---|---|---|
| Lemma 3.1 = (6.8) | vol:113-118 | W. Σ C_i = 12∫y²g verified exactly for polynomial g with g(1) = 0. |
| (T1)–(T4) | vol:120-136 | W. Sufficient. Distinct cells have distinct rank values, so a.e. fibre monotonicity forces each cell to meet a.e. fibre in an interval; boundedness of f_i makes all integrals finite. No hidden regularity is needed beyond Borel measurability. |
| Lemma 3.2 (a) basic, (b) unassigned | vol:136-142 | W. (b) needs only σ(s_j − s_{j_i}) ≤ 0 and ψ_i ≤ reference row; H_i* may be replaced by any R ≥ H_i* (this is what the records do). My controls confirm the sign condition matters: the unassigned form on the wrong side, or for all rows, violates Lemma 6.2 (margins −2.2 and −6.7). |
| Lemma 3.2 (c) activity bonus | vol:142-146 | W, and unused. I did not test it numerically. |
| Lemma 6.2 step 1 | vol:156-157 | W. W ≥ P₁ + P₂ everywhere when b_j ≠ 0. This is the step that fails behind a zero-row wall, which is why §9 needs cutoffs. |
| step 2 | vol:157-158 | W. d(ℓy) ≥ 0 on a monotone path; (fi) is used with the positive measure. |
| step 3 (path identity) | vol:159-167 | W. Verified exactly on 300 random step paths with polynomial Φ (`rv_trial.py` T6). |
| step 4 | vol:167-168 | W. Needs the common Ω and ψ₁(B) + ψ₂(B) = 0. |
| step 5 (Jensen) | vol:168-173 | W. Direction correct. Jensen itself needs no fibre monotonicity; monotonicity is needed only in step 2. The target ∫₀^R D(√(p/R)) dp = RC/3 verified exactly. |
| steps 6–7 (AM–GM) | vol:174-177 | W. R is fixed by the trial; the inequality 2X/(3√R) + RY/3 ≥ X^{2/3}Y^{1/3} holds for every R > 0. |
| "Remarks" after step 7 | — | C. The equality discussion is heuristic and not needed. Observed (★) margins as small as 5.4e-9 agree with it. |

### PROOF §5 (tabulation; vol:180-196)

| PROOF step | Source | Finding |
|---|---|---|
| Prop. 5.1 = (6.11) | vol:180-186 | W. Definition (6.10) integrated on every fibre agrees with (6.11) to 7e-31 (level cells and band cells). |
| Prop. 5.2 (ordering) | vol:187-196 | W. Bathtub proof correct. L(sorted) − Λ(permuted) ≥ 0 in all tests. |
| "Caution" after Prop. 5.2 | pr:2255-2259 | C. Correct and necessary: with two bands in the wrong order and g = f − ε·(thin tent on the interior edge), g ≤ f but Λ(g) > Λ(f) (exact example, `rv_trial.py` T4b). It is slightly over-restrictive as worded: a lower bound g that is itself a minimum of affine rows is an admissible f and Prop. 5.2 applies to it. Irrelevant for the records (all orders are monotone). |
| Prop. 5.3 (cell/edge form) | six_weights.md | W for the identity (agreement 6e-41) and for "jumps > 0 ⇔ fibre monotone". **C for the quadrature sentence**: see the verdict table. Required wording: "the nodal coefficients of the piecewise affine interpolant at the vertices of a triangulation (and at the endpoints of the edge pieces) are positive; the rule is Σ coefficient × f(vertex)". Both record folders implement exactly this: lf66 `sixw.py` distributes each midpoint weight to the two endpoints (`put(p, det*(sx + p[0]))`, and `4 t_p ℓ_p + 2(t_A+t_B)(ℓ_A+ℓ_B)` on edges); lf57 `w57.py` does the same (`h*(p[0] + t)`, `4*step*(q(u) + 2 q(mid))`). The paper's own spec says so explicitly ("distributing the midpoint value of the linear interpolant equally between its endpoints"). |
| axial analogue (n_σ, b) | — | W, provided the two ends are integrated on the same interval [0, T]. |

### PROOF §6 (Lemma 6.3; vol:200-268)

| PROOF step | Source | Finding |
|---|---|---|
| (6.13) | vol:217-225 | W. Nonnegativity of f indeed not needed. Exact test on 4,000 random concave piecewise-linear f of either sign: minimum gap 0 (affine), never negative. |
| lower bound (i)–(iv) | vol:227-238 | W. 12w(w + 2ℓ₀) ≥ 12w² handles chords that start above 0 for x < −A. |
| upper bound (i)–(v) | vol:240-254 | W. The implicit 2k ≤ 4k step is real and valid. Both bounds hold exactly for every A′ ≤ A as well (tested with A′ = A/10, A/2, 9A/10). |
| elimination | vol:256-267 | W. Both factorisations re-derived by my own polynomial arithmetic; (B₀ − C₀)²/(16A²C₀) ≤ G(A) at 3,000 rational points; no division by zero (Z_± > 0, C₀ ≥ 3). |
| G nonincreasing, convex; G∘cbrt convex | — | W. aN′ − 6N = (2 − a)Q₁ with Q₁ < 0 on (0, 2]; a²N″ − 12aN′ + 42N > 0 and a²N″ − 14aN′ + 54N > 0 on (0, 2] (Sturm, exact); N(2) = N′(2) = 0. |

### PROOF §7–8 (Theorem 6.1, Lemma 6.4; vol:270-315)

| PROOF step | Source | Finding |
|---|---|---|
| Theorem 6.1, proof | vol:270-275 | W. Monotonicity in each argument is used in the right direction. |
| restated quantifiers | vol:80-81, 92-93 | C. Correct content; see caveat (b) in the verdict table. |
| score properties | — | W. |
| Lemma 6.4 | vol:281-293 | W. 200,000 random chords of the five-variable score show no convexity violation (float), on top of the exact one-variable certificates. |
| split and transfer form | pr:2236-2243; syn:127-132 | W. Requires every branch record to stay in the domain (m, b, n > 0, l ≥ 0) after the transfer. lf66 asserts `z.min() > 0` on every adjusted entry. |
| interpolation rules (i)–(iv) | vol:295-315 | W. Signed corner values, no clipping, common trial. For m the bound must be convex in the data (positive budget); that is how lf66 R9 does it. |

### PROOF §9 (zero rows; vol:317-342)

Checked for internal consistency and against `nonstrict13/README.md` (Lemma Z) and
`twosided/README.md` §8.3 (Theorem 6.1′); not independently re-derived in full, and not tested
numerically by me.

| Point | Finding |
|---|---|
| Step (3), "a zero row is inactive on the contracted trial" | W. I re-derived both inequalities: the basic row is H^ε((1 − ℓ) + u_j t) ≥ (1 − ρ)(1 − ℓ)H^ε on t ≤ ρT_Ω(1 − ℓ), T_Ω ≤ t_j, and the reference's basic row is ≤ (1 − ℓ)(H* + \|d*\|T_Ω). This needs a **finite** T_Ω even when there is no wall (u_j ≥ 0). |
| Statement of Theorem 9.1 | C. Less precise than Lemma Z. It should say: T_Ω finite; T_b ≤ t_j (or b computed with the cuts); the side of each zero row in the limit is unknown, so (Z2) must hold on both sides or every side map must be covered; every minimiser of H over the nonzero rows must be covered as reference. Lemma Z states all four. |
| "6+6 root row: (Z1)–(Z3) hold trivially" | C. True only because every lf66 trial lies in t ≤ 2.32(1 − ℓ) (asserted at every node in `sixw.py`). With t_j = ∞ the cone condition is still needed. |
| Wall-time table | Not re-checked here. |

### PROOF §10–11 (ledger, records)

The 37-row ledger matches my own reading step for step; I have no row to move to "fails".
PROOF §11 against the code:

| Claim in PROOF §11 | Check | Result |
|---|---|---|
| jumps > 0 asserted, conforming edges | `lf66/sixw.py` lines 198-203 (`len(pairs) == 2`, one negative entry, `Lw > 0`); `lf57/w57.py` `segments`, line 256 | confirmed |
| Ω = full fibres from ℓ = 0, r ≤ 1, inside the cutoff | `sixw.py` `cells` (clipping of the triangle by h + at − bℓ ≥ 0 with b > 0), line 225; `w57.py` lines 139, 219 | confirmed |
| vertex-nodal positive rules | see Prop. 5.3 above | confirmed |
| unassigned form h + dt − Rℓ with R ≥ H_i*; tie row with max(R, h); unassigned rows dropped on the axis | `lf66/rec66.py` `make(mask)`; R = ⌈kP/(1 − s²)⌉ ≥ kP/√(1 − s²) = the second pole's intercept ≥ H_i* | confirmed |
| basic form valid on t ≤ T(1 − ℓ), unassigned on t ≤ T | re-derived: (1 − ℓ)H_j + d_j t = (1 − ℓ)(H_j + d_j t/(1 − ℓ)) | confirmed |
| signed entries, positive after transfer, no clipping | `rec66.py` `assert z.min() > 0`; `lib57.py` asserts `x > 0`, `v > 0` | confirmed |
| no y-dependent term | rows are (h, d, c) triples in both folders | confirmed |
| strict decision Φ_hi < 0 | `rec66.py` `Phi_neg = bestx[0] < 0` | confirmed |
| record counts, wall times, lf66b | — | not re-run |

## 3. Independent computations

All bodies are random simplicial polytopes with integer vertices, centred exactly (the first
moment is asserted to be 0 in Fractions), in random integer frames with every b_j ≠ 0. Rational
quantities are exact; cube and square roots use mpmath at 50 digits. Trials: f_i is the minimum over
all rows (basic form for the reference and rows assigned to σ, unassigned form for rows assigned to
−σ); Ω is optimised by a float hill-climb on L₁ + L₂ and re-evaluated exactly; cells are level cells
or bands.

| Log | What | Cases | Smallest margins | Negative? |
|---|---|---|---|---|
| `algebra.log` | all identities, Sturm certificates, (6.13), convexity | 21 checks | — | all pass |
| `planar.log` | Lemma 6.3 and (6.12), exact, polygons | 3,000 random + families + 3 searches | l63 = 0 (triangle, A = 2); relative 0.0216; vcL = vcU = 0 (attained) | none |
| `trial.log` | (6.10) = (6.11), cell/edge form, ordering, monotonicity, quadrature wording, path identity | 60 random trials + exact examples | — | all pass |
| `bodies_101.log` | Theorem 6.1 end to end, 4–8 vertices | 60 | star 3.6e-7, l62 1.2e-6, pos 3.1e-3, l63 0.19, phi 2.41 | none |
| `bodies_202.log` | same, 5–9 vertices (up to 14 facets) | 100 | star 2.0e-7, l62 2.6e-7, pos 7.3e-3, phi 3.27 | none |
| `bodies_303_tet.log` | tetrahedra | 200 | star 5.4e-9, l62 1.7e-8, pos 1.1e-4, l63 1.3e-2, phi 0.25 | none |
| `search_pos.log`, `search_l63.log`, `search_l62.log`, `search_phi.log`, `search_phi_long.log` | (1+1)-ES over bodies and frames | about 11,000 steps | pos 3.1e-8, l63 1.8e-4, l62 1.1e-5, phi 0.0125 | none |
| `refine_phi_long.log` | refinement near the best tetrahedron | 6,000 steps | **phi = 8.6e-4** at A = 1.9986 (pos 3.2e-4, l62 2.5e-6, l63 1.4e-6) | none |
| `sharp.log` | tetrahedra approaching a wall at x = 1 (the root-row configuration) | 42 | l62 4.9e-11; phi → 2.186 (no degeneration) | none |

Controls (invalid inputs, must be able to fail): unassigned form for every row (l62 down to −6.7),
unassigned form on the wrong side (−2.2), N_σ from the references only (−3.7). All three fail, so the
tests have teeth.

Margins: star = relative slack of PROOF (★); l62 = q_σ − ((L₁+L₂)₊/M)^{2/3}; pos = 3 + 2(M/N_σ)^{1/3} − p_σ;
l63 = S₊ + S₋ + G(A); phi = Φ with the true M, N, N_σ and the best trial found. In the `pos` and
`l63` searches no trial is computed, so the l62 and phi columns of those two logs are without a trial.

Not tested numerically by me: ties in H or s (bodies with ties are skipped; the argument uses only
weak inequalities), the activity bonus, non-unique support slopes on 3D bodies (the planar test
covers the support cone), and the zero-row limit.

## 4. Suggested edits to PROOF.md and README.md before publication

1. Prop. 5.3: state the quadrature claim for vertex-nodal coefficients (wording above).
2. Theorem 9.1: copy Lemma Z's hypotheses exactly (finite T_Ω, T_b ≤ t_j, every side map, every
   minimising reference), and replace "hold trivially" for the root row by "hold because every trial
   lies in t ≤ 2.32(1 − ℓ)".
3. §11 "Compatibility": add that with zero rows a row may be treated as assignable only if it is
   certified strictly above the reference (or every minimiser is covered). The records comply.
4. §7: "a record must give Φ < 0 for the admissible choice, which is unknown, hence for every sign
   map".
5. `../thm61/README.md`: delete "Φ itself stays ≥ 0.06 because their equality cases are
   incompatible". Φ = 8.6e-4 is reached; the theorem is sharp or nearly so.
6. State the scope of (T2): finite partitions; the continuum-rank trial of the paper's §8.3 is not
   covered.

None of these changes a record or a certificate.

## 5. Replay

Run from /tmp with `OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=1`, one job at a time.
`<V>` is a Python 3 with mpmath; `<D>` is this folder. Each log starts with `cmd:` and ends with `rc=`.

```
python3 -IB <D>/rv_algebra.py                  > logs/algebra.log        # < 5 s
python3 -IB <D>/rv_planar.py 7 3000 1500       > logs/planar.log         # 30 s
<V> -IB <D>/rv_trial.py 5 60                   > logs/trial.log          # 2 s
<V> -IB <D>/rv_bodies.py 101 60 4 8 150        > logs/bodies_101.log     # 40 s
<V> -IB <D>/rv_bodies.py 202 100 5 9 150       > logs/bodies_202.log     # 90 s
<V> -IB <D>/rv_bodies.py 303 200 4 4 200       > logs/bodies_303_tet.log # 80 s
<V> -IB <D>/rv_search.py pos 41 500            > logs/search_pos.log
<V> -IB <D>/rv_search.py l63 41 500            > logs/search_l63.log
<V> -IB <D>/rv_search.py l62 42 300            > logs/search_l62.log
<V> -IB <D>/rv_search.py phi 42 300            > logs/search_phi.log
<V> -IB <D>/rv_search.py phi 43 1200           > logs/search_phi_long.log
<V> -IB <D>/rv_refine.py 3 700                 > logs/refine_phi.log
<V> -IB <D>/rv_refine.py 4 6000                > logs/refine_phi_long.log # 4.5 min
<V> -IB <D>/rv_sharp.py 9                      > logs/sharp.log
```

`refine_phi.log` and the three `bodies_*.log` were produced before the clipping box in
`rv_geom.Section` was enlarged from 10⁶ to 10¹⁵ (an assertion guards the box; the arithmetic is
exact). `bodies_101.log` was re-run afterwards and is identical apart from timings.

## 6. Files

- `REVIEW.md`: this report.
- `rv_geom.py`: own exact geometry (clipping, polygon integrals, envelopes, exact centring, section
  data, trial functional (6.11)).
- `rv_algebra.py`: exact identities and Sturm certificates.
- `rv_planar.py`: Lemma 6.3 and (6.12) on exact polygons.
- `rv_trial.py`: (6.10) against (6.11), Prop. 5.1–5.3, counterexamples for the two cautions.
- `rv_bodies.py`: end-to-end margins on exactly centred polytopes, with controls.
- `rv_search.py`, `rv_refine.py`, `rv_sharp.py`: adversarial searches.
- `logs/`: all outputs. `SHA256SUMS`: digests of every file here.
