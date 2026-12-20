# Analytic Closeout: `4+8` Meridian Semantics, Quadrature Lower Bound

**Author:** David S. Edgeley, Independent Researcher (`ORCID 0009-0005-9120-0802`)  
**Scope.** Meridian box semantics and quadrature bounds for the 4+8 case.

---

## Part I — `4+8` Meridian Box Semantics

This section establishes the exact geometric equivalence between the physical `4+8` (`T7077`) cell-slot coordinates used in the first/second calculations and the 5-dimensional closed box coordinates checked by the `z41*` meridian kernels (`z41C`/`z41D`, `z41M`/`z41N`, and our exact Rust port `rust48_s48k`).

### I.1 Physical Frame and 5-D Box Coordinates

Fix the root unit vector $e = (1, 0, 0)$ and consider a hypothetical bounded solid $K = \{X \in \mathbb{R}^3 : e \cdot X \le 1,\; q \cdot X \le 1\ \forall q\}$ with uniform volume centroid $0$, carrying a long arm $L_1, \dots, L_8$ and a short arm $S_1, \dots, S_4$ satisfying the weak blocker inequalities
$$
q_{i-1} \cdot q_i \ge \lVert q_i \rVert^2 \qquad (q_0 = e,\; \text{ties allowed}).
$$
For any pivot pair $(L_i, S_j)$, write each pole as $q = r n$ with $r = \lVert q \rVert > 0$, unit direction $n = u e + s v$ ($u = e \cdot n \in [-1, 1]$, $s = \sqrt{1 - u^2}$, $v \perp e$ a unit transverse vector; arbitrary if $s = 0$). Define:
- **Angular cosine / cotangent:** $u_i = \cos \theta_i$, $B_i = \cot \theta_i = u_i / \sqrt{1 - u_i^2}$.
- **Chebyshev envelope & normalised length:** $G_m(u) := \cos^m\!\bigl(\frac{\arccos u}{m}\bigr)$, and $a_i := r_i / G_i(u_i)$. Because $G_m$ is strictly increasing and concave on $[-1, 1]$, weak blocking forces $a_i$ to be nonincreasing along each arm: $1 \ge a_1 \ge a_2 \ge \dots \ge 0$.
- **Inter-arm azimuth:** $\gamma := v_L \cdot v_S \in [-1, 1]$.

A meridian kernel box is the closed 5-D product
$$
\mathcal{B} = [u_L^-, u_L^+] \times [a_L^-, a_L^+] \times [u_S^-, u_S^+] \times [a_S^-, a_S^+] \times [\gamma^-, \gamma^+].
$$
The encoding integers in `z41meridian` identify the chosen pivot and its remaining suffix envelope order ($9 - i$ on the long arm, $5 - j$ on the short arm):
- `j = 3`: $S_3$ ($G_2$), `j = 4`: $S_2$ ($G_3$), `j = 5`: $L_3$ ($G_6$), `j = 6`: $L_2$ ($G_7$), `j = 7`: $L_4$ ($G_5$), `j = 9`: $L_5$ ($G_4$), `j = 11`: $L_6$ ($G_3$).

### I.2 Mapping from First-Calculation Cell Coordinates $(b_L, k_L, z)$ to Box Coordinates $(d, a, v_L \cdot v_S)$

In the first calculation (`z43radius`, `a51radius`), a cell specifies:
- $b_L = \cot \theta_2^L$ (long second-pole cotangent, $b_L \ge 0$),
- $k_L = 1 / a_2^L = G_2(u_2^L) / r_2^L \ge 1$ (inverse normalised radius of $L_2$),
- $z \in [0, 1]$ (an axial-offset parameter with $2z - 1 \in [-1, 1]$).

The meridian-kernel map is
$$
d = \frac{b_L}{\sqrt{1 + b_L^2}} = \cos \theta_2^L = u_2^L, \qquad a = \frac{1}{k_L} = a_2^L, \qquad \gamma = v_L \cdot v_S \in [-1, 1].
$$

**Lemma I.1 (Monotonicity and Cell Containment, P).**
1. The function $b \mapsto \frac{b}{\sqrt{1 + b^2}}$ is strictly increasing on $[0, \infty)$ (derivative $(1 + b^2)^{-3/2} > 0$). Hence $b_L \le h \implies u_2^L \le \frac{h}{\sqrt{1 + h^2}}$.
2. The function $k \mapsto 1/k$ is strictly decreasing on $(0, \infty)$. Hence $k_L \ge k_0 \implies a_2^L \le 1/k_0$.
3. Because the meridian kernels quantify over *all* $\gamma = v_L \cdot v_S \in [-1, 1]$, any cell value of $z$ (with $2z - 1 \in [-1, 1]$) is enclosed automatically without relying on $z$.

### I.3 Exact Verification of the Two Hole Sets

1. **`z43radius` (`L2S2`, 5,400 first-calculation cell-slots):**  
   Missing cells at `K[14..16]` satisfy $b_L \le 0.30$ and $k_L \ge 1.165$. By Lemma I.1, taking any outward upper rational bounds $c \ge 0.30/\sqrt{1 + 0.30^2}$ and $a \ge 1000/1165$ encloses every missing cell. The kernel box `(300, 1165, 0)` therefore validly excludes all 5,400 slots (`z41M`: 4,299 nodes; `z41N`: 4,461 nodes; verified in `lf48b` and exact Rust `rust48_s48k`).

2. **`a51radius` (`L2S3`, 97 A51 slots + 15 H23 cells beyond `K[14]`):**  
   Every entry lies in $0.10 \le b_L \le 0.20$ and $k_L \ge 1.165$.
   - Upper bound on $u_2^L$ and $a_2^L$ follows directly from Lemma I.1.
   - Lower bound $u_2^L \ge 0.10$ holds because the initial meridian test excludes smaller $u_2^L$ (and in fact widening $u_2^L$ down to $0$ still closes both `z41M` and `z41N` as verified in `lf48b/logs/m41_explore.log`).
   - Short-arm coordinate $d_3^S \in [-0.076, 0.80]$ encloses all short cells since the largest short cotangent is $0.6$ and $0.6/\sqrt{1 + 0.6^2} \approx 0.5145 < 0.80$.
   - The box closes in 37 nodes (`z41M`) and 43 nodes (`z41N`).

### I.4 Soundness of Pre-Integral Tests and Ball Factor $\kappa$

- **Axial support:** Since $L_1, \dots, L_{i-1}$ have nonnegative axial projection, some pole at or after $L_i$ must supply support $\ge 1/3$ toward $-e$. Thus any box with $3 r_L^+ G_{9-i}(-u_L^-) < 1$ strictly is impossible.
- **Ball diameter factor $\kappa$:** Every predecessor $L_1, \dots, L_{i-1}$ (or $S_1, \dots, S_{j-1}$) lies inside the closed ball of diameter $[0, \kappa e]$ because $r / u$ is bounded above by $G_2(u)/u \le 1.125$ ($u \ge 0.8$), $G_3(u)/u \le 1.17$ ($u \ge 0.8$), and $(3/2) G_m(2/3) \le 1.25, 1.335, 1.374$ for $m = 2, 3, 4$ (`COMMON_meridian48.md` §3.2).
- **Exact meaning of an exclusion:** Every leaf of a `z41*` cover either (i) fails axial/radius feasibility over the closed box, (ii) strictly satisfies $N_{\text{lo}} > 8 M_{\text{up}}$ on the meridian plane (contradicting centroid $0$), or (iii) strictly fails the 3-D volume first-moment test. Because every rounding is outward and every inequality is strict (`the weak convention`), boundary points cannot survive.

**Verdict for Part I:** **P + E** (the `A` flag on "meaning of the box coordinates" in `lf48b` Table C1a/C1b is discharged by Lemma I.1 + the verified coordinate bounds above; fully aligned with `lf48s/{PROOF.md, sem48s.py, ablate48s.py}` (`S48l`, **P + E**) and `lf48s_verify/verify_lf48s.py`).

---

## Part II — `4+8` Transport-Integral Quadrature Lower Bound (`lf48b` Item Q)

This section provides the self-contained proof that the discrete vertex/edge quadrature used by the `4+8` ledgers (`z43integral.md`, `a43domain.md`, `z43weights.py`) is a rigorous **lower bound** on the continuous transport integral of Theorem 6.1 / Lemma 6.2.

### II.1 Domain, Exact Triangle Mass, and Cell Weights

Fix a trial sign and its finite closed domain
$$
D := \{(t, \ell) : t \ge 0,\; \ell \ge 0,\; t \le T(1 - \ell),\; a_j + d_j t - c_j \ell \ge 0\ \forall j\},
$$
partitioned into convex polygonal cells (each triangulated with exact homogeneous integer vertices) representing the minimiser region of each rational trial row.

**Lemma II.1 (Exact Triangle Moment, P).** *For any triangle $\triangle$ with vertices $(t_1, \ell_1), (t_2, \ell_2), (t_3, \ell_3)$ and positive oriented double area $D_2 = |(t_2 - t_1)(\ell_3 - \ell_1) - (t_3 - t_1)(\ell_2 - \ell_1)| > 0$,*
$$
24 \int_{\triangle} t \ell \, dt\, d\ell = D_2 \Bigl[(t_1 + t_2 + t_3)(\ell_1 + \ell_2 + \ell_3) + t_1 \ell_1 + t_2 \ell_2 + t_3 \ell_3\Bigr].
$$
*Proof.* Map the standard simplex $\Sigma_2 = \{(\alpha, \beta) : \alpha, \beta \ge 0,\; \alpha + \beta \le 1\}$ affinely onto $\triangle$ via $(t, \ell) = \sum_{r=1}^3 \lambda_r (t_r, \ell_r)$ with Jacobian $D_2$. Using the Dirichlet integrals $\int_{\Sigma_2} \lambda_r^2 = 1/12$ and $\int_{\Sigma_2} \lambda_r \lambda_s = 1/24$ ($r \neq s$),
$$
24 \int_{\triangle} t \ell \, dt\, d\ell = D_2 \left( 2 \sum_{r=1}^3 t_r \ell_r + \sum_{r \neq s} t_r \ell_s \right) = D_2 \left[ \Bigl(\sum_r t_r\Bigr)\Bigl(\sum_s \ell_s\Bigr) + \sum_r t_r \ell_r \right]. \quad \square
$$
The weight generator checks that the sum of cell masses equals the exact mass of $D$ (no omitted or overlapping area).

### II.2 Weight Function and Strict Positivity of Jumps

For a cell with cumulative mass increasing from $p$ to $q$ ($0 \le p < q$) under the chosen fibre-monotone arm ordering, the exact cell weight from the integration-by-parts form of Lemma 6.2 (`thm61` Prop. 5.3) is
$$
\bar{w}(p, q) := \frac{q^{3/2} - p^{3/2}}{q - p} = \frac{1}{q - p} \int_p^q \frac{3}{2} u^{1/2} \, du,
$$
with exterior boundary weight $\frac{3}{2}\sqrt{R}$ (where $R$ is total domain mass). Because $u \mapsto \frac{3}{2} u^{1/2}$ is strictly increasing on $[0, \infty)$:
1. If cell $C_{\text{above}}$ follows cell $C_{\text{below}}$ along any non-vertical shared edge segment $[p_1, q_1] \prec [p_2, q_2]$ (with $p_1 < q_1 \le p_2 < q_2$), the **jump weight**
   $$
   \Delta w := \bar{w}(p_2, q_2) - \bar{w}(p_1, q_1) > 0
   $$
   is **strictly positive**.
2. Every non-vertical edge segment is subdivided at all coinciding endpoints so that each subsegment separates *exactly* one lower and one upper adjacent cell (including the virtual exterior cell at the upper boundary), and $2^{-100}$-resolution outward square-root intervals verify $\Delta w > 0$ strictly on every subsegment.

### II.3 Sub-Triangle, Edge, and Axis Quadrature Lower Bounds

From the integration-by-parts form of Lemma 6.2 (`thm61` Prop. 5.1/5.3, `arms.tex:327-349`, `lf48s/PROOF.md` §3.1), the continuous transport functional is
$$
L_i = \sum_c \bar{w}_c \int_c 24\, t\, f(t, \ell)\, dt\, d\ell \;+\; \sum_E \Delta w_E \int_E 24\, t\ell\, f(t, \ell)\, dt.
$$
Note carefully the distinction between the two measures: cell *mass* uses $\int_c 24\, t\ell\, dt\, d\ell$ (Lemma II.1), whereas the integrated-by-parts *interior* measure is $24\, t\, dt\, d\ell$ and the *non-vertical jump edge* measure is $24\, t\ell\, dt$.

**Proposition II.2 (Concave-Minimum Quadrature Inequality, P + E).** *Let $f(t, \ell) = \min_{\alpha} f_\alpha(t, \ell)$ be a pointwise minimum of affine functions on $D$. Because every weight $\bar{w}_c > 0$, $\Delta w_E > 0$, and $t, \ell \ge 0$ on $D$, replacing $f$ by its vertex linear interpolant $\hat{f} = \sum_i \lambda_i f(v_i) \le f$ (valid by concavity of $f$) yields a rigorous lower bound with exact Dirichlet vertex weights:*
1. **Sub-triangle interior (`lattice`, `tmp/z43weights.py:142-156`):** *On any sub-triangle $\tau \subseteq c$ with vertices $(t_1, \ell_1), (t_2, \ell_2), (t_3, \ell_3)$ and positive double area $D_2 > 0$, using $\int_{\Sigma_2} \lambda_i^2 = 1/12$ and $\int_{\Sigma_2} \lambda_i \lambda_j = 1/24$ ($i \ne j$),*
   $$
   24 \int_{\tau} t\, \lambda_i\, dt\, d\ell = 24 D_2 \Bigl(\frac{t_i}{12} + \sum_{j \ne i} \frac{t_j}{24}\Bigr) = D_2 \bigl(t_1 + t_2 + t_3 + t_i\bigr) > 0,
   $$
   *matching `det * (x + t)` at denominator $r^3$ (extended to $r^4$ in `put` at lines 197–207 via `r - y`, `x`, `y`).*
2. **Non-vertical jump edge subsegment (`edge`, `tmp/z43weights.py:158-168`, $n = 34$ subsegments):** *Along an edge subsegment from $(t_0, \ell_0)$ to $(t_1, \ell_1)$ with $\Delta t = t_1 - t_0 > 0$, parameterising $(t(s), \ell(s)) = (1 - s)(t_0, \ell_0) + s(t_1, \ell_1)$ ($s \in [0, 1]$) and using $\int_0^1 (1 - s)^3 = 1/4$, $\int_0^1 (1 - s)^2 s = \int_0^1 (1 - s) s^2 = 1/12$,*
   $$
   24 \int_{E_{\text{sub}}} t\ell\, \lambda_i\, dt = \Delta t \bigl(6 t_i \ell_i + 2 t_i \ell_{1-i} + 2 t_{1-i} \ell_i + 2 t_{1-i} \ell_{1-i}\bigr) = \Delta t \bigl[4 t_i \ell_i + 2(t_0 + t_1)(\ell_0 + \ell_1)\bigr] \quad (i \in \{0, 1\}),
   $$
   *matching `(t - l)*(4*x*y + 2*(x + X)*(y + Y))` and `(t - l)*(4*X*Y + 2*(x + X)*(y + Y))` identically.*
3. **Axial integral (`axis`, `tmp/z43weights.py:180-188`, $n = 96$ segments):** *On $[t_0, t_1]$ of length $\Delta t = t_1 - t_0 > 0$,*
   $$
   12 \int_{t_0}^{t_1} t^2 \lambda_i\, dt = \Delta t \bigl(3 t_i^2 + 2 t_i t_{1-i} + t_{1-i}^2\bigr) = \Delta t \bigl[2 t_i^2 + (t_0 + t_1)^2\bigr],
   $$
   *matching `a*(2*x*x + (2*x + j*a)**2)` identically.*
4. **Vector splitting & outward rounding (`put`/`chunk`/`emit`, `tmp/z43weights.py:170-214`):** Writing each row as $h(1 - \ell) + d t + g \ell$ with $h > 0, g \ge 0$, intermediate values accumulate at scale `extra = 2^30` with outward rounding `(floor, floor, ceil, floor)` on $(w(1 - \ell),\, w t,\, w t,\, w \ell)$ (`put` lines 204–207 and `chunk` line 213), and the sign of $d$ selects column 2 ($d \ge 0$) or column 3 ($d < 0$). Splitting any large nonnegative weight vector into nonnegative summands (`emit` lines 170–179) is sound by superadditivity of $\min$: $\min_\alpha \sum_k v_{k, \alpha} \ge \sum_k \min_\alpha v_{k, \alpha}$.
5. **Reference-row handling (`a43domain.md`):** Using identical multilinear interpolation weights $\lambda_\alpha$ on a cell to bound both $I/k \ge \sum \lambda_\alpha h_\alpha$ and $(I - H_*)/k \ge \sum \lambda_\alpha g_\alpha$ ($g_\alpha \ge 0$), any positive-weight corner with $g_\alpha > 0$ certifies $I > H_*$ strictly (so the row cannot be the minimum-intercept reference $H_*$ and may be omitted when unassigned on the axial side, and rewritten as $(1 - \ell)I - v t + \ell(I - H_*)$ on the mixed side).

**Read-only code verification (`the archive policy`) & independent Green check:** All three Dirichlet vertex formulas above were verified verbatim against in-memory text-only inspection of `tmp/z43weights.py:142-214` inside `proof-data.zip` (never extracted or executed) and independently checked against a Green's-theorem integrator on 2,000 random rational cases each in `lf48s/quad48s.py` (`Q1`–`Q6`, plus failing negative controls `N1`–`N4`; `lf48s/PROOF.md` §3).

**Verdict for Part II:** **P + E (CLOSED)** — the flagged triangle/edge/axis Dirichlet coefficient check is resolved and verified identically against both `tmp/z43weights.py:142-214` (read-only) and `lf48s/quad48s.py` (`Q1`–`Q6`).
