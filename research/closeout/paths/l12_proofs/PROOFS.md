# Complete Analytic Proofs for the Twelve-Label Lower Bound (`L12b`)

> **Scope and status.** This document provides self-contained, referee-ready analytic proofs (label **P**, with §§5–6 and §3.4's reader-bound specification labeled **P modulo reader correspondence** where correctness rests on prose matching the verified cleanroom/programme code) for the analytic steps required by the twelve-label lower bound (`13 <= F_min`), together with full expansions of the compressed centroid lemmas and a complete weak-comparison / boundary-tie soundness audit (`L12e` consistency). [verify_l12_proofs.py](verify_l12_proofs.py) independently checks in exact zero-float rational/integer arithmetic (label **E**): all analytic identities of §§1–4 (including `257` sampled tangent bins per degree `k = 2..16` across both readers), concrete centered-simplex and centered-bipyramid witnesses, tridiagonal energy tables, `cuts`/`matches`/`cannot_mark`/`old_caps`/Claim 5.1/moving-root constants, `T2551`/`T2743`/`T2923` constants and slice budgets, both independent `4,766`/`12,486` tree enumerations and the full `4,766`-tree dispatch table, pre-order binary stream leaf counts from the certificate files (`spines`, `extra`, `forks`, `lower`, `split38`, patched `smallnorm`, `central/proof6.txt`), `12` genuine mathematical/reader/data mutation controls, and consistency with the recorded full-replay logs (`programme/logs/{primary,audit,rounding}.txt`). Exhaustive leaf-by-leaf replay of the `4,766` trees and `8,192`-bin tangent tables are executed by `export/papers/thirteen-faces/run.py --full` and `programme/rounding.py` (not re-executed inside `verify_l12_proofs.py`). No repository path is cited as a proof; repository locations appear only in the auditing cross-reference table in Section 8.
>
> The conditional thirteen-facet hypotheses are outside this lemma.

---

## 0. Conventions and Standing Hypotheses

Let $K \subset \mathbb{R}^3$ be a bounded convex polytope with non-empty interior and uniform volume density. Each maximal facet is counted once. The *foot* of the centroid on a facet plane is the orthogonal projection of the volume centroid of $K$ onto that plane.

- **Stability convention (boundary contact unstable).** A facet is *stable* if the foot lies in the *relative interior* of the facet. A foot on the relative boundary of a facet makes that facet *unstable*. No restriction is placed on the number or stability of vertices, and no nondegeneracy hypothesis is assumed.
- **Polar normalization.** Translate the centroid of $K$ to the origin $0 \in \operatorname{int} K$. Write the distinct facet inequalities of $K$ as $a_i \cdot X \le 1$ ($i = 0, \dots, F-1$), with distinct nonzero vectors $a_i \in \mathbb{R}^3$. Set
  $$
  P := K^\circ = \operatorname{conv}\{a_0, \dots, a_{F-1}\}, \qquad G(X) := \max_{0 \le i < F} a_i \cdot X.
  $$
  Then $0 \in \operatorname{int} P$, $K = \{X \in \mathbb{R}^3 : G(X) \le 1\}$, and $G$ is positively homogeneous of degree $1$, convex, and comparable to the Euclidean norm (there exist $0 < c_1 \le c_2$ with $c_1 \lVert X \rVert \le G(X) \le c_2 \lVert X \rVert$ for all $X \in \mathbb{R}^3$).
- **Exactness conventions.** Throughout, $\lVert \cdot \rVert$ denotes the Euclidean norm, $(s)_+ := \max(s, 0)$, $\mathbb{E}$ denotes expectation under the uniform probability measure on $K$, and $\mathbb{E}_i$ denotes expectation under the uniform area measure on facet $F_i$. Every test derived below is *weak*: equality never refutes a polytope, and contradiction requires a *strict* violation after outward rounding.

---

## 1. Weak Blockers, Rooted Trees, and Padding

### Lemma 1.1 (Weak blockers and rooted tree)
The foot on facet $i$ is $f_i = a_i / \lVert a_i \rVert^2$. If facet $i$ is unstable, there exists a facet index $j \ne i$ such that
$$
a_i \cdot a_j \ge \lVert a_i \rVert^2. \tag{1.1}
$$
Moreover, (1.1) implies $\lVert a_j \rVert > \lVert a_i \rVert$ strictly, and equivalently $\lVert a_i - a_j/2 \rVert \le \lVert a_j \rVert/2$ (i.e., $a_i$ lies in the closed ball with diameter $[0, a_j]$).

*Proof.* Since $a_i \cdot f_i = 1$, the foot $f_i$ lies on the plane $H_i = \{X : a_i \cdot X = 1\}$. If $f_i \notin K$, then $G(f_i) > 1$, so $a_j \cdot f_i > 1$ for some $j \ne i$, giving $a_i \cdot a_j > \lVert a_i \rVert^2$. If $f_i \in K$, instability means $f_i$ lies on the relative boundary of $F_i = K \cap H_i$. Because $K$ is the intersection of the closed half-spaces $\{a_k \cdot X \le 1\}$, any point of $F_i$ satisfying $a_k \cdot f_i < 1$ for all $k \ne i$ has an open ball around it in which all other constraints hold strictly, so its intersection with $H_i$ is an open disc contained in $F_i$, contradicting $f_i \in \operatorname{relbd}(F_i)$. Hence some $j \ne i$ satisfies $a_j \cdot f_i = 1$, giving $a_i \cdot a_j = \lVert a_i \rVert^2$.

By Cauchy–Schwarz, $\lVert a_i \rVert^2 \le a_i \cdot a_j \le \lVert a_i \rVert \lVert a_j \rVert$, so $\lVert a_j \rVert \ge \lVert a_i \rVert$ (since $a_i \ne 0$). Equality $\lVert a_j \rVert = \lVert a_i \rVert$ forces $a_i \cdot a_j = \lVert a_i \rVert \lVert a_j \rVert$ and hence $a_j$ to be a positive scalar multiple of $a_i$ of equal norm, i.e., $a_j = a_i$, contradicting distinctness of facets. Finally,
$$
\lVert a_i - a_j/2 \rVert^2 - \lVert a_j/2 \rVert^2 = \lVert a_i \rVert^2 - a_i \cdot a_j \le 0,
$$
so (1.1) is equivalent to membership in the closed diameter ball $[0, a_j]$. $\square$

*Consequence.* Any row of maximal Euclidean norm has no weak blocker and is therefore stable. If $K$ has *exactly one* stable facet, label it $a_0$ (the *root*), and pick one weak blocker $p(i) \ne i$ as the *parent* of each $i \in \{1, \dots, F-1\}$. Because $\lVert a_{p(i)} \rVert > \lVert a_i \rVert$ strictly at every step, the directed graph $i \to p(i)$ is acyclic and hence forms a rooted tree on $F$ labels rooted at $0$. By a uniform positive dilation of $K$ (which scales all $a_i$ by a common positive constant and leaves the centroid at $0$, stability, and (1.1) invariant), normalize $\lVert a_0 \rVert = 1$ and write $e := a_0$. No canonical rule for choosing $p(i)$ among tied blockers is required.

### Lemma 1.2 (Padding to twelve labels; no truncation)
Every bounded full-dimensional polytope $K \subset \mathbb{R}^3$ has $F \ge 4$. If $4 \le F < 12$, adjoin $12 - F$ distinct redundant rows $t_m e$ with $0 < t_1 < \dots < t_{12-F} < 1$, assigning each the root $0$ as parent. Then:
1. Every adjoined row satisfies the weak blocker inequality (1.1) with parent $e$, and has strictly smaller norm than $e$.
2. The polytope $K$, its polar $P$, the gauge $G$, and the volume centroid $0$ are completely unchanged.
3. In every moment identity (Section 2.3), each adjoined row receives weight $\zeta_m = 0$, while in every combinatorial multiplicity test it is counted as a label (leaf of the root).

*Proof.* (1) $(t_m e) \cdot e = t_m > t_m^2 = \lVert t_m e \rVert^2$ since $0 < t_m < 1$ and $\lVert e \rVert = 1$. (2) Because $0 \in P$ and $e \in P$, convexity gives $t_m e = (1 - t_m)0 + t_m e \in P$, so $\operatorname{conv}(\{a_i\} \cup \{t_m e\}) = P$; equivalently, $e \cdot X \le 1$ implies $(t_m e) \cdot X \le t_m < 1$ for all $X \in K$, leaving $K$, $G$, and the centroid unchanged. (3) The divergence identities of Section 2.3 integrate only over the genuine facets of $K$; adjoining zero weights preserves both $\sum \zeta_i a_i = -a$ and $\sum \zeta_i \le 3$. Every geometric bound derived from (1.1) uses only the vectors and edge inequalities, never positive facet area. $\square$

*Remark (no vertex truncation).* Unlike older routes that attempt to raise $F$ by truncating a vertex, padding by $t_m e$ never alters $K$ or its centroid. Vertex truncation shifts the centroid and can destroy weak blocker inequalities (where $a_i \cdot a_j = \lVert a_i \rVert^2$); it is **not used anywhere** in this proof.

*Sufficiency of twelve-label trees.* By Lemmas 1.1 and 1.2, any hypothetical $K$ with $F \le 12$ facets and exactly one stable facet produces a rooted tree on exactly $12$ labels satisfying (1.1) with $\lVert a_0 \rVert = 1$ (and if $F < 12$, the tree has at least one root leaf). Excluding all $4{,}766$ unlabelled rooted trees on $12$ labels therefore implies $F_{\min} \ge 13$ directly for all $F \le 12$. Note that the three terminal trees `T2551`, `T2743`, and `T2923` have no root leaf, so all $F < 12$ cases are already eliminated by the first-stage tests.

---

## 2. Three Analytic Inequalities for Centred Convex Bodies

Throughout this section, $K \subset \mathbb{R}^d$ ($d \in \{2, 3\}$) is a compact convex body with non-empty interior and volume centroid $0$. For Section 2.3 we specialize to $d = 3$ and polytopal $K = \{X : a_i \cdot X \le 1\}$.

### 2.1 Axial contraction (`-K/d ⊆ K`, `-P/d ⊆ P`)

#### Lemma 2.1 (Minkowski–Radon contraction)
If $K \subset \mathbb{R}^d$ is a compact convex body with centroid $0$, then $-\frac{1}{d} K \subseteq K$. For $d = 3$, this gives $-K/3 \subseteq K$, $-P/3 \subseteq P$, and for every unit vector $e \in \mathbb{R}^3$,
$$
\max_{0 \le i < F} a_i \cdot (-e) \ge \frac{1}{3}. \tag{2.1}
$$
Moreover, for any $a \in P$, the vector $-a/3$ belongs to $P$ and therefore yields a valid lower bound $G(W) \ge (-a/3) \cdot W$ for every $W \in \mathbb{R}^3$.

*Proof.* Let $\ell : \mathbb{R}^d \to \mathbb{R}$ be any nonzero linear functional, and set $M := \max_{x \in K} \ell(x)$ and $m := -\min_{x \in K} \ell(x)$. Since $0 \in \operatorname{int} K$, we have $M > 0$ and $m > 0$. Define the affine height
$$
h(x) := \frac{\ell(x) + m}{M + m} \in [0, 1].
$$
Choose a maximizer $x_* \in K$ with $\ell(x_*) = M$, so $h(x_*) = 1$. For any $t \in [0, 1]$, consider the homothety $\Phi_t(x) := t x_* + (1 - t) x$. By convexity of $K$, $\Phi_t(K) \subseteq K$; by affinity of $h$, $h(\Phi_t(x)) = t + (1 - t) h(x) \ge t$ for all $x \in K$. Thus $\Phi_t(K) \subseteq \{x \in K : h(x) \ge t\}$. Since $\Phi_t$ scales $d$-dimensional volume by $(1 - t)^d$,
$$
\Pr(h(X) \ge t) = \frac{\operatorname{vol}_d\{x \in K : h(x) \ge t\}}{\operatorname{vol}_d K} \ge (1 - t)^d.
$$
By the layer-cake formula (Tonelli's theorem) and the centroid hypothesis $\mathbb{E}[\ell(X)] = 0$,
$$
\frac{m}{M + m} = \mathbb{E}[h(X)] = \int_0^1 \Pr(h(X) \ge t)\,dt \ge \int_0^1 (1 - t)^d\,dt = \frac{1}{d + 1}.
$$
Rearranging gives $(d + 1)m \ge M + m$, i.e., $M \le d m$. Replacing $\ell$ by $-\ell$ swaps $M$ and $m$ and yields $m \le d M$. Hence, for every $x \in K$ and every nonzero linear functional $\ell$,
$$
\ell\!\left(-\frac{x}{d}\right) = -\frac{\ell(x)}{d} \le \frac{m}{d} \le M = \max_{y \in K} \ell(y).
$$
By the Hahn–Banach separating hyperplane theorem (since $K$ is compact and convex), $-\frac{1}{d} x \in K$ for all $x \in K$, i.e., $-\frac{1}{d} K \subseteq K$.

For $d = 3$, taking polars reverses inclusions and satisfies $(-K/3)^\circ = -3 K^\circ$, so $P = K^\circ \subseteq -3 K^\circ = -3 P$, i.e., $-P/3 \subseteq P$. For any unit vector $e$, since $e \in P$ we have $-e/3 \in P = \operatorname{conv}\{a_i\}$, so
$$
\max_{0 \le i < F} a_i \cdot (-e) = \max_{p \in P} p \cdot (-e) \ge \left(-\frac{e}{3}\right) \cdot (-e) = \frac{1}{3}.
$$
Similarly, for any $a \in P$, $-a/3 \in P$ gives $G(W) = \max_{p \in P} p \cdot W \ge (-a/3) \cdot W$. $\square$

*Terminology.* A row $a_i$ with $a_i \cdot (-e) \ge 1/3$ is called a *mark*. Equality $a_i \cdot (-e) = 1/3$ counts as a mark; excluding a row requires strict inequality $< 1/3$. (The contraction $-\frac{1}{d} K \subseteq K$ is classical; see Bonnesen–Fenchel, *Theorie der konvexen Körper*, §34.)

---

### 2.2 Convexity of fibre integrals

#### Lemma 2.2 (Inverse-power fibre-integral convexity)
Let $\Omega \subset \mathbb{R}^d \times \mathbb{R}^n$ be open and convex, let $f : \Omega \to (0, \infty)$ be convex, and let $k > d$. For $z$ in the open convex projection $\Pi(\Omega) := \{z \in \mathbb{R}^n : \Omega_z \ne \emptyset\}$ (where $\Omega_z := \{x \in \mathbb{R}^d : (x, z) \in \Omega\}$), define
$$
I(z) := \int_{\Omega_z} f(x, z)^{-k}\,dx,
$$
and assume $I(z) < \infty$ for all $z \in \Pi(\Omega)$. Then $I(z)^{-1/(k-d)}$ is convex on $\Pi(\Omega)$.

*Proof.* First assume $d = 1$ (so $k > 1$). For each $z \in \Pi(\Omega)$, the fibre $\Omega_z$ is a non-empty open interval $(u_z, v_z) \subseteq \mathbb{R}$ (possibly unbounded), and $f(\cdot, z)$ is positive and convex, hence continuous on $(u_z, v_z)$. Therefore $f(\cdot, z)^{-k}$ is strictly positive and continuous on $(u_z, v_z)$, and $0 < I(z) < \infty$.

Fix $z_0, z_1 \in \Pi(\Omega)$ and $a, b \ge 0$ with $a + b = 1$, and put $z := a z_0 + b z_1 \in \Pi(\Omega)$. Write $f_s(x) := f(x, z_s)$ and $I_s := I(z_s)$ for $s \in \{0, 1\}$, and set $\lambda := I_1 / I_0 > 0$. Define the cumulative distribution functions
$$
\Phi_s(x) := \frac{1}{I_s} \int_{u_{z_s}}^x f_s(t)^{-k}\,dt \qquad (x \in \Omega_{z_s},\; s \in \{0, 1\}).
$$
Each $\Phi_s : \Omega_{z_s} \to (0, 1)$ is a strictly increasing $C^1$ bijection with $\Phi_s'(x) = I_s^{-1} f_s(x)^{-k} > 0$. Hence the quantile transport map $T := \Phi_1^{-1} \circ \Phi_0 : \Omega_{z_0} \to \Omega_{z_1}$ is a strictly increasing $C^1$ bijection satisfying $\Phi_1(T(x)) = \Phi_0(x)$. Differentiating gives
$$
\frac{f_1(T(x))^{-k}}{I_1}\,T'(x) = \frac{f_0(x)^{-k}}{I_0} \implies T'(x) = \lambda\,q(x)^k, \qquad q(x) := \frac{f_1(T(x))}{f_0(x)} > 0.
$$
Now define $m(x) := a x + b T(x)$ for $x \in \Omega_{z_0}$. Because $\Omega$ is convex and $(x, z_0), (T(x), z_1) \in \Omega$, we have $(m(x), z) \in \Omega$, so $m(\Omega_{z_0}) \subseteq \Omega_z$. Moreover, $m$ is $C^1$ and strictly increasing with $m'(x) = a + b T'(x) = a + b \lambda q(x)^k > 0$. By convexity of $f$,
$$
f(m(x), z) = f(a x + b T(x), a z_0 + b z_1) \le a f_0(x) + b f_1(T(x)) = f_0(x)\,(a + b q(x)).
$$
Note that if $\Omega_{z_0}$ or $\Omega_{z_1}$ is unbounded, $m : \Omega_{z_0} \to m(\Omega_{z_0}) \subseteq \Omega_z$ is still a $C^1$ diffeomorphism onto an open subinterval of $\Omega_z$ (equivalently, apply the change-of-variables formula on every compact subinterval $[\alpha, \beta] \subset \Omega_{z_0}$ and take the monotone limit as $\alpha \downarrow u_{z_0}, \beta \uparrow v_{z_0}$). Substituting $y = m(x)$ yields
$$
I(z) = \int_{\Omega_z} f(y, z)^{-k}\,dy \ge \int_{m(\Omega_{z_0})} f(y, z)^{-k}\,dy = \int_{\Omega_{z_0}} f(m(x), z)^{-k} m'(x)\,dx \ge \int_{\Omega_{z_0}} f_0(x)^{-k}\,\frac{a + b \lambda q(x)^k}{(a + b q(x))^k}\,dx.
$$
Apply Hölder's inequality for two-term sums with conjugate exponents $p = k$ and $p' = k/(k - 1)$ (so $\frac{1}{p} + \frac{1}{p'} = 1$):
$$
a + b q = a^{1/k} \cdot a^{(k-1)/k} + \bigl((b \lambda)^{1/k} q\bigr) \cdot \bigl(b^{(k-1)/k} \lambda^{-1/k}\bigr)
\le \bigl(a + b \lambda q^k\bigr)^{1/k} \bigl(a + b \lambda^{-1/(k-1)}\bigr)^{(k-1)/k}.
$$
(Verify the second factor: $(a^{(k-1)/k})^{k/(k-1)} + (b^{(k-1)/k} \lambda^{-1/k})^{k/(k-1)} = a + b \lambda^{-1/(k-1)}$.) Raising both sides to the power $k$ and rearranging gives the pointwise bound
$$
\frac{a + b \lambda q(x)^k}{(a + b q(x))^k} \ge \bigl(a + b \lambda^{-1/(k-1)}\bigr)^{1-k}.
$$
Integrating against $f_0(x)^{-k}\,dx$ over $\Omega_{z_0}$ gives
$$
I(z) \ge I_0\,\bigl(a + b (I_0 / I_1)^{1/(k-1)}\bigr)^{1-k} = \bigl(a I_0^{-1/(k-1)} + b I_1^{-1/(k-1)}\bigr)^{1-k}.
$$
Raising both sides to the negative power $-1/(k - 1) < 0$ reverses the inequality:
$$
I(z)^{-1/(k-1)} \le a I_0^{-1/(k-1)} + b I_1^{-1/(k-1)}.
$$
This proves the case $d = 1$.

For general $d \ge 2$ with $k > d$, assume that each successive $1$-dimensional inner fibre integral is finite pointwise on its projection (as holds explicitly in our applications in Sections 2.3 and 2.4), and proceed by induction on $d$. Write $x = (x_1, x') \in \mathbb{R} \times \mathbb{R}^{d-1}$, and let $\Pi'(\Omega) \subset \mathbb{R}^{d-1} \times \mathbb{R}^n$ be the open convex projection onto $(x', z)$. For each $(x', z) \in \Pi'(\Omega)$, let $I_1(x', z) := \int_{\Omega_{(x', z)}} f(x_1, x', z)^{-k}\,dx_1 < \infty$. By the $d = 1$ case, $g(x', z) := I_1(x', z)^{-1/(k-1)} > 0$ is convex on $\Pi'(\Omega)$. By Tonelli's theorem, $I(z) = \int_{\Pi'(\Omega)_z} g(x', z)^{-(k-1)}\,dx'$; since $k - 1 > d - 1$, the induction hypothesis gives convexity of $I(z)^{-1/((k-1)-(d-1))} = I(z)^{-1/(k-d)}$. $\square$

*(This is the power-convexity specialization of the Borell / Brascamp–Lieb theorem; see Borell 1975 and Brascamp–Lieb 1976.)*

---

### 2.3 Weights of squared slack (the slot proposition)

#### Proposition 2.3 (Slots)
Let $K = \{X \in \mathbb{R}^3 : a_i \cdot X \le 1,\; i = 0, \dots, F-1\}$ be a bounded convex polytope with centroid $0$, and let $P = \operatorname{conv}\{a_i\}$. For every $a \in P \setminus \{0\}$ (including any genuine facet row or any padded row $t e$ with $0 < t < 1$), there exist real numbers $\zeta_0, \dots, \zeta_{F-1} \in [0, 1]$, one for each genuine facet $i$, such that
$$
\sum_{i=0}^{F-1} \zeta_i \le 3 \qquad \text{and} \qquad \sum_{i=0}^{F-1} \zeta_i a_i = -a. \tag{2.2}
$$
Consequently, for every test vector $W \in \mathbb{R}^3$,
$$
-a \cdot W \le \text{sum of the three largest values among } (a_0 \cdot W)_+, \dots, (a_{F-1} \cdot W)_+, \tag{2.3}
$$
charging distinct slots even when scores tie (and allowing padded labels as additional slots with weight $0$ only preserves (2.3)).

*Proof.* Set $u(X) := 1 - a \cdot X$. Since $a \in P$, we have $u \ge 0$ on $K$; since $a \ne 0$ and $K$ has non-empty interior, $u > 0$ on $\operatorname{int} K$. Since $\mathbb{E}[X] = 0$, $\mathbb{E}[u] = 1$.

**Step 1: Divergence identities.** For each genuine facet $F_i$ with area $A_i > 0$ and outer unit normal $\nu_i = a_i / \lVert a_i \rVert$, the perpendicular distance from $0$ to the plane of $F_i$ is $1 / \lVert a_i \rVert$. Thus the pyramid (cone) from $0$ over $F_i$ has volume $V_i = \frac{1}{3} A_i / \lVert a_i \rVert$. Writing $H_i := V_i / \operatorname{vol} K$, we have $\sum_i H_i = 1$ and
$$
\frac{A_i}{\lVert a_i \rVert \operatorname{vol} K} = 3 H_i. \tag{2.4}
$$
Define $\zeta_i := \frac{3}{2} H_i \mathbb{E}_i[u^2] \ge 0$. For any constant vector $c \in \mathbb{R}^3$, $\nabla \cdot (c u^2) = -2 (c \cdot a) u$. Applying the divergence theorem on $K$ and dividing by $\operatorname{vol} K$ gives
$$
-2 (c \cdot a) \mathbb{E}[u] = \frac{1}{\operatorname{vol} K} \sum_{i=0}^{F-1} (c \cdot \nu_i) \int_{F_i} u^2\,dA = \sum_{i=0}^{F-1} (c \cdot a_i) \frac{A_i}{\lVert a_i \rVert \operatorname{vol} K} \mathbb{E}_i[u^2] = 2 \sum_{i=0}^{F-1} \zeta_i (c \cdot a_i).
$$
Since $\mathbb{E}[u] = 1$ and $c \in \mathbb{R}^3$ is arbitrary, $\sum_i \zeta_i a_i = -a$. Next, for the vector field $X u^2$, notice $X \cdot a = 1 - u$, so
$$
\nabla \cdot (X u^2) = 3 u^2 + X \cdot (-2 u a) = 3 u^2 - 2 u (1 - u) = 5 u^2 - 2 u.
$$
On facet $F_i$, $X \cdot \nu_i = (a_i \cdot X) / \lVert a_i \rVert = 1 / \lVert a_i \rVert$. Applying the divergence theorem and dividing by $\operatorname{vol} K$ gives
$$
5 \mathbb{E}[u^2] - 2 = \sum_{i=0}^{F-1} \frac{A_i}{\lVert a_i \rVert \operatorname{vol} K} \mathbb{E}_i[u^2] = 3 \sum_{i=0}^{F-1} H_i \mathbb{E}_i[u^2] = 2 \sum_{i=0}^{F-1} \zeta_i. \tag{2.5}
$$
*(Note: the same calculation applied to $c u$ and $X u$ gives the linear-slack weights $w_i := H_i \mathbb{E}_i[u]$ with $\sum w_i = 1$ and $3 \sum w_i a_i = -a$, recorded in fixture checks; the individual cap $w_i \le 10/27$ is **not** used in the lower-bound proof.)*

**Step 2: Total mass bound $\sum_i \zeta_i \le 3$.** By (2.5), this is equivalent to $\mathbb{E}[u^2] \le 8/5$.

First assume $a \in \partial P$, so that $\min_K u = 0$, and put $S := \max_K u > 0$. The normalized variable $Y := u(X)/S$ takes values in $[0, 1]$ and has a density $q(y)$ on $[0, 1]$ given by $(\operatorname{vol} K)^{-1}$ times the $2$-dimensional area of the cross-section $K_y := \{X \in K : u(X) = S y\}$ multiplied by $S / \lVert a \rVert$. By the Brunn–Minkowski inequality in $\mathbb{R}^2$ (for any $y_0, y_1 \in [0, 1]$ and $\lambda \in [0, 1]$, convexity of $K$ gives $(1-\lambda)K_{y_0} + \lambda K_{y_1} \subseteq K_{(1-\lambda)y_0 + \lambda y_1}$, hence $\sqrt{\operatorname{Area}(K_{(1-\lambda)y_0 + \lambda y_1})} \ge (1-\lambda)\sqrt{\operatorname{Area}(K_{y_0})} + \lambda\sqrt{\operatorname{Area}(K_{y_1})}$), the function $\sqrt{q}$ is **concave** on $[0, 1]$ (in particular, $q$ is continuous on $(0, 1)$ and strictly positive there, since $K$ has non-empty interior and $Y$ attains both $0$ and $1$).

Let $m := \mathbb{E}[Y] = 1/S$. Applying the contraction bound of Lemma 2.1 ($d = 3$) to the linear functional $\ell(X) = -a \cdot X$ (which has $\max_K \ell = S - 1$ and $\min_K \ell = -1$) gives $S - 1 \le 3$ and $1 \le 3(S - 1)$, i.e., $4/3 \le S \le 4$ and hence $m = 1/S \in [1/4, 3/4]$.

Introduce the one-parameter family of comparison densities on $[0, 1]$, indexed by $r \in [0, \infty]$:
$$
p_r(y) := \frac{3\,(1 - y + r y)^2}{1 + r + r^2} \quad (0 \le r < \infty), \qquad p_\infty(y) := 3 y^2.
$$
Each $p_r$ has an affine positive square root on $[0, 1]$ (except at $0$ for $r = \infty$ and at $1$ for $r = 0$). Direct integration verifies unit mass and mean:
$$
\int_0^1 (1 + (r-1)y)^2\,dy = 1 + (r-1) + \frac{(r-1)^2}{3} = \frac{1 + r + r^2}{3} \implies \int_0^1 p_r(y)\,dy = 1,
$$
$$
\int_0^1 y\,(1 + (r-1)y)^2\,dy = \frac{1}{2} + \frac{2(r-1)}{3} + \frac{(r-1)^2}{4} = \frac{1 + 2r + 3r^2}{12} \implies m(r) := \int_0^1 y\,p_r(y)\,dy = \frac{1 + 2r + 3r^2}{4(1 + r + r^2)}.
$$
Its derivative is
$$
m'(r) = \frac{(2 + 6r)(1 + r + r^2) - (1 + 2r + 3r^2)(1 + 2r)}{4(1 + r + r^2)^2} = \frac{1 + 4r + r^2}{4(1 + r + r^2)^2} > 0
$$
for all $r \ge 0$, with $m(0) = 1/4$ and $\lim_{r \to \infty} m(r) = 3/4$. Thus there exists a unique $r \in [0, \infty]$ with $m(r) = m$.

*Sign pattern ("minus, plus, minus").* Define $\varphi(y) := \sqrt{q(y)} - \sqrt{p_r(y)}$ on $[0, 1]$. Since $\sqrt{q}$ is concave and $\sqrt{p_r}$ is affine on $[0, 1]$, $\varphi$ is concave on $[0, 1]$. Because $\sqrt{q}, \sqrt{p_r} \ge 0$, we have $\operatorname{sgn}(q(y) - p_r(y)) = \operatorname{sgn}(\varphi(y))$ at every $y \in [0, 1]$. Consider the superlevel set
$$
I_+ := \{y \in [0, 1] : \varphi(y) > 0\} = \{y \in [0, 1] : q(y) > p_r(y)\}.
$$
By concavity of $\varphi$, $I_+$ is a convex subset of $[0, 1]$, hence an interval (possibly empty).
- If $I_+$ is empty, then $q(y) \le p_r(y)$ for all $y \in [0, 1]$. Since $\int_0^1 (q - p_r)\,dy = 0$, we have $q = p_r$ a.e., so $\mathbb{E}_q[Y^2] = \mathbb{E}_{p_r}[Y^2]$.
- If $I_+$ is non-empty, put $c_1 := \inf I_+$ and $c_2 := \sup I_+$, so $0 \le c_1 \le c_2 \le 1$. (If $c_1 = c_2$, then $I_+$ has measure zero, again giving $q = p_r$ a.e.; so assume $c_1 < c_2$.) By definition of infimum and supremum and convexity of $I_+$, we have $(c_1, c_2) \subseteq I_+$ and $[0, c_1) \cup (c_2, 1] \subseteq [0, 1] \setminus I_+$. Therefore:
  - on $[0, c_1)$, $q - p_r \le 0$ and $(y - c_1)(y - c_2) > 0$;
  - on $(c_1, c_2)$, $q - p_r > 0$ and $(y - c_1)(y - c_2) < 0$;
  - on $(c_2, 1]$, $q - p_r \le 0$ and $(y - c_1)(y - c_2) > 0$.
  (This covers all boundary cases uniformly: if $c_1 = 0$, the left "minus" interval is simply empty and $y - c_1 = y$; if $c_2 = 1$, the right "minus" interval is empty and $y - c_2 = y - 1$. Note that $c_1 = 0, c_2 = 1$ simultaneously would make $q > p_r$ on all of $(0, 1)$, contradicting $\int_0^1 (q - p_r)\,dy = 0$.)
  Hence in *all* cases,
  $$
  (q(y) - p_r(y))(y - c_1)(y - c_2) \le 0 \qquad \text{for every } y \in [0, 1].
  $$
  Because $q$ and $p_r$ have equal mass ($\int_0^1 (q - p_r)\,dy = 0$) and equal mean ($\int_0^1 y(q - p_r)\,dy = 0$), expanding $(y - c_1)(y - c_2) = y^2 - (c_1 + c_2)y + c_1 c_2$ gives
  $$
  \int_0^1 (q(y) - p_r(y))\,y^2\,dy = \int_0^1 (q(y) - p_r(y))(y - c_1)(y - c_2)\,dy \le 0.
  $$

Thus $\mathbb{E}_q[Y^2] \le \mathbb{E}_{p_r}[Y^2]$ in every case. Computing the second moment of $p_r$ for $r < \infty$:
$$
\int_0^1 y^2(1 + (r-1)y)^2\,dy = \frac{1}{3} + \frac{r-1}{2} + \frac{(r-1)^2}{5} = \frac{1 + 3r + 6r^2}{30}
\implies \mathbb{E}_{p_r}[Y^2] = \frac{1 + 3r + 6r^2}{10(1 + r + r^2)}.
$$
Substituting $m = m(r)$ and using the exact polynomial identity
$$
(1 + 3r + 6r^2)(1 + r + r^2) = 1 + 4r + 10r^2 + 9r^3 + 6r^4 = (1 + 2r + 3r^2)^2 - 3r^3(1 + r),
$$
we obtain
$$
\mathbb{E}[u^2] = \frac{\mathbb{E}_q[Y^2]}{m^2} \le \frac{16(1 + 3r + 6r^2)(1 + r + r^2)}{10(1 + 2r + 3r^2)^2} = \frac{8}{5} - \frac{24 r^3 (1 + r)}{5(1 + 2r + 3r^2)^2} \le \frac{8}{5}. \tag{2.6}
$$
For $r = \infty$, $m = 3/4$ and $\mathbb{E}_{p_\infty}[Y^2] = \int_0^1 3 y^4\,dy = 3/5$, giving $\mathbb{E}[u^2] \le (3/5)/(9/16) = 16/15 < 8/5$. By (2.5), $\sum_i \zeta_i = \frac{5}{2} \mathbb{E}[u^2] - 1 \le 3$. *(For the control fixtures, substituting (2.5) into (2.6) gives the sharper range-dependent cap $\sum_i \zeta_i \le B(r) := 3 - \frac{12 r^3(1+r)}{(1+2r+3r^2)^2}$ where $S = \frac{4(1+r+r^2)}{1+2r+3r^2}$; the tree proof uses only the uniform bound $3$.)*

Finally, if $a \in \operatorname{int} P \setminus \{0\}$, write $a = \lambda a_*$ with $a_* \in \partial P$ and $0 < \lambda < 1$. Then $u = 1 - \lambda + \lambda u_*$ with $\mathbb{E}[u_*] = 1$ and $\mathbb{E}[u_*^2] \le 8/5$, so
$$
\mathbb{E}[u^2] = (1 - \lambda)^2 + 2\lambda(1 - \lambda) + \lambda^2 \mathbb{E}[u_*^2] = 1 - \lambda^2 + \lambda^2 \mathbb{E}[u_*^2] \le 1 + \frac{3}{5}\lambda^2 < \frac{8}{5},
$$
hence $\sum_i \zeta_i < 3$ strictly.

**Step 3: Individual cap $\zeta_i \le 1$.** Fix any genuine facet $i$, and put $v(X) := 1 - a_i \cdot X$. Then $v > 0$ on $\operatorname{int} K$, $v = 0$ on $F_i$, and $\mathbb{E}[v] = 1$. If $a = a_i$, then $u = 0$ on $F_i$, so $\zeta_i = 0 \le 1$ immediately. Assume now $a \ne a_i$ (and recall $a \ne 0$). For $t \ge 0$, define
$$
R(t) := \mathbb{E}\bigl[u\,\mathbf{1}_{\{v > t u\}}\bigr].
$$
Since $u > 0$ and $v > 0$ everywhere on $\operatorname{int} K$ (and $\partial K$ has volume $0$), we have $R(0) = \mathbb{E}[u] = 1$, $\lim_{t \downarrow 0} R(t) = R(0)$ by monotone convergence, and by Tonelli's theorem,
$$
\int_0^\infty R(t)\,dt = \mathbb{E}\!\left[u \int_0^{v/u} dt\right] = \mathbb{E}[v] = 1. \tag{2.7}
$$
Let $t_{\max} := \sup_{X \in \operatorname{int} K} (v(X)/u(X)) \in (0, \infty]$. Then $R(t) > 0$ for $t \in [0, t_{\max})$ and $R(t) = 0$ for $t \ge t_{\max}$.

*Convexity of $R(t)^{-1/2}$ on $(0, t_{\max})$.* Apply the projective diffeomorphism $Y = X / u(X)$ from $\operatorname{int} K$ onto
$$
D_0 := \{Y \in \mathbb{R}^3 : 1 + a \cdot Y > 0 \text{ and } (1 + a \cdot Y) - a_k \cdot Y > 0 \text{ for all } k = 0, \dots, F-1\}.
$$
Check the inverse: $a \cdot Y = (a \cdot X)/(1 - a \cdot X) = 1/u - 1$, so $h(Y) := 1 + a \cdot Y = 1/u > 0$ and $X = Y / h(Y)$. Conversely, for any $Y \in D_0$, $X = Y/h(Y)$ satisfies $a_k \cdot X < 1$ for all $k$ (so $X \in \operatorname{int} K$) and $1 - a \cdot X = 1 - (h(Y)-1)/h(Y) = 1/h(Y)$. Thus $Y \mapsto Y/h(Y)$ is a $C^\infty$ diffeomorphism from $D_0$ onto $\operatorname{int} K$.

Compute its Jacobian matrix:
$$
\frac{\partial X}{\partial Y} = h(Y)^{-1}\bigl(I_3 - h(Y)^{-1} Y a^T\bigr).
$$
By the matrix determinant lemma $\det(I_3 - p q^T) = 1 - q^T p$,
$$
\det\!\left(\frac{\partial X}{\partial Y}\right) = h(Y)^{-3}\!\left(1 - \frac{a \cdot Y}{h(Y)}\right) = h(Y)^{-3} \cdot \frac{h(Y) - a \cdot Y}{h(Y)} = h(Y)^{-4},
$$
because $h(Y) - a \cdot Y = 1$. Therefore $u\,dX = h(Y)^{-1} \cdot h(Y)^{-4}\,dY = h(Y)^{-5}\,dY$.

On $\operatorname{int} K$, the condition $v > t u$ becomes $(h(Y) - a_i \cdot Y)/h(Y) > t/h(Y)$, i.e., $h(Y) - a_i \cdot Y > t$. Hence
$$
R(t) = \frac{1}{\operatorname{vol} K} \int_{D_t} h(Y)^{-5}\,dY, \qquad D_t := \{Y \in D_0 : h(Y) - a_i \cdot Y > t\}.
$$
The set $\Omega := \{(Y, t) \in \mathbb{R}^3 \times (0, t_{\max}) : Y \in D_t\}$ is defined by finitely many strict linear inequalities, hence is open and convex, and $h(Y) > 0$ is affine (hence convex) on $\Omega$.

To verify pointwise finiteness of every iterated fibre integral, choose an orthonormal coordinate system $Y = (y_2, y_3, y_1)$ with the $y_1$-axis along $a / \lVert a \rVert$, so $h(Y) = 1 + \lVert a \rVert y_1$ depends only on $y_1$. Let $M_K := \max_{X \in K} \lVert X \rVert$ and $M_u := \max_{X \in K} u(X)$. For every $Y \in D_0$:
- $h(Y) = 1/u(X) \ge 1/M_u > 0$, so $y_1 \ge (M_u^{-1} - 1)/\lVert a \rVert$ is bounded below;
- $\lVert Y \rVert = h(Y) \lVert X \rVert \le M_K h(Y)$, so $|y_2|, |y_3| \le M_K h(Y)$.

Integrate sequentially:
1. Over $y_2$ ($k = 5 > 1$): at fixed $(y_3, y_1, t)$, $h$ is constant and the $y_2$-interval lies in $[-M_K h, M_K h]$ (length $\le 2 M_K h$), so $I_1(y_3, y_1, t) = \int h^{-5}\,dy_2 \le 2 M_K h^{-4} < \infty$ everywhere on the open convex projection. By Lemma 2.2 ($d = 1, k = 5$), $g_1 := I_1^{-1/4} > 0$ is convex.
2. Over $y_3$ ($k = 4 > 1$): at fixed $(y_1, t)$, the $y_3$-interval lies in $[-M_K h, M_K h]$ (length $\le 2 M_K h$), so $I_2(y_1, t) = \int g_1^{-4}\,dy_3 = \int I_1\,dy_3 \le 4 M_K^2 h^{-3} < \infty$ everywhere on the open convex projection. By Lemma 2.2 ($d = 1, k = 4$), $g_2 := I_2^{-1/3} > 0$ is convex.
3. Over $y_1$ ($k = 3 > 1$): at fixed $t \in (0, t_{\max})$, $y_1 \ge (M_u^{-1} - 1)/\lVert a \rVert$ and $g_2^{-3} = I_2 \le 4 M_K^2 (1 + \lVert a \rVert y_1)^{-3}$, whose integral over $y_1$ converges since $3 > 1$ and $h$ is bounded below by $M_u^{-1} > 0$. By Lemma 2.2 ($d = 1, k = 3$), $I_3(t)^{-1/2} = (\operatorname{vol} K \cdot R(t))^{-1/2}$ is convex on $(0, t_{\max})$.

Hence $\psi(t) := R(t)^{-1/2}$ is convex on $(0, t_{\max})$, and by right-continuity of $R$ at $0$, $\psi$ extends continuously to $[0, t_{\max})$ with $\psi(0) = 1$ (and remains convex on $[0, t_{\max})$).

*Exact evaluation of $-R'(0+) = 2 \zeta_i$.* Since $v = 0$ has volume $0$ and $u > 0$ on $\operatorname{int} K$,
$$
\frac{1 - R(t)}{t} = \frac{1}{t} \mathbb{E}\bigl[u\,\mathbf{1}_{\{0 < v \le t u\}}\bigr] \qquad (t > 0).
$$
Choose an orthonormal coordinate system $(x', \xi) \in \mathbb{R}^2 \times \mathbb{R}$ so that the plane of facet $F_i$ is $\{\xi = 0\}$ and $K \subseteq \{\xi \ge 0\}$. Then $\xi = v / \lVert a_i \rVert$ is the perpendicular distance to $F_i$. For each $\xi \ge 0$, write $K_\xi := \{x' \in \mathbb{R}^2 : (x', \xi) \in K\}$ (so $K_0 = F_i$), and let $\Pi_i(K) \subset \mathbb{R}^2$ be the compact orthogonal projection of $K$ onto $\{\xi = 0\}$. By Fubini's theorem and the substitution $\xi = \frac{t}{\lVert a_i \rVert} s$ ($d\xi = \frac{t}{\lVert a_i \rVert}\,ds$),
$$
\frac{1 - R(t)}{t} = \frac{1}{\lVert a_i \rVert \operatorname{vol} K} \int_0^{M_u} \int_{\Pi_i(K)} \mathbf{1}_{K_{(t/\lVert a_i \rVert) s}}(x')\,u\!\left(x', \tfrac{t}{\lVert a_i \rVert} s\right)\mathbf{1}_{\{u(x', (t/\lVert a_i \rVert) s) \ge s\}}\,dx'\,ds.
$$
The integrand is nonnegative and uniformly bounded by $M_u$, which is integrable on the finite-measure domain $[0, M_u] \times \Pi_i(K)$. Check the pointwise limit as $t \downarrow 0$ for every $(x', s)$ outside the measure-zero set $(\operatorname{relbd}(F_i) \times [0, M_u]) \cup \{(x', s) : u(x', 0) = s\}$ (where $\operatorname{relbd}(F_i)$ is a finite union of segments of $2$-area $0$, and for each $x'$ the slice $\{s : s = u(x', 0)\}$ is a single point of $1$-measure $0$):
- If $x' \in \operatorname{relint}(F_i)$, fix an interior point $p_0 \in \operatorname{int} K$ (with $\xi(p_0) > 0$) and a closed disc $D \subset \operatorname{relint}(F_i)$ centered at $x'$. By convexity, $\operatorname{conv}(D \cup \{p_0\}) \subseteq K$ contains $(x', \xi)$ for all sufficiently small $\xi > 0$. Thus $\mathbf{1}_{K_{(t/\lVert a_i \rVert)s}}(x') \to 1$.
- If $x' \notin F_i$, then $(x', 0) \notin K$; since $K$ is closed, $\mathbf{1}_{K_{(t/\lVert a_i \rVert)s}}(x') \to 0$.
- By continuity of $u$ and $u(x', 0) \ne s$, $u(x', \frac{t}{\lVert a_i \rVert} s)\,\mathbf{1}_{\{u(x', (t/\lVert a_i \rVert) s) \ge s\}} \to u(x', 0)\,\mathbf{1}_{\{u(x', 0) \ge s\}}$.

By the dominated convergence theorem and (2.4),
$$
-R'(0+) = \lim_{t \downarrow 0} \frac{1 - R(t)}{t} = \frac{1}{\lVert a_i \rVert \operatorname{vol} K} \int_{F_i} u(x', 0) \left(\int_0^{u(x', 0)} ds\right) dx' = \frac{A_i}{\lVert a_i \rVert \operatorname{vol} K}\,\mathbb{E}_i[u^2] = 3 H_i \mathbb{E}_i[u^2] = 2 \zeta_i.
$$
Consequently,
$$
\psi'(0+) = \lim_{t \downarrow 0} \frac{R(t)^{-1/2} - 1}{t} = \lim_{t \downarrow 0} \frac{1 - R(t)}{t\,R(t)^{1/2}\bigl(1 + R(t)^{1/2}\bigr)} = \frac{2 \zeta_i}{1 \cdot 2} = \zeta_i.
$$
Because $\psi$ is convex on $[0, t_{\max})$, its difference quotient $(\psi(t) - \psi(0))/t$ is nondecreasing, so $\psi(t) \ge 1 + \zeta_i t$ for all $t \in [0, t_{\max})$. Rearranging gives $R(t) \le (1 + \zeta_i t)^{-2}$ on $[0, t_{\max})$, and for $t \ge t_{\max}$ we have $R(t) = 0 \le (1 + \zeta_i t)^{-2}$ trivially. If $\zeta_i = 0$, then $\zeta_i \le 1$ immediately. If $\zeta_i > 0$, integrating over $[0, \infty)$ and applying (2.7) gives
$$
1 = \int_0^\infty R(t)\,dt \le \int_0^\infty (1 + \zeta_i t)^{-2}\,dt = \frac{1}{\zeta_i},
$$
hence $\zeta_i \le 1$.

**Step 4: Three-slot inequality.** For any $W \in \mathbb{R}^3$, let $s_0 \ge s_1 \ge \dots \ge s_{F-1} \ge 0$ be the numbers $(a_i \cdot W)_+$ sorted in nonincreasing order, and let $\tilde{\zeta}_0, \dots, \tilde{\zeta}_{F-1} \in [0, 1]$ be the corresponding weights (with $\sum \tilde{\zeta}_i \le 3$). Using (2.2) and $\tilde{\zeta}_i \ge 0$,
$$
-a \cdot W = \sum_{i=0}^{F-1} \tilde{\zeta}_i (a_i \cdot W) \le \sum_{i=0}^{F-1} \tilde{\zeta}_i s_i.
$$
If $F \le 3$, $\sum \tilde{\zeta}_i s_i \le \sum s_i$ immediately. If $F \ge 3$, since $\tilde{\zeta}_i \le 1$ and $s_i \le s_2$ for $i \ge 3$:
$$
\sum_{i=0}^{F-1} \tilde{\zeta}_i s_i - (s_0 + s_1 + s_2) = \sum_{i=0}^2 (\tilde{\zeta}_i - 1) s_i + \sum_{i=3}^{F-1} \tilde{\zeta}_i s_i \le s_2 \left(\sum_{i=0}^{F-1} \tilde{\zeta}_i - 3\right) \le 0.
$$
This proves (2.3). (Notice that any upper bound for any subset of scores, or adjoining padded labels with weight $0$ and nonnegative clipped scores, only increases the right-hand side.) $\square$

*Remark on the legacy weighted slot test.* For sorted nonnegative bounds $A \ge B' \ge C \ge 0$, the older expression $(10A + 10B' + 7C)/9$ satisfies $(10A + 10B' + 7C) - 9(A + B' + C) = A + B' - 2C \ge 0$, so $\min(A + B' + C, \lfloor (10A + 10B' + 7C)/9 \rfloor) = A + B' + C$. It never strengthens the test, and the proof rests solely on (2.3).

---

### 2.4 Central section inequality (factor $8$)

#### Lemma 2.4 (Central section half-moment inequality)
Let $K \subset \mathbb{R}^3$ be a compact convex body with non-empty interior and centroid $0$. For every plane $E$ through $0$ and every nonzero linear functional $H : E \to \mathbb{R}$,
$$
\int_{K \cap E} (-H)_+^2\,dA \le 8 \int_{K \cap E} H_+^2\,dA. \tag{2.8}
$$
The section $K \cap E$ need **not** have its own centroid at $0$.

*Proof.* Choose an invertible linear coordinate chart $\Psi : \mathbb{R}^2 \times \mathbb{R} \to \mathbb{R}^3$, $(v, s) \mapsto X$ with $v = (v_1, v_2) \in \mathbb{R}^2$ and $s \in \mathbb{R}$, such that $E = \Psi(\{v_2 = 0\})$ and $H(\Psi(v_1, 0, s)) = v_1$. Let $J := |\det \Psi| > 0$, and let $J_E > 0$ be the constant $2$-dimensional Jacobian of $(v_1, s) \mapsto \Psi(v_1, 0, s)$ onto $E$. Write $\widetilde{G}(v, s) := G(\Psi(v, s))$; this is a gauge on $\mathbb{R}^3$ satisfying $\tilde{c}_1 \lVert (v, s) \rVert \le \widetilde{G}(v, s) \le \tilde{c}_2 \lVert (v, s) \rVert$ for constants $0 < \tilde{c}_1 \le \tilde{c}_2$.

Define the auxiliary function $R : \mathbb{R}^2 \to [0, \infty)$ by $R(0) := 0$ and
$$
R(v) := \left(\int_{\mathbb{R}} \widetilde{G}(v, s)^{-4}\,ds\right)^{-1/3} \qquad (v \in \mathbb{R}^2 \setminus \{0\}).
$$
*Well-definedness and comparability to norm.* For $v \ne 0$, substitute $s = \lVert v \rVert y$ ($ds = \lVert v \rVert\,dy$) and put $\omega := v / \lVert v \rVert \in S^1$. By degree-$1$ homogeneity of $\widetilde{G}$,
$$
\int_{\mathbb{R}} \widetilde{G}(v, s)^{-4}\,ds = \lVert v \rVert^{-3} \int_{\mathbb{R}} \widetilde{G}(\omega, y)^{-4}\,dy.
$$
Since $\tilde{c}_1 (1 + y^2)^{1/2} \le \widetilde{G}(\omega, y) \le \tilde{c}_2 (1 + y^2)^{1/2}$ and $\int_{\mathbb{R}} (1 + y^2)^{-2}\,dy = \pi/2$, the integral over $y$ lies in $[\frac{\pi}{2} \tilde{c}_2^{-4}, \frac{\pi}{2} \tilde{c}_1^{-4}]$. Raising to the power $-1/3$ shows that $R$ is finite, positively homogeneous of degree $1$ ($R(\lambda v) = \lambda R(v)$ for all $\lambda \ge 0$), and satisfies
$$
(\pi/2)^{-1/3} \tilde{c}_1^{4/3} \lVert v \rVert \le R(v) \le (\pi/2)^{-1/3} \tilde{c}_2^{4/3} \lVert v \rVert \qquad (v \in \mathbb{R}^2).
$$
Hence $B := \{v \in \mathbb{R}^2 : R(v) \le 1\}$ is compact and contains $0$ in its interior.

*Convexity of $B$ (and of $R$).* Take any $v_0, v_1 \in \mathbb{R}^2$ and $a, b \ge 0$ with $a + b = 1$; we show $R(a v_0 + b v_1) \le a R(v_0) + b R(v_1)$.
- If the closed segment $[v_0, v_1]$ does *not* contain $0$, it lies inside an open half-plane $U \subset \mathbb{R}^2 \setminus \{0\}$. On $\Omega := \mathbb{R} \times U \subset \mathbb{R}^1 \times \mathbb{R}^2$, $\Omega$ is open and convex, $\widetilde{G} > 0$ is convex, and $\int_{\mathbb{R}} \widetilde{G}(v, s)^{-4}\,ds < \infty$ for every $v \in U$. By Lemma 2.2 with $d = 1$ and $k = 4$, $R(v) = (\int \widetilde{G}(v, s)^{-4}\,ds)^{-1/3}$ is convex on $U$, giving $R(a v_0 + b v_1) \le a R(v_0) + b R(v_1)$.
- If the closed segment $[v_0, v_1]$ contains $0$, then $v_0$ and $v_1$ are oppositely directed (or one is $0$), so $a v_0 + b v_1 = \mu v_s$ for some $s \in \{0, 1\}$ and $0 \le \mu \le a$ (if $s = 0$) or $0 \le \mu \le b$ (if $s = 1$). Indeed, if $v_0 = 0$ then $a v_0 + b v_1 = b v_1$; if $v_1 = -\lambda v_0$ ($\lambda > 0$), then $a v_0 + b v_1 = (a - b\lambda) v_0$, which is $\mu v_0$ with $\mu = a - b\lambda \in [0, a]$ when $a \ge b\lambda$, or $\mu' v_1$ with $\mu' = b - a/\lambda \in [0, b]$ when $a < b\lambda$. By homogeneity and $R \ge 0$, in the first case $R(\mu v_0) = \mu R(v_0) \le a R(v_0) \le a R(v_0) + b R(v_1)$, and symmetrically in the second case.

Hence $R$ is convex (in fact a continuous gauge, so $B$ is a compact convex body in $\mathbb{R}^2$ with $0 \in \operatorname{int} B$).

*Centring of $B$.* Introduce cylindrical-polar coordinates $(v, s) = (r \omega, r y)$ with $r > 0$, $\omega \in S^1$, $y \in \mathbb{R}$. The Jacobian is $dv\,ds = (r\,dr\,d\omega)(r\,dy) = r^2\,dr\,dy\,d\omega$, and $\Psi(r\omega, ry) \in K \iff r \le 1/\widetilde{G}(\omega, y)$. Thus
$$
\int_K v\,dX = J \int_{S^1} \int_{\mathbb{R}} \int_0^{1/\widetilde{G}(\omega, y)} (r\omega)\,r^2\,dr\,dy\,d\omega
= \frac{J}{4} \int_{S^1} \omega \left(\int_{\mathbb{R}} \widetilde{G}(\omega, y)^{-4}\,dy\right) d\omega
= \frac{J}{4} \int_{S^1} \omega\,R(\omega)^{-3}\,d\omega.
$$
On the other hand, writing $v = r\omega$ in $\mathbb{R}^2$ ($dv = r\,dr\,d\omega$), $v \in B \iff r \le 1/R(\omega)$, so
$$
\int_B v\,dv = \int_{S^1} \int_0^{1/R(\omega)} (r\omega)\,r\,dr\,d\omega = \frac{1}{3} \int_{S^1} \omega\,R(\omega)^{-3}\,d\omega.
$$
Since $K$ has centroid $0$, $\int_K v\,dX = 0$, hence $\int_B v\,dv = 0$: the planar convex body $B$ has its area centroid at $0$.

*Ratio of opposite radii and section half-moments.* Applying Lemma 2.1 with $d = 2$ to $B$ gives $-B/2 \subseteq B$. For any $\omega \in S^1$, the point $\omega / R(\omega)$ lies in $B$ (since $R(\omega/R(\omega)) = 1$), so $-\omega / (2 R(\omega)) \in B$, which gives $R(-\omega) / (2 R(\omega)) \le 1$, i.e., $R(-\omega) \le 2 R(\omega)$. Replacing $\omega$ by $-\omega$ yields
$$
\frac{R(\omega)}{R(-\omega)} \le 2 \qquad \text{for every } \omega \in S^1. \tag{2.9}
$$
Now compute the two half-moments on $E = \Psi(\{v_2 = 0\})$ using $(v_1, s) = (\pm r, r y)$ ($r > 0$, $y \in \mathbb{R}$), whose Jacobian is $dv_1\,ds = r\,dr\,dy$:
$$
\int_{K \cap E} (\pm H)_+^2\,dA = J_E \int_{\mathbb{R}} \int_0^{1/\widetilde{G}((\pm 1, 0), y)} r^2 \cdot r\,dr\,dy
= \frac{J_E}{4} \int_{\mathbb{R}} \widetilde{G}((\pm 1, 0), y)^{-4}\,dy
= \frac{J_E}{4}\,R(\pm 1, 0)^{-3}.
$$
Dividing the negative half-moment by the positive half-moment, the common positive constant $J_E / 4$ cancels and (2.9) at $\omega = (1, 0)$ gives
$$
\frac{\int_{K \cap E} (-H)_+^2\,dA}{\int_{K \cap E} H_+^2\,dA} = \left(\frac{R(1, 0)}{R(-1, 0)}\right)^3 \le 2^3 = 8. \quad \square
$$

*(This auxiliary planar body is due to K. Ball, Studia Math. 88 (1988). Inequality (2.8) holds weakly: a ratio of exactly $8$ never refutes a body.)*

---

## 3. Chain Bounds, Tangent Lines, Tridiagonal Energy, and the Sorted Angular Walk (`paper.tex:349`)

### 3.1 Chain bound $F_k$ and diameter balls

Define $F_1(t) := \max(t, 0)$ on $[-1, 1]$, and for each integer $k \ge 2$,
$$
F_k(t) := \cos^k\!\left(\frac{\arccos t}{k}\right) \qquad (t \in [-1, 1]).
$$
For $z \in \mathbb{R}$ and $r > 0$, define the homogeneous envelope $L_k(z, r) := r\,F_k(\operatorname{clamp}(z/r, -1, 1))$, where $\operatorname{clamp}(s, -1, 1) := \min(1, \max(-1, s))$.

#### Lemma 3.1 (Chain bound)
Let $p_0 = n u$ ($n > 0, \lVert u \rVert = 1$) and let $p_1, \dots, p_m$ satisfy $\lVert p_s \rVert^2 \le p_s \cdot p_{s-1}$ ($1 \le s \le m$). Then for every nonzero $W \in \mathbb{R}^3$ and every $k \ge m + 1$,
$$
p_m \cdot W \le n\,L_k(u \cdot W, \lVert W \rVert). \tag{3.1}
$$
In particular, $\lVert p_m \rVert \le n\,F_m(u \cdot p_m / \lVert p_m \rVert)$ whenever $p_m \ne 0$ and $m \ge 1$ (omitting the last projection).

*Proof.* If $p_m \cdot W \le 0$, then (3.1) is trivial because $F_k \ge 0$. Otherwise $p_m \cdot W > 0$, so $p_m \ne 0$ and inductively $p_s \ne 0$ for all $0 \le s \le m$ (since $p_{s-1} = 0$ would force $\lVert p_s \rVert^2 \le 0$). Let $\alpha_s := \angle(p_{s-1}, p_s)$ ($1 \le s \le m$) and $\beta := \angle(p_m, W)$. From (1.1), $\lVert p_s \rVert \le \lVert p_{s-1} \rVert \cos \alpha_s$, so $\alpha_s \in [0, \pi/2)$; from $p_m \cdot W > 0$, $\beta \in [0, \pi/2)$. Hence
$$
p_m \cdot W \le n \left(\prod_{s=1}^m \cos \alpha_s\right) \cos \beta.
$$
Pad the list of $m + 1$ acute angles with $k - (m + 1) \ge 0$ zeros (each contributing $\cos 0 = 1$). By the spherical triangle inequality, the sum of all $k$ acute angles is at least $\gamma := \angle(u, W) = \arccos(u \cdot W / \lVert W \rVert) \in [0, \pi]$, so their mean $\bar{\alpha}$ satisfies $\gamma / k \le \bar{\alpha} < \pi/2$. Since $(\log \cos)''(\theta) = -\sec^2 \theta < 0$ on $[0, \pi/2)$, Jensen's inequality gives
$$
\left(\prod_{s=1}^m \cos \alpha_s\right) \cos \beta \le \cos^k(\bar{\alpha}) \le \cos^k(\gamma / k) = F_k(u \cdot W / \lVert W \rVert),
$$
using that $\cos$ is decreasing on $[0, \pi/2]$. Multiplying by $n \lVert W \rVert$ gives (3.1). Setting $W = p_m / \lVert p_m \rVert$ (so $\beta = 0$) and repeating with $m$ angles gives the norm bound. $\square$

*Closed forms and monotonicity.*
- $F_k$ is nondecreasing on $[-1, 1]$ (since $\arccos t$ decreases and $\cos$ decreases on $[0, \pi/k]$).
- $F_k(t) \le F_{k+1}(t)$ for all $k \ge 1$ and $t \in [-1, 1]$ (by padding with one zero angle in the proof above).
- $L_k(z, r)$ is nondecreasing in *both* $z$ and $r > 0$: monotonicity in $z$ follows from $F_k$; for $r$, if $z \ge r$ then $L_k(z, r) = r$ increases, if $z \le -r$ then $L_k(z, r) = r F_k(-1) = r \cos^k(\pi/k)$ increases, and for $t = z/r \in (-1, 1)$ we compute $\partial L_k / \partial r = F_k(t) - t F_k'(t) = A(w) \ge 0$ (proved in Lemma 3.2 below!).
- Special exact formulas:
  - $k = 2$: $F_2(t) = \cos^2(\frac{1}{2}\arccos t) = \frac{1 + t}{2}$, so $L_2(z, r) = \frac{r + z}{2}$ on $[-r, r]$.
  - $k = 3$: setting $c = \cos(\frac{1}{3}\arccos t) \in [1/2, 1]$, the triple-angle identity gives $4c^3 - 3c = t$ (strictly increasing on $[1/2, 1]$ since $12c^2 - 3 > 0$ on $(1/2, 1]$) and $F_3(t) = c^3$, so $L_3(z, r) = r c^3 = \frac{3 r c + z}{4}$.
  - $k = 4$: with $u = \cos(\frac{1}{2}\arccos t) = \sqrt{(1+t)/2}$, $F_4(t) = \cos^4(\frac{1}{2}\arccos u) = \bigl(\frac{1+u}{2}\bigr)^2 = \frac{1 + 2u + u^2}{4} = \frac{3 + t + 4\sqrt{(1+t)/2}}{8}$, so $L_4(z, r) = \frac{3r + z + 4\sqrt{r(r+z)/2}}{8}$ on $[-r, r]$.
  - *Mark depth:* $F_4(-1) = \cos^4(\pi/4) = 1/4 < 1/3$, so any mark (scoring $\ge 1/3$ on $-e$) has depth **at least $4$** from the root.

---

### 3.2 Global upper tangent lines to $F_k$ (Chebyshev recurrence)

Define the Chebyshev polynomials of the second kind by $U_0(w) = 0$, $U_1(w) = 1$, and $U_{j+1}(w) = 2w U_j(w) - U_{j-1}(w)$, and of the first kind by $T_k(w) = w U_k(w) - U_{k-1}(w)$ (so for $w = \cos \theta$, $U_j(\cos \theta) = \sin(j\theta)/\sin \theta$ and $T_k(\cos \theta) = \cos(k\theta)$).

#### Lemma 3.2 (Global upper tangents to $F_k$)
Let $k \ge 2$ and let $w \in (\cos(\pi/k), 1]$. Define
$$
B(w) := \frac{w^{k-1}}{U_k(w)}, \qquad A(w) := B(w)\,U_{k-1}(w) = \frac{w^{k-1} U_{k-1}(w)}{U_k(w)}. \tag{3.2}
$$
Then $A(w) \ge 0$, $B(w) > 0$, $F_k$ is globally concave on $[-1, 1]$, and for every $t' \in [-1, 1]$,
$$
F_k(t') \le A(w) + B(w)\,t', \tag{3.3}
$$
with equality at $t' = T_k(w)$. At the endpoint $w = 1$ ($t' = 1$), $A(1) = (k-1)/k$ and $B(1) = 1/k$, giving $F_k(t') \le (k - 1 + t')/k$.

*Proof.* Parametrize $t \in [-1, 1]$ by $\theta = (\arccos t)/k \in [0, \pi/k]$ and $w = \cos \theta \in [\cos(\pi/k), 1]$, so $t = \cos(k\theta) = T_k(w)$ and $F_k(t) = w^k$. On $\theta \in (0, \pi/k)$, both $\sin \theta > 0$ and $\sin(k\theta) > 0$, so $U_k(w) = \sin(k\theta)/\sin \theta > 0$ (and $U_{k-1}(w) = \sin((k-1)\theta)/\sin \theta > 0$ since $0 < (k-1)\theta < \pi$). Differentiating with respect to $\theta$:
$$
F_k'(t) = \frac{d(w^k)/d\theta}{d(\cos(k\theta))/d\theta} = \frac{-k w^{k-1} \sin \theta}{-k \sin(k\theta)} = \frac{w^{k-1}}{U_k(w)} = B(w) > 0.
$$
The tangent intercept at $t = T_k(w)$ is
$$
F_k(t) - F_k'(t)\,t = w^k - \frac{w^{k-1}}{U_k(w)}\bigl(w U_k(w) - U_{k-1}(w)\bigr) = \frac{w^{k-1} U_{k-1}(w)}{U_k(w)} = B(w)\,U_{k-1}(w) = A(w) \ge 0.
$$
To prove concavity of $F_k$ on $[-1, 1]$, recall that $U_k(w)$ has degree $k - 1$, leading coefficient $2^{k-1}$, and distinct roots $w_j = \cos(j\pi/k)$ for $j = 1, \dots, k-1$. Pairing $j$ with $k - j$ (where $w_{k-j} = -w_j$, and for even $k$ the middle root $j = k/2$ gives $w_{k/2} = 0$) yields
$$
U_k(w) = 2^{k-1} w^{\mathbf{1}_{k \text{ even}}} \prod_{1 \le j < k/2} \bigl(w^2 - \cos^2(j\pi/k)\bigr).
$$
Notice that the number of factors $(w^2 - \cos^2(j\pi/k))$ is $\lfloor (k-1)/2 \rfloor$, and $2\lfloor (k-1)/2 \rfloor + \mathbf{1}_{k \text{ even}} = k - 1$! Dividing $w^{k-1}$ by $U_k(w)$ therefore gives
$$
B(w) = 2^{-(k-1)} \prod_{1 \le j < k/2} \left(1 - \frac{\cos^2(j\pi/k)}{w^2}\right)^{-1}.
$$
For $w \in (\cos(\pi/k), 1]$ and each $1 \le j < k/2$, we have $0 \le \cos^2(j\pi/k) < \cos^2(\pi/k) < w^2$, so every factor $1 - \cos^2(j\pi/k)/w^2$ is strictly positive and strictly increasing in $w$. Hence $B(w)$ is nonincreasing in $w$ (constant $1/2$ for $k = 2$, strictly decreasing for $k \ge 3$). Because $t = \cos(k\theta)$ is strictly increasing in $w = \cos \theta$ on $[\cos(\pi/k), 1]$, $F_k'(t) = B(w)$ is nonincreasing on $(-1, 1)$. Since $F_k$ is continuous on $[-1, 1]$, it is globally concave on $[-1, 1]$, so every tangent line satisfies (3.3) for all $t' \in [-1, 1]$. At $w = 1$, $U_j(1) = j$ by induction, giving $B(1) = 1/k$ and $A(1) = (k-1)/k$ (and (3.3) holds at $w = 1$ by continuity). $\square$

*Outward integer rounding of tangents.* On scale $T = 10^8$, if integers $a, b$ satisfy $b/T \ge B(w)$ with $0 \le b/T - B(w) < 1/T$ and $a/T \ge A(w) + 1/T$, then for every $t' \in [-1, 1]$:
$$
\frac{a}{T} + \frac{b}{T} t' - \bigl(A(w) + B(w) t'\bigr) \ge \frac{1}{T} + \left(\frac{b}{T} - B(w)\right) t' \ge \frac{1}{T} - \frac{1}{T} = 0.
$$
Thus rounding `ceil(T * B)` up and adding `+1` to `ceil(T * A)` certifies a valid global upper line on all of $[-1, 1]$. (An independent exact certification minimizes $f(w) := a + b T_k(w) - T w^k$ on the last Chebyshev branch $w \in [\cos(\pi/k), 1]$: if $b k \le T$ the minimum lies at $w = 1$ since $F_k'(1) = 1/k \ge b/T$; if $b k > T$, the derivative $f'(w) = k\bigl(b U_k(w) - T w^{k-1}\bigr)$ vanishes at a unique interior point, bracketed rationally on grid denominator $D = 10^{13}$ with $|U_k(\cos \theta)| = |\sin(k\theta)/\sin \theta| \le k$ and $|w^{k-1}| \le 1$, giving $|f'(w)| \le k^2 b + k T$, so a bracket step of at most $1/D$ changes $f$ by at most $(k^2 b + k T)/D$.)

*Note on $F_k$ degree coverage.* Across all $k \in \{2, \dots, 16\}$, `verify_l12_proofs.py` independently certifies `257` evenly-spaced bins $j \in \{-4095, -4063, \dots, 4065, 4096\}$ across both readers (`verify_twelve.tangent` and `independent_audit.pencil`), while the bundled `programme/rounding.py` (receipt `programme/logs/rounding.txt`) checks all $8{,}192$ bins $j \in \{-4095, \dots, 4096\}$. Both readers also agree identically on the exact integer formulas for $k = 2$ and $k = 4$, and for $k = 1$ use $F_1(t) = \max(0, t)$ directly.

---

### 3.3 Tridiagonal energy bound of a chain

#### Lemma 3.3 (Tridiagonal energy balls)
Let $e = a_0, a_1, \dots, a_i$ ($i \ge 2$) satisfy $\lVert e \rVert = 1$, $\lVert a_j \rVert^2 \le a_j \cdot a_{j-1}$ ($1 \le j \le i$), $n := \lVert a_i \rVert$, and $z_i := e \cdot a_i$. Let $q > 0$ be such that the Chebyshev sequence $U_0 = 0, U_1 = 1, U_{r+1} = 2q U_r - U_{r-1}$ satisfies $U_1, \dots, U_i > 0$. Set
$$
E := \frac{U_{i-1} + 2 z_i q^{-i} - U_{i+1} n^2 q^{-2i}}{U_i}. \tag{3.4}
$$
Then $E \ge 0$, and for every interior vertex $j \in \{1, \dots, i - 1\}$,
$$
\bigl\lVert a_j - A_j e - B_j a_i \bigr\rVert^2 \le q^{2j}\,E\,\frac{U_j U_{i-j}}{U_i}, \qquad A_j := \frac{q^j U_{i-j}}{U_i}, \qquad B_j := \frac{q^{j-i} U_j}{U_i}. \tag{3.5}
$$

*Proof.* Rescale $y_j := q^{-j} a_j$ for $j = 0, \dots, i$ (so $y_0 = e$, $\lVert y_0 \rVert = 1$, $\lVert y_i \rVert = n q^{-i}$, $y_0 \cdot y_i = z_i q^{-i}$). For each $j = 1, \dots, i$, the weak blocker inequality $q^{2j} \lVert y_j \rVert^2 \le q^{2j-1} y_{j-1} \cdot y_j$ divides by $q^{2j-1} > 0$ to give $y_{j-1} \cdot y_j - q \lVert y_j \rVert^2 \ge 0$. Summing over $j = 1, \dots, i$ and multiplying by $2$ yields
$$
0 \le 2 \sum_{j=1}^i \bigl(y_{j-1} \cdot y_j - q \lVert y_j \rVert^2\bigr) = -y^T M y + 2 y^T b - 2 q \lVert y_i \rVert^2,
$$
where $y = (y_1, \dots, y_{i-1})$ (each entry in $\mathbb{R}^3$, applying $M$ coordinatewise), $M$ is the $(i-1) \times (i-1)$ symmetric tridiagonal matrix with diagonal entries $2q$ and super/sub-diagonal entries $-1$, and $b_r := \delta_{r,1} y_0 + \delta_{r, i-1} y_i$ (so for $i = 2$, $b_1 = y_0 + y_2$ and $M = [2q]$).

Expanding along the last row shows the leading principal minors $d_r$ of $M$ satisfy $d_0 = 1 = U_1$, $d_1 = 2q = U_2$, and $d_r = 2q d_{r-1} - d_{r-2} = U_{r+1}$. Since $U_2, \dots, U_i > 0$, Sylvester's criterion implies $M$ is symmetric positive definite. Define $y^*_j := (U_{i-j} y_0 + U_j y_i)/U_i$ for $0 \le j \le i$. It matches the endpoints $y^*_0 = y_0, y^*_i = y_i$ and satisfies $-y^*_{j-1} + 2q y^*_j - y^*_{j+1} = 0$ for $1 \le j \le i-1$ (by the recurrence for $U$), so $M y^* = b$. Completing the square coordinatewise gives
$$
(y - y^*)^T M (y - y^*) \le (y^*)^T M y^* - 2q \lVert y_i \rVert^2 = b^T y^* - 2q \lVert y_i \rVert^2.
$$
Evaluating the right-hand side (which works identically for $i = 2$ and $i \ge 3$):
$$
\begin{aligned}
b^T y^* - 2q \lVert y_i \rVert^2
&= y_0 \cdot \frac{U_{i-1} y_0 + U_1 y_i}{U_i} + y_i \cdot \frac{U_1 y_0 + U_{i-1} y_i}{U_i} - 2q \lVert y_i \rVert^2 \\
&= \frac{U_{i-1} + 2 y_0 \cdot y_i - (2q U_i - U_{i-1}) \lVert y_i \rVert^2}{U_i}
= \frac{U_{i-1} + 2 z_i q^{-i} - U_{i+1} n^2 q^{-2i}}{U_i} = E.
\end{aligned}
$$
Since $M \succ 0$, $E \ge (y - y^*)^T M (y - y^*) \ge 0$ (so $E < 0$ is impossible).

Next, establish the Casorati identity $U_{j+1} U_{i-j} - U_j U_{i-j-1} = U_i$ for $0 \le j \le i - 1$ by induction on $j$: at $j = 0$, $U_1 U_i - U_0 U_{i-1} = U_i$; for the step,
$$
U_{j+1} U_{i-j} - U_j U_{i-j-1} = U_{j+1} U_{i-j} - U_j(2q U_{i-j} - U_{i-j+1}) = U_j U_{i-j+1} - (2q U_j - U_{j+1}) U_{i-j} = U_j U_{i-j+1} - U_{j-1} U_{i-j}.
$$
Using this identity, for fixed $j \in \{1, \dots, i-1\}$ define $g_r := U_r U_{i-j} / U_i$ ($0 \le r \le j$) and $g_r := U_j U_{i-r} / U_i$ ($j \le r \le i$). Then $g_0 = g_i = 0$, $-g_{r-1} + 2q g_r - g_{r+1} = 0$ for $r \ne j$, and at $r = j$:
$$
-g_{j-1} + 2q g_j - g_{j+1} = \frac{(2q U_j - U_{j-1}) U_{i-j} - U_j U_{i-j-1}}{U_i} = \frac{U_{j+1} U_{i-j} - U_j U_{i-j-1}}{U_i} = 1.
$$
Thus $g$ is the $j$-th column of $M^{-1}$, so $(M^{-1})_{jj} = U_j U_{i-j} / U_i$. (Likewise $(M^{-1})_{1,1} = U_{i-1}/U_i$, $(M^{-1})_{1, i-1} = 1/U_i$, and $(M^{-1})_{i-1, i-1} - 2q = -U_{i+1}/U_i$, matching direct rational matrix inversion.)

Finally, for each Cartesian coordinate $s \in \{1, 2, 3\}$ of $v := y - y^*$, Cauchy–Schwarz in the $M$-inner product gives $v_{j,s} = e_j^T v_s = (M^{-1} e_j)^T M v_s$, so
$$
v_{j,s}^2 \le \bigl(e_j^T M^{-1} e_j\bigr)\bigl(v_s^T M v_s\bigr) = \frac{U_j U_{i-j}}{U_i}\,v_s^T M v_s.
$$
Summing over $s = 1, 2, 3$ yields $\lVert y_j - y^*_j \rVert^2 \le E U_j U_{i-j}/U_i$. Multiplying by $q^{2j}$ gives (3.5). $\square$

*Parameters and outward rounding.* Both readers apply Lemma 3.3 with $q = 1 - v / (10000 i^2)$ for $v \in \{10800, 6900, 15600\}$ (checking $U_1, \dots, U_i > 0$ at every $i \ge 2$). Note that $2/(U_i q^i) > 0$, so maximizing $E$ uses the upper bound $Z \ge z_i$ (scaled by $T^2$), while the coefficient $-U_{i+1}/(U_i q^{2i})$ selects $M^2$ if positive and $m^2$ if negative. The ball coefficients $A_j, B_j$ are truncated down to integers $A = \lfloor T A_j \rfloor, B = \lfloor T B_j \rfloor$, losing at most $1/T$ each. Because $\lVert e \rVert = 1$ and $\lVert a_i \rVert \le 1$, the shifted center error is at most $2/T$ in Euclidean norm; setting $R := \lfloor \sqrt{T^2 E U_j U_{i-j}/U_i} \rfloor + 3$ (which exceeds the exact scaled radius by $> 2$) covers both the square root rounding and the $2/T$ center error in *every* direction $W$ simultaneously (including axial checks against $e$ since $Z \le T^2$ implies $(B_j - B/T) z_i \le 1/T$).

---

### 3.4 Simultaneous domination by the sorted angular walk and Bellman recurrence

#### Lemma 3.4 (Sorted angular walk — simultaneous domination)
Let $a_0 = n b$ ($n > 0, \lVert b \rVert = 1$) be an anchor, and let $\mathcal{D}$ be a finite collection of nonzero descendants of $a_0$ in a weak blocker tree satisfying (1.1). Assume $\mathcal{D}$ is **ancestor-closed** below $a_0$ (whenever $v \in \mathcal{D} \setminus \{a_0\}$, its tree parent also belongs to $\{a_0\} \cup \mathcal{D}$). Let
$$
0 = \alpha_0 \le \alpha_1 \le \dots \le \alpha_k \le \pi
$$
be the sorted inclinations $\alpha_s = \angle(b, a_s)$ of $\{a_0\} \cup \mathcal{D}$ (including multiplicities, ignoring zero descendants, which can have only zero descendants since $\lVert c \rVert^2 \le c \cdot 0 = 0$; without ancestor-closure, a single grandchild at angle $\alpha$ could attain norm $\cos^2(\alpha/2) > \cos\alpha$). Define
$$
r_0 := n, \qquad r_s := r_{s-1} \cos(\alpha_s - \alpha_{s-1}) \qquad (1 \le s \le k). \tag{3.6}
$$
Then:
1. Every gap satisfies $0 \le \alpha_s - \alpha_{s-1} < \pi/2$, and $\lVert a_j \rVert \le r_j$ for every $j \in \{0, \dots, k\}$.
2. For **every** nonzero probe $W \in \mathbb{R}^3$ simultaneously, with $\beta := \angle(b, W) \in [0, \pi]$,
   $$
   \max_{v \in \{a_0\} \cup \mathcal{D}} (v \cdot W)_+ \le \lVert W \rVert\,M(\beta), \qquad M(\beta) := \max\!\left(0,\;\max_{0 \le s \le k} r_s \cos(\beta - \alpha_s)\right). \tag{3.7}
   $$
3. For each $s \in \{1, \dots, k\}$, $r_{s-1} \cos(\beta - \alpha_{s-1}) - r_s \cos(\beta - \alpha_s) = r_{s-1} \sin(\alpha_s - \alpha_{s-1}) \sin(\alpha_s - \beta)$. Consequently, before clipping at $0$, the last index $s$ with $\alpha_s \le \beta$ attains the maximum in (3.7), and $M(\beta)$ is nonincreasing on $[0, \pi]$.
4. **Coordinate shift.** If $\angle(e_0, b) = t \ge 0$ for a reference unit vector $e_0$, and $\gamma \in [t, \pi]$ satisfies $\gamma \le \angle(e_0, W)$, then $\beta \ge \gamma - t$, hence $M(\beta) \le M(\gamma - t)$ — equivalently, shifting all angles to $t + \alpha_s$ and discarding any shifted angles $> \pi$ yields an upper bound on $\max(v \cdot W)_+ / \lVert W \rVert$ at probe angle $\gamma$.

*Proof.* First note the elementary acute-angle splitting inequality: if $\theta_1, \dots, \theta_m \ge 0$ satisfy $\sum_{l=1}^m \theta_l \le \varphi < \pi/2$, then $\prod_{l=1}^m \cos \theta_l \ge \cos \varphi$. Indeed, for two angles $x, y \ge 0$ with $x + y < \pi/2$, $\cos x \cos y - \cos(x + y) = \sin x \sin y \ge 0$; induction yields $\prod \cos \theta_l \ge \cos(\sum \theta_l) \ge \cos \varphi$. (An empty product equals $1 \ge \cos \varphi$.)

(1) Fix any $j \in \{1, \dots, k\}$ and follow the unique path $a_0 = v_0, v_1, \dots, v_q = a_j$ in the tree. Since all $v_r$ lie in $\{a_0\} \cup \mathcal{D}$, their inclinations $\phi_r := \angle(b, v_r)$ appear among $\alpha_0, \dots, \alpha_k$, with $\phi_0 = 0$ and $\phi_q = \alpha_j$. For each gap index $s \in \{1, \dots, j\}$ with $\alpha_{s-1} < \alpha_s$, there is at least one step $r \in \{1, \dots, q\}$ with $\phi_{r-1} \le \alpha_{s-1} < \alpha_s \le \phi_r$ (take the first $r$ with $\phi_r \ge \alpha_s$). Assign gap $s$ to this edge $(v_{r-1}, v_r)$. The distinct non-degenerate gaps assigned to any single edge $(v_{r-1}, v_r)$ are pairwise disjoint open subintervals of $[\phi_{r-1}, \phi_r]$, so their sum is at most $\phi_r - \phi_{r-1}$. By the spherical triangle inequality and weak blocking (1.1),
$$
\phi_r - \phi_{r-1} \le \angle(v_{r-1}, v_r) < \frac{\pi}{2}.
$$
In particular, every gap $\alpha_s - \alpha_{s-1}$ is strictly acute (taking $j = s$ gives $\alpha_s - \alpha_{s-1} < \pi/2$), and by the acute-angle splitting inequality,
$$
\cos\angle(v_{r-1}, v_r) \le \prod_{s \text{ assigned to } r} \cos(\alpha_s - \alpha_{s-1}).
$$
Multiplying along the path $r = 1, \dots, q$ (noting degenerate zero gaps contribute $\cos 0 = 1$) gives
$$
\lVert a_j \rVert \le n \prod_{r=1}^q \cos\angle(v_{r-1}, v_r) \le n \prod_{s=1}^j \cos(\alpha_s - \alpha_{s-1}) = r_j.
$$
Notice this argument handles arbitrary branching and extra leaves without modification, and holds *simultaneously* for every $j$ using the same sequence $(\alpha_s, r_s)$.

(2) Write $a_j = \lVert a_j \rVert (b \cos \alpha_j + u_j^\perp \sin \alpha_j)$ and $W = \lVert W \rVert (b \cos \beta + w^\perp \sin \beta)$ with unit vectors $u_j^\perp, w^\perp \perp b$ (since $\sin \alpha_j, \sin \beta \ge 0$). By Cauchy–Schwarz, $u_j^\perp \cdot w^\perp \le 1$, so
$$
a_j \cdot W \le \lVert a_j \rVert \lVert W \rVert \cos(\beta - \alpha_j).
$$
If $\cos(\beta - \alpha_j) \le 0$, then $(a_j \cdot W)_+ = 0 \le \lVert W \rVert M(\beta)$. If $\cos(\beta - \alpha_j) > 0$, then using $\lVert a_j \rVert \le r_j$ from (1) gives $(a_j \cdot W)_+ \le \lVert W \rVert r_j \cos(\beta - \alpha_j) \le \lVert W \rVert M(\beta)$.

(3) Substitute $r_s = r_{s-1} \cos(\alpha_s - \alpha_{s-1})$ and apply the product-to-sum identity:
$$
\begin{aligned}
r_{s-1} \cos(\beta - \alpha_{s-1}) - r_s \cos(\beta - \alpha_s)
&= r_{s-1}\bigl[\cos(\beta - \alpha_{s-1}) - \tfrac{1}{2}(\cos(\beta - \alpha_{s-1}) + \cos(\beta + \alpha_{s-1} - 2\alpha_s))\bigr] \\
&= \tfrac{r_{s-1}}{2}\bigl[\cos(\beta - \alpha_{s-1}) - \cos(\beta + \alpha_{s-1} - 2\alpha_s)\bigr]
= r_{s-1} \sin(\alpha_s - \alpha_{s-1}) \sin(\alpha_s - \beta).
\end{aligned}
$$
(using the sum-to-product identity $\cos(\beta - \alpha_{s-1}) - \cos(\beta + \alpha_{s-1} - 2\alpha_s) = 2\sin(\alpha_s - \alpha_{s-1})\sin(\alpha_s - \beta)$). Because $\alpha_s - \alpha_{s-1} \in [0, \pi/2)$ has $\sin(\alpha_s - \alpha_{s-1}) \ge 0$, and $\alpha_s - \beta \in [-\pi, \pi]$, the sign of $\sin(\alpha_s - \beta)$ is $\le 0$ when $\alpha_s \le \beta$ and $\ge 0$ when $\alpha_s \ge \beta$. Thus the sequence $s \mapsto r_s \cos(\beta - \alpha_s)$ is nondecreasing while $\alpha_s \le \beta$ and nonincreasing once $\alpha_s \ge \beta$, so the last index with $\alpha_s \le \beta$ maximizes it. Moreover, $M(\beta)$ is continuous and piecewise $C^1$ on $[0, \pi]$; on every open interval where a single piece $r_s \cos(\beta - \alpha_s) > 0$ attains the maximum, we have $\alpha_s \le \beta$ and $\beta - \alpha_s \in (0, \pi/2)$, so $M'(\beta) = -r_s \sin(\beta - \alpha_s) \le 0$ (and where $M(\beta) = 0$, $M'(\beta) = 0$). Hence $M$ is nonincreasing on $[0, \pi]$.

(4) By the spherical triangle inequality, $\angle(e_0, W) \le \angle(e_0, b) + \angle(b, W) = t + \beta$, so $\beta \ge \gamma - t \ge 0$. Since $M$ is nonincreasing on $[0, \pi]$, $M(\beta) \le M(\gamma - t)$. Shifting $\tilde{\alpha}_s := t + \alpha_s$ gives $\cos(\gamma - \tilde{\alpha}_s) = \cos((\gamma - t) - \alpha_s)$, and since $\gamma \le \pi$, any $\tilde{\alpha}_s > \pi$ exceeds $\gamma$ and cannot be the last index $\le \gamma$, so discarding it leaves $M(\gamma - t)$ unchanged. $\square$

*Note:* The domination is *joint* across all probes $W$, though not necessarily realizable by a single spatial chain (e.g., from $e = (1, 0, 0)$, one child cannot achieve $1/2$ simultaneously on $(0, \pm 1, 0)$, yet $M(\pi/2) = 1/2$ dominates both).

#### Lemma 3.5 (Finite Bellman recurrence and independent angular rounding)
Let $0 = \gamma_0 < \gamma_1 < \dots < \gamma_M = \pi$ be a finite angular grid with maximum spacing $h := \max_{l} (\gamma_l - \gamma_{l-1})$. Given a finite set of probes $\{(W_p, B_p, w_p)\}$ with $w_p \ge 0, B_p \ge 0$, define for any grid node $a = \gamma_l$, radius $r \ge 0$, and step budget $k \ge 0$ the exact dynamic-programming value
$$
V(a, r, k) := \max_{\substack{a = \theta_0 < \theta_1 < \dots < \theta_s \le \pi \\ 0 \le s \le k,\; \theta_j - \theta_{j-1} < \pi/2}} \sum_{p : \angle_p \ge a} w_p \Bigl(\lVert W_p \rVert M_{\theta, r}(\angle_p) - B_p\Bigr)_+, \tag{3.8}
$$
where $\angle_p$ is the probe angle and $M_{\theta, r}$ is the envelope (3.7) of the grid walk $(\theta_0, \dots, \theta_s)$ starting at radius $r$. Then:
1. **Bellman recurrence:** $V(a, r, k)$ equals the maximum of the stopping cost $\sum_{p : \angle_p \ge a} w_p (r \lVert W_p \rVert \cos(\angle_p - a) - B_p)_+$ and, over all grid nodes $b > a$ with $b - a < \pi/2$ (when $k \ge 1$),
   $$
   \sum_{p : a \le \angle_p < b} w_p \bigl(r \lVert W_p \rVert \cos(\angle_p - a) - B_p\bigr)_+ + V\bigl(b, r \cos(b - a), k - 1\bigr). \tag{3.9}
   $$
   (Ties $\angle_p = b$ belong to the next interval, which agrees with the last-winning-angle rule of Lemma 3.4(3). Also, if $r \max_p \lVert W_p \rVert \le B_p$ for every $p$, then $V(a, r, k) = 0$ identically — justifying the cutoff `nmin` and skipping continuations once $r \cos(b - a) \le r_{\min}$.)
2. **Convexity and monotonicity in $r$:** For every fixed $(a, k)$, $r \mapsto V(a, r, k)$ is convex and nondecreasing on $[0, \infty)$. Consequently, for any upper-bound table $\widehat{V}(a, r_j, k) \ge V(a, r_j, k)$ on a radius grid $\{r_j\}$, the linear chord interpolation between $\widehat{V}(a, r_j, k)$ and $\widehat{V}(a, r_{j+1}, k)$ is a valid upper bound on $V(a, r, k)$ for all $r \in [r_j, r_{j+1}]$ (even if $\widehat{V}$ itself is not convex after rounding!). Upward rounding of $r \cos(b - a)$ is likewise valid.
3. **Angular discretization error:** Let $0 = \alpha_0 \le \alpha_1 \le \dots \le \alpha_s$ ($s \le k$) be any continuous walk with acute gaps starting at a grid node $\tilde{\alpha}_0 = \gamma_{l_0} \in [0, \pi]$, with initial radius $r \le 1$, and shifted angles $\tilde{\alpha}_j = \gamma_{l_0} + \alpha_j \in [\gamma_{l_0}, \pi]$. Then
   $$
   \sum_{p : \angle_p \ge \gamma_{l_0}} w_p \Bigl(\lVert W_p \rVert M_{\tilde{\alpha}, r}(\angle_p) - B_p\Bigr)_+
   \le V(\gamma_{l_0}, r, k) + \frac{k h^2}{4} \sum_{p : \angle_p \ge \gamma_{l_0}} w_p \lVert W_p \rVert. \tag{3.10}
   $$

*Proof.* (1) Follows immediately from Lemma 3.4(3): for any walk starting at $a$ whose first move (if any) is to $b > a$ with $b - a < \pi/2$, every probe with $a \le \angle_p < b$ achieves its maximum at $a$ (since $b$ and all subsequent nodes are $> \angle_p$), while every probe with $\angle_p \ge b$ has $b$ as an eligible winning node (at a tie $\angle_p = b$, node $b$ achieves $r \cos(b - a) \cos 0 = r \cos(b - a)$, matching the value at $a$). Thus the sum splits cleanly at $b$, and the remaining tail is an arbitrary walk from $b$ with radius $r \cos(b - a)$ and at most $k - 1$ steps. (Repeated nodes are suboptimal since $\cos 0 = 1$, so strict inequality $b > a$ suffices.)

(2) For any fixed sequence of nodes, each term $w_p (c_p r - B_p)_+$ with $c_p \ge 0$ is convex and nondecreasing in $r$ (since $w_p \ge 0$ and $(\cdot)_+$ is convex and nondecreasing). Sums and finite maxima preserve both convexity and monotonicity. Thus $r \mapsto V(a, r, k)$ is convex and nondecreasing, so for $r = (1 - \lambda) r_j + \lambda r_{j+1}$,
$$
V(a, r, k) \le (1 - \lambda) V(a, r_j, k) + \lambda V(a, r_{j+1}, k) \le (1 - \lambda) \widehat{V}(a, r_j, k) + \lambda \widehat{V}(a, r_{j+1}, k).
$$

(3) Fix $\gamma_{l_0}$ and the continuous shifted walk $\gamma_{l_0} = \tilde{\alpha}_0 \le \tilde{\alpha}_1 \le \dots \le \tilde{\alpha}_s \le \pi$ ($s \le k$). Independently round each $\tilde{\alpha}_j$ ($1 \le j \le s$) to a random grid node $\Theta_j \in \{\gamma_{l_j^-}, \gamma_{l_j^+}\}$ (its two adjacent grid nodes, with $\gamma_{l_j^-} \le \tilde{\alpha}_j \le \gamma_{l_j^+}$) chosen so that $\mathbb{E}[\Theta_j] = \tilde{\alpha}_j$ (note $\Theta_j \ge \gamma_{l_0}$ and $\Theta_j \le \pi$ always, because $\gamma_{l_0}$ and $\pi$ are grid nodes!). Then
$$
\operatorname{Var}(\Theta_j) = (\tilde{\alpha}_j - \gamma_{l_j^-})(\gamma_{l_j^+} - \tilde{\alpha}_j) \le \frac{(\gamma_{l_j^+} - \gamma_{l_j^-})^2}{4} \le \frac{h^2}{4}.
$$
Put $\Theta_0 := \tilde{\alpha}_0 = \gamma_{l_0}$. Define the clipped cosine $\cos_+(t) := \max(0, \cos t)$. For any fixed probe $p$ with angle $\angle_p \ge \gamma_{l_0}$, let $j_p \in \{0, \dots, s\}$ be the maximizing index in $M_{\tilde{\alpha}, r}(\angle_p)$ (if $M_{\tilde{\alpha}, r}(\angle_p) = 0$, the excess is $0$ and the bound for $p$ is trivial). Then all steps $1 \le j \le j_p$ and the final gap $\angle_p - \tilde{\alpha}_{j_p}$ are acute, so
$$
M_{\tilde{\alpha}, r}(\angle_p) = r \left(\prod_{j=1}^{j_p} \cos_+(\tilde{\alpha}_j - \tilde{\alpha}_{j-1})\right) \cos_+(\angle_p - \tilde{\alpha}_{j_p}).
$$
Consider replacing $\tilde{\alpha}_1, \dots, \tilde{\alpha}_{j_p}$ by $\Theta_1, \dots, \Theta_{j_p}$ one variable at a time (in any order). Hold all other variables fixed and examine $x \mapsto f(x) := \cos_+(x - u)\,\cos_+(v - x)$ for fixed $u, v \in [0, \pi]$ and $x \in [0, \pi]$.
- The support $\{x \in [0, \pi] : f(x) > 0\}$ is the intersection of $[0, \pi]$ with the open interval $(u - \pi/2, u + \pi/2) \cap (v - \pi/2, v + \pi/2)$, which is a single interval (possibly empty).
- On the interior of this positivity interval, the product-to-sum identity gives $f(x) = \frac{1}{2}(\cos(v - u) + \cos(2x - u - v))$, so $f''(x) = -2 \cos(2x - u - v) \ge -2$.
- Outside the positivity interval, $f(x) = 0$ and $f''(x) = 0 \ge -2$.
- At each endpoint of the positivity interval, $f$ is continuous and its derivative jumps *upward* (from $0$ to $\ge 0$ at a left endpoint, and from $\le 0$ to $0$ at a right endpoint).

Therefore $x \mapsto f(x) + x^2$ is continuous and piecewise $C^2$ with second derivative $\ge 0$ on every piece and nondecreasing one-sided derivative across every join — hence globally **convex** on $[0, \pi]$! For any random variable $X \in [0, \pi]$ with $\mathbb{E}[X] = x$ and $\operatorname{Var}(X) \le h^2/4$, Jensen's inequality gives
$$
\mathbb{E}[f(X) + X^2] \ge f(x) + x^2 \implies \mathbb{E}[f(X)] \ge f(x) - \operatorname{Var}(X) \ge f(x) - \frac{h^2}{4}.
$$
Since every other factor in the product lies in $[0, 1]$ and $r \le 1$, replacing each $\tilde{\alpha}_j$ ($1 \le j \le j_p$) sequentially (by tower property / independence) lowers the expectation of the product by at most $j_p h^2/4 \le k h^2/4$:
$$
\mathbb{E}\bigl[r \Pi_p(\Theta)\bigr] \ge M_{\tilde{\alpha}, r}(\angle_p) - \frac{k h^2}{4},
$$
where $\Pi_p(\Theta) := (\prod_{j=1}^{j_p} \cos_+(\Theta_j - \Theta_{j-1}))\,\cos_+(\angle_p - \Theta_{j_p})$.

Now fix **any** realization $\theta = (\Theta_0, \dots, \Theta_s)$ of the random rounding (which is *independent* of the probe $p$!). For each probe $p$:
- If any factor in $\Pi_p(\theta)$ vanishes (i.e., $|\theta_j - \theta_{j-1}| \ge \pi/2$ for some $j \le j_p$ or $|\angle_p - \theta_{j_p}| \ge \pi/2$), then $\Pi_p(\theta) = 0 \le M_{\text{sorted}(\theta), r}(\angle_p)$.
- Otherwise, stop the walk at the first index $j_*$ where $|\theta_j - \theta_{j-1}| \ge \pi/2$ (note $j_* > j_p$, so $\theta_{j_p}$ is retained!), take the retained nodes $\{\theta_0, \dots, \theta_{j_*-1}\}$ (all lying in the grid and $\ge \gamma_{l_0}$!), and sort them into nondecreasing order $\gamma_{l_0} = \beta_0 \le \beta_1 \le \dots \le \beta_{j_*-1} \le \pi$. Every consecutive edge in $(\theta_0, \dots, \theta_{j_*-1})$ has strictly acute length $|\theta_j - \theta_{j-1}| < \pi/2$, so the exact same gap-charging proof as Lemma 3.4(1) gives
  $$
  r \prod_{j=1}^{j_p} \cos(\theta_j - \theta_{j-1}) \le r_{\text{sorted}}(\theta_{j_p}),
  $$
  and hence $r \Pi_p(\theta) \le M_{\beta, r}(\angle_p)$ (removing duplicates among $\beta_l$ only preserves the sequence since $\cos 0 = 1$)!

Because the sorted grid walk $\beta$ depends only on $\theta$ (not on $p$) and has at most $s \le k$ distinct moves starting at $\gamma_{l_0}$, summing over all probes $p$ with $\angle_p \ge \gamma_{l_0}$ yields, for *every* realization $\theta$,
$$
\sum_{p : \angle_p \ge \gamma_{l_0}} w_p \bigl(\lVert W_p \rVert r \Pi_p(\theta) - B_p\bigr)_+ \le V(\gamma_{l_0}, r, k).
$$
Taking expectations over $\Theta$, applying Jensen's inequality to the convex function $u \mapsto (u - B_p)_+$, and using $1$-Lipschitzness $(u - \varepsilon)_+ \ge u_+ - \varepsilon$ ($\varepsilon \ge 0$), we conclude:
$$
\begin{aligned}
V(\gamma_{l_0}, r, k)
&\ge \sum_{p : \angle_p \ge \gamma_{l_0}} w_p\,\mathbb{E}\bigl[(\lVert W_p \rVert r \Pi_p(\Theta) - B_p)_+\bigr]
\ge \sum_{p : \angle_p \ge \gamma_{l_0}} w_p\,\bigl(\lVert W_p \rVert \mathbb{E}[r \Pi_p(\Theta)] - B_p\bigr)_+ \\
&\ge \sum_{p : \angle_p \ge \gamma_{l_0}} w_p\,\left(\lVert W_p \rVert M_{\tilde{\alpha}, r}(\angle_p) - B_p - \lVert W_p \rVert \frac{k h^2}{4}\right)_+
\ge \sum_{p : \angle_p \ge \gamma_{l_0}} w_p\,\bigl(\lVert W_p \rVert M_{\tilde{\alpha}, r}(\angle_p) - B_p\bigr)_+ - \frac{k h^2}{4} \sum_{p : \angle_p \ge \gamma_{l_0}} w_p \lVert W_p \rVert.
\end{aligned}
$$
Rearranging gives (3.10). $\square$

#### Lemma 3.6 (Second-derivative chord interpolation & parameter-error budget)
Let $f : [a, b] \to \mathbb{R}$ be $C^2$ with $f''(x) \ge -C$ ($C \ge 0$) on $[a, b]$, and put $h := b - a$. Then for every $x = (1 - \lambda) a + \lambda b \in [a, b]$ ($\lambda \in [0, 1]$),
$$
f(x) \le (1 - \lambda) f(a) + \lambda f(b) + \frac{C h^2}{8}. \tag{3.11}
$$
Moreover, if a family $\{f_\alpha\}$ satisfies (3.11) with the same $C$, then $\sup_\alpha f_\alpha$ also satisfies (3.11). Reversing signs, if $f'' \le C$, then $f(x) \ge (1 - \lambda) f(a) + \lambda f(b) - C h^2/8$, preserved by $\inf_\alpha f_\alpha$.

*Proof.* Set $g(x) := f(x) + \frac{C}{2} x^2$; then $g''(x) \ge 0$, so $g$ is convex. Thus $g(x) \le (1 - \lambda) g(a) + \lambda g(b)$, i.e.,
$$
f(x) \le (1 - \lambda) f(a) + \lambda f(b) + \frac{C}{2}\bigl[(1 - \lambda) a^2 + \lambda b^2 - x^2\bigr] = (1 - \lambda) f(a) + \lambda f(b) + \frac{C}{2} \lambda(1 - \lambda) h^2 \le (1 - \lambda) f(a) + \lambda f(b) + \frac{C h^2}{8}.
$$
Taking the supremum over $\alpha$ preserves the inequality since for any single $\alpha$, $f_\alpha(x) \le (1 - \lambda) \sup_\beta f_\beta(a) + \lambda \sup_\beta f_\beta(b) + C h^2/8$. $\square$

*Exact application to the central 5+6 angular walk (P modulo reader correspondence).* Coordinates are $(z, x, y)$ with root $e = (1, 0, 0)$, depth-two anchor direction $b_s(\theta, q) = (\cos \theta, s \sin \theta \cos q, \sin \theta \sin q)$ ($s = -1$ for the $5$-arm, $s = +1$ for the $6$-arm), $n = (\cos \theta + \cos \delta)/2$, and negative probe $W(u, q) = (z, u, d(q) z)$ with $u \in [-1, 1]$, $h(u) = 1 - |u|$, $z = -h(u) - \tau u$ ($\tau = 15/1000$). The piecewise-linear shear has nodes $(\tan(q_j/2), d_j) = (j/100, 12j/1000)$ for $j = 0, \dots, 10$, so $|d(q)| \le 120/1000 \le 1/4$ and $d''(q) = 0$ on each slice. Because $dq/d(\tan(q/2)) = 2/(1 + t^2) \ge 2/(1 + t_{\max}^2)$, each slice has $|d'(q)| \le \frac{12/1000}{2(1/100)/(1 + t_{\max}^2)} = \frac{3}{5}(1 + t_{\max}^2) \le \frac{3}{5}(1 + 0.01) < 1$ (checked explicitly at every slice $j = 1, \dots, 10$ via $\frac{12}{1000} \le \frac{200}{10000(1 + (j/100)^2)}$), and $h_q = q_j - q_{j-1} \le 2 \cdot \frac{1}{100} = \frac{1}{50}$.

1. **Second derivative in $q$:** Rotating $(x, y)$ by $q$ so the anchor transverse axis lies along $(1, 0)$ maps $p(q) = (u, d(q) z)$ to $v(q) = R(-q) p(q)$. Differentiating twice (using $p'(q) = (0, d' z)$ and $p''(q) = 0$, $J(a, b) = (b, -a)$):
   $$
   v''(q) = R(-q)\bigl(-p(q) + 2 J p'(q)\bigr) \implies \lVert W_{\text{rot}}''(q) \rVert = \lVert -p(q) + 2 J p'(q) \rVert \le \lVert p(q) \rVert + 2 |d'| |z| \le \sqrt{z^2 + u^2 + z^2/16} + 2 |z| =: A(W).
   $$
   (In `general/verify.py:178`, `Q` sums $w_p(\lfloor\sqrt{z^2 + x^2 + (z//4)^2}\rfloor + 2 + 2|z|)$ across all negative rays, adding $+2$ to absorb integer truncation of `y = z*d//1000` and `isqrt`.) Applying a fixed rotation by $\theta_0$ (or $\theta$) preserves the Euclidean norm of the second derivative. For a fixed shifted angle $t + \alpha \in [0, \pi]$ (with $t = \theta - \theta_0$), the angular score factor $Z_0 \cos(t + \alpha) + Y_0 \sin(t + \alpha)$ equals $\max_{\lVert v \rVert = 1, v \cdot e_{\theta_0} = \cos(t + \alpha)} v \cdot W_{\text{rot}}(q)$ (since $\sin(t + \alpha) \ge 0$), so by Lemma 3.6 its chord error in $q$ is at most $A(W) h_q^2 / 8$ (and with $r_j \le 1$, also after multiplying by $r_j$ and taking $\max$ over walks and $(\cdot - B)_+$).
2. **Second derivatives in $t = \theta - \theta_0$ and $\delta$ (at each $q$-endpoint):** Keeping the relative suffix angles $\alpha_s$ fixed (even if $t_1 + \alpha_s$ slightly crosses $\pi$), consider $g(t, \delta) := n(t, \delta)\,\bigl(Z_0 \cos(t + \alpha_s) + Y_0 \sin(t + \alpha_s)\bigr)$, where $Z_0^2 + Y_0^2 = \lVert W \rVert^2$ and $n = (\cos(\theta_0 + t) + \cos \delta)/2 \in [0, 1]$. Put $S_\alpha := Z_0 \cos(t + \alpha_s) + Y_0 \sin(t + \alpha_s)$; then $|S_\alpha|, |S_\alpha'| \le \lVert W \rVert$ and $S_\alpha'' = -S_\alpha$, while $|n'|, |n''| \le 1/2$. By the product rule:
   $$
   |\partial_t^2 g| = |n'' S_\alpha + 2 n' S_\alpha' + n S_\alpha''| \le \tfrac{1}{2}\lVert W \rVert + 2(\tfrac{1}{2})\lVert W \rVert + 1\cdot\lVert W \rVert = \tfrac{5}{2}\lVert W \rVert,
   $$
   $$
   |\partial_\delta^2 g| = \bigl|(-\tfrac{1}{2}\cos \delta)\,S_\alpha\bigr| \le \tfrac{1}{2}\lVert W \rVert.
   $$
   (In fact $|\partial_t^2 g| \le \frac{3}{2} \lVert W \rVert$ by Cauchy–Schwarz on $\cos\theta S_\alpha + \sin\theta S_\alpha'$; $\frac{5}{2}\lVert W \rVert$ is even more conservative.) Subtracting $B$, multiplying by $r_s \le 1$, applying Lemma 3.6 in $t$ and $\delta$, and taking $(\cdot)_+$ and $\max$ over walks gives chord errors $\frac{5}{16} \lVert W \rVert h_t^2$ and $\frac{1}{16} \lVert W \rVert h_\delta^2$.
3. **Discarding $t_c + \alpha_s > \pi$ at corners:** At any $t \in [t_0, t_1]$ where $\alpha_s$ was retained, $t + \alpha_s \le \pi$. At the upper corner $t_1 \ge t$, if $t_1 + \alpha_s > \pi$, note that $\gamma_0 \ge t_1$ (checked explicitly on all rays via `min(y*nodes(m)[end][0] - v*nodes(m)[end][1]) >= 10*T`) and $t \ge 0$, so $0 < t_1 + \alpha_s - \gamma_0 \le \pi + (t_1 - t) - \gamma_0 \le \pi - t \le \pi$. Hence $\sin(t_1 + \alpha_s - \gamma_0) \ge 0$, so by Lemma 3.4(3), $r_s \cos(t_1 + \alpha_s - \gamma_0) \le r_{s-1} \cos(t_1 + \alpha_{s-1} - \gamma_0)$! Repeating drops every shifted angle $> \pi$ without decreasing the maximum (and $t_1 + \alpha_0 = t_1 \le \gamma_0 \le \pi$ is never dropped).
4. **Combined negative error (per unit weight):** Adding the $q$-error, $t$-error, $\delta$-error, and rounding error (Lemma 3.5(3), $k_{\text{dp}} h_t^2 / 4$ with $k_{\text{dp}} = k - 2 \in \{3, 4\}$) gives
   $$
   \frac{A(W)\,h_q^2}{8} + \lVert W \rVert\,\frac{(4 k_{\text{dp}} + 5)\,h_t^2 + h_\delta^2}{16},
   $$
   with $h_q \le 2/100$, $h_\delta \le 2/100$, and $h_t \le 2/m$ (since $\frac{d}{du}(2 \arctan u) = \frac{2}{1 + u^2} \le 2$; matching `general/verify.py:185` and `dp-audit/replay.py:201` via $(4k_{\text{dp}}+5)10^4 + m^2$ over $40000 m^2$).
5. **Positive-side witness errors:** On the half facing arm $s$, write $Z := b(\theta, q) \cdot (-W)$ (`Z = (z*a + x*w)//T - 24` in `general/verify.py:208`, checked $\ge 0$ on every ray; at $u = 0$, $Z = \cos \theta + d \sin \theta \sin q > 0$; at $u = 1$, $Z \ge \sin \theta \cos q - 0.015(1 + 1/4) > 0$) and $Y := \lVert (-W)_\perp \rVert$ (bounded up by `isqrt(r^2 - Z^2) + 1`).
   - *Root:* $e \cdot (-W) = -z$ is exact (independent of $\theta, \delta, q$).
   - *Anchor:* $n Z$ has the same second-derivative bounds $A(W)$, $\frac{5}{2}\lVert W \rVert$, $\frac{1}{2}\lVert W \rVert$, giving deductions `adj` $= \lceil A(W) h_q^2 / 8 \rceil$ and $\lceil \lVert W \rVert (5 h_t^2 + h_\delta^2)/16 \rceil$ from $\max(0, n - 10) Z / T$ (matching `general/verify.py:212-213`, where `n - 10` covers trig rounding of `(ca*c - sa*s)//T` and `cd`).
   - *Parent:* the first row is $(e + v)/2$ with $\lVert v \rVert \le 1$ and $v \cdot b \ge \cos \delta$. Since $Z = b \cdot (-W) \ge 0$ and $\cos \delta > 0$, the unconstrained minimizer $+W/\lVert W \rVert$ lies outside the cap $\{v \cdot b \ge \cos \delta\}$ (or on its boundary when $Z = 0$), so the minimum occurs on the boundary circle $\lVert v \rVert = 1, v \cdot b = \cos \delta$, giving
     $$
     a_1 \cdot (-W) \ge \frac{-z + Z \cos \delta - Y \sin \delta}{2} = \frac{-z}{2} + \frac{1}{2} \min_{\lVert v \rVert = 1,\, v \cdot b = \cos \delta} v \cdot (-W).
     $$
     For each fixed relative unit vector $v$ rotated coherently with $b(\theta, q)$, the linear score $\frac{1}{2} v(\theta, q) \cdot (-W(q))$ has second derivatives bounded in magnitude by $A(W)/2$ in $q$, $\lVert W \rVert/2$ in $\theta$, and $\lVert W \rVert/2$ in $\delta$. By Lemma 3.6 (for $\inf$), the deductions are $\lceil \text{adj}/2 \rceil$ and $\lceil \lVert W \rVert (h_t^2 + h_\delta^2)/16 \rceil$ (matching `general/verify.py:214` and `dp-audit/replay.py:219,232`).
   Because the *same* multilinear weights $(1-\lambda_q, \lambda_q) \otimes (1-\lambda_t, \lambda_t) \otimes (1-\lambda_\delta, \lambda_\delta)$ apply to both the negative excess and the positive convex cost (Section 4.1), picking a single witness valid on all $8$ corners of a cell allows bounding the weighted sum by the maximum over the $8$ corners. *(The exact correspondence between these derivations and the integer loops in `general/verify.py` and `dp-audit/replay.py` is audited in Section 8.)*

---

### 3.5 Exact rational half-angle chart

Let $P_0 := 16384 = 2^{14}$. An index $x \in [0, 2P_0]$ represents the angle
$$
g(x) := \begin{cases} 2 \arctan(x / P_0), & 0 \le x \le P_0, \\ \pi - 2 \arctan((2P_0 - x) / P_0), & P_0 < x \le 2P_0. \end{cases}
$$
Writing $u := \min(x, 2P_0 - x)$, the half-angle tangent identities give exact rational coordinates
$$
\cos g(x) = \frac{\sigma(x)(P_0^2 - u^2)}{P_0^2 + u^2}, \qquad \sin g(x) = \frac{2 P_0 u}{P_0^2 + u^2} \ge 0, \qquad \sigma(x) := \begin{cases} +1, & x \le P_0, \\ -1, & x > P_0. \end{cases}
$$
Notice $g$ is strictly increasing from $0$ to $\pi$, with $g(P_0) = \pi/2$ and $g(2P_0 - x) = \pi - g(x)$. For any closed interval $[a, b] \subseteq [0, \pi]$ and any $(z, x) \in \mathbb{R}^2$, consider $\phi(\theta) = z \cos \theta + x \sin \theta$. Its critical points satisfy $(z, x) \parallel (\cos \theta, \sin \theta)$ (since $\phi'(\theta) = -z \sin \theta + x \cos \theta = 0$).
- If $x > 0$ and the unit vector $(z, x)/\lVert (z, x) \rVert$ lies in $[a, b]$ (equivalently $x \cos a \ge z \sin a$ and $x \cos b \le z \sin b$), then the maximum is $\lVert (z, x) \rVert$, rounded up by $\lfloor \sqrt{z^2 + x^2} \rfloor + 1$.
- Otherwise, no interior maximum exists on $(a, b)$ (if $x < 0$, any interior critical point has $\phi''(\theta) = -\phi(\theta) = +\lVert(z, x)\rVert > 0$, a *minimum*!), so $\max_{\theta \in [a, b]} \phi(\theta) = \max(\phi(a), \phi(b))$, rounded up by ceiling division.

This validates `high` / `sup` for **all** signs of $(z, x)$. Negating gives rigorous lower bounds: $\min_{[a, b]} \phi = -\max_{[a, b]}(-\phi)$.

---

## 4. Sector Estimates, Four-Corner Accounting, and Shared-Terminal Slopes (`paper.tex:382`)

### 4.1 Polar sector cost and monotonicity/convexity

Fix a central plane $E$ and a nonzero linear height $H : E \to \mathbb{R}$. On a cone sector spanned by linearly independent vectors $u, w \in E$ on which $H$ does not change sign, parametrize $X = r\bigl((1 - s) u + s w\bigr)$ with $r > 0$, $0 \le s \le 1$. The Jacobian is $|\det(u, w)|\,r\,dr\,ds$, and $X \in K \iff r \le 1/G((1 - s) u + s w)$, so the contribution to $\int_{K \cap E} H_+^2\,dA$ is
$$
\frac{|\det(u, w)|}{4} \int_0^1 \frac{H((1 - s) u + s w)^2}{G((1 - s) u + s w)^4}\,ds. \tag{4.1}
$$

#### Lemma 4.1 (Sector cost and triangle bounds)
For $\alpha, \beta \in \mathbb{R}$ and $x, y > 0$, define
$$
C(\alpha, \beta; x, y) := \int_0^1 \frac{((1 - s)\alpha + s\beta)^2}{((1 - s)x + sy)^4}\,ds = \frac{\alpha^2 y^2 + \alpha \beta x y + \beta^2 x^2}{3 x^3 y^3}. \tag{4.2}
$$
1. *(Inner triangle.)* If $G(u) \le x$ and $G(w) \le y$ ($x, y > 0$), then the integral in (4.1) with $\alpha = H(u), \beta = H(w)$ is $\ge C(\alpha, \beta; x, y)$.
2. *(Outer triangle.)* If there exists a **single common** polar point $p \in P$ with $p \cdot u \ge x > 0$ and $p \cdot w \ge y > 0$, then the integral in (4.1) is $\le C(\alpha, \beta; x, y)$.

*Proof.* Set $\tau := (1 - s) x + s y$, so $1 - s = \frac{y - \tau}{y - x}$ and $s = \frac{\tau - x}{y - x}$ (assume $x \ne y$; if $x = y$, direct integration gives $\frac{\alpha^2 + \alpha\beta + \beta^2}{3 x^4}$, matching (4.2)). Write $(1 - s)\alpha + s\beta = \frac{(\alpha y - \beta x) + (\beta - \alpha)\tau}{y - x}$. Equivalently, make the projective substitution $t = \frac{s y}{(1 - s) x + s y} \in [0, 1]$, so $1 - t = \frac{(1 - s) x}{(1 - s) x + s y}$! Check the differential:
$$
\frac{dt}{ds} = \frac{x y}{((1 - s) x + s y)^2}, \qquad \frac{1}{(1 - s) x + s y} = \frac{1 - t}{x} + \frac{t}{y}.
$$
Hence
$$
\frac{((1 - s)\alpha + s\beta)^2}{((1 - s) x + s y)^4}\,ds = \frac{1}{x y} \left((1 - t)\frac{\alpha}{x} + t\frac{\beta}{y}\right)^2 dt.
$$
Integrating over $t \in [0, 1]$ gives immediately (for *both* $x \ne y$ and $x = y$!):
$$
C(\alpha, \beta; x, y) = \frac{1}{3 x y}\left(\frac{\alpha^2}{x^2} + \frac{\alpha \beta}{x y} + \frac{\beta^2}{y^2}\right) = \frac{\alpha^2 y^2 + \alpha \beta x y + \beta^2 x^2}{3 x^3 y^3}.
$$
For (1), convexity of $G$ gives $G((1 - s) u + s w) \le (1 - s) G(u) + s G(w) \le (1 - s) x + s y$, so $G^{-4} \ge ((1-s)x + sy)^{-4}$. For (2), $p \in P$ implies $G((1 - s) u + s w) \ge p \cdot ((1 - s) u + s w) = (1 - s)(p \cdot u) + s(p \cdot w) \ge (1 - s) x + s y > 0$, so $G^{-4} \le ((1-s)x + sy)^{-4}$. *(Crucially, two unrelated witnesses $p_1, p_2$ at $u$ and $w$ do **not** suffice for (2), because $\max(p_1 \cdot, p_2 \cdot)$ can dip below the chord.)* $\square$

*Joint convexity in $(x, y)$.* For fixed $\alpha, \beta$, the function $g \mapsto g^{-4}$ is convex on $(0, \infty)$, so $(x, y) \mapsto ((1-s)x + sy)^{-4}$ is convex on $(0, \infty)^2$. Multiplying by $((1-s)\alpha + s\beta)^2 \ge 0$ and integrating over $s \in [0, 1]$ proves that $C(\alpha, \beta; x, y)$ is **jointly convex** in $(x, y) \in (0, \infty)^2$ (justifying multilinear chord interpolation of positive sector upper bounds in Section 3.4).

---

### 4.2 Constant-determinant fan parameterization

For integer $N \ge 2$, define rays indexed by $l \in \{-N, \dots, N\}$ with heights $t_l := N - |l| \ge 0$ and base coordinates $(t_l, l) \in \mathbb{R}^2$. For every adjacent pair $(l, l + 1)$ ($-N \le l < N$):
- If $l \ge 0$: $t_l = N - l$, $t_{l+1} = N - l - 1$, so $t_l(l + 1) - l t_{l+1} = (N - l)(l + 1) - l(N - l - 1) = N$.
- If $l < 0$: $t_l = N + l$, $t_{l+1} = N + l + 1$, so $t_l(l + 1) - l t_{l+1} = (N + l)(l + 1) - l(N + l + 1) = N$.

Thus every fan obtained by applying an injective linear map $L : \mathbb{R}^2 \to E$ to $(t_l, l)$ — specifically:
1. spine fan: $W_l = (16 t_l - h l,\; h t_l + 16 l)$ (det $= 256 + h^2 > 0$, height $t_l$);
2. fork fan: $W_l = (16(16 t_l - h l),\; 256 l,\; d(16 t_l - h l))$ (linear map of rank $2$, height $t_l$);
3. central 5+6 ring fan: $W_j = (t_j - 0.015 \sigma j,\; \sigma j,\; (d/1000) z_j)$ (height $z + 0.015 x = t_j$, constant area element)

— spans the entire open half-plane $\{H > 0\}$ (with opposite rays $-W_l$ spanning $\{H < 0\}$) with **constant** $|\det(W_l, W_{l+1})|$. Notice that at $l = \pm N$, $t_{\pm N} = 0$, so the extreme rays lie on $\{H = 0\}$ and $W_{-N} = -W_N$. Dividing out the common positive factor $|\det(L)| N / 12$ yields the scaled integer sector cost
$$
\widetilde{C}(a, b; u, v) := \frac{(a v)^2 + (a v)(b u) + (b u)^2}{(u v)^3}, \qquad (a, b) = (t_l, t_{l+1}). \tag{4.3}
$$
On the integer support scale $T = 10^8$, define the floored sector cost `sector(a, b, u, v) := floor(T^6 * ((a*v)^2 + (a*v)*(b*u) + (b*u)^2) / (u*v)^3)`. Notice `T^6 * C(a, b; u, v)` is homogeneous of degree $2$ in $(a, b)$ and degree $-4$ in $(u, v)$: multiplying heights $(a, b)$ by $65536$ (in fork fans) or dividing supports $(u, v)$ by $256$ (in `smallnorm`) multiplies all sector costs identically by $65536^2 = 256^4$, reducing relative flooring loss without changing the inequality. (In `general`/`dp-audit`, the analogous fan uses $W(u) = (-1 + |u| - \tau u,\; u,\; d(-1 + |u| - \tau u))$ over $u \in [-1, 1]$ with height $1 - |u|$ and constant step $du = 1/N$.)

---

### 4.3 Signed sector comparison, mixed derivative, and four-corner flooring accounting

#### Lemma 4.2 (Exact mixed derivative and four-corner supermodularity)
For $\alpha, \beta \ge 0$ (not both zero) and $x, y > 0$, the sector cost $C(x, y) := C(\alpha, \beta; x, y)$ of (4.2) satisfies:
$$
\frac{\partial C}{\partial x} = -4 \int_0^1 \frac{(1 - s) H(s)^2}{((1 - s)x + sy)^5}\,ds \le 0, \qquad
\frac{\partial C}{\partial y} = -4 \int_0^1 \frac{s H(s)^2}{((1 - s)x + sy)^5}\,ds \le 0,
$$
$$
\frac{\partial^2 C}{\partial x\,\partial y} = 20 \int_0^1 \frac{s(1 - s) H(s)^2}{((1 - s)x + sy)^6}\,ds \ge 0, \tag{4.4}
$$
where $H(s) := (1 - s)\alpha + s\beta$. Consequently, for any ordered endpoints $0 < x_0 \le x_1$ and $0 < y_0 \le y_1$,
$$
C(x_1, y_1) + C(x_0, y_0) \ge C(x_1, y_0) + C(x_0, y_1). \tag{4.5}
$$
Equivalently, for any two positive pairs $S = (S_u, S_w)$ and $L = (L_u, L_w)$ and any baseline pair $B = (B_u, B_w)$ with $0 < B_u \le \min(S_u, L_u)$ and $0 < B_w \le \min(S_w, L_w)$,
$$
C(\max(S, L)) \ge C(S) + C(L) - C(\min(S, L)) \ge C(S) + C(L) - C(B), \tag{4.6}
$$
where $\max$ and $\min$ are taken componentwise.

*Proof.* Differentiating under the integral sign gives (4.4) directly (also visible term-by-term from the closed form $\frac{\alpha^2}{3} x^{-3} y^{-1} + \frac{\alpha\beta}{3} x^{-2} y^{-2} + \frac{\beta^2}{3} x^{-1} y^{-3}$, since $\frac{\partial^2}{\partial x \partial y}(x^{-p} y^{-q}) = p q x^{-p-1} y^{-q-1} > 0$ for $p, q > 0$). By the fundamental theorem of calculus,
$$
C(x_1, y_1) - C(x_1, y_0) - C(x_0, y_1) + C(x_0, y_0) = \int_{x_0}^{x_1} \int_{y_0}^{y_1} \frac{\partial^2 C}{\partial x\,\partial y}\,dy\,dx \ge 0.
$$
For (4.6), let $x_0 = \min(S_u, L_u) \le \max(S_u, L_u) = x_1$ and $y_0 = \min(S_w, L_w) \le \max(S_w, L_w) = y_1$. Either $\{S, L\} = \{(x_0, y_0), (x_1, y_1)\}$ (in which case $C(\max) + C(\min) = C(S) + C(L)$ with equality) or $\{S, L\} = \{(x_0, y_1), (x_1, y_0)\}$ (in which case (4.5) gives $C(\max) + C(\min) \ge C(S) + C(L)$). Finally, $B \le \min(S, L)$ and monotonicity give $C(\min(S, L)) \le C(B)$, so $-C(\min(S, L)) \ge -C(B)$. $\square$

*How (4.6) is used in both separation modes:*
1. **Two-arm separation (`3+8`, `4+7` high, `5+6` ring).** Fix a common artificial baseline $B_l > 0$ covering all shallow/free labels. For the true negative-side scores $s_l$ (short arm) and $\ell_l$ (long arm), set $S_l := \max(B_l, s_l)$ and $L_l := \max(B_l, \ell_l)$. Then $\max(S_l, L_l) = \max(B_l, s_l, \ell_l)$ bounds the true negative gauge $G(-W_l)$, and $B_l \le \min(S_l, L_l)$. By (4.6), on every sector,
   $$
   C(\text{true neg}) \ge C(\max(S, L)) \ge C(S) + C(L) - C(B).
   $$
   Because this is applied to the *actual* score vectors $S, L$ before making independent estimates, each arm can separately invoke its single-terminal slope bound (Section 4.4) without coupling the two unknown terminal slopes!
2. **Two-terminal sharing (`arc == 2` in spine boxes, and `smallnorm`).** Let $F_l = \max(o_l, c_l, c'_l)$ be the unshared cap vector, where $c_l$ caps terminal 1 (with non-terminal fallback $p_l \le c_l$) and $c'_l$ caps terminal 2 (with fallback $p'_l \le c'_l$), and $o_l$ caps all remaining rows. Let $t_l \le c_l$ and $t'_l \le c'_l$ be the true linear scores of the two terminals. Define
   $$
   X_l := \max(o_l, c'_l, p_l, t_l) \quad (\text{only terminal 1 restricted}), \qquad Y_l := \max(o_l, c_l, p'_l, t'_l) \quad (\text{only terminal 2 restricted}).
   $$
   Then componentwise $\min(X_l, Y_l) = \max(o_l, \max(p_l, t_l), \max(p'_l, t'_l))$ still upper-bounds every actual negative score on ray $l$, while $\max(X_l, Y_l) = \max(o_l, c_l, c'_l) = F_l$. By monotonicity and (4.6),
   $$
   C(\text{true neg}) \ge C(\min(X, Y)) \ge C(X) + C(Y) - C(\max(X, Y)) = C(X) + C(Y) - C(F). \tag{4.7}
   $$
   *(In the `verify_twelve.py` spine code for `arc == 2`, $p'_l = 0$ is absorbed into $o_l$ since `out` already includes $D_0$ without the unique root terminal; in `smallnorm`, `min(u, a0)` replaces $p_l$ because both $u$ and $a_0$ are valid upper bounds on the fallback.)*

*Exact integer flooring bookkeeping (one unit per sector vs. one unit per ray).* Write $\lfloor C \rfloor$ for the integer-scaled floored sector cost `sector(...)` (on scale $T^6$).
- **Two-arm separation:** On each sector $e$, $\lfloor C(B) \rfloor + 1 > C(B)$ strictly, so
  $$
  C(\text{true neg}) \ge C(S) + C(L) - C(B) > \lfloor C(S) \rfloor + \lfloor C(L) \rfloor - \bigl(\lfloor C(B) \rfloor + 1\bigr).
  $$
  Summing over all $2N$ sectors, with $A := \sum_{e=1}^{2N} (\lfloor C_e(B) \rfloor + 1)$, $\text{neg}_S \le \sum \lfloor C_e(S) \rfloor$, $\text{neg}_L \le \sum \lfloor C_e(L) \rfloor$, and upper positive sums $\text{pos}_S := \sum_{e \in \mathcal{E}_S} (\lfloor C_e(\text{wit}) \rfloor + 1)$ and $\text{pos}_L := \sum_{e \in \mathcal{E}_L} (\lfloor C_e(\text{wit}) \rfloor + 1)$ over a partition $\mathcal{E}_S \sqcup \mathcal{E}_L$ of the $2N$ positive sectors:
  $$
  \int_{K \cap E} (-H)_+^2 - 8 \int_{K \cap E} H_+^2 \quad (\text{scaled}) \quad > \quad (\text{neg}_S - 8\,\text{pos}_S) + (\text{neg}_L - 8\,\text{pos}_L) - A.
  $$
  Thus proving $\text{neg}_S - 8\,\text{pos}_S > Q$ and $\text{neg}_L - 8\,\text{pos}_L > A - Q$ yields a **strictly positive** excess over $8$ (contradicting (2.8)).
- **Two-terminal sharing:** From (4.7), on each sector $e$, writing $\text{gain}_1 := \sum_e (\lfloor C_e(X) \rfloor - \lfloor C_e(F) \rfloor)$ and $\text{gain}_2 := \sum_e (\lfloor C_e(Y) \rfloor - \lfloor C_e(F) \rfloor)$, we have
  $$
  C_e(\text{true neg}) \ge \lfloor C_e(X) \rfloor + \lfloor C_e(Y) \rfloor - \bigl(\lfloor C_e(F) \rfloor + 1\bigr).
  $$
  Summing over all $2N$ sectors gives
  $$
  \sum_{e=1}^{2N} C_e(\text{true neg}) \ge \sum_{e=1}^{2N} \lfloor C_e(F) \rfloor + \text{gain}_1 + \text{gain}_2 - 2N.
  $$
  Because there are $2N$ sectors and $2N + 1$ rays (`len(rr) = 2N + 1`), both readers deduct **`len(rr) = 2N + 1`** — exactly **one unit per ray**, which is one unit *more* conservative than the tight deduction $2N$ (one unit per sector). Note that in the `smallnorm` and `arc == 2` paths, `gain_1` is bounded below by the exact minimum of the decision tree for terminal 1 (`exact=True`), and `gain_2` is added via the second `shared` call against `8 * pos - gain_1 + len(rr)`.
- **Strict negative-interior tightening (`low/separate.py`, `central/check_low.py`):** In the fan `W_l = (16 t_l - h l, h t_l + 16 l)` with $|h| \le 3 < 16$, the transverse coordinate $x_l = h t_l + 16 l$ increases by $16 \pm h \ge 13 > 0$ at every step, so $\{l : x_l < 0\}$ is a prefix. If both $x_j < 0$ and $x_{j+1} < 0$, then *every* sector touching ray $j$ has $x < 0$ at both endpoints. On $\{x < 0\}$, the short arm equals $B_{\text{orig}}$ identically, so $C(S) - C(B_{\text{orig}}) = 0$ *before* rounding, and hence on such a sector $C(\max(S, L)) = C(L)$ holds directly with *any* valid long-side upper vector $L_{\text{tight}}$ dominating the actual short+long scores (keeping $A = \sum (\lfloor C(B_{\text{orig}}) \rfloor + 1)$ and $Q$ untouched!).

*(Reciprocal-fourth tangent bound for the sorted walk.)* Since $g \mapsto g^{-4}$ is convex on $(0, \infty)$, for any $g, C > 0$, $g^{-4} \ge C^{-4} - 4 C^{-5}(g - C) = 5 C^{-4} - 4 C^{-5} g$. On an interval $[u_{i-1}, u_i]$ of width $1/N$ with nonnegative linear height $h(s) = (1-s)a + sb$ and convex gauge $G(s) \le (1-s)g_{i-1} + s g_i$:
$$
\frac{1}{N} \int_0^1 \bigl((1-s)a + sb\bigr)^2 \bigl(5 C^{-4} - 4 C^{-5}((1-s)g_{i-1} + s g_i)\bigr)\,ds
= \frac{5(a^2 + ab + b^2)}{3 N C^4} - \frac{3a^2 + 2ab + b^2}{3 N C^5} g_{i-1} - \frac{a^2 + 2ab + 3b^2}{3 N C^5} g_i. \tag{4.8}
$$
Flooring the constant term and ceiling each nonnegative weight gives a rigorous lower bound on $\int_{-1}^1 h^2 G^{-4}\,du$.

---

### 4.4 Shared-terminal slope test (`shared` / `shared_gain`)

Suppose a single terminal row $a_*$ has true negative-side scores $s_k := a_* \cdot (-W_k)$ that are linear in $(t_k, l_k)$ ($k = 0, \dots, 2N$, $l_k = k - N$, $t_k = N - |l_k|$):
$$
s_k = \alpha t_k + \beta l_k \le c_k \qquad (0 \le k \le 2N),
$$
where $c_k \ge 0$ are known caps, $b_k > 0$ are the combined caps of all *other* rows (including the pre-terminal cap), and $F_k := \max(b_k, c_k)$.

#### Lemma 4.3 (Extrapolated-chord slope dichotomy and balanced decision tree)
For any interior index $i \in \{1, \dots, 2N - 1\}$ and direction $d \in \{+1, -1\}$, write $p := l_i$, $h := t_i > 0$, $g := t_{i+d} \ge 0$. Then:
1. $h(p + d) - p g = d N$.
2. Let $f_{i, d}(t, l) := \frac{d}{N}\bigl[(t(p + d) - l g) c_i + (h l - p t) c_{i+d}\bigr]$ be the unique linear form agreeing with $c$ at $i$ and $i + d$, with slope coefficient $B_{i, d} := \frac{d}{N}(h c_{i+d} - g c_i)$.
3. For any $i \in \{1, \dots, 2N - 2\}$, setting $B_i := B_{i, +1} = B_{i+1, -1}$:
   - if $\beta \le B_i$, then $s_k \le f_{i, +1}(t_k, l_k)$ for all $k \in \{i + 1, \dots, 2N\}$;
   - if $\beta \ge B_i$, then $s_k \le f_{i+1, -1}(t_k, l_k)$ for all $k \in \{0, \dots, i\}$.
   In particular, defining `gain(i, +1)` as the change in sector sum over sectors $[i, 2N]$ when replacing $F_k$ by $\max(b_k, \min(c_k, \lceil f_{i,+1}(t_k, l_k) \rceil))$ for $k > i$ (keeping $F_i$ at $i$), and symmetrically `gain(i, -1)` over $[0, i]$, the recursive predicate `rec(l, u, left, right)` initialized at `rec(1, 2N - 1, 0, 0)` with midpoint $m = \lfloor (l + u)/2 \rfloor$ and branches
   $$
   \text{rec}(l, m, \text{left}, \text{gain}(m, +1)) \quad \text{and} \quad \text{rec}(m + 1, u, \text{gain}(m + 1, -1), \text{right})
   $$
   returns a valid lower bound on $\sum_{e} C_e(\max(b, s)) - \sum_e C_e(F)$ for **all** $(\alpha, \beta) \in \mathbb{R}^2$ satisfying $s_k \le c_k$ — with **no** convexity or slope-ordering assumption on the cap vector $c$!

*Proof.* (1) Verify in all four sign cases of $p$ and $d$:
- $p \ge 0, d = +1$: $(N - p)(p + 1) - p(N - p - 1) = N$.
- $p \le -1, d = +1$: $(N + p)(p + 1) - p(N + p + 1) = N$.
- $p \ge 1, d = -1$: $(N - p)(p - 1) - p(N - p + 1) = -N$.
- $p \le 0, d = -1$: $(N + p)(p - 1) - p(N + p - 1) = -N$.

(2) Check at $(h, p)$: $\frac{d}{N}(h(p+d) - pg) c_i + 0 = c_i$. At $(g, p+d)$: $0 + \frac{d}{N}(h(p+d) - pg) c_{i+d} = c_{i+d}$. The coefficient of $l$ is $\frac{d}{N}(h c_{i+d} - g c_i) = B_{i, d}$. Notice $f_{i, +1} = f_{i+1, -1}$ (both pass through the two points $i, i+1$), so $B_{i, +1} = B_{i+1, -1}$.

(3) Take $i \in \{1, \dots, 2N - 2\}$, so both $t_i > 0$ and $t_{i+1} > 0$. Write $\Delta(t, l) := (\alpha t + \beta l) - f_{i, +1}(t, l) = (\alpha - A_i) t + (\beta - B_i) l$. By hypothesis, $\Delta(t_i, l_i) \le 0$ and $\Delta(t_{i+1}, l_{i+1}) \le 0$.
- For any $k \ge i + 1$ ($l_k \ge l_{i+1}$):
  $$
  \Delta(t_k, l_k) = \frac{t_k}{t_{i+1}}\,\Delta(t_{i+1}, l_{i+1}) + (\beta - B_i)\,\frac{t_{i+1} l_k - l_{i+1} t_k}{t_{i+1}}.
  $$
  Check that $t_{i+1} l_k - l_{i+1} t_k \ge 0$ for all $l_k \ge l_{i+1}$: if $l_{i+1} \ge 0$, then $(N - l_{i+1}) l_k - l_{i+1}(N - l_k) = N(l_k - l_{i+1}) \ge 0$; if $l_{i+1} < 0$ and $l_k \le 0$, then $(N + l_{i+1}) l_k - l_{i+1}(N + l_k) = N(l_k - l_{i+1}) \ge 0$; if $l_{i+1} < 0 < l_k$, then $t_{i+1} l_k > 0$ and $-l_{i+1} t_k \ge 0$. (This even holds at the extreme ray $k = 2N$ where $t_{2N} = 0, l_{2N} = N$!) Hence when $\beta \le B_i$, both terms are $\le 0$, giving $s_k \le f_{i, +1}(t_k, l_k)$.
- Symmetrically, for any $k \le i$ ($l_k \le l_i$):
  $$
  \Delta(t_k, l_k) = \frac{t_k}{t_i}\,\Delta(t_i, l_i) + (\beta - B_i)\,\frac{t_i l_k - l_i t_k}{t_i}.
  $$
  By the same check, $t_i l_k - l_i t_k \le 0$ for all $l_k \le l_i$ (including $k = 0$ where $t_0 = 0, l_0 = -N$). Hence when $\beta \ge B_i$, both terms are $\le 0$, giving $s_k \le f_{i, +1}(t_k, l_k) = f_{i+1, -1}(t_k, l_k)$.

Finally, prove by induction on $u - l$ the invariant of `rec(l, u, left, right)`: for every feasible $(\alpha, \beta)$ satisfying the accumulated slope cuts (which restrict $s$ on $[0, l]$ with gain $\ge \text{left}$, and on $[u, 2N]$ with gain $\ge \text{right}$, noting $l \le u$ makes the sector ranges $[0, l]$ and $[u, 2N]$ **disjoint**!), the total gain is at least $\text{left} + \text{right}$ (since every remaining sector in $[l, u]$ has nonnegative gain as $\max(b, s) \le F$). At $l = u$, the disjoint ranges $[0, l]$ and $[l, 2N]$ partition all $2N$ sectors. For $l < u$, $m = \lfloor (l+u)/2 \rfloor$ satisfies $1 \le l \le m < m + 1 \le u \le 2N - 1$, so $m \in \{1, \dots, 2N - 2\}$ and both $t_m, t_{m+1} > 0$. Either $\beta \le B_m$ (replacing the suffix gain on $[u, 2N]$ by `gain(m, +1)` on $[m, 2N]$, which is disjoint from $[0, l]$ since $l \le m$!) or $\beta \ge B_m$ (replacing the prefix gain on $[0, l]$ by `gain(m + 1, -1)` on $[0, m + 1]$, which is disjoint from $[u, 2N]$ since $m + 1 \le u$!). Rounding $f_{i, d}$ *up* via `ceil` only increases the upper bound and hence decreases the guaranteed gain (since $\partial C/\partial x, \partial C/\partial y \le 0$). Note that `exact=True` returns the global minimum of `left + right` across all leaves, which is a rigorous lower bound on the total gain. $\square$

---

## 5. Profile Cover, Spine-Box Tests, Moving the Root, and Two-Anchor Forks (`paper.tex:460`)

### 5.1 Enumeration and first-stage dispatch *(P; dispatch cover P modulo reader correspondence)*

Unlabelled rooted trees on $n$ labels (OEIS A000081) are generated by two independent constructions:
1. **Multiset-forest construction.** Recursively enumerate all nondecreasing tuples $(T_1, \dots, T_r)$ of smaller rooted trees with $\sum |T_j| = n - 1$ (ordered by size, then generation order). Every unlabelled rooted tree has a unique canonical multiset representation.
2. **Leaf-insertion construction.** Starting from all trees of size $n - 1$, insert one new leaf at every vertex, normalize sibling order, and deduplicate. Completeness holds inductively because every tree of size $n \ge 2$ has at least one leaf whose removal yields a tree of size $n - 1$.

Both constructions agree on $4{,}766$ shapes at $n = 12$ (and $12{,}486$ at $n = 13$). Every twelve-label shape is routed to the first applicable test in a fixed mutually exclusive dispatch (recomputed across all $4{,}766$ shapes by `verify_l12_proofs.py`, while the underlying leaf-by-leaf box certificates are replayed by `run.py --full`):

| First successful test | Shapes |
|---|---:|
| Height $\le 3$ (no mark possible since $F_4(-1) = 1/4 < 1/3$) | 565 |
| Spine profile cover (`spines.json` + `extra.json`) | 3,908 |
| Two-anchor forks of local height $5$ after $0, 1, 2$ advances (`55`) | 264 |
| Two-anchor forks of local height $6$ after $0, 1$ advances (`64a`/`64b`) | 21 |
| Other advanced spines (codes `2, 3, 5, 6, 7`) | 5 |
| Terminal two-arm trees `T2551` ($3+8$), `T2743` ($4+7$), `T2923` ($5+6$) | 3 |
| **Total** | **4,766** |

None of `T2551`, `T2743`, `T2923` has a root leaf, so all $F < 12$ polytopes (padded via Lemma 1.2) are eliminated among the first $4{,}763$ shapes.

---

### 5.2 First crossing and profile cover

Let $K$ have a twelve-label rooted tree of height $h \in \{4, \dots, 11\}$, and let $p = (a_0, a_1, \dots, a_m)$ be the path from $e = a_0$ to a mark $a_m$ (so $a_m \cdot (-e) \ge 1/3$).
- **Depth and ancestor norm.** By Lemma 3.1, $m \ge 4$ (since $F_4(-1) = 1/4 < 1/3$). For every ancestor $a_j$ ($0 \le j \le m$), Lemma 3.1 gives $1/3 \le a_m \cdot (-e) \le \lVert a_j \rVert F_{m-j+1}(-1) \le \lVert a_j \rVert$, so $\lVert a_j \rVert \in [1/3, 1]$. For $j = 1$, weak blocking gives $z_1 := e \cdot a_1 \ge \lVert a_1 \rVert^2 \ge 1/9 > 1/10 =: c_1$.
- **First-crossing scheme.** Fix thresholds $c_1 = 1/10$ and $c_2, \dots, c_{h^*}$ with $h^* := \max(2, h - 3)$ and $c_{h^*} = 1$ (specifically, the last cutoff is at index $h - 3$ for $h \ge 5$ and index $2$ for $h = 4$, from `cuts[h]`: height 4,5: `(100,)`; 6: `(35, 100)`; 7: `(40, 70, 100)`; 8: `(38, 55, 80, 100)`; 9: `(29, 40, 55, 79, 100)`; 10: `(23, 15, 36, 52, 70, 100)`; 11: `(16, 5, 13, 35, 55, 75, 100)`, all in hundredths). Because $z_{h^*} \le \lVert a_{h^*} \rVert \le 1 = c_{h^*}$ (and if $m < h^*$, $z_m \le -1/3 < 0 \le c_m$), there is a **first** index $i \in \{2, \dots, \min(m, h^*)\}$ with $z_i \le c_i$. For every $1 \le j < i$, we have $z_j > c_j$ (and $z_1 \ge 1/9$). In `extra.json`, either $c_2$ alone is replaced, or an *angular* cutoff sequence $(\gamma_2, \dots, \gamma_{h^*})$ with $\gamma_{h^*} = 0$ selects the first $i \ge 2$ with $\angle(e, a_i) \ge \gamma_i$ (so $\angle(e, a_j) < \gamma_j$ for $2 \le j < i$, hence $z_j \ge \lVert a_j \rVert \cos \gamma_j \ge m_{\text{lo}} \cos \gamma_j$ and $\lVert a_i \rVert \le \cos(\angle(e, a_i) - \gamma_{i-1})$ when $\angle(e, a_i) > \gamma_{i-1}$).
- **Pruning impossible prefixes (`cannot_mark` / `possible`).** For a candidate prefix $p[:i]$ with remaining distance $d = m - (i - 1)$ from $a_{i-1}$ to the mark:
  - If $(i - 1) + d = m \le 3$, impossible.
  - *Axial cutoffs:* partition $[0.33, 1.00] \supseteq [1/3, 1]$ into $67$ bins $[a, b]$ of width $0.01$. At $j = i - 1$, weak blocking from $e$ via the tangent at $1$ (Lemma 3.2) gives $\lVert a_j \rVert \le (j - 1 + z_j/\lVert a_j \rVert)/j$, i.e., $z_j \ge \lVert a_j \rVert (j \lVert a_j \rVert - (j - 1))$. Observe that $q_j(r) := r(jr - (j - 1))$ has derivative $2jr - (j - 1) > 0$ whenever $q_j(r) > 0$ (since $q_j(r) > 0 \implies r > (j-1)/j > (j-1)/(2j)$); when $q_j(a) \le 0$, the nonnegative cutoff $c_j \ge 0$ dominates $q_j(a)$. Thus $Z := \max(c_j, a(ja - j + 1))$ is a valid lower bound on $z_j$ for all $\lVert a_j \rVert \in [a, b]$. If $Z > b$ (contradicting $z_j \le \lVert a_j \rVert$) or $3 L_{d+1}(-Z, b) < 1$, then bin $[a, b]$ cannot contain an ancestor of $p$. If every bin fails, the crossing must have occurred at or before $i - 1$, so no later prefix $p[:i']$ ($i' \ge i$) needs testing.
  - *Angular cutoffs ($j \ge 2$):* partition $[0, \gamma_j)$ into closed subintervals $[a, b]$ of index width $\le 400$. For $\angle(e, a_j) \in [a, b]$, $\lVert a_j \rVert \le F_j(\cos a)$ and $a_m \cdot (-e) \le \lVert a_j \rVert F_{d+1}(-\cos b)$. Rounding $\cos a$ and $-\cos b$ *up*, if $3 F_j(\lceil \cos a \rceil) F_{d+1}(\lceil -\cos b \rceil) < 1$ on every subinterval, $a_j$ cannot precede a mark.
- **Profile cover (`matches` / `admits`).** Fix a crossing path $p = (a_0, \dots, a_i)$. Classify every vertex $v$ *not* on $p$ by the pair $(j, k)$, where $j \in \{0, \dots, i\}$ is the length of the longest common prefix of $v$ and $p$ (so $a_j$ is the departure point, $0 \le j \le i$) and $k \ge 1$ is the distance from $a_j$ to $v$. A profile $(D_0, \dots, D_i)$ with multiplicity mode $U \in \{0, 1, 2\}$ is valid for $(p, T)$ if:
  - every vertex with $j = i$ satisfies $k \le D_i$, and if $U \ge 1$, **at most one** vertex satisfies $(j, k) = (i, D_i)$;
  - every vertex with $j < i$ fits in some slot $l \le j$ with $l + D_l \ge j + k$ (because any chain starting at $a_j$ of length $k$ extends to a chain starting at $a_l$ of length $(j - l) + k \le D_l$!); and if $U = 2$, the *deepest* root slot (depth $D_0$ from $a_0$) is reserved for **at most one** vertex leaving *directly at the root* ($j = 0, k = D_0$), so no vertex with $1 \le j < i$ may use depth $D_0$ at $l = 0$, and at most one vertex may have $(j, k) = (0, D_0)$.
  - Crucially, a tree is excluded by a cutoff scheme only if **every** non-pruned prefix $p[:i]$ across **all** candidate marks $p$ fits a proved profile for that *same* cutoff scheme (different marks cannot mix schemes).

---

### 5.3 Two-variable spine-box tests *(P modulo reader correspondence)*

For a crossing path $a_0, \dots, a_i$ matching profile $(D_0, \dots, D_i)$ and mode $U$, work in the central plane spanned by $e$ and $a_i = n u$, with $u = (\cos g, \sin g)$ (choosing any transverse axis if $a_i \parallel e$). A closed box is $[l, u] \times [m, M]$ enclosing $\angle(e, a_i) \in [g(l), g(u)]$ and $n \in [m, M]$ (scaled by $T = 10^8$), starting from $[0, 2P_0] \times [\lfloor T/3 \rfloor, T]$ (or starting angle $\gamma_{i-1}$ for angular cutoffs). Write $c := \lceil \cos g(l) \rceil$ and $C := \lfloor \cos g(u) \rfloor$, so $C \le \cos g \le c$. Set $\text{tail} := D_i + 1$.

1. **Box tightenings and infeasibility:**
   - $n \le F_i(c)$ (Lemma 3.1 from $e$).
   - If $C > 0$, $n C \le z_i \le c_i \implies n \le \lceil c_i / C \rceil$.
   - For angular cutoffs: replace $c_j$ ($2 \le j < i$) by $\max(0, \lfloor m \cos \gamma_j \rfloor)$ (since $\lVert a_j \rVert \ge n \ge m$ and $\angle(e, a_j) < \gamma_j$); if $l > \gamma_{i-1}$, tighten $M \le \lceil \cos(g(l) - \gamma_{i-1}) \rceil$ (since $\angle(a_{i-1}, a_i) \ge g(l) - \gamma_{i-1}$ and $\lVert a_{i-1} \rVert \le 1$).
   - If $c < 0$: for each $t \in \{1, 2, 4, 6, 8, 12\}$, test $a_{i-1}$ against $W_t := 4u + t e$ ($\lVert W_t \rVert \le \sqrt{16 + t^2 + 8 t c}$ rounded up, $e \cdot W_t = 4c + t$). Because $a_{i-1} \cdot u \ge n$ (weak blocking) and $a_{i-1} \cdot e \ge c_{i-1}$, Lemma 3.1 gives
     $$
     4 n + t c_{i-1} \le a_{i-1} \cdot W_t \le L_i\!\left(4c + t,\; \sqrt{16 + t^2 + 8 t c}\right),
     $$
     yielding $n \le \lceil (L_i - t c_{i-1}) / 4 \rceil$.
   - Mark reachability: some row in the tail must score $\ge 1/3$ on $-e$, so $3 M F_{\text{tail}}(-C) \ge 1$ and $m \ge \lfloor T^2 / (3 F_{\text{tail}}(-C)) \rfloor$. If $M < m$, the box is empty.
   - Energy balls (Lemma 3.3): with upper bound $Z := \min(c_i, \max(mc, Mc))$ on $z_i$ and $q = 1 - v/(10000 i^2)$ ($v \in \{10800, 6900, 15600\}$), if the upper bound on $E$ is $< 0$, or if any ancestor $j \in \{1, \dots, i-1\}$ has $A + R + B Z / T^2 < c_j$ (tested exactly in integer form $(A + R - c_j) T^2 + B Z < 0$, using the equivalence $A + \lfloor N/D \rfloor < t \iff (A - t)D + N < 0$ for integers with $D > 0$), the box is empty.
2. **Algebraic slot test (`probe == 0`, $U \ge 1$):** Apply Proposition 2.3 with $a = e$ and $W = -e$ (so $-a \cdot W = 1$). All ancestors $a_0, \dots, a_{i-1}$ have $z_j \ge c_j \ge 0$, so they score $\le 0$ on $-e$. In mode $U \ge 1$, at most one tail row reaches depth $D_i$ (scoring $\le M F_{\text{tail}}(-C)$), all other tail rows score $\le M F_{\text{tail}-1}(-C)$ (including $a_i$ itself since $\text{tail} - 1 = D_i \ge 1$), and every exterior row from slot $j < i$ ($D_j > 0$) scores $\le F_{j + D_j + 1}(-1)$. Thus the sorted top three of the multiset $\{M f, \text{rest}, \text{rest}, \text{free}, \text{free}, \text{free}\}$ (where $\text{rest} = M F_{\text{tail}-1}(-C)$ and $\text{free} = \max_{j < i, D_j > 0} F_{j+D_j+1}(-1)$) must sum to $\ge 1$; a strict shortfall excludes the box.
3. **Ancestor lower scores on positive fan rays $W = (z, x)$ *(P modulo reader correspondence)*:** Take the maximum of:
   - *Axial floor:* $\min(Z_{\text{fl}} z, z) - |x|$ (since $z_j \in [Z_{\text{fl}}, 1]$ and $\lVert (a_j)_\perp \rVert \le 1$), with $Z_{\text{fl}} = c_j$ (and $Z_{\text{fl}} \ge m^2$ at $j = 1$ since $z_1 \ge \lVert a_1 \rVert^2 \ge m^2$; $Z_{\text{fl}} \ge \text{lower}$ at $j = i - 1$ from the radius guard below).
   - *Energy ball (Lemma 3.3):* $A_j z + B_j v_{\text{lo}} - \rho \lVert W \rVert$, where $v_{\text{lo}} \le a_i \cdot W$ (and $R = \lfloor \sqrt{T^2 E k} \rfloor + 3$ covers the $2/T$ truncation of $A_j, B_j$).
   - *Basis decomposition ($x \ge 0$, $s := \min(\sin g(l), \sin g(u)) > 0$, $S := \max_{[l, u]} \sin g$):* Writing $W = (z - x \cos g / \sin g) e + (x / \sin g) u$, since $z_j \ge 0$ and $\cos g \le c$,
     $$
     a_j \cdot W \ge \frac{(z \sin g - x c) z_j + x (u \cdot a_j)}{\sin g}.
     $$
     For any fixed $(z_j, u \cdot a_j)$, this is affine in $1/\sin g$, so its minimum over $\sin g \in [s, S]$ lies at $y \in \{s, S\}$. For any tangent line $(a/T, b/T)$ of $F_j$ ($a, b$ integers on scale $T$) and $(e/T, f/T)$ of $F_{i-j}$ (Lemma 3.2), setting $p = T \lVert a_j \rVert \in [m, T]$ gives
     $$
     \frac{p}{T} \le \frac{a}{T} + \frac{b}{T}\frac{T z_j}{p} \implies T z_j \ge \frac{p^2 - a p}{b}, \qquad \frac{m}{T} \le \frac{p}{T}\left(\frac{e}{T} + \frac{f}{T}\frac{T(u \cdot a_j)}{p}\right) \implies T(u \cdot a_j) \ge \frac{m T - e p}{f}.
     $$
     With $A_y := z y - x c$ and $B := x T$:
     - If $A_y < 0$, bound $A_y z_j \ge \min(A_y Z_{\text{fl}}, A_y T)$ and use the tangent at $1$ for $F_{i-j}$ ($u \cdot a_j \ge (i - j)m - (i - j - 1)T$), giving $( \min(A_y Z_{\text{fl}}, A_y T) + B((i-j)m - (i-j-1)T) ) // y$.
     - If $A_y \ge 0$, `corner` uses the tangent at $1$ for both ($a/T = (j-1)/j, b/T = 1/j$, $e/T = (h-1)/h, f/T = 1/h$ with $h = i - j$), yielding the convex quadratic $\frac{1}{T}(j A_y p^2 - L_c p + B h m T)$ with $L_c := ((j - 1) A_y + (h - 1) B) T$; if $L_c \ge 2 j A_y$ the minimum on $[m, T]$ is at $p = T$ ($A_y T + B(h m - (h - 1)T)$), else at integer $n = \max(m, \lfloor L_c / (2 j A_y) \rfloor)$ where $|n - p^*| < 1$ implies $\frac{j A_y}{T}(n - p^*)^2 < j A_y / T$, so subtracting $\lfloor j A_y / T \rfloor + 1$ before `// y` rigorously covers both vertex discretization and floor division (`verify_twelve.py:154-160`).
     - When $N \ge 24$ and $i \ge 4$, `refined` maximizes over all $5 \times 5$ pairs from $\text{slopes}(j) \times \text{slopes}(i - j)$ ($j_{\text{tan}} \in \{4096, 2600, 700, -1500, -3200\}$): clearing denominators gives $(R p^2 - L p + B b m T)/(b f)$ with $R := A_y f$, $L := A_y f a + B b e$. If $L \ge 2 R T$, minimum on $[m, T]$ is at $p = T$; else at integer $n = \max(m, \lfloor L/(2R) \rfloor)$, where $Q(n) - Q(p^*) = R(n - p^*)^2 < R$ guarantees `(R*n*n - L*n + B*b*m*T - R) // (b*f)` is a rigorous integer lower bound (`verify_twelve.py:141-151`; the audit reader `minimize` evaluates the exact rational discriminant $(4 R (B b m T) - L^2)/(4 R b f)$ directly).
4. **Side-branch negative upper scores (slot $j \ge 1$ with $D_j > 0$) *(P modulo reader correspondence)*:** Take the minimum of $L_{j + D_j + 1}(-z, r)$ (from $e$) and $L_{D_j + 1}(-w, r)$ (from $a_j$ with lower score $w$ and $\lVert a_j \rVert \le 1$). When $N \ge 24$ and $D_j > 0$, `side` (`verify_twelve.py:163-187`) covers $\lVert a_j \rVert \in [m, T]$ by $8$ closed bins $[a, n]$ with $n = \lfloor b T / 20 \rfloor$ ($b = 13, \dots, 20$) and $a = \max(m, n - \lfloor T/20 \rfloor \text{ if } b > 13 \text{ else } 0)$ (skipping bins with $n < m$): on $[a, n]$, $Z := \max(Z_{\text{fl}}, \lfloor a(ja - (j-1)T)/T \rfloor)$ (valid since $a(ja - (j-1)T)$ is increasing where positive and dominated by $Z_{\text{fl}} \ge 0$ otherwise; if $Z > n$ the bin is empty), transverse length is $\le \lfloor \sqrt{n^2 - Z^2} \rfloor + 1$, giving $a_j \cdot W \ge \min(Z z, n z) - |x|(\lfloor\sqrt{n^2 - Z^2}\rfloor + 1)$; when $x \ge 0$, combining with $u \cdot a_j \ge d := h m - (h - 1)n$ gives $a_j \cdot W \ge \min_{y \in \{s, S\}, z_j \in [Z, n]} ((z y - x c) z_j + T x d)/y$. Taking `max` with $w$ gives $v$, and capping by $L_{D_j + 1}(-v, \lceil n r / T \rceil)$ across all nonempty bins bounds the side branch. For angular cutoffs (`turn`), also cap $a_j \cdot (-W) \le \max_{0 \le \theta \le \gamma_j}(-z \cos \theta + |x| \sin \theta) =: \text{support}$, and split $[0, \gamma_j]$ at $s_0 \in \{\lfloor \gamma_j/2 \rfloor, \lfloor 4\gamma_j/5 \rfloor\}$: on $[0, s_0]$ use $L_{D_j + 1}(\text{high}(0, s_0, -z, |x|), r)$, and on $[s_0, \gamma_j]$ use $\lceil F_j(\lceil \cos s_0 \rceil) \cdot L_{D_j + 1}(\text{support}, r) \rceil$.
5. **The $i = 3$ radius guard (with $c \ge 0$, $m > 1/2$).** For $p = \lVert a_2 \rVert \in [L, b]$ ($L \ge m > 1/2$), we have $z_2 = e \cdot a_2 \ge \max(c_2, p(2p - 1))$ (from $F_2$) and $u \cdot a_2 \ge m$ (weak blocking from $a_3 = n u$ with $n \ge m$ and $e \cdot u \le c$).

   **Claim 5.1 (Projection rejection & exact monotonicity guard).** Set $g_0 := \arccos c \in [0, \pi/2]$ (note $c = \lceil \cos g(l) \rceil \ge \cos g(u_e)$, so $g_0 \le g$).
   - *(a) Rejection criterion:* For any uniform floor $Z \ge 0$ on $e \cdot a_2$ over $p \in [L, b]$, no feasible $a_2$ exists if $Z > b$, OR if all three hold:
     $$
     Z > m c, \qquad m > Z c, \qquad Z^2 + m^2 - 2 c Z m > b^2(1 - c^2). \tag{5.1}
     $$
   - *(b) Soundness with ceiling-rounded $c$:* Inequalities (5.1) imply $Z > b c$ (i.e., $\alpha_b := \arccos(Z/b) < g_0$) and $b \cos(g_0 - \alpha_b) < m$. Since $c \ge c_{\text{exact}}$ implies $g_0 \le g_{\text{exact}} = \angle(e, u)$, every feasible vector with $\lVert a_2 \rVert = b$ and $e \cdot a_2 \ge Z$ satisfies $a_2 \cdot u \le b \cos(g_{\text{exact}} - \alpha_b) \le b \cos(g_0 - \alpha_b) < m$.
   - *(c) Monotonicity guard:* For the moving floor $Z_p = p(2p - 1)$, define $\Phi(p) := p \cos(\max(0, g_0 - 2 \arccos \sqrt{p}))$. Then $\Phi$ is strictly increasing on $[0, \cos^2(g_0/3)]$ and strictly decreasing on $[\cos^2(g_0/3), 1]$. Moreover, for $b \in (1/2, 1]$ and $c \ge 0$,
     $$
     b \le \cos^2(g_0 / 3) \iff \left(b \le \tfrac{3}{4} \;\text{ or }\; b(4b - 3)^2 \le c^2\right). \tag{5.2}
     $$
     Hence, when testing a trial radius $b \in [L, 1]$: if (5.2) holds, testing (5.1) with $Z = \max(c_2, \lfloor b(2b - 1) \rfloor)$ certifies rejection of the *entire* interval $[L, b]$; if (5.2) fails, testing (5.1) with the uniform floor $Z = \max(c_2, \lfloor L(2L - 1) \rfloor)$ certifies rejection of $[L, b]$.

   *Proof.* (a)–(b): If $Z > b$, then $e \cdot a_2 \le \lVert a_2 \rVert \le b < Z$, impossible. Otherwise $Z \le b$; rewrite the third inequality of (5.1) as $(m - c Z)^2 > (b^2 - Z^2)(1 - c^2)$. Since $m > c Z$, taking positive square roots gives
   $$
   m > c Z + \sqrt{b^2 - Z^2}\sqrt{1 - c^2}. \tag{5.3}
   $$
   Combine (5.3) with $Z > m c$: if $c = 0$, $Z > 0 = b c$ immediately; if $c > 0$, then $\frac{Z}{c} > m > c Z + \sqrt{b^2 - Z^2}\sqrt{1 - c^2}$, so $\frac{Z(1 - c^2)}{c} > \sqrt{b^2 - Z^2}\sqrt{1 - c^2}$, which (after dividing by $\sqrt{1 - c^2} > 0$ and squaring) yields $Z^2(1 - c^2) > c^2(b^2 - Z^2)$, i.e., $Z^2 > b^2 c^2$, so $Z > b c$ strictly! Setting $\alpha_b := \arccos(Z/b) \in [0, \pi/2)$, we have $\cos \alpha_b = Z/b > c = \cos g_0$, so $\alpha_b < g_0 \le g_{\text{exact}}$. For any vector $a_2$ with $\lVert a_2 \rVert \le b$ and $e \cdot a_2 \ge Z$, its angle $\alpha = \angle(e, a_2)$ satisfies $\cos \alpha \ge Z/\lVert a_2 \rVert \ge Z/b = \cos \alpha_b$, so $\alpha \le \alpha_b < g_0 \le g_{\text{exact}}$; by the spherical triangle inequality, $\angle(a_2, u) \ge g_{\text{exact}} - \alpha \ge g_0 - \alpha_b > 0$, so
   $$
   a_2 \cdot u \le b \cos(g_0 - \alpha_b) = c Z + \sqrt{b^2 - Z^2}\sqrt{1 - c^2} < m,
   $$
   contradicting $a_2 \cdot u \ge m$! (Rounding $Z$ down only enlarges $\alpha_b$ and hence enlarges $b \cos(g_0 - \alpha_b)$, so it is conservative; notice (5.1) holds even if $g_{\text{exact}} > \pi/2$ because $g_{\text{exact}} \ge g_0$!)

   (c): Put $p = \cos^2 \beta$ with $\beta = \arccos \sqrt{p} \in [0, \pi/4)$, so $\arccos(2p - 1) = 2 \beta$. On the aligned branch ($2\beta \ge g_0$), $\Phi(p) = p$ is strictly increasing. On the nonaligned branch ($2\beta < g_0$), $\Phi(p) = \cos^2 \beta \cos(g_0 - 2\beta)$, whose derivative in $\beta$ is
   $$
   \frac{d\Phi}{d\beta} = -2\cos\beta\sin\beta\cos(g_0 - 2\beta) + 2\cos^2\beta\sin(g_0 - 2\beta) = 2\cos\beta\,\sin(g_0 - 3\beta).
   $$
   Since $g_0 \in [0, \pi/2]$ and $\beta \in [0, \pi/4)$, we have $g_0 - 3\beta \in (-3\pi/4, \pi/2]$, so $\sin(g_0 - 3\beta) < 0$ iff $3\beta > g_0$ iff $p = \cos^2 \beta < \cos^2(g_0/3)$ (and $dp/d\beta < 0$, so $d\Phi/dp > 0$ iff $p < \cos^2(g_0/3)$!). Finally, since $g_0/3 \in [0, \pi/6]$, $\cos^2(g_0/3) \ge \cos^2(\pi/6) = 3/4$. Thus $b \le 3/4$ guarantees $b \le \cos^2(g_0/3)$. If $b > 3/4$, then $\beta = \arccos \sqrt{b} \in [0, \pi/6)$, so $3\beta \in [0, \pi/2)$ and $\cos(3\beta) = \sqrt{b}(4b - 3) > 0$; hence $3\beta \ge g_0 \iff \cos(3\beta) \le c \iff b(4b - 3)^2 \le c^2$. $\square$

   *(Historical correction note: an earlier unguarded rule that tested $Z = b(2b - 1)$ without checking (5.2) was withdrawn because $\Phi(p)$ turns downward past $\cos^2(g_0/3)$. Concrete counterexample: at $c = 1/20$, $b = 9/10$, $m = 3/5$, we have $b > 3/4$ and $b(4b - 3)^2 = 81/250 > 1/400 = c^2$ (guard fails), yet $Z_b = 18/25$ satisfies (5.1) (rejecting $b = 9/10$ because $\Phi(9/10) \approx 0.5753 < 3/5$), while the feasible vector $a_2 = (12/25, 16/25)$ of norm $p = 4/5$ satisfies $e \cdot a_2 = p(2p - 1) = 12/25$ and $a_2 \cdot u > 411/625 = 0.6576 > 3/5 = m$. This counterexample is verified exactly in `verify_l12_proofs.py`.)*

   Fifteen bisections (primary) or sixteen (audit) advance the lower bound `left` *only* after a certified rejection of `[left, mid]`.

---

### 5.4 Moving the root (forks and advanced spines) *(P; finite stream execution P modulo reader correspondence)*

Let $O$ be the original root ($\lVert O \rVert \ge 1$ after rescaling to the new pivot!) and let the pivot $e := a_k$ at stem depth $k \in \{1, 2, 3\}$ become the new unit root ($\lVert e \rVert = 1$), with remaining subtree height $H$ (so original height is $h = k + H$). In the old frame (before rescaling), any large inclination $\angle(O, e) \ge g(l_0)$ is excluded by Section 5.3 with profile $(1, 0, \dots, 0, H)$, no uniqueness ($U = 0$), and the following seven inclusive lower thresholds:

| Stem $k$ | Remaining $H$ | First high index $l_0$ | Target |
|---:|---:|---:|---|
| 1 | 5 | 3800 | forks (`55`) |
| 2 | 5 | 4400 | forks (`55`) |
| 1 | 6 | 5600 | forks (`64`) & code 3 |
| 1 | 7 | 6400 | code 2 |
| 1 | 8 | 7200 | code 7 |
| 2 | 6 | 6400 | code 5 |
| 3 | 5 | 6000 | code 6 |

*(In $(k=3, H=5, l_0=6000)$, `levels = [T, T/10, 0, T]`: the floor $z_2 \ge 0$ holds because the preceding test $(k=2, H=6, l_0=6400)$ applies to the exact same tree — whose exterior outside $a_2$ is $\{O, a_1\}$ — and already restricts $\angle(O, a_2) \le g(6400) < \pi/2$, forcing $O \cdot a_2 > 0$!)*

Now rescale so $\lVert e \rVert = 1$. Then $\lVert O \rVert \ge 1$ and $g := \angle(O, e) \le g(l_0)$. Every threshold satisfies $\cos g(l_0) > 3/5$, hence $O_z := O \cdot e = \lVert O \rVert \cos g > 3/5$. Check every row *outside* the pivot subtree on $-e$:
- $O$ itself scores $-O_z < 0 < 1/3$.
- The last parent $a_{k-1}$ (for $k \ge 2$) satisfies $a_{k-1} \cdot e \ge \lVert e \rVert^2 = 1 > 0$, so it scores $\le -1 < 1/3$.
- Any child $c$ of $O$ (old-root leaves in forks and code 3, and $a_1$ in code 6) lies in the diameter ball $[0, O]$ (Lemma 1.1), so its score on $-e$ is at most $(\lVert O \rVert - O_z)/2$. Because $\cos g > 3/5 \iff 3\lVert O \rVert < 5 O_z \iff (\lVert O \rVert - O_z)/2 < O_z/3$, and every certified bound has $(\lVert O \rVert - O_z)/2 \le \text{diff}/200 \le 0.20 < 1/3$, no such row can be a mark!

By Lemma 2.1, some row scores $\ge 1/3$ on $-e$, and since no exterior row can reach $1/3$, the *global maximizer* of $a_i \cdot (-e)$ must lie in the pivot subtree (at depth $\le H$ below $e$), hence scores $\le F_{H+1}(-1)$ by Lemma 3.1. Because $-O/3 \in P$ scores $O_z/3$ on $-e$, we obtain
$$
O_z \le Z_H := 3 F_{H+1}(-1), \qquad \lVert O \rVert \le \frac{Z_H}{\cos g}, \qquad \lVert O_\perp \rVert \le Z_H \tan g, \qquad \lVert O \rVert - O_z \le Z_H(\sec g - 1), \tag{5.4}
$$
with the exact value $Z_5 = 3 \cos^6(\pi/6) = 81/64$. Moreover, $O_z \ge 1$ when $k = 1$ (from $O \cdot e \ge \lVert e \rVert^2 = 1$) and $O_z \ge \cos g(l_0)$ when $k \ge 2$ (from $\lVert O \rVert \ge 1$). For codes `5` and `6`, the last parent $a_{k-1}$ has axial coordinate in $[1, \lVert O \rVert]$ and transverse length $\le \sqrt{\lVert O \rVert^2 - 1}$ (bounded by $1.71$ since $198^2 - 100^2 = 29204 \le 29241 = 171^2$, and by $1.33$ since $166^2 - 100^2 = 17556 \le 17689 = 133^2$).

*Bounding the diameter ball of $O$ on $-W = (-z, -x)$:* Write $O = (O_z, O_x, O_y)$ with $O_z \in [z_{\min}, z_1]$, $\lVert O \rVert \le R$, $\lVert O \rVert - O_z \le D$, and $O_x \in [\text{lo}, \text{hi}]$ (four closed signed bands splitting $[-W_0, W_0]$ at $-0.60, -0.23, 0$). Put $u := -\min(x \cdot \text{lo}, x \cdot \text{hi}) \ge -x O_x$. Then for *any* sign of $z$:
- if $z \ge 0$: $\lVert O \rVert r - O_z z = (\lVert O \rVert - O_z) z + \lVert O \rVert (r - z) \le D z + R(r - z) = R r - (R - D) z$;
- if $z < 0$: $\lVert O \rVert r - O_z z = \lVert O \rVert r + O_z(-z) \le R r - z_1 z$.
Combining gives $2 c \cdot (-W) \le R r + u - \min(z(R - D), z z_1)$ for every $c$ in the diameter ball $[0, O]$! (In fork `55`, $R = 1.47, D = 0.24, W_0 = 0.76, z_1 = 1.27$, giving $R - D = 1.23$ and $\frac{1.47 r + 0.76 l - \min(1.23 z, 1.27 z)}{2}$; in fork `64`, $O$ alone has $1 \le O_z \le 1.46, W_0 = 1.14$, giving $1.14 l - \min(z, 1.46 z)$.)

The five advanced-spine codes (hundredths) are:

| Code | $(k, H)$ | $l_0$ | $R$ | $D$ | $W_0$ | $(L, U)$ | Exterior | Local profiles |
|---:|---|---:|---:|---:|---:|---|---|---|
| 2 | $(1, 7)$ | 6400 | 218 | 58 | 148 | $(100, 160)$ | $O$ | `305, 3004, 30003` |
| 3 | $(1, 6)$ | 5600 | 184 | 40 | 113 | $(100, 146)$ | ball of $O$ | `304, 3003` |
| 5 | $(2, 6)$ | 6400 | 198 | 54 | 135 | $(73, 146)$ | $O$, last parent | `304, 3003` |
| 6 | $(3, 5)$ | 6000 | 166 | 40 | 108 | $(76, 127)$ | ball of $O$, last parent | `303` |
| 7 | $(1, 8)$ | 7200 | 255 | 83 | 188 | $(100, 173)$ | $O$ | `026, 0205, 02004, 020003` |

*(For code 7, the fourth cutoff is lowered from $80/100$ to $70/100$. For every tree routed to these codes, every local path of length $\ge 4$ agrees with the longest path up to depth $H - 3$ for codes 2,3,5,6 — leaving a depth-3 root allowance — and starts with the same child and agrees through depth $5$ for code 7 — leaving a depth-2 allowance at depth 1. Because a new mark lies inside the pivot subtree, every candidate mark matches every relevant local profile.)*

---

### 5.5 Two-anchor forks (`T1555`, `T4001`, `T4479`, and partial `T2923` streams) *(P; finite stream execution P modulo reader correspondence)*

1. **Applicability (`fork_route` / `paired`).** After advancing $k \in \{0, 1, 2\}$ steps along the unique stem (allowing old-root leaves for $H = 5$, and for $H = 6$ requiring $k = 0$ or $k = 1$ with at most one old-root leaf — i.e., `T4001`), group all local paths of length $\ge 4$ by their first two edges.
   - At $H = 5$: accept if there are $\le 2$ groups, OR if all length-$5$ paths share one group and all remaining length-$4$ groups share one first child (copying that child as a second depth-$2$ anchor keeps every descendant within $3$ edges of the copy, giving $4$ factors — the same as a depth-$2$ anchor with height $5$!). Thus `T1555` ($k=1$, old-root leaf allowed, local $4+5$) and `T4479` ($k=2$, local $4+5$) map to stream `55`.
   - At $H = 6$: accept if there are $\le 2$ groups, all paths of length $\ge 5$ share one group `six`, and all paths in `six` of length $\ge 4$ share their third edge (so switching to the common third row in `64b` loses no depth-$4$ or deeper row on the long arm!). Thus `T4001` ($k=1$, sole child at old root, local $4+6$) maps to `64a` + `64b`.
2. **Coordinates and feasibility.** Choose axes so the two depth-$2$ anchor directions are $u_s = (\cos \theta_s, s \sin \theta_s \cos q, \sin \theta_s \sin q)$ ($s = \pm 1$, $q \in [0, \pi/2]$, transverse separation $\pi - 2q$). Each parent $a_1$ lies in the diameter ball $[0, e]$, so $a_1 = (e + v)/2$ with $\lVert v \rVert \le 1$. Writing the anchor as $n u$ ($n > 0$), define $\delta \in [0, \pi]$ by $2 n = \cos \theta + \cos \delta$. Check that $\delta$ exists and $\theta + \delta < \pi$: weak blocking gives $2 n^2 \le n(u \cdot e + u \cdot v) = n(\cos \theta + u \cdot v)$, so $u \cdot v \ge 2n - \cos \theta = \cos \delta \in [-1, 1]$ (note $2n - \cos \theta \le 2\cos^2(\theta/2) - \cos \theta = 1$, and $2n - \cos \theta > -\cos \theta \ge -1$ since $n > 0$!), and $2n > 0$ implies $\cos \theta + \cos \delta = 2\cos((\theta+\delta)/2)\cos((\theta-\delta)/2) > 0$, forcing $\theta + \delta < \pi$! Thus any box with lower index sum $\theta_{\text{lo}} + \delta_{\text{lo}} \ge 2P_0$ is empty. For equal-height `55`, swap arms if needed so $\theta_1 \ge \theta_2$; thus $\theta_{1,\text{hi}} < \theta_{2,\text{lo}}$ is infeasible.
3. **Fan and single-ray probes.** Probe $(N, h, d, \text{ref})$ uses $W_l = (16(16 t_l - h l), 256 l, d(16 t_l - h l))$ for $N > 0$ (injective linear map, constant determinant), and single ray $(32, h, d)$ for $N = 0$ (testing $3 G(-W) < G(W)$ via Lemma 2.1). Reference azimuth $\text{ref} = 0$ uses $q$, while $\text{ref} = \pm 1$ aligns the transverse axis with arm $\text{ref}$ (setting its azimuth to $0$ and the other's to $2q$).
4. **Simultaneous arm bounds on a ray $W = (z, x, y)$ ($\lVert W \rVert \le r$):**
   - Lower transverse projection $w := \min_{q \in [q_{\text{lo}}, q_{\text{hi}}]} (s x \cos q + y \sin q)$, lower axial projection $g := \max(-r, \min_{\theta \in [\theta_{\text{lo}}, \theta_{\text{hi}}]} (z \cos \theta + w \sin \theta)) \le u_s \cdot W$.
   - *Positive anchor (log-concave endpoint bound):* For $g > 0$ and $n_{\text{lo}} > 0$, the product $(z \cos \theta + w \sin \theta)(\cos \theta + \cos \delta_{\text{hi}})/2$ is **log-concave** in $\theta \in [\theta_{\text{lo}}, \theta_{\text{hi}}]$: the first factor is a positive sinusoid $A \cos(\theta - \varphi)$ with $(\ln \cos)'' = -\sec^2 < 0$; the second equals $\cos((\theta + \delta_{\text{hi}})/2)\cos((\theta - \delta_{\text{hi}})/2)$ where both arguments lie in $(-\pi/2, \pi/2)$ (since $\theta + \delta_{\text{hi}} < \pi$ and $|\theta - \delta_{\text{hi}}| < \pi$), and each has $(\ln \cos)'' = -\frac{1}{4}\sec^2 < 0$. Hence its minimum on $[\theta_{\text{lo}}, \theta_{\text{hi}}]$ is attained at an endpoint!
   - *Positive parent (spherical-cap bound):* Minimizing $v \cdot W$ over $\lVert v \rVert \le 1$ and $v \cdot u_s \ge \cos \delta_{\text{hi}}$ yields the minimum on the spherical cap boundary:
     $$
     a_1 \cdot W = \frac{z + v \cdot W}{2} \ge \frac{1}{2}\left[z - \max_{0 \le t \le \delta_{\text{hi}}} \bigl(-g \cos t + \sqrt{r^2 - g^2} \sin t\bigr)\right].
     $$
     The bracketed maximum equals $r \cos(\max(0, \pi - \arccos(g/r) - \delta_{\text{hi}}))$ (namely $r$ if the opposite direction $(-g, \sqrt{r^2 - g^2})$ lies in $[0, \delta_{\text{hi}}]$, else the endpoint value), which is manifestly nonincreasing in $g \in [-r, r]$ and nondecreasing in $r$ for every $\delta_{\text{hi}} \in [0, \pi]$.
   - *Negative arm AM-GM tangent bound:* For $k$ factors from the anchor ($k = H_s - 1$) and any global tangent $F_k(t) \le A + B t$ ($A \ge 0, B \ge 0$), since $A r - B(u_s \cdot W) \ge r F_k(-u_s \cdot W / r) \ge 0$ and $\cos \theta + \cos \delta = 2n > 0$, the AM-GM inequality $u v \le \frac{(\lambda u + v)^2}{4\lambda}$ (for any $\lambda > 0$) gives:
     $$
     n\,(A r - B u_s \cdot W) = \frac{(\cos \theta + \cos \delta)(A r - B u_s \cdot W)}{2}
     \le \frac{\bigl[A r + (\lambda - B z)\cos \theta - B w \sin \theta + \lambda \cos \delta_{\text{lo}}\bigr]^2}{8 \lambda}. \tag{5.5}
     $$
     (And for the short arm's depth-$3$ row in `3+8`, the extra diameter-ball factor $1/2$ gives $(r - u \cdot W)/2$ and denominator $16\lambda$!) Maximizing the linear term $(\lambda - B z)\cos \theta - B w \sin \theta$ over $\theta \in [\theta_{\text{lo}}, \theta_{\text{hi}}]$ with `high` before squaring yields a valid upper cap. (Choosing $\lambda = \max(1, \lfloor (A r - B g)/(2 n_{\text{hi}}) \rfloor)$ affects sharpness only.)
5. **Switching anchor at $\alpha := g(3072) = 2 \arctan(3/16)$.** When the depth-$2$ inclination satisfies $\beta \le \alpha$ (used in `64b`, `65l`, and `56l`), replace that arm's anchor by its third row $n u$ (inclination $\theta$, independent radius index $2P_0 n \in [0, 2P_0]$, remaining factors $H_s - 2$, omitting the second row as a positive witness). The radius satisfies:
   $$
   n \le F_3(\cos \theta), \qquad n \le \max\bigl(0, \cos(\theta - \alpha)\bigr) \quad (\theta > \alpha), \qquad n \le \cos^2(\alpha/2)\,\cos(\theta - \alpha) \quad (\theta \ge g(6144)). \tag{5.6}
   $$
   *Proof of (5.6).* The first bound is Lemma 3.1 from $e$. For $\theta > \alpha \ge \beta$, the angle from $a_2$ to $a_3$ is $\ge \theta - \beta \ge \theta - \alpha > 0$, while $\lVert a_2 \rVert \le F_2(\cos \beta) = \cos^2(\beta/2) \le 1$, giving $n \le \cos^2(\beta/2)\,\max(0, \cos(\theta - \beta))$ (if $\theta - \beta \ge \pi/2$, $n = 0$). For the third bound, first prove the general identity **$g(2 t_0) > \frac{3}{2} g(t_0)$ for all $0 < t_0 \le P_0/2$**: put $x := t_0 / P_0 \in (0, 1/2]$, so $\tan(g(2 t_0)/2) = 2x$ and $\tan(g(t_0)/2) = x$. By the double- and triple-angle tangent formulas (both angles in $(0, \pi/2]$ since $1 - 4x^2 \ge 0$ and $1 - 3x^2 \ge 1/4 > 0$), for $x < 1/2$:
   $$
   \tan g(2 t_0) - \tan\!\left(\tfrac{3}{2} g(t_0)\right) = \frac{4x}{1 - 4x^2} - \frac{3x - x^3}{1 - 3x^2} = \frac{x(1 + x^2 - 4x^4)}{(1 - 4x^2)(1 - 3x^2)} > 0,
   $$
   since $4x^4 \le 1/4 < 1$ on $[0, 1/2]$ (and at $x = 1/2$, $g(2 t_0) = \pi/2 > \frac{3}{2} g(t_0)$ since $1 - 3x^2 = 1/4 > 0$). Thus $g(6144) > \frac{3}{2} g(3072) = \frac{3}{2}\alpha$ (and likewise $g(8192) > \frac{3}{2} g(4096)$ for `low/separate.py`!). Now for $\theta \ge \frac{3}{2}\alpha$ and $0 \le \beta \le \alpha$ with $\theta - \beta < \pi/2$ (required for $n > 0$), the log-derivative of $\cos^2(\beta/2)\cos(\theta - \beta)$ in $\beta$ is $\tan(\theta - \beta) - \tan(\beta/2) \ge 0$, because $\theta - \beta \ge \frac{3}{2}\alpha - \beta \ge \frac{1}{2}\beta \ge 0$. Hence the maximum over $\beta \in [0, \alpha]$ occurs at $\beta = \alpha$, proving (5.6). (All three bounds decrease with $\theta_{\text{lo}}$.)
6. **Saved stream domains and leaf counts:** All five streams use pre-order midpoint splits with weights $(5, 5, 2, 2, 4)$ on $(\theta_1, \theta_2, \delta_1\text{ or }2P_0 n_1, \delta_2, q)$, retaining both closed halves:
   - `55`: factors $(4, 4)$, free depth $3$, full up to exchange — $30{,}829$ leaves;
   - `64a`: factors $(5, 3)$, free depth $3$, $\theta_6 \ge \alpha$ — $124{,}479$ leaves;
   - `64b`: factors $(-4, 3)$ (switched), free depth $3$, $\theta_6 \le \alpha$ — $6{,}832$ leaves;
   - `65l`: factors $(-4, 4)$ (switched), free depth $2$, $\theta_6 \le \alpha$ — $30{,}188$ leaves;
   - `56l`: factors $(-3, 5)$ (switched), free depth $2$, $\theta_5 \le \alpha, \theta_6 \ge \alpha$ — $36{,}857$ leaves.

---

## 6. Complete Case Arguments for the Three Terminal Trees (`paper.tex:490`)

Each of the three remaining twelve-label trees consists of two simple paths meeting only at the root $e$ ($\lVert e \rVert = 1$), with no root leaf.

### 6.1 Tree `T2551` (arms `3 + 8`) *(analytic reductions P; finite box replay P modulo reader correspondence)*

#### Proposition 6.1 (`T2551` exclusion)
No bounded full-dimensional convex polytope $K \subset \mathbb{R}^3$ with centroid $0$ admits a weak blocker tree of arm lengths $3$ and $8$ meeting only at the root (even with an additional leaf at the root, the first short-arm row, or any of the first five long-arm rows).

*Proof structure (all leaves certified in exact integer arithmetic by `split38/verify.py` and `audit38/audit.py`, with baseline `A`, quotas `Q`, `Q_ext2`, multiple-angle sines, and long-arm stream counts `2,977` verified directly by `verify_l12_proofs.py` and short-arm leaf count `4,605` cross-checked against `logs/primary.txt` and `logs/audit.txt`).*
1. **At most four first crossings.** By Lemma 2.1, there exists a mark scoring $\ge 1/3$ on $-e$. By Lemma 3.1, its depth is $\ge 4$ ($F_4(-1) = 1/4 < 1/3$), so it cannot lie on the length-$3$ short arm (nor be an extra shallow leaf of depth $\le 3$). Write the long-arm rows as $e = a_0, a_1, \dots, a_8$ with $z_j := e \cdot a_j$. Define $(c_1, c_2, c_3, c_4, c_5) := (0.10, 0.42, 0.55, 0.70, 1.00)$. Since $z_5 \le \lVert a_5 \rVert \le 1 = c_5$ and every ancestor of a mark has norm $\ge 1/3$ (so $z_1 \ge 1/9 > 0.10$), there is a unique **first crossing** $i \in \{2, 3, 4, 5\}$ with $z_i \le c_i$ and $z_j > c_j$ for all $1 \le j < i$. Any extra leaf off long row $j \in \{3, 4\}$ strictly before $i$ lies in the diameter ball $[0, a_j]$ and scores at most $(1 - z_j)/2 < (1 - 0.55)/2 = 0.225 < 1/3$ on $-e$, so it cannot be a mark either; thus the mark is at or below $a_i$, giving $\lVert a_i \rVert \in [1/3, 1]$.
2. **Common fan and two-arm separation.** In the plane of $(e, a_i)$, fix $N = 28, h = 4$, rays $W_l = (16 t_l - 4 l, 4 t_l + 16 l) = (z, x)$ ($t_l = 28 - |l|$, $-28 \le l \le 28$), and common allowance
   $$
   B_l := \max\!\bigl\{L_{4 \text{ if } x < 0 \text{ else } 3}(-z, r),\; 0.445 x - 0.130 z,\; 0.30 r,\; 0.425(16 t_l) + 0.120(16 l)\bigr\}
   $$
   (second entry rounded down, others up; note $L_3$ covers all depth $\le 2$ labels and $L_4$ covers depth $3$ on $x < 0$). On scale $T = 10^8$, $T^6$ sector scaling, the baseline upper sum is
   $$
   A = \sum_{e=1}^{56} \bigl(\lfloor C_e(B) \rfloor + 1\bigr) = 929{,}540{,}057{,}115, \qquad Q := \lceil 0.788 A \rceil = 732{,}477{,}565{,}007.
   $$
   By Lemma 4.2, it suffices to prove $\text{neg}_S - 8\,\text{pos}_S > Q$ (positive sectors ending at $l \le 0$) and $\text{neg}_L - 8\,\text{pos}_L > A - Q = 197{,}062{,}492{,}108$ (positive sectors ending at $l > 0$).
3. **Short arm (`4,605` leaves in `logs/{primary,audit}.txt`).** Parametrize the second short row as $n u$ with $u = (\cos \theta, -y \sin \theta, *)$, $y \in [-1, 1]$, $2n = \cos \theta + \cos \delta$, $\theta + \delta < \pi$ (weights $(4, 2, 3)$ on $(\theta, \delta, P_0 y)$). Positive sectors use root, second row (log-concave endpoint bound), and first row (spherical-cap bound). On negative rays, $x < 0$ is already covered by $L_4(-z, r)$ in $B$; on $x \ge 0$, the third short row is capped by the minimum of $L_4(-z, r)$, $n(r - g)/2$, and the AM-GM bound (5.5) with denominator $16\lambda$, tightened by the single-terminal slope test (Lemma 4.3).
4. **Long arm (`2,977` leaves from `stream-{2,3,4,5}-1.json`: $i = 5: 59$, $i = 4: 190$, $i = 3: 947$, $i = 2: 1{,}781$).** Crossings $4$ and $5$ (and legacy tags in $2, 3$) are closed directly by the spine-box tests of Section 5.3 with profile $D = (3, 0, 1, \dots, 1, 8 - i)$ and mode $U = 2$. Remaining boxes in crossings $2, 3$ use the separate sector budget $A - Q + 8\,\text{pos}_L$, with $k = 9 - i$ factors from $a_i$ to the unique depth-$8$ terminal ($k - 1$ for depth $7$, $k - 2$ for earlier tail rows) and the **conditioned penultimate-turn bound**:

   **Lemma 6.2 (Conditioned angle to an intermediate ancestor).** Let $a_i = n u$ ($\lVert u \rVert = 1$) be an anchor, let $a_{i+j}$ ($j \ge 1$) be a nonzero descendant at distance $j$ along a chain, and let $\rho := \angle(u, a_{i+j}) / j \in [0, \pi/j]$. Let $a_{i+m-1}$ ($m > j$) be a descendant of $a_{i+j}$ at distance $m - 1 - j$ below it, and let $-W \ne 0$ have $\gamma := \angle(u, -W) \in [0, \pi]$. Then
   $$
   a_{i+m-1} \cdot (-W) \le n \lVert W \rVert\,\cos^j(\rho)\,F_{m-j}\bigl(\cos(|\gamma - j\rho|)\bigr). \tag{6.1}
   $$
   Moreover, for fixed $\gamma \in [0, \pi]$ and $m > j \ge 1$, the function $\Psi(\rho) := \cos^j(\rho)\,F_{m-j}(\cos(|\gamma - j\rho|))$ is nondecreasing on $[0, \gamma/m]$ and nonincreasing on $[\gamma/m, \pi/j]$ (with the convention $\Psi(\rho) = 0$ if $\rho \ge \pi/2$, which only occurs at $j = 2, j\rho = \pi$; note $j = 1$ always has $\rho < \pi/2$ by weak blocking!).

   *Proof.* First note that $j \rho = \angle(u, a_{i+j}) \le \pi$ by definition of spherical angle (it is **not** the sum of edge turns!), so for $j \ge 2$ we have $\rho \le \pi/j \le \pi/2$, and for $j = 1$ weak blocking gives $\rho < \pi/2$. By Lemma 3.1 (norm bound over $j$ edges), $\lVert a_{i+j} \rVert \le n \cos^j(\rho)$. By the spherical reverse triangle inequality, $\angle(a_{i+j}, -W) \ge |\gamma - \angle(u, a_{i+j})| = |\gamma - j\rho| \in [0, \pi]$. Applying Lemma 3.1 (with $m - j$ factors) from $a_{i+j}$ to $a_{i+m-1}$ on $-W$ yields (6.1). (If $a_{i+j} = 0$, then $a_{i+m-1} = 0$ and (6.1) holds trivially.)

   For monotonicity on $\rho \in (0, \pi/2)$:
   - *Subrange $j\rho \le \gamma$:* Put $\Delta := \gamma - j\rho \in [0, \pi]$. If $m - j = 1$ and $\Delta \ge \pi/2$, then $F_1(\cos \Delta) = 0$, so $\Psi = 0$. Otherwise $\frac{\Delta}{m - j} \in [0, \pi/2)$, so $\Psi(\rho) = \cos^j(\rho) \cos^{m-j}(\Delta / (m - j)) > 0$, and its logarithmic derivative is
     $$
     \frac{\Psi'(\rho)}{\Psi(\rho)} = -j \tan \rho + j \tan\!\left(\frac{\gamma - j\rho}{m - j}\right).
     $$
     Because $\tan$ is strictly increasing on $[0, \pi/2)$, this has the exact sign of $\frac{\gamma - j\rho}{m - j} - \rho = \frac{\gamma - m\rho}{m - j}$: $\ge 0$ for $\rho \le \gamma/m$, and $\le 0$ for $\rho \ge \gamma/m$!
   - *Subrange $j\rho > \gamma$:* Both $\cos^j(\rho)$ (on $[0, \pi/2]$) and $F_{m-j}(\cos(j\rho - \gamma))$ (since $j\rho - \gamma \in (0, \pi]$ increases with $\rho$ and $F_{m-j} \circ \cos$ is nonincreasing on $[0, \pi]$) are nonnegative and nonincreasing in $\rho$, so their product $\Psi$ is nonincreasing! (Note $\gamma/m < \gamma/j$, so all of $j\rho > \gamma$ lies inside $[\gamma/m, \pi/j]$.) $\square$

   For `T2551`, $a_7$ (depth $7$, unique) plays the role of $a_{i+j}$ with $j = k - 2$ (`offset = 2`), giving (6.1) with $m = k$ for depth $8$ and $m = k - 1$ for depth $7$ (while depth $\le 6$ rows keep the unconditioned $F_{k-2}$ cap). The interval of $\rho$ starts split at chart index $2800$ (with unbounded tail `[2800, ∞)` split at $3500$ if needed, and bounded intervals split at integer midpoints down to width $\le 50$). For any interval $[L, U]$ (with $\cos \gamma \in [\text{lo}, \text{hi}]$): if $L > 0$ and $\cos(m g(L)) \le \text{lo}$ (so $g(L) \ge \gamma/m$ throughout, verified with all intermediate sines $\ge 0$ by exact complex powering), evaluate (6.1) at $\rho = g(L)$; if $U > 0$ is finite and $\cos(m g(U)) \ge \text{hi}$ (so $g(U) \le \gamma/m$), evaluate at $\rho = g(U)$; otherwise fall back to the unconditioned cap. For $\cos(|\gamma - j\rho|)$, if $\cos(j\rho) \in [\text{lo}, \text{hi}]$ (alignment bracketed!), set the cosine upper bound to $1$; else evaluate `high` at the interval endpoints with upward-rounded sines. Each conditioned sub-case invokes Lemma 4.3 for the depth-$8$ terminal.

   *(Note on F13 bonus extensions outside L12b: attaching at parent 2 uses mode $1$, no short slope sharing, $Q = \lceil 0.785 A \rceil = 729{,}688{,}944{,}836$; attaching at parent 9 conditions at depth $6$ with $j = k - 3$. Neither is needed for `13 <= F_min`.)*

---

### 6.2 Tree `T2743` (arms `4 + 7`) *(analytic reductions P; finite box replay P modulo reader correspondence)*

#### Proposition 6.3 (`T2743` exclusion)
No bounded full-dimensional convex polytope $K \subset \mathbb{R}^3$ with centroid $0$ admits a weak blocker tree of arm lengths $4$ and $7$ meeting only at the root (even with an additional depth $\le 2$ row, child of short row $2$, or descendant of long row $2$ through depth $5$).

*Proof structure (constants, fans, upper-root bin divisibility, `0.32` floor, and `smallnorm` patched stream counts verified in `verify_l12_proofs.py`; full low-angle and large-norm box replays in `low/separate.py`, `smallnorm/cover.py`, `split38/proof47.py` and audit counterparts).* Let $g$ be the chart index of $\angle(e, a_2^{\text{long}})$ and $n := \lVert a_2^{\text{long}} \rVert \in [0, 1]$. The entire parameter domain $(g, n) \in [0, 2P_0] \times [0, 1]$ is covered by the union of three closed regions:

1. **Low-angle switched-plane region ($0 \le g \le 4096$, any $n \in [0, 1]$).** Split on $\angle(e, a_3^{\text{long}})$ at the closed threshold $4200$: set $i = 3$ if $\angle(e, a_3^{\text{long}}) \ge g(4200)$, and $i = 4$ if $\angle(e, a_3^{\text{long}}) \le g(4200)$. Switch the anchor to $a_i^{\text{long}} = n_i u$ ($\gamma = \angle(e, u)$, parent inclination ceiling $\beta = g(4096)$ for $i = 3$ and $\beta = g(4200)$ for $i = 4$).
   - *Anchor norm floor $n_i \ge 0.32$:* Apply Proposition 2.3 on $-e$ ($\sum$ top three $\ge 1$). Outside the subtree of $a_i^{\text{long}}$, the sole short depth-$4$ terminal scores $\le F_5(-1) = \cos^5(\pi/5) < 0.35$; every other short row scores $\le F_4(-1) = 1/4$; any side child of an earlier long row at depth $2$ or $3$ lies in its parent's diameter ball and scores $\le (1 - \cos g(4200))/2 < 0.07$; shallow depth $\le 2$ rows score $\le F_3(-1) = 1/8$. Because $0.35 + 2(0.32) = 0.99 < 1$, the anchor subtree must contain a row scoring $\ge 0.32$ on $-e$, forcing $n_i \ge 0.32$ (and $n_i F_{8-i}(-C) \ge 0.32$, plus the 6-slot test $\{F_5(-1), F_4(-1), F_4(-1), M F_k(-C), M F_{k-1}(-C), M F_{k-2}(-C)\}$ with $k = 8 - i$).
   - *Parent geometry (`low/separate.py:130-143`, P modulo reader correspondence):* Set axes $(e, X, Y)$ with $u = (\cos \gamma, \sin \gamma, 0)$ and short second row having $Y \ge 0$. For the parent $a_{i-1}^{\text{long}} = (Z_p, X_p, Y_p)$, weak blocking gives $m \le Z_p \cos \gamma + X_p \sin \gamma$ with $Z_p \in [\text{lower}, 1]$, $\cos \gamma \le c$, and $\sin \gamma \le S$. Because $\angle(e, a_{i-1}) \le \beta < \pi/2$, we have $\sqrt{X_p^2 + Y_p^2} \le Z_p \tan \beta$ and $X_p \le Z_p \tan \beta$, hence $m \le Z_p(c + S \tan \beta)$, giving the axial lower bound $\text{lower} \ge m \cos \beta / (c \cos \beta + S \sin \beta)$ whenever `den` $= c \cos \beta + S \sin \beta > 0$ (`separate.py:131-134`; and for $i = 3$, $\gamma > \beta$ also bounds $M \le \lceil \cos(\gamma_{\text{lo}} - \beta) \rceil$ and $\text{CUT}[2] \ge m \cos\beta / \cos(\gamma_{\text{lo}} - \beta)$). Next, $\lVert a_{i-1} \rVert \le F_{i-1}(\cos \angle(e, a_{i-1}))$ yields the transverse length ceiling $R_p := \sin \beta \cos^2(\beta/2)$ for $i = 3$ (since $\frac{d}{db}[\sin b \cos^2(b/2)] = \cos^2(b/2)(2 \cos b - 1) \ge 0$ for $\cos b \ge 1/2$, checked at $\beta = g(4096)$ where $\cos \beta = 15/17 > 1/2$!) and $R_p := \sin \beta$ for $i = 4$. Putting $\text{axial} := \text{lower}$ if $c < 0$ else $1$ (maximizing $c Z_p$ over $Z_p \in [\text{lower}, 1]$), weak blocking gives $X_p \ge \text{proj} := \max(0, (m - c \cdot \text{axial}) / \max(S, 10^{-8}))$ (box empty if $\text{proj} > R_p$), so $|Y_p| \le \text{off} := \lfloor \sqrt{R_p^2 - \text{proj}^2} \rfloor + 1$. On any tilted fan ray $(z, x, d t)$ (where $Y(a_2^{\text{short}}) \ge 0$ and the third planar component is $y = d t$ with $d \ge 0$), $a_{i-1}^{\text{long}} \cdot W \ge Z_p z + X_p x - d t \cdot \text{off}$, while earlier ancestors score $\ge z_j z - |x| - d t$ (`separate.py:137-165`). For $i = 3$ and $l \ge 8192 = 2 \cdot 4096$, (5.6) tightens $n_3 \le \cos^2(\beta/2) \cos(\gamma - \beta)$ (since $g(8192) > \frac{3}{2} g(4096)$).
   - *Projection split on $U := -X(a_2^{\text{short}})$ (`separate.py:14-47, 54-71`, P modulo reader correspondence):*
     - For $U \le 0.47$: use full planar fans ($N = 30$, zero quota, trying $h \in \{6, 4, 8, 10, 12, 14, 3, 16\}$) with the short-arm upper-root binning below (substituting $0.47$ for $0.28$).
     - For $U \ge 0.47$: reuse the three separated high-angle fans $(h, d, q) \in \{(2, 0, 556), (2, 1, 560), (3, 1, 596)\}$ ($N = 30$, since the short bounds require only $U \ge 0.28$ and make no assumption on the long arm!), with the long arm paying $A - Q$ on sectors ending at $l > 0$, plus the negative-interior `shrink` tightening (`separate.py:14-24, 44-46`): for every ray $j$ with $x_j < 0$ and $x_{j+1} < 0$ (which implies $x_{j-1} < x_j < 0$ since $x$ increases strictly by $\ge 13$ per step, so *both* sectors touching ray $j$ have $x < 0$ at both endpoints!), `B[j]` is tightened to $\min(B_j, \text{shrink}(z_j, x_j, r_j, 47))$, where `shrink` takes $\max$ over $L_3(-z, r)$ and the $150$ upper-root bins $[l_0, n_0] = [(i-1)/200, i/200] \subseteq [1/4, 1]$ ($i = 51..200$, skipping bins with $n_0^2 - \max(0, c, -d)^2 < 0.47^2$, using $Y(a_2^{\text{short}}) \ge 0 \implies -d t Y \le 0$ and $x U \le 0.47 x$ since $x < 0$? Wait: since $x < 0$ and $U \le 0.47$? No: for $U \ge 0.47$ and $x < 0$, $x(-X) = x U \le 0.47 x$ strictly!). By Section 4.3, since the short arm matches $B_{\text{orig}}$ on every $\{x < 0\}$ sector, $C(S) = C(B_{\text{orig}})$ *before* rounding, so keeping $A = \sum (\lfloor C(B_{\text{orig}}) \rfloor + 1)$ and $Q$ untouched while evaluating $C(L_{\text{tight}})$ on `shrink`-tightened rays is exact! Notice at $T = 10^8$, $n_0 = 5 \cdot 10^5 i$, so $n_0(2 n_0 - T)/T = 5000 i (i - 100)$ is an **exact integer** with zero rounding!
2. **High-angle small-norm region ($g \ge 4096$, small $n$) *(P modulo reader correspondence)*.** Closed patched records (`smallnorm/range{1,2,5}.json` + `extra.json`, leaf counts verified in `verify_l12_proofs.py`) cover:
   - `range5`: $g \in [4096, 5000]$, $n \le 0.80$ ($3{,}975$ leaves with extended short multiplicity);
   - `range2`: $g \in [4096, 8192]$, $n \le 0.72$ ($4{,}441$ leaves);
   - `range1`: $g \in [5600, 32768]$, $n \le 0.58$ ($11{,}485$ leaves);
   (plus `range0`: $[4096, 5600], n \le 0.68$, contained in `range2`). Every box is closed in $(\theta_6, \theta_3, \delta_6, \delta_3, q)$, discarding infeasible boxes ($\theta + \delta \ge 2P_0$ or certified $n_{\text{lo}} > \text{limit}$), and proving remaining boxes via $9$-slot single-ray tests (long slots $6, 5, 4$; short slots $3, 2, 2$ — including the extra short depth-$3$ child; three free depth-$2$ slots) or two-terminal supermodular fans downscaled by $256$ (Section 4.3, deducting `len(rr) = 2N + 1`).
3. **High-angle large-norm region ($g \ge 4096$, large $n$) *(P modulo reader correspondence)*.** Require $n \ge 0.80$ on $[4096, 5000]$, $n \ge 0.72$ on $(5000, 8192)$ (note the closed union includes $g = 5000$ in `range2` with $n \le 0.72$ and in the $0.72$ large-norm sweep!), and $n \ge 0.58$ on $[8192, 32768]$. Split on $U := -X(a_2^{\text{short}})$:
   - *Small projection ($U \le 0.28$, `240` leaves in `logs/{primary,audit}.txt`):* Full fans ($N = 24$, $h \in \{4, 5, 3\}$). For $x < 0$, cap the short arm by $L_5(-z, r)$. For $x \ge 0$, let $a = e \cdot a_2^{\text{short}}$; by $F_2$, $\lVert a_2^{\text{short}} \rVert^2 \le (1 + a)/2$, i.e., $2 \lVert a_2^{\text{short}} \rVert^2 - \lVert a_2^{\text{short}} \rVert - a \le 0$, so $a \ge -1/8$ and $\lVert a_2^{\text{short}} \rVert \le p := \max(1/4, (1 + \sqrt{1 + 8a})/4) \in [1/4, 1]$ (covering *all* actual short radii, including $< 1/4$!). Partition $p$ into $150$ closed bins $[l_0, n_0] = [i/200, (i+1)/200]$ ($i = 50, \dots, 199$). On each bin, $c := l_0(2l_0 - 1) \le a \le d := n_0(2n_0 - 1)$ (exact integers on scale $T = 10^8$), so $U \le u := \min(0.28, \sqrt{n_0^2 - \max(0, c, -d)^2})$ and every short row through depth $4$ scores $\le L_3(x u - \min(z c, z d), n_0 r)$ (take $\max$ with $L_3(-z, r)$ over bins, capped by $L_5(-z, r)$).
   - *Large projection ($U \ge 0.28$, $N = 30$):* Common allowance $B = \max(L_{5 \text{ if } x < 0 \text{ else } 3}(-z, r), 0.34 r, 0.430(16 t) + 0.060(16 l), 0.430 x - 0.130 z)$ across three fans $(h, d, q)$ covering all short domains: $(2, 0, 556)$ for $P_0 y \in [15872, P_0]$; $(2, 1, 560)$ for $P_0 y \in [12600, 15872], i \le 14500$; $(3, 1, 596)$ for $P_0 y \in [12600, 15872], i \ge 14500$ and $P_0 y \in [0, 12600]$ (baselines $A = 683{,}542{,}335{,}463$; $679{,}993{,}558{,}328$; $677{,}324{,}653{,}011$, with $Q = \lceil q A / 1000 \rceil$). On tilted rays $(d > 0)$, the short transverse projection $-x y + d t \sqrt{1 - y^2}$ is concave in $y$ (since $(\sqrt{1 - y^2})'' = -(1 - y^2)^{-3/2} \le 0$), so its lower bound is attained at an endpoint of $[y_{\text{lo}}, y_{\text{hi}}]$, and its upper bound replaces $\sqrt{1 - y^2}$ by $1$. Long arms use conditional angle pivots $3080$ and $4260$ (Lemma 6.2, $j = 4$).

*Completeness of the union:*
- $g \in [0, 4096]$: covered by low-angle switched-plane (for every $n \in [0, 1]$, both $U \le 0.47$ and $U \ge 0.47$, both $\angle(e, a_3) \le 4200$ and $\ge 4200$).
- $g \in [4096, 5000]$: $n \le 0.80$ by `range5`; $n \ge 0.80$ by large-norm fan $(3, 1, 596)$ (and $(2, 0, 556), (2, 1, 560)$ only require $0.72 \le 0.80$).
- $g \in (5000, 8192]$: $n \le 0.72$ by `range2`; $n \ge 0.72$ by the large-norm sweep on $[4096, 2P_0]$. (At the exact boundary $g = 5000$ itself, `range2` covers $n \le 0.72$ and the $(3, 1)$ fan covers $n \ge 0.80$; for $n \in (0.72, 0.80)$ at $g = 5000$, take any sequence $g_r \downarrow 5000$ at fixed auxiliary parameters — some closed leaf of the finite cover of $[4096, 2P_0]$ contains a subsequence and hence the limit point $g = 5000$, and that leaf has upper endpoint $u > 5000$, so it certifies the weaker threshold $0.72$!)
- $g \in [8192, 32768]$: $n \le 0.58$ by `range1`; $n \ge 0.58$ by large-norm `bridge=True` sweep on $[8192, 2P_0]$. $\square$

---

### 6.3 Tree `T2923` (arms `5 + 6`) *(analytic reductions P; finite box/DP replay P modulo reader correspondence)*

#### Proposition 6.4 (`T2923` exclusion)
No bounded full-dimensional convex polytope $K \subset \mathbb{R}^3$ with centroid $0$ admits a weak blocker tree of arm lengths $5$ and $6$ meeting only at the root (even with arbitrary additional depth $\le 2$ rows).

*Proof structure (stream counts `65l`/`56l`/`proof6.txt`, slice domain/budgets/shear slopes, and DP error budget fractions verified in `verify_l12_proofs.py`; full `upper.py`, `ranges.py`, and 10-slice DP replays recorded in `logs/{primary,audit}.txt`).* Parametrize the two depth-$2$ rows by $(\theta_6, \theta_5, \delta_6, \delta_5, q) \in [0, 2P_0]^4 \times [0, P_0]$ as in Section 5.5, with $\alpha := g(3072) = 2 \arctan(3/16)$. The entire domain is covered by four successive closed reductions:

1. **Low-angle switched-anchor streams (`65l` and `56l`).** If $\theta_6 \le 3072$, stream `65l` ($30{,}188$ leaves, free depth $2$, factors $(-4, 4)$) excludes the configuration for all $(\theta_5, \delta_5, q)$ and all third-row radii $n_6$. If $\theta_6 \ge 3072$ and $\theta_5 \le 3072$, stream `56l` ($36{,}857$ leaves, free depth $2$, factors $(-3, 5)$) excludes it for all $(\theta_6, \delta_6, q)$ and $n_5$. Thus we may assume $\theta_6, \theta_5 \in [3072, 2P_0]$.
2. **Outer fringe sweep and upper-$q$ sweep (`proof6.txt` and `upper.py`).** Starting from $[3072, 2P_0]^2 \times [0, 2P_0]^2 \times [0, P_0]$ (weights $(4, 4, 2, 2, 4)$), single-ray tests (charging three slots $(H-1, H-2, H-3)$ per arm plus three free $L_3$ slots — covering arbitrary ties and multiplicities because the top three actual scores are bounded componentwise by the max over the top $1, 2, \dots$ depths!) and fork fans exclude all boxes except $2{,}865$ retained central rectangles satisfying
   $$
   q \le 7168, \qquad \theta_s \le 14336, \qquad \delta_s \le 7168, \qquad \theta_s + \delta_s \le 18432 \quad (s \in \{5, 6\}).
   $$
   (Total primary leaves: $19{,}578 = 2{,}865 + 15{,}161 + 1{,}482 + 70$.) On the $229$ retained rectangles with $q_{\text{hi}} > 6250$, `upper.py` intersects with $q \ge 6250$ and excludes the entire region $q \in [6250, 7168]$ ($4{,}415$ leaves in `logs/primary.txt`; the independent audit `central/audit.py` verifies $21{,}058$ combined fringe probe leaves in `logs/audit.txt`).
3. **Twenty-slice ring calculation ($q \in [0, 6250]$, `ranges.py`, `21{,}112` leaves in `logs/{primary,audit}.txt`).** Partition $[0, 6250]$ into $20$ contiguous closed slices with shear $d \in [19, 500]$ (in thousandths), fan size $N \in [23, 44]$, and complementary allowance parameters $(s, b)$ (in millionths) for the $5$- and $6$-edge arms inside the central box $\mathcal{C} := [5750, 11500] \times [0, 3100]$. On each slice, use the single plane $y = (d/1000) z$ with rays $W_j = (t_j - 0.015 \sigma j, \sigma j, (d/1000) z_j)$ ($\sigma = +1$ for $6$-arm, $-1$ for $5$-arm, so the two enumerations reverse the same global rays and their positive halves $j > 0$ partition all $2N$ sectors!) and common allowance $B = \max(L_3(-z, r), 0.36 r, 0.430 t + 0.025 \sigma j)$, giving baseline upper sum $A = \sum_{e=1}^{2N} (\lfloor C_e(B) \rfloor + 1)$.
   - *Direction and strictness of the budget check (`central/ring.py:57,75` and `central/verify.py:63`):* Calling `test(H, box, q, rr, goal)` passes `target = ceil(A * (10^6 - goal), 10^6) + 8 * pos` to `shared(...)`, which certifies **strictly** $\text{neg}_{\text{arm}} - 8\,\text{pos}_{\text{arm}} > \lceil (1 - \text{goal}/10^6) A \rceil \ge (1 - \text{goal}/10^6) A$. Thus an arm with parameter `goal` is proven to clear a baseline share strictly exceeding $(1 - \text{goal}/10^6) A$. Inside $\mathcal{C}$, arm $5$ uses `goal = s` (required share $> (1 - s/10^6)A$) and arm $6$ uses `goal = b` (required share $> (1 - b/10^6)A$); outside $\mathcal{C}$, arm $5$ uses `goal = 10^6 - b` (required share $> (b/10^6)A$) and arm $6$ uses `goal = 10^6 - s` (required share $> (s/10^6)A$). By Lemma 4.2, adding both arms' strict inequalities yields $(\text{neg}_5 - 8\,\text{pos}_5) + (\text{neg}_6 - 8\,\text{pos}_6) > \text{share}_5 + \text{share}_6$, which contradicts (2.8) whenever $\text{share}_5 + \text{share}_6 \ge A$ (so the net excess over $A$ is strictly $> 0$).
   - If *either* arm lies outside $\mathcal{C}$, the required share sum divided by $A$ is:
     - $(b/10^6) + (1 - b/10^6) = 1$ (arm $5$ outside, arm $6$ inside),
     - $(1 - s/10^6) + (s/10^6) = 1$ (arm $5$ inside, arm $6$ outside), or
     - $(b/10^6) + (s/10^6) = (s + b)/10^6 \ge 1$ (both outside; $1.0098$ on slices $1$–$4$ and $1$ on slices $5$–$20$).
     Hence **every** exterior combination has share sum $\ge A$ and is strictly excluded on all $20$ slices!
   - On slices $5$–$20$ ($q \in [1600, 6250]$), $s + b = 10^6$ identically, so the interior-interior combination also has share sum $(1 - s/10^6) + (1 - b/10^6) = 2 - (s + b)/10^6 = 1$, excluding the entire region $q \in [1600, 6250]$ strictly! (On slices $1$–$4$, $q \in [0, 1600]$, $s + b = 446000 + 563800 = 1{,}009{,}800$, giving interior-interior share sum $0.9902 < 1$.)
   Thus any surviving polytope must lie in the closed central box
   $$
   \theta_6, \theta_5 \in [5750, 11500], \qquad \delta_6, \delta_5 \in [0, 3100], \qquad q \in [0, 1600]. \tag{6.2}
   $$
4. **Ten-slice sorted angular walk (closure of (6.2)).** Apply Lemmas 3.4–3.6 and (4.8) on the central plane with tilt $\tau = 15/1000$, $N = 80$, and $10$ contiguous closed slices $(\tan(q_j/2), d_j) = (j/100, 12j/1000)$ for $j = 0, \dots, 10$. Verify the exact rational domain coverage:
   - Inclination bands: band 1 starts at $\tan(\theta_0/2) = 3500/10000 = 7/20$ ($m = 112, H = 32, \text{end} = 9$) and reaches $\frac{7/20 + 9/112}{1 - (7/20)(9/112)} = 964/2177 > 11/25 = 0.44$; band 2 starts at $11/25$ ($m = 160, H = 56, \text{end} = 33$) and reaches $\frac{11/25 + 33/160}{1 - (11/25)(33/160)} = 2585/3637$. Check $7/20 = 0.35 \le 5750/16384$ and $2585/3637 > 11500/16384$ (and $2585/3637 \le 3/4$, so $\theta \in (0, \pi/2)$!).
   - Auxiliary angle: $\tan(\delta/2) \in [0, 19/100]$, covering $3100/16384 < 19/100$.
   - Half-azimuth: $\tan(q/2) \in [0, 10/100] = [0, 1/10]$, covering $1600/16384 < 1/10$.
   - Shear slope: $|d| \le 120/1000 \le 1/4$ and $\frac{12}{1000} \le \frac{2/100}{1 + (j/100)^2}$ for all $j = 1, \dots, 10$, giving $|d'(q)| \le 1$.
   - Probe angle guard: on the negative fan $z/|W| \le \tau = 0.015$, while $\cos \theta \ge \frac{1 - (3/4)^2}{1 + (3/4)^2} = \frac{7}{25} = 0.28 > 0.015$, so every negative probe satisfies $\gamma \ge t = \theta - \theta_0$ (explicitly verified with synthetic rounding buffer `10 T` in `general/verify.py:183` and `last >= end` in `dp-audit/replay.py`).
   - Exact rounding cushions (`general/verify.py:171-215`, `dp-audit/replay.py`):
     - *Negative axial projection:* `general/verify.py:172` adds $+16$ at scale $T = 10^8$ (covering trig/dot truncation errors: `ca, sa, cl, cq, sl, sq` $\le 1/T$, `y` $\le 1/T$, `transverse` $\le 2/T$, giving total projection error $< 1.015 + 1.265 + 1.25 = 3.53 < 16$, or $< 6$ with reflected trig errors, checked explicitly in `verify_l12_proofs.py`), and `dp-audit/replay.py` adds $+3$ at scale $10^{12}$, so $\gamma_{\text{syn}} \le \gamma_{\text{exact}}$ and $\lVert W_{\text{syn}} \rVert \ge \lVert W \rVert$.
     - *Positive axial projection `Z` and anchor/parent:* `general/verify.py:208` subtracts $24$ from `(z*a + x*w)//T` (covering $5 \cdot 1.015 + 5 \cdot 1.254 + 2.254 + 1 = 14.6 < 24$, checked explicitly in `verify_l12_proofs.py`), subtracts $10$ from `n` for anchor (`n - 10`), and uses `sd + 1` in parent; `dp-audit/replay.py:217-232` uses exact rational/integer `up(...)` bounds throughout.
     - *DP table & discretization:* `bellman` dots add $+4 T$; `nmin` skips only radii guaranteed to have zero excess on every probe; `reachable` propagates upper radius indices including both chord endpoints; total negative + positive chord/DP error budgets match Section 3.4 exactly.
   - Across all $10$ slices, the exact lower bound on $\int_{-1}^1 h^2 [G(W)^{-4} - 8 G(-W)^{-4}]\,du$ is strictly positive (minimum scaled margin $7{,}584{,}894{,}407$ at scale $64 \cdot 10^9$ recorded in `logs/primary.txt`, and $118{,}534{,}423{,}046$ at scale $10^{12}$ recorded in `logs/audit.txt`), contradicting Lemma 2.4! $\square$

*(Combining Sections 5.1 and 6.1–6.3 excludes all $4{,}766$ twelve-label rooted trees, establishing $F_{\min} \ge 13$.)*

---

## 7. Weak-Comparison / Boundary-Tie Soundness Audit (`L12e` Consistency)

| Component | Equality / tie / boundary case | Why soundness holds |
|---|---|---|
| Weak blocker (Lem. 1.1) | $a_i \cdot a_j = \lVert a_i \rVert^2$ (foot on facet boundary) | Distinctness + Cauchy–Schwarz still give $\lVert a_j \rVert > \lVert a_i \rVert$ strictly; tree remains acyclic. |
| Padding (Lem. 1.2) | $t e$ with $0 < t < 1$, zero facet area | $(te) \cdot e = t > t^2$; $K, P, G$, centroid unchanged; $\zeta_m = 0$; never assumes positive facet area. |
| Contraction (Lem. 2.1) | Mark ties $a_i \cdot (-e) = 1/3$ | Included as a mark; pruning requires strict $< 1/3$ after outward rounding. |
| Slots (Prop. 2.3) | Tied scores, $\zeta_i = 1$, $\sum \zeta_i = 3$, $a$ touching $K$ or interior | Step 2 covers $I_+ = \emptyset$, $c_1 = 0$, $c_2 = 1$; Step 3 covers $a = a_i$, $\zeta_i = 0$, $u = 0$ on $\operatorname{relbd}(F_i)$ via DCT; Step 4 charges distinct slots on ties. |
| Section bound (Lem. 2.4) | Ratio $= 8$, uncentred section | No centring of $K \cap E$ assumed; exclusion requires strict `neg > 8 * pos` after flooring `neg` and ceiling `pos`. |
| Chain / tangents (Lem. 3.1–3.2) | $\alpha_s = 0$, $t' = \pm 1$, $w = 1$ | $F_k$ continuous on $[-1, 1]$; tangent rounding adds `+1` to intercept to cover $t' < 0$. |
| Energy balls (Lem. 3.3) | $E = 0$, $a_j$ on ball boundary, $z_i = c_i$ | Strict rejection requires `E < 0` or `(A + R - c_j)T^2 + B Z < 0`; `+3` covers truncation error $2/T$ and `isqrt`. |
| Sorted walk & DP (Lem. 3.4–3.6) | Equal angles $\alpha_s = \alpha_{s-1}$, probe tie $\angle_p = b$, shifted $t_1 + \alpha_s > \pi$ | Zero gap has $\cos 0 = 1$; probe tie $\angle_p = b$ has equal value at $a$ and $b$; $t_1 + \alpha_s > \pi$ satisfies $0 < t_1 + \alpha_s - \gamma_0 \le \pi$. |
| Sector supermodularity (Lem. 4.2) | Tied endpoints $S_u = L_u$, saturated baseline $S = B$ | Inequality reduces to equality; integer flooring deducts `2N + 1` (one per ray $\ge 2N$ per sector). |
| Slope dichotomy (Lem. 4.3) | $\beta = B_i$ (tie at comparison slope), nonconvex caps | Both closed half-lines $\beta \le B_i$ and $\beta \ge B_i$ are tested; no convexity/ordering of $c_k$ assumed; `ceil` on $f_{i,d}$ is conservative. |
| Radius guard (Claim 5.1) | $g = g_0$, $b = 3/4$, $b(4b-3)^2 = c^2$ | All three inequalities in (5.1) are strict; guard uses `<=` so equality uses the rising branch; ceiling-rounded $c$ stays valid because $g_0 \le g_{\text{exact}}$. |
| Box subdivisions & domain joins | Shared endpoints (`l = mid`, $g = 4096, 5000, 8192$, $n = 0.80, 0.72, 0.58$, $U = 0.28, 0.47$, $\angle = 4200$, $q = 1600, 6250$, $\theta = 3072$) | Every split retains *both* closed halves containing the midpoint; every domain join overlaps on the closed boundary; `g = 5000` uses a leaf with $u > 5000$ at threshold $0.72$. |
| Integer comparison | $A + \lfloor N/D \rfloor < t$ | Tested as $(A - t)D + N < 0$ ($D > 0$), exact over $\mathbb{Z}$ with zero floating point. |

---

## 8. Code Cross-Reference Table (Audit Only)

All proofs above are self-contained. This table maps each section to the bundled exact verification code in `export/papers/thirteen-faces/verify/F/` (and notes the single difference from `research/monostable-9-through-13/twelve-cleanroom/`: removal of control row 17, verified by `diff`).

| Proof Item | Primary Reader | Audit Reader |
|---|---|---|
| Chart `angle`/`circle` & `high`/`sup` (§3.5) | `twelve-cleanroom/verify_twelve.py:37-48` | `twelve-cleanroom/independent_audit.py:35-45` |
| Tangents `tangent`/`pencil` & `F`/`envelope` (§3.1–3.2) | `verify_twelve.py:52-88`, `programme/rounding.py:23-59` | `independent_audit.py:48-90` |
| Tridiagonal energy `energy`/`grids`/`inverse` (§3.3) | `verify_twelve.py:91-113,214-224` | `independent_audit.py:93-125,242-252` |
| Fan rays & `sector`/`price` (§4.1–4.2) | `verify_twelve.py:116-132` | `independent_audit.py:128-130,203-211` |
| `refined`/`corner`/`minimize` & `side` (§5.3) | `verify_twelve.py:134-187,301-362` | `independent_audit.py:170-200,327-396` |
| Radius guard $i = 3$ (Claim 5.1) | `verify_twelve.py:238-257`, `guard_probe.py` | `independent_audit.py:270-287`, `guard_probe.py` |
| Shared-terminal `shared`/`shared_gain` (§4.4) | `verify_twelve.py:402-461` | `independent_audit.py:133-167` |
| Enumeration, `cuts`, `matches`/`admits`, `cannot_mark`/`possible` (§5.1–5.2) | `verify_twelve.py:676-733,937-1037` | `independent_audit.py:421-435,748-859,890-938` |
| Moving root & `old_caps`/`exterior_rules` (§5.4) | `verify_twelve.py:10-23,667-717,865-903,1039-1121` | `independent_audit.py:302-326,482-501,644-717,900-916` |
| Two-anchor forks `pair`/`evaluate_pair`, `limit` (§5.5) | `verify_twelve.py:555-673,798-862` | `independent_audit.py:503-641` |
| Fixture controls ($w_i$, $\zeta_i$, $B(r)$) (§2.3) | `verify_twelve.py:474-552` | `independent_audit.py:945-1052` |
| `T2551` ($3+8$) & conditioned `restricted`/`partial` (§6.1) | `programme/split38/verify.py:13-290` | `programme/audit38/audit.py:14-250` |
| `T2743` ($4+7$) low switched plane (§6.2) | `programme/low/separate.py:11-277` | `programme/central/check_low.py:13-244` |
| `T2743` ($4+7$) small norm (§6.2) | `programme/smallnorm/cover.py:14-163` | `programme/smallnorm/audit.py:9-91` |
| `T2743` ($4+7$) high large norm (§6.2) | `programme/split38/proof47.py:12-148`, `verify_low47.py:10-79` | `programme/audit38/audit47.py:12-195` |
| `T2923` ($5+6$) fringe, upper, 20-slice ring (§6.3) | `programme/central/fringe.py`, `verify.py`, `upper.py`, `ring.py`, `ranges.py` | `programme/central/audit.py` |
| `T2923` ($5+6$) 10-slice sorted angular walk (§3.4, §6.3) | `programme/general/verify.py:1-303` | `programme/dp-audit/replay.py:1-307` |

*Classical references (for standard background facts only; every proof used is given in full above):* Bonnesen–Fenchel, *Theorie der konvexen Körper* (1934), §34 (contraction); Schneider, *Convex Bodies: The Brunn–Minkowski Theory* (Brunn–Minkowski concavity); Borell (1975) and Brascamp–Lieb (1976) (power-convexity of fibre integrals); K. Ball, *Studia Math.* 88 (1988) (auxiliary planar body for central sections); Conway–Guy (1966), Goldberg–Guy (1969), Reshetov (2014) (problem history and known $14$-facet example); OEIS A000081 (rooted tree counts).
