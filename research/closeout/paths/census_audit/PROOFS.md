# C4 Census Analytic Audit: Independent Derivations and Line-by-Line Code Review

19 December 2026. Independent referee pass closing claims-ledger item **C4** (the four **A**-labelled analytic internals of the 13-node census flagged in [`censusties/README.md`](../censusties/README.md#L206-L207)).

No existing file in the repository was edited, committed, or pushed. All paths below are relative to `research/monostable-9-through-13/f11-discovery/` unless otherwise stated. Labels follow the programme convention: **P** = proved here by hand derivation; **E** = verified here by exact rational/integer computation (`python3 -IBS`, zero floating-point values in deciding checks).

**Overall verdict:** All four subsystems (`stem10`, `deep13`, `axis13`, `span13`) are **SOUND and WEAK-OK (P+E)** under the weak convention ($|v|^2 \le v \cdot u$, equality allowed, no general position, no strict blockers). Every floating-point call across all four directories is strictly an untrusted hint certified by exact integer or `Fraction` assertions. Zero mathematical gaps, zero unsound rounding bugs, and zero unguarded strict-tie assumptions were found. Two minor non-unsound documentation/comment discrepancies were noted (listed in §3.6 and §4.3); neither weakens any inequality or certificate.

---

## 0. Shared exact primitives audited

Before the four subsystems, we verify the shared integer helpers that all four import via `runpy.run_path`.

### 0.1 `outer13/triangle.py` (scale $T = 10^9$)

- **$\pi$ enclosure (`triangle.py:7,63-67`).** `PI = 3141592653` is bracketed by Machin's formula $\pi/4 = 4\arctan(1/5) - \arctan(1/239)$ with alternating Taylor series: `PI < T * pi < PI + 1`.
- **Upward division (`triangle.py:21-23`).** `up(a, b) = -(-a // b)` for $b > 0$ computes $\lceil a/b \rceil$ for all $a \in \mathbb{Z}$, including negative $a$.
- **Trig enclosures (`triangle.py:26-51,68`).**
  - For $0 \le x \le 2T$, $\cos(x/T) = 1 + \sum_{j=1}^{10} (-1)^j \frac{(x/T)^{2j}}{(2j)!} + R_{10}$. Since $x/T \le 2$, the tail starting at $j=11$ is alternating with strictly decreasing magnitudes ($\frac{4}{(2j+1)(2j+2)} < 1$), and its first term is negative with magnitude $\le \frac{2^{22}}{22!} < \frac{1}{T}$ (asserted at line 68). Thus the exact truncated sum is strictly above $T\cos(x/T)$ by less than $1$. Rounding each of the 10 terms up adds $[0, 10)$, so $T\cos(x/T) \le \operatorname{coshi}(x) < T\cos(x/T) + 11 < T\cos(x/T) + 12$. Hence $\operatorname{coslo}(x) = \operatorname{coshi}(x) - 12 < T\cos(x/T) \le \operatorname{coshi}(x)$.
  - For $0 \le x \le 2T$, $\sin(x/T)$ has 11 terms ($j = 0,\dots,10$) rounded up (error $[0, 11)$), and first omitted term ($j=11$) negative with magnitude $\le \frac{2^{23}}{23!} < \frac{1}{T}$ (line 68). Thus $T\sin(x/T) \le \operatorname{sinhi}(x) < T\sin(x/T) + 12$.
  - For $-2T \le x < 0$, `sinhi(x) = 12 - sinhi(-x)`. Since $\operatorname{sinhi}(-x) < T\sin(-x/T) + 12$, this gives $\operatorname{sinhi}(x) > -T\sin(-x/T) = T\sin(x/T)$, and $\operatorname{sinlo}(x) = \operatorname{sinhi}(x) - 12 = -\operatorname{sinhi}(-x) \le T\sin(x/T)$.
- **Chain cap (`triangle.py:54-57`).** For $k \ge 2$ and $0 \le \text{angle} \le \text{PI}$, let $\theta = \text{angle}/T \in [0, \pi)$. Then $\lfloor \text{angle}/k \rfloor / T \le \theta/k \le \pi/2$, where $\cos$ is nonnegative and decreasing. Thus $\operatorname{coshi}(\text{angle}//k) \ge T\cos(\theta/k) \ge 0$, so `up(coshi(angle // k)**k, T**(k - 1))` $\ge T \cos^k(\theta/k) = T C_k(\theta)$.

### 0.2 `focus/pair.py` (half-angle chart $P = 4096$, scale $S = 2^{32}$)

- **Rational angles (`pair.py:12-16`).** For $0 \le i \le 2P$, set $a = \min(i, 2P - i) \in [0, P]$ and $t = a/P \in [0, 1]$. Then $\theta_i = 2\arctan(t) \in [0, \pi/2]$ for $i \le P$, and $\theta_i = \pi - 2\arctan(t) \in [\pi/2, \pi]$ for $i > P$. By the Weierstrass substitution, `angle(i)` returns exact integers $(c, s, d)$ with $d = P^2 + a^2 > 0$, $c/d = \cos\theta_i$, $s/d = \sin\theta_i \ge 0$. As $i$ increases from $0$ to $2P$, $\theta_i$ increases strictly from $0$ to $\pi$.
- **Interval linear maximizer (`pair.py:28-32`).** For $0 \le g_0 \le g_1 \le \pi$ with `theta = ((a, b, c), (d, e, f))`, `high(theta, z, x)` upper-bounds $\max_{g \in [g_0, g_1]} (z\cos g + x\sin g)$. Let $v = (z, x)$ with angle $\phi = \operatorname{atan2}(x, z)$.
  - If the `if` branch triggers (`theta[0] != theta[1] and x*a >= z*b and x*d <= z*e`), it returns $\lfloor \sqrt{z^2 + x^2} \rfloor + 1 > |v| \ge v \cdot (\cos g, \sin g)$ unconditionally by Cauchy–Schwarz.
  - Otherwise, suppose for contradiction an interior point $g \in (g_0, g_1)$ attained a strictly larger value than both endpoints. Then $\phi \in (g_0, g_1) \subset (0, \pi)$ (modulo $2\pi$). Since $g_0, g_1 \in [0, \pi]$, we have $0 < \phi - g_0 < \pi$ and $0 < g_1 - \phi < \pi$, so $\sin(\phi - g_0) = \frac{xa - zb}{|v|c} > 0$ and $\sin(g_1 - \phi) = \frac{ze - xd}{|v|f} > 0$, forcing the `if` branch to trigger—contradiction. (If $g_0 = g_1$, the endpoints exhaust the interval.)
  - Rounding each endpoint up with `ceil` yields a sound upper bound for all $z, x \in \mathbb{Z}$ and all closed subintervals of $[0, \pi]$, including poles $g = 0, \pi$.
- **Perspective monotonicity of $F_k$ (`stem10/README.md:27-29`, `focus/pair.md:31-34`).** Define $F_k(t) = \cos^k(\arccos(t)/k)$ for $k \ge 2$, $t \in [-1, 1]$. For $v = \arccos(t)/k \in (0, \pi/k)$:
  $$F_k'(t) = \frac{k\cos^{k-1}v(-\sin v)}{-k\sin(kv)} = \frac{\cos^{k-1}v \sin v}{\sin(kv)} > 0.$$
  Hence $F_k$ is strictly increasing on $[-1, 1]$ with $F_k(t) \ge F_k(-1) = \cos^k(\pi/k) \ge 0$. Also $F_k$ is concave on $[-1, 1]$ (proved in §3.3 below), so by concavity, for every $u \in [-1, 1]$,
  $$F_k(u) - u F_k'(u) \ge F_k(0) = \cos^k(\pi/(2k)) > 0.$$
  Therefore $\frac{\partial}{\partial r}\big(r F_k(x/r)\big) = F_k(x/r) - (x/r)F_k'(x/r) > 0$ for all $|x| \le r$, $r > 0$. Replacing $r$ by an upper bound (and $x$ by an upper bound) only increases $r F_k(x/r)$.

### 0.3 Shared convexity and tie-neutral primitives

- **Weak edge and diameter ball.** $|v|^2 \le v \cdot u \iff |v - u/2|^2 \le |u|^2/4$. Equality places $v$ on the closed boundary sphere. Also $|v|^2 \le |v||u| \implies |v| \le |u|$, with equality iff $v = u$ (copies).
- **Centroid support.** $-e/3 \in \operatorname{conv}(\text{rows})$ for unit root $e$: the slack $1 - e \cdot X \ge 0$ has mean $1$; if $M = \max_K (1 - e \cdot X)$, convexity gives $\operatorname{vol}\{1 - e \cdot X \ge t\} / \operatorname{vol}(K) \ge (1 - t/M)^3$, so $1 \ge \int_0^M (1 - t/M)^3 dt = M/4$, hence $M \le 4$ and $e \cdot X \ge -3$ on $K$. Body-only, independent of ties.
- **Squared-slack weights.** For any row $a$ (normalized to $|a| = 1$ or divided by $|a|$), there exist weights $\zeta_i \in [0, 1]$ with $\sum_i \zeta_i \le 3$ and $\sum_i \zeta_i a_i = -a$ (from `transfer165/README.md`, cited as shared input S13 in `censusties/README.md:64`; independent of weak/strict blocking). Consequently $\sum_i \zeta_i (-a \cdot a_i) = |a|^2$, so the three largest nonnegative scores $-a \cdot a_i / |a|$ (padded with zeros) sum to at least $|a|$. When one row $p$ is distinguished with nonterminal upper bound $J \ge 0$ and overall upper bound $H \ge J$, writing $\zeta_p \le 1$ gives
  $$|a|^2 \le \zeta_p H + \Big(\sum_i \zeta_i - \zeta_p\Big) J = \zeta_p(H - J) + \Big(\sum_i \zeta_i\Big) J \le H + 2J.$$
- **Triangle moment formula.** For a triangle in $\mathbb{R}^2$ with vertices $(0, p, q)$ and a linear functional $H$ with $H(p) = h_p, H(q) = h_q$:
  $$\iint_{\Delta} H^2 \, dA = |\det(p, q)| \int_0^1 \int_0^{1-u} (u h_p + v h_q)^2 \, dv \, du = \frac{|\det(p, q)|}{12}(h_p^2 + h_p h_q + h_q^2).$$
  For $p = W_0 / y$, $q = W_1 / w$ with $y, w > 0$, $H(W_0) = t_0$, $H(W_1) = t$, setting $A = t_0 w$, $B = t y$ gives
  $$\iint_{\Delta} H^2 \, dA = \frac{|\det(W_0, W_1)|}{12} \cdot \frac{A^2 + A B + B^2}{(y w)^3}.$$
- **Central half-moment lemma.** $I_- \le 8 I_+$ (body-only; `section/README.md`). Every route excludes a closed box only via a strict outward-rounded violation $I_- > 8 I_+$.

---

## 1. Subsystem 1: `stem10`

Files audited: `stem10/README.md`, `stem10/check.py` (lines 1–224), `stem10/count.py` (lines 1–57).

### 1.1 Crossing split and tie coverage (P)

Hypotheses: height $H \in \{9, 10\}$, unit root $e$, unique vertex at depths $2,\dots,6$ ($H=9$, arbitrary depth-1 leaves allowed) or depths $1,\dots,7$ ($H=10$).

- By $-e/3 \in \operatorname{conv}(\text{rows})$, some row $v^*$ has $e \cdot v^* \le -1/3$. Since $C_4(\pi) = \cos^4(\pi/4) = 1/4 < 1/3$ (and $C_1, C_2, C_3 \le 1/4$), $\operatorname{depth}(v^*) \ge 4$.
- Along the path $e = a_0, a_1, \dots, v^*$, weak monotonicity gives $1 \ge |a_j| \ge |v^*| \ge 1/3$, so $z_1 = e \cdot a_1 \ge |a_1|^2 \ge 1/9 > 1/10 = c_1$.
- Let $i \ge 2$ be the first depth with $z_i \le c_i$, with $100 c = (100, 10, 29, 40, 65, 79, 100)$ for $H=9$ and $(100, 10, 23, 15, 19, 33, 52, 100)$ for $H=10$.
  - If $\operatorname{depth}(v^*) \le H - 3$, then $z_{\operatorname{depth}(v^*)} \le -1/3 < c_{\operatorname{depth}(v^*)}$, so a crossing exists.
  - If $\operatorname{depth}(v^*) > H - 3$, then $z_{H-3} \le |a_{H-3}| \le 1 = c_{H-3}$, so a crossing exists.
  - Hence $i \in \{2,\dots,H-3\}$ always exists (`stem10/check.py:217`, `range(2, H - 2)`).
- **Tie safety at cutoffs.** By definition of first crossing, $z_i \le c_i$ (closed) and $z_j > c_j$ for $1 \le j < i$ (so $z_j \ge c_j$ holds). No equality $z_i = c_i$ or $z_j = c_j$ is excluded: `check.py:77` discards only when `min(neg*m, neg*M) > T * cuts[i]` strictly, and `check.py:85` discards only when the upper bound on $z_j$ is `< cuts[j]` strictly.
- **Uniqueness.** Because each depth in $\{2,\dots,H-3\}$ has exactly one vertex, every row outside the subtree of $a_i$ is either an ancestor $a_0,\dots,a_{i-1}$ or (when $H=9$) a depth-1 leaf. Thus the proof does not need to know which descendant of $a_i$ is $v^*$.
- **Initial box (`check.py:206`).** `walk((0, 2*P, T//3, T))` covers $g \in [0, \pi]$ and $n \in [\lfloor T/3 \rfloor / T, 1] \supset [1/3, 1]$. Every split (`check.py:200-204`) retains both closed children sharing the midpoint `d`.

### 1.2 Tridiagonal ancestor-ball algebra (P)

Let $q > 0$ satisfy $U_1, \dots, U_i > 0$ where $U_0 = 0$, $U_1 = 1$, $U_{l+1} = 2q U_l - U_{l-1}$. (Note $U_{i+1}$ need not be positive.) Set $y_l = q^{-l} a_l$ and
$$D_k(x, y) = \frac{U_{k+1}|y|^2 - 2 x \cdot y - U_{k-1}|x|^2}{U_k}.$$

**Lemma (index addition identity).** For all $j, h \ge 1$ with $j + h = i$ and $U_j, U_h, U_i > 0$,
1. $U_{j+1} U_h - U_j U_{h-1} = U_{j+h}$,
2. $U_{i-1} U_j - U_i U_{j-1} = U_h$,
3. $U_{h+1} U_i - U_h U_{i+1} = U_j$.

*Proof.*
1. Fix $j$ and induct on $h$: at $h=1$, $U_{j+1} \cdot 1 - U_j \cdot 0 = U_{j+1}$; at $h=2$, $2q U_{j+1} - U_j = U_{j+2}$. For the step, $U_{j+1}(2q U_h - U_{h-1}) - U_j(2q U_{h-1} - U_{h-2}) = 2q U_{j+h} - U_{j+h-1} = U_{j+h+1}$.
2. Observe $U_a U_b - U_{a+1} U_{b-1} = U_a(2q U_{b-1} - U_{b-2}) - (2q U_a - U_{a-1}) U_{b-1} = U_{a-1} U_{b-1} - U_a U_{b-2}$. Applying this shift invariance $j-1$ times to $U_{i-1} U_j - U_i U_{j-1}$ yields $U_h U_1 - U_{h+1} U_0 = U_h$.
3. By the same shift invariance (exchanging signs), $U_{h+1} U_i - U_h U_{i+1} = U_h U_{i-1} - U_{h-1} U_i$. Applying it $h$ times yields $U_1 U_{i-h} - U_0 U_{i-h+1} = U_j$. $\square$

**Corollary (composition identity).** For arbitrary vectors $x, w, y \in \mathbb{R}^3$,
$$D_j(x, w) + D_h(w, y) = D_i(x, y) + \frac{U_i}{U_j U_h}\left|w - \frac{U_h x + U_j y}{U_i}\right|^2.$$

*Proof.* Expanding the LHS minus $D_i(x, y)$:
- $|w|^2$ coefficient: $\frac{U_{j+1}}{U_j} - \frac{U_{h-1}}{U_h} = \frac{U_{j+1} U_h - U_j U_{h-1}}{U_j U_h} = \frac{U_i}{U_j U_h}$ by (1).
- $|x|^2$ coefficient: $\frac{U_{i-1}}{U_i} - \frac{U_{j-1}}{U_j} = \frac{U_{i-1} U_j - U_i U_{j-1}}{U_i U_j} = \frac{U_h}{U_i U_j} = \frac{U_i}{U_j U_h}\cdot\frac{U_h^2}{U_i^2}$ by (2).
- $|y|^2$ coefficient: $\frac{U_{h+1}}{U_h} - \frac{U_{i+1}}{U_i} = \frac{U_{h+1} U_i - U_h U_{i+1}}{U_h U_i} = \frac{U_j}{U_h U_i} = \frac{U_i}{U_j U_h}\cdot\frac{U_j^2}{U_i^2}$ by (3).
- Cross terms: $w\cdot x$ has $-2/U_j$, $w\cdot y$ has $-2/U_h$, $x\cdot y$ has $+2/U_i$, matching the RHS directly. $\square$

**Application to the weak chain.** Each edge $a_{l-1} \to a_l$ gives
$$D_1(y_{l-1}, y_l) = 2q |y_l|^2 - 2 y_{l-1}\cdot y_l = 2 q^{1-2l}(|a_l|^2 - a_{l-1}\cdot a_l) \le 0.$$
Inducting with $h = 1$ (since $U_1, \dots, U_i > 0$ makes the quadratic remainder nonnegative) yields $D_j(e, y_j) \le 0$ and $D_{i-j}(y_j, y_i) \le 0$ for every $1 \le j < i$. Applying the identity at $(x, w, y) = (e, y_j, y_i)$ with $|e|=1, |y_i|^2 = n^2/q^{2i}, e\cdot y_i = z_i/q^i$ gives
$$0 \ge D_j(e, y_j) + D_{i-j}(y_j, y_i) = -E + \frac{U_i}{U_j U_{i-j}}\left|y_j - \frac{U_{i-j} e + U_j y_i}{U_i}\right|^2,$$
where $E = (U_{i-1} + 2 z_i / q^i - U_{i+1} n^2 / q^{2i}) / U_i$. Thus $E \ge 0$ (with equality forcing $a_j$ to the center, valid on ties!), and multiplying by $q^{2j}$ yields
$$|a_j - A_j e - B_j a_i|^2 \le q^{2j} E \frac{U_j U_{i-j}}{U_i}, \qquad A_j = \frac{q^j U_{i-j}}{U_i} > 0, \quad B_j = \frac{q^{j-i} U_j}{U_i} > 0.$$

**Exact check of `stem10/check.py:14-36, 81-86, 141`:**
- Line 16: `q = Q([718, 816, 927, 953, 967, 976][i - 2], 1000)`. Line 20 asserts `0 < q <= 1 and min(U[1:i+1]) > 0` in exact `Fraction` arithmetic.
- Lines 23–25: `A = int(T * A_j)`, `B = int(T * B_j)` (floored, since positive; error in $[0, 1/T)$ each), and `h = q**(2*j) * U[j] * U[i-j] / U[i] > 0`.
- Lines 33, 81: `z = up(max(z_cos * m, z_cos * M), T)` upper-bounds $T z_i$ for both signs of `z_cos = high((p, p), T, 0)` (since $m \le n \le M$ and $g \in [g_a, g_b]$ implies $\cos g \le \cos g_a$). Since `y = 2/(U[i]*q**i) > 0`, maximizing $z_i$ maximizes $E$. For `t = -U[i+1]/(U[i]*q**(2*i))`, selecting `M` if `t >= 0` else `m` maximizes $t n^2$ (since $0 < m \le M$).
- Line 36: `isqrt(int(E * h)) + 3`. Since $E \ge 0, h > 0$, letting $k = \operatorname{isqrt}(\lfloor E h \rfloor)$, $(k+1)^2 \ge \lfloor E h \rfloor + 1 > E h$, so $k + 1 > \sqrt{E h}$. The extra $+2$ absorbs the two center floor errors $\Delta A = T A_j - A \in [0, 1)$ and $\Delta B = T B_j - B \in [0, 1)$ because $|e| = 1$ and $|a_i| \le 1$.
- Line 85: $e \cdot a_j \le A_j + B_j z_i + R_j \le (A + \operatorname{up}(B \max(z_{\cos} m, z_{\cos} M), T^2) + R)/T$, using $+2$ in $R$ to cover $(\Delta A |e| + \Delta B |a_i|)/T \le 2/T$. Strictly `< cuts[j]` safely discards.
- Line 141: for any ray $W = (z, x)$ with $r > T|W|$,
  $$T^2 (W \cdot a_j) \ge A (Tz) + B \cdot \text{bmin} - (\Delta A |TW| + \Delta B |TW| + T^2 |W| R_j) \ge A(Tz) + B \cdot \text{bmin} - R r.$$
  Dividing by $T$ and flooring (`// T`, toward $-\infty$) preserves the lower bound for all signs of $z, x, \text{bmin}$.

### 1.3 Chain tangent $F_k(t) \le (k - 1 + t)/k$ (P)

**Lemma.** For all integers $k \ge 2$ and all $t \in [-1, 1]$, $F_k(t) \le \frac{k - 1 + t}{k}$, with equality at $t = 1$ (all $k$) and $t = -1, k = 2$, and strict inequality for $k > 2, t < 1$.

*Proof.* Set $v = \arccos(t)/k \in [0, \pi/k] \subseteq [0, \pi/2]$. Let $X = \sum_{r=1}^k \varepsilon_r$ with i.i.d. uniform $\varepsilon_r \in \{\pm 1\}$. By independence,
$$\mathbb{E}[\cos(Xv)] = \operatorname{Re}\prod_{r=1}^k \mathbb{E}[e^{i\varepsilon_r v}] = (\cos v)^k = F_k(t).$$
Since $0 \le |X|v/2 \le kv/2 \le \pi/2$ and $\sin$ is concave on $[0, \pi/2]$ with $\sin(0) = 0$, we have $\sin(|X|v/2) \ge \frac{|X|}{k}\sin(kv/2) \ge 0$. Squaring and doubling gives
$$1 - \cos(Xv) = 2\sin^2(|X|v/2) \ge \frac{X^2}{k^2} \cdot 2\sin^2(kv/2) = \frac{X^2}{k^2}(1 - \cos(kv)) = \frac{X^2}{k^2}(1 - t).$$
Taking expectations with $\mathbb{E}[X^2] = k$ yields $1 - F_k(t) \ge (1 - t)/k$, i.e. $F_k(t) \le (k - 1 + t)/k$. At $t = 1$ ($v = 0$) both sides equal $1$; at $k = 2, t = -1$ ($v = \pi/2$) both sides equal $0$; for $k > 2, t < 1$, outcomes with $|X| = k - 2$ satisfy $0 < |X|v/2 < kv/2 \le \pi/2$, where $\sin$ is strictly concave, making the inequality strict. $\square$

For $k = 1$, the single-edge blocker inequality directly gives $z_1 \ge s^2$ and $u \cdot a_{i-1} \ge n \ge m/T$, matching $k s^2 - (k-1)s$ and $k m/T - (k-1)s$ at $k = 1$. For $k \ge 2$, since $s = |a_j| \le F_j(z_j/s)$ (with $z_j > c_j > 0$) and $m/T \le n \le s F_h(u \cdot a_j / s)$ (valid for **all** $u \cdot a_j / s \in [-1, 1]$, including negative values, because $F_h$ is the norm cap for any turn angle in $[0, \pi]$!), substituting the tangent yields
$$z_j \ge j s^2 - (j - 1) s, \qquad u \cdot a_j \ge h m/T - (h - 1) s \ge h m/T - (h - 1).$$

### 1.4 Line-by-line rounding audit of `stem10/check.py` (P)

| Lines | Formula / Step | Audit |
|---|---|---|
| 39–53 | `score(k, x, r)` | Float line 45 proposes `a`; `a >= D` returns `r` (valid since $F_k \le 1$). Else loop checks $c_l = D^l \sin((l+1)v)/\sin v > 0$ for $1 \le l \le k-1$ where $v = \arccos(a/D) \in (0, \pi/2)$ (if $a \le 0$, $c_1 = 2a \le 0$ fails assert!), preventing half-period skipping, so $kv < \pi$. Line 52 asserts $(ac - D^2 b) r = D^k r \cos(kv) \ge x D^k$, so $kv \le \arccos(\max(-1, x/r))$ and $r(a/D)^k \ge r F_k(x/r)$ (also valid if $x/r < -1$ since $\cos(kv) > -1$ gives $v < \pi/k$). `up` rounds up. |
| 56–66 | `rays(N, h)` | Rotated diamond rays $W_t = \begin{pmatrix}16&-h\\h&16\end{pmatrix}(N-|t|, t)$ for $-N \le t \le N$. Exact constant determinant $|\det(W_{t-1}, W_t)| = N(256 + h^2)$ for every adjacent pair (checked both $t \ge 1$ and $t \le 0$). Linear height $H(W_t) = N - |t|$ since $N - |t| = (16 z + h x)/(256 + h^2)$. `r = isqrt(...) + 1 > T |W_t|`. |
| 72–80 | Box bounds & pruning | `z = high((p,p), T, 0) >= T cos g_a >= T cos g`; `neg = -high((q,q), -T, 0) <= T cos g_b <= T cos g`. Pruning requires strict `min(neg*m, neg*M) > T*cuts[i]` or strict `3*M*score(H+1-i, -neg, T) < T^2`. |
| 87–94 | Obtuse parent caps (`z < 0`) | `z < 0` guarantees $\cos g < 0$ across box. `z_{i-1} >= cuts[i-1]` and $x_{i-1} \le C_i(\pi/2)$ give line 88 (`high` maximizes $c_{i-1}\cos g + C_i(\pi/2)\sin g$). For $t \in \{1,\dots,8\}$, $a_{i-1}\cdot(4u + te) \ge 4n + t c_{i-1}$ and $|4u+te| \le r/T$ (line 91 rounds up using $z \ge T\cos g$). By perspective monotonicity, `score(i, 4z+tT, r)` is valid, and line 92 rounds `up(..., 4)` **up**. |
| 100–107 | `L`, `U`, `extra` | `f = -high((p,q), -Tz, -Tx) <= T(W\cdot u)`; `bmin = min(f*m, f*M)//T <= T(W\cdot a_i)` (correct for negative `f`). For $H=9$, `extra = 1` calls `score(2, -Tz, r)`, valid for arbitrary depth-1 leaves since $F_2 \ge 0$. |
| 109–110 | Generic ancestor lower bound | For $j=1$, $z_1 \ge |a_1|^2 \ge n^2 \ge m^2/T^2$ (`m*m//T`). `min(floor*z, T*z) - T*abs(x)` valid for all signs of $z, x$. |
| 111–123 | Reciprocal-sine lower bound ($x \ge 0$) | $W\cdot a_j = (z - x\cos g/\sin g)z_j + (x/\sin g)(u\cdot a_j)$. Since $z_j > 0, x \ge 0$, replacing $\cos g$ by $X/T = \max(\lfloor T p_0/p_2\rfloor+1, -T)/T$ lowers the value. Affine in $T/\text{den}$ over `den` $\in [\min(\lfloor Tp_1/p_2\rfloor, \lfloor Tq_1/q_2\rfloor), T]$ (note smallest nonzero $p_1/p_2 = 2P/(P^2+1)$ gives `den >= 488281 > 0`). Linear in $z_j \in [\text{floor}/T, 1]$. Floor division `// den` rounds down. Omitted at poles (`if p[1] and q[1]:`). |
| 124–140 | Joint quadratic ($j \le 2$) | For $A = z\cdot\text{den} - x X \ge 0$, $B = xT \ge 0$: minimizes $jA\sigma^2/T - L\sigma + Bhm$ over $\sigma = Ts \in [0, T]$ with $L = (j-1)A + (i-j-1)B \ge 0$. If $A = 0$, gives $(Bd)//\text{den}$. If $L \ge 2jA$ (vertex $\ge T$), gives $(AT + Bd)//\text{den}$. Else unconstrained vertex value $(4jAB(i-j)m - L^2 T)//(4jA\cdot\text{den}) \le \min_{[0,T]}$. All floored. |
| 143–148 | Ancestor upper & optional `arms` | `-v >= T(-W\cdot a_j)`, capped by `score(j+1, -Tz, r)`. Optional `arms[j] = h2` (unused in `stem10` itself): `up(r-v, 2)` for $h_2=1$, `score(h2+1, -v, r)` for $h_2 \ge 2$ (valid by perspective monotonicity), capped by `score(h2+j+1, -Tz, r)`. |
| 152–164 | Section comparison | `cost(y, w) = (A^2 + AB + B^2) T^5 // (y w)^3` rounds **down** (negative fan). Positive fan takes `min(cost(y, w) + 1)` over all witnesses `L0, L` with `min(y, w) > 0` (same row paired index-by-index: root, crossing, $a_1, \dots, a_{i-1}$), rounding **up**. Returns `False` if no witness exists. `tot > 0` proves $I_- > 8 I_+$ strictly. |
| 199 | Resolution guard | `assert c - a > 1 and M - m > 100`. |

**Tightest margin (context):** Over all 1,073 passing tests of `stem10/check.py`, `censusties/README.md:121` reports a minimum integer surplus of **1** (on a negative sum of 22,777 units, relative $4.4 \times 10^{-5}$). Because every negative sector is floored and every positive sector is incremented by $+1$ over the closed box, a surplus $\ge 1$ is a strict certificate even at boundary ties. (Note: no references to `J130`/`J138` exist in `stem10/` or `research/f13_final/`; the repository margin-1 cases belong to `stem10/check.py`.)

**Verdict for `stem10`: WEAK-OK, SOUND (P+E).**

---

## 2. Subsystem 2: `deep13`

Files audited: `deep13/README.md`, `deep13/GENERAL.md`, `deep13/ADVANCE.md`, `deep13/ninth.py` (1–151), `deep13/general.py` (1–128), `deep13/advance.py` (1–114), plus supporting helper sections of `walk13/walk.py` (14–140) and `walk8x/direct.py` (14–134).

### 2.1 Old-ancestor bounds (`deep13/README.md:20-47`, `ninth.py:20-29, 101-108`) (P)

Height 9, $O$ has unique child $r$, $r$ has unique child $p$, height 7 below $p$.
- Normalize $|O| = 1$, $p$ at inclination $g$, $y = 1/|p|$. Then $1/y \le C_2(g) = (1+\cos g)/2$, and exterior rows $O, r$ score $\le C_2(\pi - |d|)$ on $w_d = (-\cos d, \sin d)$. Testing $-O/3$ gives $y \le 3 C_8(\pi - g)$.
- `ninth.py:101`: `3 * C(2, 2*T) < T` excludes $g \ge 2$.
- Rescale $|p| = 1$, $|O| = y$, $p$-axis $= z$. Then $r_z \ge 1$ (weak edge $r \to p$). For $g \le A = 1.23$, `ninth.py:102` verifies $2A < \pi$ and $3\cos(1.23) > 1$, so since $x \mapsto 2x/(1+x)$ increases on $(-1, \infty)$,
  $$t = O_z = y\cos g \ge \frac{2\cos g}{1+\cos g} > \frac{2/3}{4/3} = \frac{1}{2}.$$
- Both $O, r$ score negatively on $-p$, so $-O/3$ tested on $-p$ gives $t \le 3 C_8(\pi) < 8/5 = 1.6$ (`ninth.py:103`: `15 * C(8, PI) < 8 * T`).
- If $g \le 0.38$ (including $g = 0$), `ninth.py:105` verifies $\cos(0.38) > 32/35 = 1.6/1.75$ and $\tan(0.38) < 1.45/1.6$, giving $|O| = t/\cos g < 1.75 = 7/4$ and $|O_\perp| = t\tan g < 1.45 = R$.
- If $g \in [0.38, 1.23]$ and either $|O| \ge 7/4$ or $|O_\perp| \ge R$, then $1/y \le \max(4/7, \sin(b)/R)$ (since $b \le 1.23 < \pi/2$); `first(0.38, 1.23)` excludes this in 5 intervals, and `first(1.23, 2)` excludes $[1.23, 2]$ in 25 intervals.
- Thus $|O| < 1.75$ and $|O_\perp| < 1.45$ unconditionally. Since $|r| \le |O|$ and $r_z \ge 1$, `ninth.py:106` (`16*R*R > 33*T*T`, i.e. $R^2 > 49/16 - 1$) gives $|r_\perp| \le \sqrt{|O|^2 - 1} < 1.45$.

### 2.2 Three transverse cases, `old(d, mode)`, and wedge integral (`ninth.py:32-45, 72-87`) (P)

In the $p$-frame, $|d| \le 1.56 < \pi/2$ so $\cos d > 0$. A row with $v_z \ge a$ and $v_x \in [-b, c]$ scores at most $-a\cos d + \max(c\sin d, -b\sin d)$ on $w_d = (-\cos d, \sin d)$. The three cases partition all pairs $(O_x, r_x)$ with closed overlapping boundaries:
1. **Mode 0 ($O_x, r_x \ge -0.8$).** Uses $a = 0.5, 1$, $b = 0.8, 1$, $c = 1.45$. For $d \ge 0$, $O$'s term $-\frac12\cos d + 1.45\sin d$ dominates $r$'s $-\cos d + 1.45\sin d$. For $d < 0$, `ninth.py:42-43` takes the max of both (`Q = 0.8`, `1.0`).
2. **Mode 1 (not mode 0, and $O_x \ge -1.06$).** Uses $a = 0.5, 1$, $b = 1.06, 1.5$ (since $|r_\perp| < 1.45 < 1.5$), $c = 1.45$. `ninth.py:40,42-43` covers both signs of $d$.
   - **Wedge removal.** Some row $v \in \{O, r\}$ has $v_z > 0.5$ and $v_x < -0.8$, so $0.5 z - 0.8 x \le v \cdot X \le 1$ whenever $z \ge 0, x \le 0$. On $H = z + \lambda x \ge 0$ ($\lambda > 0$), $x \le 0$ implies $z \ge -\lambda x \ge 0$. Also $cz + sx \le z \le 1 \le y$ for $z \le 1, x \le 0$, so the entire removed region $W = \{0 \le z \le 1, \; x \le 0, \; z + \lambda x \ge 0, \; 0.5 z - 0.8 x > 1\}$ lies inside the original positive triangle.
   - **Exact integral.** Write $q = 0.8 = Q/T$ and $p = 0.5$. For fixed $z$, $x$ runs from $-z/\lambda$ to $(pz - 1)/q \le 0$, nonempty iff $z > z_0 = \frac{\lambda}{q + p\lambda}$ (with $z_0 < 1 \iff \lambda < q/(1-p) = 2q = 1.6$, asserted at `ninth.py:85`: `0 < L < 2 * Q`). Substituting $u = z + \lambda x$ ($du = \lambda dx$, $u_{\max}(z) = \frac{q + p\lambda}{q}(z - z_0)$):
     $$12 \iint_W H^2 \, dx \, dz = \frac{12}{\lambda} \int_{z_0}^1 \frac{u_{\max}(z)^3}{3} \, dz = \frac{1}{\lambda}\left(\frac{q + p\lambda}{q}\right)^3 (1 - z_0)^4 = \frac{(q - (1-p)\lambda)^4}{\lambda q^3 (q + p\lambda)}.$$
     At $p = 1/2$, $2q = 1.6$: this equals $\frac{G}{\lambda}$ with $G = \frac{(2q - \lambda)^4}{(2q)^3(2q + \lambda)} = \frac{(1 - \lambda/1.6)^4}{1 + \lambda/1.6}$.
   - **Conservative rounding (`ninth.py:81-86`, `triangle.py:123-126`).** `L` matches `triangle.py:114` exactly. `div = up(3*T*(d - n), L*n)` ensures $D = \text{div} \ge 3(1/G - 1)/\lambda$ (unscaled), so $\frac{3}{3 + D\lambda} \le G$. In `triangle.py:124-126`, multiplying $U(y) = \text{upper}(y)^4/(\lambda m)$ by `num/den` $= 1 - \frac{3m}{\text{upper}(y_1)^4(3 + D\lambda)}$ (with `divisor * L + 3 * T` $= (D\lambda + 3)T$) removes $\frac{\text{upper}(y)^4}{\text{upper}(y_1)^4}\frac{3}{\lambda(3+D\lambda)} \le \frac{G}{\lambda}$ using a common positive factor at both $y_0, y_1$ (preserving Brunn–Minkowski fourth-root convexity). Here the two-radius Brunn–Minkowski lemma (from `outer13/README.md`) applies to the true convex sets—specifically the $4$-dimensional lifts $\widetilde{P}_j = \{(x, z, u, v) : (x, z) \in P_j,\; 0 \le u, v \le -H(x, z)\}$ of the genuine convex inner polygons $P_j \subset K \cap \{H \le 0\}$, whose Minkowski combination $(1-t)\widetilde{P}_0 + t\widetilde{P}_1$ lies inside the lift of the true negative half-section—and **not** to the naive ray-interpolated polygon sum, which is not fourth-root concave.
3. **Mode 2 ($O_x = -b < -1.06$).** By the blocker ball $|r - O/2| \le |O|/2$, $r_x \le (O_x + |O|)/2 < (1.75 - 1.06)/2 = 0.345 < 0.5$ (`ninth.py:107`: `7*T - 4*B < 4*T`).
   - For $d < 0$: $O$ has $b_O \le 1.45$, $r$ has $b_r \le 1.5$ (`ninth.py:37`).
   - For $d \ge 0$: $O \cdot w_d \le -0.5\cos d - 1.06\sin d < 0$, strictly dominated by the positive `C(m, ...)` term; $r \cdot w_d \le -\cos d + 0.5\sin d$ (`ninth.py:38`).

### 2.3 Tilt-reversal integral (`deep13/README.md:95-120`, `ninth.py:47-69`, `general.py:28-51`) (P)

Take $H = z - \lambda x$ with $\lambda = L/T = 0.45$. The positive half is contained in $\{H \ge 0, \; z \le 1, \; tz - bx \le 1\}$ with $t = O_z \in (0.5, 1.6)$ and $b = -O_x > 1.06$. Set affine slacks $u = 1 - z \ge 0$, $v = 1 - tz + bx \ge 0$. Then $bx = v - (1-t) - tu$, Jacobian $|\partial(z, x)/\partial(u, v)| = 1/b$, and
$$H = \alpha - \beta u - \gamma v, \qquad \alpha = 1 + \frac{\lambda(1-t)}{b}, \quad \beta = 1 - \frac{\lambda t}{b}, \quad \gamma = \frac{\lambda}{b}.$$
All three bases are strictly positive ($\alpha > 1 - 0.45(0.6)/1.06 > 0$, $\beta > 1 - 0.45(1.6)/1.06 > 0$, $\gamma > 0$). Integrating over $\{u, v \ge 0, \beta u + \gamma v \le \alpha\}$ yields
$$12 I_+ \le f(t, b) := \frac{\alpha^4}{b \beta \gamma} = \frac{(1 + \lambda(1-t)/b)^4}{\lambda(1 - \lambda t/b)}.$$
**Monotonicity:**
$$\frac{\partial}{\partial t}\ln f(t, b) = \frac{-4\lambda/b}{1 + \lambda(1-t)/b} + \frac{\lambda/b}{1 - \lambda t/b} = \frac{\lambda\big(\lambda(1 + 3t) - 3b\big)}{b\big(b + \lambda(1-t)\big)(b - \lambda t)}.$$
Since $t \le 1.6$ and $b \ge 1.06$, $\lambda(1 + 3t) - 3b \le 0.45(5.8) - 3(1.06) = -0.57 < 0$ (verified at `ninth.py:108`: `45*29*T < 1500*B`). Thus $f(t, b) \le f(1/2, b) = \frac{(1 + \lambda/(2b))^4}{\lambda(1 - \lambda/(2b))}$. As $b$ increases, $\lambda/(2b)$ decreases, decreasing the numerator and increasing the positive denominator; hence $f(t, b) \le f(1/2, 1.06)$.

**Outward integer comparison (`ninth.py:52-69`, `general.py:35-51`):**
- `h = coslo(abs(d)) + L * sinlo(d) // T <= T(cos d + lambda sin d) = T(-H(w_d))` (valid for negative `sinlo(d)` since `// T` floors toward $-\infty$). Rays with `h <= 0` are skipped (`prev = None`).
- `r = T*T // support` and `z = h*r // T` both round down, so `total = sum r*r0*(z^2 + z*z0 + z0^2)` satisfies $12 I_- \ge \text{total} \cdot \operatorname{sinlo}(\Delta) / T^5$.
- `u = T + up(T*L, 2*B)` and `m = T - up(T*L, 2*B) > 0` satisfy $12 I_+ \le u^4 / (L m T^2)$.
- Cross-multiplying by $L m T^5$ yields `total * sinlo(DELTA) * L * m > 8 * u**4 * T**3` (scale $T^7$ on both sides). No radius interpolation is needed because the anchor enters only via its upper norm cap `cap`.

### 2.4 `deep13/general.py` effective wedge parameter and disjointness (P)

In `walk13/walk.py:124-129`, for wedge mode (`wide[1] = 1`), $n = 2T^2/(y + Y) \le T$ (since $Y \ge y \ge T$), so `slope = n*(T+n)*sinlo(...)//(4*T*T) <= T/2`, and `factor in [50, 20, 80, 100]` gives $\lambda \in (0, 1/2]$.

Define $g(u) = (1 + u)(1 - u)^{-4}$ for $u = \lambda/1.6 \in [0, 5/16]$. Then $g'(u) = (5 + 3u)(1-u)^{-5} > 0$ and $g''(u) = (28 + 12u)(1-u)^{-6} > 0$, so $1/A(\lambda) = g(\lambda/1.6)$ is strictly convex on $[0, 1/2]$. At $\lambda = 0$, $1/A(0) = 1$; at $\lambda = 1/2$, $1/A(1/2) = \frac{21}{16}\big(\frac{16}{11}\big)^4 = \frac{21 \cdot 16^3}{11^4} = \frac{86016}{14641} < 6$ (`general.py:73`). By convexity, $1/A(\lambda) \le 1 + (6 - 1)(2\lambda) = 1 + 10\lambda$, hence
$$A(\lambda) \ge \frac{1}{1 + 10\lambda} \qquad \forall \lambda \in [0, 1/2].$$
In `walk13/walk.py:86-87`, `cut += T**4 * m * wide[1] // (wide[1]*T + 10*L)` removes $\frac{\text{cut}}{u(Y)^4} U(Y) \le \frac{1}{\lambda(1+10\lambda)} \le \frac{A(\lambda)}{\lambda}$.

**Disjointness of parent-corner cut and wedge cut:** In `walk13/walk.py:69` (and `walk8x/direct.py:64`), the parent-corner cut requires $A < 1$ and $n > Ac$, subtracting points with $Az + (n - Ac)x/s > 1$ inside $z \le 1$. Whenever $x \le 0$ and $z \le 1$, $Az + (n - Ac)x/s \le A < 1$, so the parent-corner cut lies strictly in $x > 0$, while the wedge lies in $x \le 0$. Adding both cuts is exact.

### 2.5 `deep13/advance.py` ($\sin g / n < 1.15$, parallel case, wedge) (P)

Height 9, $O$ has unique child $r$; tree at $r$ satisfies `walk8x` four-anchor conditions.
- Normalize $|O| = 1$, $r = n u$ at angle $g$ from $O$. Weak edge $O \to r$ gives $0 < n \le \cos g$, hence $g \in [0, \pi/2)$. Testing $-O/3$ gives $1/n \le 3 C_9(\pi - g) \le 3$.
- **Claim: $\sin g / n < 1.15$ (including $g = 0$).**
  - If $g = 0$ (parallel case), $\sin g / n = 0 < 1.15$.
  - If $0 \le g \le 0.3$, $\sin g / n \le 3\sin(0.3) < 1.15$ (`advance.py:44`: `3 * sinhi(300000000) < R`).
  - If $g \in [0.3, \pi/2)$ and (for contradiction) $\sin g / n \ge 1.15$, then $n \le \min(\cos g, \sin g / 1.15)$. On closed $[a, b] \subseteq [0.3, 2]$, `advance.py:22` uses `min(coshi(a), up(T * sinhi(b), R))` when $b \le \pi/2$ (`2 * b <= PI`) and `coshi(a)` otherwise (note $\cos a$ decreases and $\sin b$ increases on $[0, \pi/2]$; equality $\sin g / n = 1.15$ is included). `stem(0.3, 2)` excludes all of $[0.3, 2]$ in 8 intervals using `TESTS["ninth"] = (9, 2)` (exterior row $O$ only, $\le C_2(\pi - |d|)$).
- Rescale $|r| = 1$. Then $O_z = \cos g / n \ge 1$ and $|O_\perp| = \sin g / n < 1.15$ (parallel case $g = 0$ gives $O_z = 1/n \ge 1, O_\perp = 0$, included).
- In the `walk8x` frame ($|d| \le 1.56 < \pi/2$, $\cos d > 0$):
  - Case $O_x \ge -0.75$ (`narrow(d)`, `advance.py:31-32`): $O \cdot w_d \le -\cos d + \max(1.15\sin d, 0.75\sin(-d))$. Note `sinhi(-d) = 12 - sinhi(d)` when $d > 0$ remains an upper bound on $T\sin(-d)$ (and symmetrically for $d < 0$), so `max(R*sinhi(d), Q*sinhi(-d))` is sound for all $d \in [-1.56, 1.56]$.
  - Case $O_x \le -0.75$ (`wide(d)`, `advance.py:36-37`): $O \cdot w_d \le -\cos d + 1.15|\sin d|$. Both closed cases cover the tie $O_x = -0.75$. In addition, $O_z \ge 1, O_x \le -0.75$ gives $z - q x \le 1$ ($q = 0.75$) on $z \ge 0, x \le 0$. Integrating $12 \iint_W (z + \lambda x)^2 dx\,dz$ over $W = \{0 \le z \le 1, x \le 0, z + \lambda x \ge 0, z - qx > 1\}$ ($z_0 = \frac{\lambda}{q + \lambda} < 1$ for all $\lambda > 0$):
    $$12\iint_W H^2 \, dx \, dz = \frac{1}{\lambda}\left(\frac{q+\lambda}{q}\right)^3\left(\frac{q}{q+\lambda}\right)^4 = \frac{q}{\lambda(q + \lambda)} = \frac{1}{\lambda} - \frac{1}{\lambda + q}.$$
    `walk8x/direct.py:83` adds `T**3 * m * Q // (Q + L)` (with $Q = qT, L = \lambda T$), removing $\le \frac{q}{\lambda(q+\lambda)}$ from $U(Y)$ via a common factor at both $y, Y$, disjoint from the parent-corner cut ($x > 0$).
- Constants `advance.py:45-52` ensure `2*max(G[7], G[6]) < PI - 1.56`, `3*C(2, 2) < 1`, `3*cos(2 - g) < 1`, and `3*max(free(k, 0), E[0](0)) < 1` (exterior scores strictly below $1/3$ on $-r$).

**Verdict for `deep13`: WEAK-OK, SOUND (P+E).**

---

## 3. Subsystem 3: `axis13`

Files audited: `axis13/README.md`, `check.py`, `arc.{md,py}`, `twin.{md,py}`, `crown.{md,py}`, `early.{md,py}`, `leaf.{md,py}`, `double.{md,py}`, `six.{md,py}`, `fifth.{md,py}`, `joint.py`, `joint_control.py`.

### 3.1 Necessary turn and the `0.746` enclosure (`axis13/README.md`, `check.py`) (P)

Hypotheses: single path $a_0 = e, a_1, \dots, a_7 = mu$ ($|e| = |u| = 1$); below $a_7$, height $\le 3$, or height $4$ with $\le 2$ depth-4 rows, or height $5$ with $1$ depth-4 and $1$ depth-5 row; optional direct root leaves (`extra = True`).

**Lemma (`0.746` bound).** If every exterior row has normalized score $h_i = -u \cdot a_i / m \le 0.254$, the three largest nonnegative scores cannot sum to $1$.

*Proof.* Relative depth $\le 3$: $h_i \le C_4(\pi) = 1/4 = 0.25$. Relative depth $4$: $h_i \le C_5(\pi) < 0.347$ (`check.py:118`). Relative depth $5$: $h_i \le C_6(\pi) = 27/64 = 0.421875$.
- Height 4 ($\le 2$ depth-4 rows): top-3 sum $\le 2(0.347) + 0.254 = 0.948 < 1$.
- Height 5 (one depth-4 parent $p$, one depth-5 child $c$): if at most one of $\{p, c\}$ is used, top-3 sum $\le 27/64 + 2(0.254) = 0.929875 < 1$. If both are used, we may assume $h_p > 0$ (else $h_c$ alone applies), so $v = \angle(p, u) \in (\pi/2, \pi]$. Writing $|p| = mr$, child $c$ lies in the closed diameter ball $[0, p]$, so $h_c \le r(1 - \cos v)/2$ and $h_p = -r\cos v$. Thus $h_p + h_c \le r(1 - 3\cos v)/2$. Since $1 - 3\cos v > 1 > 0$ and $r \le \cos^4(v/4)$, substitute $x = \cos^2(v/4) \in [1/2, 1]$: $\cos(v/2) = 2x - 1$, $\cos v = 8x^2 - 8x + 1$, so $(1 - 3\cos v)/2 = 12x(1 - x) - 1$, and
  $$h_p + h_c \le f(x) := x^2\big(12x(1 - x) - 1\big).$$
  We have $f'(x) = -x(48x^2 - 36x + 2)$. The roots of $q(x) = 48x^2 - 36x + 2$ are $(18 \pm \sqrt{228})/48$; the smaller is $< 3/48 < 1/2$, while the larger $x^*$ lies in $(a, b) = (0.6895764, 0.6895765)$ (`check.py:114-116`: $q(a) < 0 < q(b)$). Hence $f$ is maximized on $[1/2, 1]$ at $x^*$. Since $x^2$ increases and $12x(1-x) - 1$ is positive and decreasing on $[a, b]$ (derivative $12 - 24x < 0$),
  $$f(x^*) \le b^2\big(12a(1 - a) - 1\big) < \frac{746}{1000}$$
  (`check.py:117`; exact enclosure $\approx 0.7459556$, slack $\approx 4.44 \times 10^{-5}$). Thus top-3 sum $< 0.746 + 0.254 = 1$, impossible. $\square$

(At a full tie—four equal coplanar turns with saturated edge ratios and diameter-ball boundary support point—$f(x^*) = \frac{57\sqrt{228} + 858}{2304} = \frac{19\sqrt{57} + 143}{384} \approx 0.74595535$ is attained, leaving a strict gap of $\approx 4.47 \times 10^{-5}$ below $0.746$.)

**Preliminary angle bounds (`check.py:119-127`).** Assuming $e \cdot a_j \ge -0.10$ for $1 \le j \le 6$ (root and root leaves have $e \cdot v \ge 0$):
- $-e/3 \in \operatorname{conv}(\text{rows})$ gives $m \ge 1/3$. For $w = -e - 0.22 x$ (unit $x \perp e$), $w \cdot (-e/3) = 1/3$, so some row scores $\ge 1/3$ on $w$. Since $e, a_1, \dots, a_6$, and root leaves all score $\le 0.10 + 0.22 = 0.32 < 1/3$, that row is $a_7$ or a descendant. Here $|w| < 1.024$ (`check.py:119`) and $0.216 < \arctan(0.22) < 0.22$ (`check.py:120`).
- If $g \le 0.68$: $\angle(u, \hat{w}) = \min(\pi + \alpha - g, \pi - \alpha + g) \ge \pi - 0.464$, so $3(1.024) m C_6(\pi - 0.464) \ge 1 \implies m > 0.60$ (`check.py:121`). Root leaves score $\le (1 - \cos 0.68)/(2 \cdot 0.60) < 0.254$ (`check.py:123`). Thus $e$ or some $a_j$ ($1 \le j \le 6$) has $-u \cdot a_j > 0.254(0.60) > 0.152$, so $\angle(a_j, u) > \pi/2 + 0.152$ (since $\sin t \le t$). Spherical triangle inequality gives total turn $\ge 2\angle(a_j, u) - g > \pi + 0.304 - 0.68$, forcing $m \le C_7(\pi + 0.304 - 0.68) < 0.60$ (`check.py:122`), contradiction. So $g > 0.68$.
- No extra leaves, $g \le 1.59$: $\cos(1.59) > -0.05$ (`check.py:124`) excludes $e$ ($-\cos g / m < 0.15 < 0.254$). If $m \ge 0.77$, some ancestor $a_j$ ($1 \le j \le 6$) has $\angle(a_j, u) > \pi/2 + 0.254(0.77) > 1.766$ (`check.py:125`), forcing $m \le C_6(1.766) < 0.77$ (`check.py:126`), contradiction. Thus $m < 0.77$.
- For both cases, $\angle(u, \hat{w}) = \pi - g + \alpha \ge \pi - b + 0.216$, giving the closed lower bound on $m$ at `check.py:100`.
- **Tridiagonal balls & fan (`check.py:16-95`).** Uses $q = 24/25$ with $U_1, \dots, U_8 > 0$ (`check.py:20`); energy $E$ maximizes the linear term using `M if coshi(a) >= 0 else m` and minimizes the squared term using `m` (since $U_8 > 0$). Each ball adds $+1$ (`isqrt`) $+ 2$ (center floorings). At line 54, `ang = -coslo(w) if w <= 2*T else coshi(max(0, PI - w))` is a sound upper bound on $-T\cos(g + d)$ for all $w = \max(|a+d|, |b+d|)$ (for $2 < w \le \pi$, $-\cos w = \cos(\pi - w) \le \operatorname{coshi}(\pi - w)$; for $w > \pi$, $\operatorname{coshi}(0) = T$ bounds $1$). Line 52 clips ancestors at $0.10\cos d + |\sin d|$ for $|d| \le 1.56$ ($\cos d > 0$) and $1$ for $d < -1.56$. Lines 74, 77, 80, 84, 92 round outward identically to `triangle.py`.

### 3.2 `axis13/arc.py`: crossing, triple-angle bounds, and interval pricing (P)

- **Stopping at depth 7 (`arc.py:13, 310-311`).** If no crossing through depth 7 (`cuts = [100, 10, 16, 5, 13, 35, 55, 75] * T // 100`), then $a_7 = nu$ has $n\cos g > 3/4$, so $n > 3/4$ and $g < \pi/4$. Any ancestor with $a_j \cdot u \le 0$ forces total turn $\ge \pi - g > 3\pi/4$, giving $n \le C_7(3\pi/4) < 3/4$ (`arc.py:310`), contradiction. Squared-slack scores on $-u$ divided by $n$ are $\le C_4(\pi) = 1/4$ for depths $\le 10$ and $\le C_5(\pi) < 1/2$ for the unique depth-11 row (`arc.py:311`); top-3 sum $< 1$, contradiction.
- **Three Green balls (`arc.py:16-42`).** Rational $q = \operatorname{round}(1000\cos(u/i))/1000$ for $u \in \{1.32, 1.54, 1.85\}$ are each certified in exact `Fraction` arithmetic by `assert 0 < q <= 1 and min(U[1:i+1]) > 0` (`arc.py:22`). Same tridiagonal proof as §1.2.
- **Two extra prefix bounds (`arc.py:137-153`):**
  - **$i = 4, j = 3$:** $u \cdot a_3 \ge m/T$ (1 edge). Let $s = |a_3| \ge m/T$. For $m/T \ge 1/2$, 3 edges $e \to a_3$ give $\angle(e, a_3) \le 3\arccos(s^{1/3}) \le \pi$ (since $(1/2)^{1/3} > 1/2$), so by $\cos(3\theta) = 4\cos^3\theta - 3\cos\theta$, $z_3 \ge 4s^2 - 3s^{4/3}$. Since $\frac{d}{ds}(4s^2 - 3s^{4/3}) = 4s^{1/3}(2s^{2/3} - 1) > 0$ for $s \ge 1/2$ (indeed $s \ge 2^{-3/2}$), $z_3 \ge 4m_0^2 - 3m_0^{4/3}$. Line 138 proposes `r` via float and line 139 certifies `r**3 >= m * T * T` in exact integers; line 142 floors `(4*m*m - 3*r*m)//T`.
  - **$i = 4, j = 1$:** $z_1 \ge s^2$ (1 edge) and $m_0 \le n \le s\cos^3(\angle(u, a_1)/3)$ with $m_0 \ge \lfloor T/3 \rfloor / T > 1/8 = (1/2)^3$, so $3\arccos((m_0/s)^{1/3}) < \pi$ and $u \cdot a_1 \ge 4m_0 - 3m_0^{1/3}s^{2/3}$. For $A > 0, B \ge 0$, putting $w = s^{2/3} \in [0, 1]$ turns $A z_1 + B(u \cdot a_1)$ into the convex cubic $h(w) = A w^3 - 3 B m_0^{1/3} w + 4 B m_0$, with stationary point $w^* = (B m_0^{1/3}/A)^{1/2}$ (i.e. $(s^*)^4 = B^3 m_0 / A^3$).
    - If $B^3 m > A^3 T$ (line 148), $w^* > 1$, so minimum is at $w = 1$, where concavity $m_0^{1/3} \le (2 + m_0)/3$ gives $4m_0 - 3m_0^{1/3} \ge 3m_0 - 2 = d/T$, matching `(T*A + B*d)//den` (line 149).
    - If $B^3 m \le A^3 T$, unconstrained minimum over $w \ge 0$ is $h(w^*) = 4Bm_0 - 2B\sqrt{Bm_0/A}$, rounded down by `isqrt(B*m*T//A) + 1` (line 152).
- **Tightened quadratic (`arc.py:157-160`).** When vertex $\sigma^* = LT/(2jA) \le m$, convexity on $[m, T]$ puts the minimum at $\sigma = m$, yielding `(j*A*m*m + (B*(i-j) - L)*m*T)//(den*T)`.
- **Reciprocal-sine upper endpoint (`arc.py:120,128`).** Uses `high((p, q), 0, T) >= T sin g`, valid (tighter than `T` when $\pi/2 \notin [g_a, g_b]$). Lines 110–112 also apply $y_j \ge (d - \max(0, X))/T$ whenever $d \ge \max(0, X)$, valid at poles too (at $g = 0$, $d > X$ is infeasible; at $g = \pi$, $d \ge 0$ with $z_j > 0$ is infeasible).
- **Discrete convexity & single-interval lemma (`arc.py:88-98`).**
  For opposite fan rays $w_k = -W_k = -M(N - |k - N|, k - N)$ ($0 \le k \le 2N$), direct evaluation gives
  $$w_{k-1} + w_{k+1} = c_k w_k, \qquad c_k = \begin{cases} 2 - 2/N & k = N,\\ 2 & k \ne N.\end{cases}$$
  Lines 89–96 enforce $b_k \ge c_{k-1} b_{k-1} - b_{k-2}$ (since `-(2*prevA // N) >= -2*prevA/N` rounds the subtracted term down, keeping $b_k$ at least as large!). Hence $b_{k-1} + b_{k+1} \ge c_k b_k$ for all $1 \le k \le 2N - 1$. Extending $b$ linearly on each sector and positively homogeneously to the closed half-plane $\{H \le 0\}$ produces a convex function: for each interior ray $w_k$, the midpoint $\frac{1}{2}(w_{k-1} + w_{k+1}) = \frac{c_k}{2} w_k$ satisfies $b(\frac{c_k}{2} w_k) = \frac{c_k}{2} b_k \le \frac{1}{2}(b_{k-1} + b_{k+1})$, so slopes are nondecreasing across every sector ray. Consequently $B \cdot w - b(w)$ is concave, so $E = \{k : B \cdot w_k > b_k\}$ is a convex cone intersecting the ray sequence in a single contiguous interval (or empty). Moreover $w_0 + w_{2N} = 0$ and $b_0, b_{2N} \ge 0$ forbid $\{0, 2N\} \subseteq E$.
  Since $f_k = \max(U_k, b_k) \ge b_k$, the true support obeys $H_k \le \max(f_k, B \cdot w_k) \le f_k + (B \cdot w_k - b_k)_+$.
- **Convexity and dual prices of $c(y, w)$ (`arc.py:189-216`).**
  $$c(y, w) = \frac{t_0^2}{y^3 w} + \frac{t_0 t}{y^2 w^2} + \frac{t^2}{y w^3} \qquad (y, w > 0, \; t_0, t \ge 0).$$
  Each monomial $y^{-a} w^{-b}$ ($a, b > 0$) is log-convex ($\ln$ is convex on $(0, \infty)^2$), hence convex; nonnegative combinations preserve convexity. Differentiation gives
  $$-c_y = \frac{3(t_0 w)^2 + 2(t_0 w)(t y) + (t y)^2}{y(y w)^3} \ge 0, \qquad -c_w = \frac{(t_0 w)^2 + 2(t_0 w)(t y) + 3(t y)^2}{w(y w)^3} \ge 0,$$
  matching `arc.py:204-205` at scale $T^8$ (with `tot` at scale $T^7$, so `tot * T` is at scale $T^8$, and `d` is the derivative of `T * c_code` with respect to integer $y_k$).
  For any true $H_k > 0$ and guess $u_k = y_k \ge 1$ (`factors, tang >= 1` via `U = max(1, -T*z)`):
  - Each ray appears in at most 2 sectors, so the exact derivative $d_k^{\text{ex}}$ exceeds the floored integer `dual[k]` $= d_k$ by $\epsilon_k \in [0, 2)$.
  - For $0 \le h \le 36$ (`arc.py:73`), $|W_k| \le \sqrt{16^2 + 36^2}\, N = \sqrt{1552}\, N < 40 N < 100 N$, so $0 < H_k \le T |W_k| < 100 T N$. Hence $|u_k - H_k| \le \max(u_k, 100 T N)$.
  - Therefore $d_k^{\text{ex}}(u_k - H_k) \ge d_k(u_k - H_k) - 2\max(u_k, 100 T N)$, giving the exact lower bound
    $$\text{tot}_{\text{true}} \cdot T \ge \text{budget} - \sum_{k \in E} d_k(B \cdot w_k - b_k),$$
    where `budget` is computed at `arc.py:209-212`.
- **Interval branch-and-bound (`arc.py:218-242`).** Requires `budget > 0` for the empty interval (line 215). For nonempty $I = [l, u)$ with $l \in [a, b], u \in [c, d]$: if $d \le a$, impossible; else `G_d - G_a` upper-bounds $\sum_{I} d_k \text{gain}_k$. When $b < c$, $[b, c) \subseteq I \subseteq [a, d)$, so replacing $G_c - G_b$ by the single-row chain bound $M |W_{[b,c)}| C_{H+1-i}(\angle(u_{\text{dir}}, W_{[b,c)})) / T - \sum_{[b,c)} d_k b_k$ (with `r = isqrt(T^2(z^2+x^2)) + 1 > T|W|` and `high((p, q), Tz, Tx)`) safely bounds the whole interval (including $W = 0$, where `score <= 1` bounds $0$). Leaves have $a = b < c = d$, covering all $\binom{2N+2}{2}$ nonempty intervals.

### 3.3 `axis13/twin.py`: concavity of $F_k$, discrete convexity of $r_t$, and AM-GM pricing (P)

- **Stopping (`twin.py:330`).** `8 * C(5, PI) < 3 * T` gives $C_5(\pi) < 3/8$. Two depth-11 siblings + one $\le 1/4$ row sum to $< 3/8 + 3/8 + 1/4 = 1$, forcing a crossing at $i \in \{2,\dots,7\}$.
- **Concavity and certified tangent of $F_k$ (`twin.py:30-39`).** For $s = \cos(k\theta)$, $x = \cos\theta$, $0 < \theta < \pi/k$, let $U_l(x) = \sin((l+1)\theta)/\sin\theta$ (indexed so `c` $= D^{k-1} U_{k-1}(x)$ and `b` $= D^{k-2} U_{k-2}(x)$ after $k-1$ iterations of line 35, with $U_l$ of degree $l$ and leading coefficient $2^l$).
  - Asserting `0 < a < D` and `c > 0` at every step forces $\theta \in (0, \pi/2)$ and $\sin(2\theta),\dots,\sin(k\theta) > 0$, hence $k\theta < \pi$.
  - $F_k'(s) = \frac{x^{k-1}}{U_{k-1}(x)}$. The $k-1$ roots of $U_{k-1}(x)$ are $\cos(r\pi/k)$ ($1 \le r < k$), occurring in opposite pairs (plus $0$ when $k$ is even). Thus
    $$\frac{U_{k-1}(x)}{x^{k-1}} = 2^{k-1} \prod_{1 \le r < k/2}\left(1 - \frac{\cos^2(r\pi/k)}{x^2}\right).$$
    For $x > \cos(\pi/k)$, every factor is positive and strictly increasing in $x$ (hence in $s$). Thus $F_k'(s)$ strictly decreases on $(-1, 1)$, proving $F_k$ is strictly concave on $[-1, 1]$ (including both endpoints by continuity).
  - Tangent intercept: $x^k - \cos(k\theta)\frac{x^{k-1}}{U_{k-1}(x)} = \frac{x^{k-1}(\cos\theta\sin(k\theta) - \cos(k\theta)\sin\theta)}{U_{k-1}(x)\sin\theta} = \frac{x^{k-1} U_{k-2}(x)}{U_{k-1}(x)} = \frac{a^{k-1} D^2 b}{D^k c}$.
  - Line 39 returns `(1 + up(T*a**(k-1)*D*D*b, D**k*c), up(T*a**(k-1), c))`. Since the slope error lies in $[0, 1/T)$ and $|s| \le 1$, the extra $+1$ in the intercept ensures $A/T + (B/T)s > F_k(s)$ for all $s \in [-1, 1]$.
- **Diameter-ball single-interval reduction (`twin.py:117-129, 236`).** For depth-10 parent $\rho v$ ($\rho \le (M/T) F_{10-i}(u\cdot v)$), all depth-10 and depth-11 rows lie in $[0, \rho v]$, giving scaled support $q_t = \frac{\rho}{2}(r_t + T v \cdot w_t)$ with $T|w_t| < r_t \le T|w_t| + 1$ (`r_t = lens[t]`). Line 123 asserts `dr = N*(r + lens[-3]) - mid*lens[-2] >= 0` (discrete convexity of $r_t$ itself), and line 125 enforces $b_t + b_{t-2} - c_{t-1} b_{t-1} \ge \frac{M}{2T}(r_t + r_{t-2} - c_{t-1} r_{t-1})$. Thus
  $$b_t - q_t = \Big(b_t - \frac{M}{2T} r_t\Big) + \frac{M - T\rho}{2T} r_t - \frac{\rho T}{2}(v \cdot w_t)$$
  is discretely convex (sum of discretely convex, nonnegative multiple of discretely convex, and linear). Line 236 asserts $T(b_0 + b_{2N}) \ge M r_0 = \rho_{\max} r_0 \ge q_0 + q_{2N}$ (since $w_0 = -w_{2N}$), preventing both boundary rays from entering $E$. Since $r_t - T|w_t| \le 1$, $\rho(r_t - T|w_t|)/2 \le 1/2 < 1$, so `gain = max(0, cap + 1 - baseline)` (line 128) is exact.
- **AM-GM joint bound (`twin.py:42-70`).** All floats at lines 50–67 only propose integer hints $a \in [1, D-1]$ and $L \ge 1$. For `w2 == 0` ($W = 0$), $\sum_I d_t q_t \le \frac{M}{2T} R$, checked as `M*r < 2*T*budget` (exact scaling: `budget` is $T^9$, `M` is $T$, `r` is $T^9$). For `w2 > 0` ($R \ge |W| > 0$), with $a_0 = A/T, b_0 = B/T, \ell = L/T > 0$, $\lambda = \ell/R > 0$, both $a_0 + b_0 u\cdot v \ge F_k(u\cdot v) \ge 0$ and $R + W\cdot v \ge 0$. Applying $xy \le \frac{1}{4\lambda}(x + \lambda y)^2$ and Cauchy–Schwarz gives
  $$\frac{M_{\text{real}}}{2}(a_0 + b_0 u\cdot v)(R + W\cdot v) \le \frac{M_{\text{real}} R}{8\ell}\left(a_0 + \ell + \frac{|b_0 R u + \ell W|}{R}\right)^2 = \frac{M_{\text{real}}}{8\ell R}\big((a_0 + \ell)R + |b_0 R u + \ell W|\big)^2.$$
  Clearing denominators (`M` in $T$, `A, L` in $T$, `r, z, x` in $T^9$, `root` in $T^{10}$, `budget` in $T^9$) produces line 70: `M * ((A + L)*r + root)**2 < 8 * L * r * T * T * budget`. The radicand is nonnegative because `dot = high((p, q), z, x) >= -|W|`, so the radicand is $\ge (Br - L|W|)^2 \ge 0$, and `isqrt + 1` rounds up.

### 3.4 `fifth.py`, `crown.py`, `early.py`, `leaf.py`, `double.py`, `six.py` (P)

- **`fifth.py` ($c_7 = 0.80$, depth-5 leaf on $p = a_4$).** Without crossing through depth 4, $z_4 > 0.13$ and $z_4 \ge 4s^2 - 3s$, so $s - z_4 \le \max(0.79 - 0.13, 4(0.79)(0.21)) = 0.6636 < 2/3$; diameter ball gives $-e$ score $< 1/3$. Without crossing through depth 7, $a_7 = nu$ ($n > 0.80$), all ancestors score $\le 0$ on $-u$, 3-edge tangent gives $u \cdot p \ge 3n - 2s$, so leaf score divided by $n$ is $\le 3(1-n)/(2n) < 3/8$; terminal $< C_5(\pi) < 3/8$ (`fifth.py:57`), rest $\le 1/4$, sum $< 1$. In `leaf()` (`fifth.py:12-39`): `X` uses upper $\cos g$ if $x \ge 0$ else lower $\cos g$, so $-x X \le -x T\cos g$; `Q` uses lower $u \cdot p$ ($hm - (h-1)R$) if $x \ge 0$ else upper $u \cdot p$ ($R$), so $x Q \le x(u \cdot p)$; $4l^2 - 3l$ increases on $[0.79, 1]$, and `floor = 0.13T <= R` guarantees $0 < Z \le R$. For $z \ge 0$, $|y_4| \le \sqrt{R^2 - Z^2}$ (rounded up by `isqrt + 1`). Diameter score `up(r*R - T*low, 2*T)` is exact.
- **`leaf.py` ($c_7 = 0.80$, leaves at depths 6, 7).** Parents $a_5, a_6$ have $z_j > 0.35$ (`leaf.py:36`: $3\cdot 0.35 > 1$), so leaf $-e$ score $\le (1 - 0.35)/2 < 1/3$. Without crossing through 7, 1 or 2 edges to $a_7 = nu$ give $n \le (|p| + p\cdot u)/2$, so leaf score divided by $n$ is $\le (|p| - n)/n \le (1 - n)/n < 1/4$; top-3 sum $< 1/2 + 1/4 + 1/4 = 1$.
- **`crown.py` ($c_7 = 0.80$, arbitrary leaves at depths 5, 6, 7; copied roots).** Combines `fifth.py` and `leaf.py`. For any depth-5 leaf ($p = a_4, s = |p|$) with no crossing through 7 ($n > 0.80$): score $\le 3(s - n)/(2n) \le 0.30$ whenever $s \le 0.96$ or $n \ge 0.84$. Otherwise $s > 0.96$ and $0.80 < n < 0.84$: $e\cdot p \ge 4s^2 - 3s > 0.8064 > 0.806$, $e\cdot u > 0.80/0.84 > 0.95$, $|p_\perp| < \sqrt{1 - 0.806^2} < 0.60$, $|u_\perp| < \sqrt{1 - 0.95^2} < 0.32$, so $p\cdot u > 0.806(0.95) - 0.60(0.32) = 0.5737 > 0.57$, giving $(s - p\cdot u)/(2n) < (1 - 0.57)/1.60 = 0.26875 < 0.30$. Top-3 sum $< 0.30 + 0.30 + 3/8 = 0.975 < 1$. Prepending $11 - h$ root copies adds equality edges $e \to e$ ($|e|^2 = e \cdot e$), preserves all supports and sections, receives zero coefficient in squared-slack sums, and leaves real roots/terminals untouched.
- **`early.py` ($c_7 = 0.80$, arbitrary leaves at depths 4, 5, 6, 7).** For depth-4 leaf ($p = a_3, z_3 > 0.05$): $z_3 \ge 3s^2 - 2s$ gives $s - z_3 \le \max(0.69 - 0.05, 3(0.69)(0.31)) = 0.6417 < 2/3$ (`early.py:95`), so $-e$ score $< 1/3$. For no crossing through 7 ($n > 0.80$), every child of $a_j$ ($0 \le j \le 6$, $h = 7 - j$) scores $\le 0.30$ on $-u$ divided by $n$:
  - $j = 0$: $(1 - n)/(2n) < 0.125$.
  - $h \le 2$: $h(1 - n)/(2n) < 0.25$.
  - $s \le (1 + 0.6/h)n$: $h(s - n)/(2n) \le 0.30$.
  - Otherwise ($1 \le j \le 4$), $t := 0.8(1 + 0.6/h) < s \le 1$, so $e\cdot u > 0.8/n > t/s$ and $e\cdot p/s \ge 1 - j(1 - s) > 0$ (`early.py:93`). Using $s^2 - t^2 \le 2(s - t)$ and $2\sqrt{(s-t)(1-s)} \le 1 - t$:
    $$s - p\cdot u \le s - t + tj(1 - s) + \sqrt{(s^2 - t^2) 2j(1 - s)} \le (\max(1, tj) + \sqrt{j})(1 - t) \le (\max(1, tj) + 2)(1 - t) < 0.48$$
    (`early.py:94`), so $(s - p\cdot u)/(2n) < 0.48/1.60 = 0.30$.
  - In `leaf()` (`early.py:14-48`): $j l^2 - (j-1)l$ increases for $l \ge 0.69$ ($j=3$) and $l \ge 0.79$ ($j=4$). Skipping `Z > R` or `m > R` (when $j < i$, $|a_j| \ge |a_i| \ge m/T$) drops only empty intervals; `assert best is not None` verifies nonemptiness. Processing `t` downward makes the break `r*R - T*v <= best*2*T` exact because `low >= v` on all smaller intervals.
- **`double.py` ($c_7 = 0.80$, two depth-11 siblings + leaves at 5, 6, 7).** `double.py:56` asserts `20 * C(5, PI) < 7 * T` ($C_5(\pi) < 0.35$). With the `crown.py` bound $0.30$, top-3 sum $< 0.35 + 0.35 + 0.30 = 1$. Crossings 2–4 reuse `twin.py`, crossing 5 runs `twin["run"](5, (4,))`, crossings 6–7 reuse `crown.py`.
- **`six.py` ($c_6 = 0.55$, unique depths 1–6, 10, 11).** Without crossing through depth 6, $z_6 = n\cos g > 0.55$. Any ancestor $a_j$ ($0 \le j \le 5$) with $a_j \cdot u \le 0$ gives total turn $\ge \pi - g$ through depth 6; appending projection angle $g < \pi/2$ yields $z_6 \le C_7(\pi) < 0.55$ (`six.py:21`), contradiction. Scoring on $-u$ divided by $n$: ancestors $\le 0$, depth-$\le 9$ descendants $\le C_4(\pi) = 1/4$, depth-10/11 pair $< 0.746$ (or single row $\le 27/64$). Top-3 sum $< 0.996 < 1$ (or $59/64 < 1$).

### 3.5 `joint.py` and `joint_control.py` (single root leaf + unique terminal) (P)

Used for T4765 (`arc.test(i, box, paired=(joint, [(n, h)]))`, with `free = 0` asserted at `arc.py:246`).
- `hull` (`joint.py:19-35`) computes the greatest discretely convex minorant $\le \text{factors}$ (popping `y` whenever `d * factors[y] >= det(y, z)*factors[x] + det(x, y)*factors[z]`, keeping points strictly below chords and lowering popped points to the chord in exact `Fraction` arithmetic). Since `hull <= factors` and `d >= 0`, shifting `budget += sum(d * (factors - hull))` cancels `factors` exactly (`d*(u - factors) + d*(factors - hull) = d*(u - hull)`).
- Since $w_0 = -w_{2N}$ has `det(0, 2N) = 0`, `not d` breaks safely without dividing by zero; every strictly interior ray $0 < y < 2N$ lies in the open half-plane $\{H < 0\}$ so all strict bracketing pairs have $\det(x, z) > 0$.
- For a single root leaf $v_0 \in B(e/2, 1/2)$ and unique depth-11 terminal $v_1$, both $v_0 \cdot w - \text{hull}(w)$ and $v_1 \cdot w - \text{hull}(w)$ are concave on $\{H \le 0\}$, and the hyperplane $(v_0 - v_1) \cdot w = 0$ cuts the fan into at most one prefix and one suffix. Charging each ray $k \in E_0 \cup E_1$ to whichever of $v_0, v_1$ scores higher yields two **disjoint** contiguous intervals (possibly empty), with sums bounded by $(|W| + e \cdot W)/2 - V$ (`up(r + Z, 2) - V`) and $M |W| C_{12-i}(\angle(u, W))/T - V$ (`up(M * score(12-i, high((p,q), Z, X), r), T) - V`).
- `joint.py:41-61` checks `max_{k, j} (left[k][j] + right[1-k][j]) < budget`, matching `joint_control.py`'s all-pairs hull and 2-label bitmask DP identically on all 9 cases.
- **Scope note:** `joint.py` relies on having **at most one** extra root leaf (so its winning set is a single convex interval); it does not apply to arbitrary multiple root leaves (which is why its docstring explicitly scopes it to T4765).

### 3.6 Minor note in `axis13` (non-unsound)

- `axis13/check.py:127` checks `500 * coshi(1590000000) < -9 * T` ($\cos(1.59) < -0.018$), an extra conservative fact not required by any downstream line.
- `axis13/crown.py` omits explicit Python asserts for the numerical lines of `crown.md:30-35` ($0.8064 > 0.806$, $20/21 > 0.95$, $0.350364 < 0.36$, $0.0975 < 0.1024$, $0.5737 > 0.57$, $0.43/1.60 < 0.30$); all are proved above and checked exactly in `verify_census_audit.py`.
- `axis13/arc.py:18` and `twin.py:50-67` and `arc.py:138` / `twin.py:166` contain floats solely as untrusted proposal hints, immediately certified by exact integer/Fraction guards.

**Verdict for `axis13`: WEAK-OK, SOUND (P+E).**

---

## 4. Subsystem 4: `span13`

Files audited: `span13/README.md`, `span13/pivot.py` (1–38), `span13/check.py` (1–203), `span13/count.py` (1–88), and imported helpers in `focus/pair.py` (1–192) and `height5-new/stage.py` (1–63).

### 4.1 `span13/pivot.py` (including $g = 0$ parallel root copy) (P)

Height 6, all paths reaching depth 4 share one depth-2 row $q = nu$ at angle $g$ from unit root $e$.
- Exterior rows have depth $\le 3$, so score $\le C_4(\pi - |d|)$ on $w_d$ (`TESTS["pivot"] = (5, 4)`). Anchor group has $4$ edges + $1$ projection $= 5$ factors, so $1/n \le 3 C_5(\pi - g)$, and $n \le C_2(g) = (1+\cos g)/2$.
- `first(0.26, 2)` excludes $[0.26, 2]$ in 30 intervals; $g \ge 2$ is excluded by `3*C(2, 2*T) < T` (`triangle.py:70`).
- **Small angle $g < 0.26$ (including $g = 0$, parallel root copy):**
  - Project both $-e/3$ and $-q/3$ along $-u$: some row scores $\ge \max(n, \cos g)/3$.
  - Every exterior row makes angle $\ge \pi - 0.26$ from $e$ to $-u$ and scores $\le C_4(\pi - 0.26) < \cos(0.26)/3 \le \cos g / 3$ (`pivot.py:28`: `3*C(4, PI - G) < coslo(G)`).
  - Hence the winning row is at or below $q$, forcing $n C_5(\pi) \ge \cos g / 3 \implies n > 0.92$ (`pivot.py:29`: `100*coslo(G) > 3*92*C(5, PI)`). (At $g = 0$, $\cos g = 1$ and $n \le 1$, so $q$ can even be a copy of $e$ with $n = 1 > 0.92$.)
  - Divide all rows by $n$ ($|q| = 1, |e| = 1/n < 1/0.92$). The first child of $q$ on the winning path has norm $m$ and angle $b$ from $u$ with $m \le \cos b$ and $1/m \le 3 C_4(\pi - b)$. Line 28 forces $b > 0.26 > 0.25$; line 30 (`3*coshi(13*T//10) < T`) forces $b < 1.3$.
  - `second(0.25, 1.3)` uses `compare("last", ...)` with `extra(d) = max(C(5, PI - abs(d)), up(C(4, PI - abs(d) - G)*100, 92))`. Rows at or below $q$ have $\le 4$ edges below $q$ ($\le C_5(\pi - |d|)$); original exterior rows have norm $< 1/0.92$ and angle $\ge \pi - |d| - 0.26$ ($\le C_4(\pi - |d| - 0.26)/0.92$). Note `triangle.py:138` also takes `max` with `C(4, PI - |d| - 0.28)`, which is valid because it is dominated by `C(4, PI - |d| - 0.26)/0.92` and `C(5, PI - |d|)`. Excluded in 16 closed intervals, including $g = 0$.

### 4.2 Global $F_3, F_5$ tangents and `focus/pair.py` $F_4$ tangent (P)

For $k = 3, 5$, write $w = \cos(\arccos(t)/k) \in (\cos(\pi/k), 1]$, $t = T_k(w)$, $F_k(t) = w^k$.
- **$k = 3$:** $T_3(w) = 4w^3 - 3w$, $T_3'(w) = 3(4w^2 - 1) > 0$ for $w > \cos(\pi/3) = 1/2$ (`span13/check.py:24`: `2*j > D`).
  - Slope: $F_3'(t) = \frac{w^2}{4w^2 - 1}$, derivative $\frac{-2w}{(4w^2 - 1)^2} < 0$.
  - Intercept: $w^3 - T_3(w) F_3'(t) = \frac{2w^3}{4w^2 - 1}$.
- **$k = 5$:** $T_5(w) = 16w^5 - 20w^3 + 5w$, $T_5'(w) = 5(16w^4 - 12w^2 + 1) > 0$ for $w > \cos(\pi/5) = (1+\sqrt{5})/4$ (`check.py:27`: `5*j > 4*D and (4*j - D)**2 > 5*b`, and line 29 asserts `den > 0`).
  - Slope: $F_5'(t) = \frac{w^4}{16w^4 - 12w^2 + 1}$, derivative numerator $4w^3(16w^4 - 12w^2 + 1) - w^4(64w^3 - 24w) = 4w^3(1 - 6w^2) < 0$ (since $w > 4/5 \implies 6w^2 > 3.84 > 1$).
  - Intercept: $w^5 - T_5(w) F_5'(t) = \frac{4w^5(2w^2 - 1)}{16w^4 - 12w^2 + 1}$.
- In both cases $F_k'$ strictly decreases on $(-1, 1]$, so every tangent line is a global upper bound on $[-1, 1]$, **including the left endpoint $t = -1$ by continuity**.
- `check.py:26,30` rounds both slope and intercept up in units of $1/S$ ($S = 2^{32}$) and adds $+1$ to the intercept to absorb `0 <= slope_err < 1/S` times $t \in [-1, 1]$. Line 44 independently re-verifies both bounds in exact `Fraction` arithmetic against `(T_k, w**k)`. The float at line 49 is strictly a hint, clamped at `D//2 + 1` ($k=3$) or `13256` ($k=5$, $13256/16384 \approx 0.809082 > \cos(\pi/5) \approx 0.809017$).
- **`focus/pair.py:42-47` (`fourth`).** Uses $F_4(t) = (3 + t + 4\sqrt{(1+t)/2})/8$ and AM-GM $\sqrt{(1+t)/2} \le \frac{2w^2 + 1 + t}{4w}$ for any $w > 0$ (`w = max(1, isqrt(...)) / S`), giving $F_4(t) \le \frac{3w + 2w^2 + 1}{8w} + \frac{w + 1}{8w} t$. Rounds both up with `ceil` and adds $+1$ to `A` to absorb slope rounding on $t \in [-1, 1]$.
- **`focus/pair.py:72-75` (`arm`).** Uses $n \le (\cos\theta + \cos\delta)/2$, `co = high(theta, S, 0) + high(J, S, 0)`, and $cV/(2S) \le (V + \beta' c)^2/(8\beta' S)$ with $\beta = \max(1, \lfloor \text{val}\cdot S/\text{co}\rfloor)$, `joint = max(0, Ar + high(theta, Bz + beta, Bb) + ceil(beta*dm, S))`. Exact (with `B > 0` for `fourth`, `tangent(3)`, `tangent(5)`).

### 4.3 Unique-terminal fan binding argument (`span13/check.py:80-118`, `focus/pair.py:88-90, 113-114, 144`) (P)

- **Support probe (`pair.py:89-90`).** `terminal` returns `(*long(*args), arm(*args)[2])`: index 2 bounds the unique depth-6 terminal ($F_5$), index 3 bounds all nonterminal rows in $a$'s group ($F_4$). With `rest = max(other, a[3])` and `H = max(rest, a[2])`, the squared-slack identity (§0.3) gives $H + 2\cdot\text{rest} \ge S$, so `H + 2*rest < S` strictly excludes the box.
- **Section rays and binding functional (`check.py:84-113`).** On `pair.py:104-111`, the negative rays $(-z_i, -x_i, -y_i)$ are a common linear image of $R_i = (n - |i - n|, i - n)$ ($0 \le i \le 2n$), with scaled heights $S \cdot R_i[0]$. So the unique depth-6 row defines a single linear functional $\ell(R_i) \le H_i = \text{old}[i]$, and true support at ray $i$ is $\le \max(J_i, \ell(R_i))$ where $J_i = \text{rest}[i] \le H_i$, $J_i \ge 1$.
  - Let `active` $= \{i : J_i < H_i\}$. Only indices in `active` can improve. If `len(active) < 2`, line 87 returns `False`.
  - Otherwise let $i_0 = \text{active}[0] < i_1 = \text{active}[-1]$. Perturb $\ell$ to $\ell'(t, s) = \ell(t, s) + \delta t$ with $\delta \ge 0$. Since $t_i = n - |i - n| \ge 0$ for all $i$, $\ell'(R_i) \ge \ell(R_i)$ everywhere. Moreover, $[i_0, i_1]$ contains at least one interior index with $t_i > 0$ (even when `active = [0, 2*n]`!), so there exists a finite maximum $\delta^* \ge 0$ keeping $\ell'(R_i) \le H_i$ for all $i \in [i_0, i_1]$ while achieving equality $\ell'(R_i) = H_i$ at some binding index $i \in [i_0, i_1]$.
  - **Key check:** line 102 iterates over `range(active[0], active[-1] + 1)`—**all** indices in $[i_0, i_1]$, not just `active`—so a binding non-active interior index is never missed.
  - For any $j \in \text{active} \setminus \{i\}$, put `step = 1 if i < j else -1` and `k = i + step`. Necessarily $k \in [i_0, i_1]$, so $\ell'(R_k) \le H_k$. Direct case check on $R_a = (n - |a - n|, a - n)$ gives $\det(R_i, R_k) = \text{step}\cdot n$. Since $R_0,\dots,R_{2n}$ traverse $[-\pi/2, \pi/2]$ monotonically, $\text{step}\cdot\det(R_i, R_j) \ge 0$. By Cramer's rule,
    $$R_j = \frac{\text{step}\cdot\det(R_j, R_k)}{n} R_i + \frac{\text{step}\cdot\det(R_i, R_j)}{n} R_k.$$
    Applying $\ell'$ uses the **equality** $\ell'(R_i) = H_i$ (valid regardless of the sign of its coefficient!) and the inequality $\ell'(R_k) \le H_k$ (valid because its coefficient is nonnegative!), yielding
    $$\ell(R_j) \le \ell'(R_j) \le \frac{\text{step}\cdot\big(H_i\det(R_j, R_k) + H_k\det(R_i, R_j)\big)}{n}.$$
  - Line 109 rounds up (`ceil`), line 110 takes `max(rest[j], min(old[j], h))`, keeping indices outside `active` equal to `old[j]`.
  - **Scaling match (`check.py:96-101, 111`).** Since `pair.py:129` scales $t$ by $S$, `weight(a, H) = (u^2 + uv + v^2)*S**6 // (H[a]*H[a+1])**3` equals `pair.cost(H[a], H[a+1])` identically (floored, conservative). Only sectors in `sectors = {k : k in (i-1, i), i in active, 0 <= k < 2n}` change endpoints; all others cancel from `total`. Thus `sum(weight(a, H) for a in sectors) > floor` proves the modified `total > 0` strictly. Returning `False` whenever any binding choice fails guarantees a strict excess for **every** possible binding choice (including ties $\ell(R_i) = H_i$ and simultaneous ties at multiple indices).

### 4.4 Anchor switch at threshold equality & blocker ball (`span13/check.py:123-166`) (P)

- **Closed threshold split.** $\alpha = 2\arctan(768/4096)$ (index `768`). `high` starts at `768` ($v \in [\alpha, \pi]$); `low` allows all $v \in [0, \alpha]$. Equality $v = \alpha$ is covered on both sides.
- **Depth-3 child radius cap (`check.py:124-137`).** Always bounded by `free(z, S)` ($F_3(\cos\theta_a)$). When `a > 768` ($\theta > \alpha$), the edge from $a$ (norm $\le \cos^2(v/2)$, $v \in [0, \alpha]$) gives $|c| \le \cos^2(v/2)\cos(\theta - v) \le \cos(\theta - \alpha) \le \operatorname{high}((p, q), cS, sS)/d$.
  - Line 132 tests `p[0]*d*d <= p[2]*(c*c - s*s)`, i.e. $\cos\theta_a \le \cos(2\alpha) \iff \theta \ge 2\alpha$ (since $2\alpha < \pi$). For $v \in [0, \alpha]$ and $\theta \ge 2\alpha$: if $\theta - v < \pi/2$, then $\frac{d}{dv}\ln(\cos^2(v/2)\cos(\theta - v)) = \tan(\theta - v) - \tan(v/2) > 0$ (since $\theta - v \ge \alpha \ge v > v/2$), so $v = \alpha$ maximizes the product, giving $\frac{1+\cos\alpha}{2}\cos(\theta - \alpha) = \frac{c+d}{2d}\cos(\theta - \alpha)$ (line 135). If $\theta - \alpha \ge \pi/2$, $\cos(\theta - v) \le \cos(\theta - \alpha) \le 0$ and multiplying a negative `factor` by $\frac{c+d}{2d} \in (0, 1)$ keeps it $\ge \cos^2(v/2)\cos(\theta - v)$ (and still negative, so `lowdrop` safely discards!). If $\theta - \alpha < \pi/2 \le \theta - v$, $\cos(\theta - v) \le 0 < \text{factor}\cdot\frac{c+d}{2d}$.
  - *(Minor non-unsound comment discrepancy: line 133 says `>= 3 cutoff/2`, whereas line 132 actually checks the stronger condition `>= 2 cutoff`.)*
- **Blocker ball for extra children of $a$ (`check.py:144-149`).** Every other child of $a$ (with $|a| \le 1$, inclination $v \in [0, \alpha]$) is a leaf lying in the closed diameter ball $[0, a]$. On $W = (z, x, y)$ with $|W| \le r$, $|W_\perp| \le \sqrt{r^2 - z^2}$, its score is at most
  $$\frac{1}{2}\left(r + \max_{0 \le v \le \alpha}\big(z\cos v + \sqrt{r^2 - z^2}\sin v\big)\right),$$
  soundly rounded up using `isqrt(r*r - z*z) + 1` (since $r > |z|$) and `high((angle(0), angle(768)), ...)`.
- **Low-mode `third` (`check.py:152-165`).** Uses `lower = m*S//(2*P)`, `h = min(M*S//(2*P), cap(box[0]))`, no parent lower score (`0`), positive dot lower score only (`max(0, lower*f//S)`), and `fourth` tangent upper score (`ceil(h*(A*r + B*g), S*S)`). `lowdrop` drops only when `box[1][0] + box[3][0] >= 2*P` (violating $\theta_b + \delta_b < \pi$) or `cap(box[0]) < S*box[2][0]//(2*P)`.

**Verdict for `span13`: WEAK-OK, SOUND (P+E).**

---

## 5. Summary of checks on floating-point hints and weak ties

An exhaustive `rg` scan across all `.py` files in `stem10/`, `deep13/`, `axis13/`, and `span13/` confirmed exactly five float sites, every one strictly an untrusted proposal verified by integer/`Fraction` guards:

1. `stem10/check.py:45` — Chebyshev cosine hint `a`, certified by `c > 0` and `(a*c - D^2*b)*r >= x*D^k`.
2. `axis13/arc.py:18` — Green-ball parameter `q`, certified by `0 < q <= 1 and min(U[1:i+1]) > 0` in `Fraction`.
3. `axis13/arc.py:138`, `axis13/twin.py:166` — cube-root hint `r`, certified by `r**3 >= m*T*T`.
4. `axis13/twin.py:50-67` — AM-GM hints `a, L`, certified by `tangent(length, a)` (`0 < a < D`, `c > 0`) and `L >= 1`.
5. `span13/check.py:49` — tangent-point hint `j`, certified by `coeff(k, max(..., j))` domain and `Fraction` assertions.

Every inequality in all four subsystems holds for weak comparisons $|v|^2 \le v \cdot u$ including boundary ties, and every excluding decision is a strict violation after outward rounding over closed boxes.
