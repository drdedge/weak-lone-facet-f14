# Independent Referee Review: `cov4b.py` and `tpk5.py` (Fifth-Direction Support Bound)

**Verdict: `AGREE`** — No mathematical bug, missing case, or rounding flaw was found in `research/closeout/paths/lf66d/tpk5.py` or `research/closeout/paths/lf66d/cov4b.py`. The `c27up_g0b` run (`gamma in [-49/50, -4/5]`) with `cov4b.py` is **cleared to run**.

> [!NOTE]
> Two minor non-blocking hygiene notes were recorded (neither affects soundness or any production run):
> 1. `cov4b.py:109`: `--tri2` (`rhoB`) is not gated on `CORR` (`--nocorr`), though `--tri2` is off by default and `incl_gain2` remains a valid lower bound even if combined with `--nocorr`.
> 2. `tpk5.py:49,142`: `Fifth(k, m)` implicitly assumes `m >= 1` (enforced by `cov4b.py:61-63`), and `incl_test5` (like `tpk.incl_test`) assumes `X >= 0` on all `fan.rays` (satisfied by `ifan = tpk.Fan(24, 0)`).

---

## 1. First-Principles Derivation of the Fifth-Direction Support Bound

### 1.1 Setup and weak-blocker chain
Let $e = (1, 0, 0)$ be the root facet pole (centroid at $0$). On an arm of a 6+6 polyhedron, let $q_j = r_j n_j$ ($r_j > 0$, $|n_j| = 1$) be a pivot pole at depth $j \in \{2, 3, 4\}$, and let $q_j, q_{j+1}, \dots, q_5, q_6$ be the suffix chain to the 5th and 6th poles, with $k = 5 - j \in \{1, 2, 3\}$ steps from $q_j$ to $q_5$.

Under the weak convention (boundary contact is unstable), each child $q_{i+1}$ is a weak blocker of its parent $q_i$:
$$|q_{i+1}|^2 \le q_{i+1} \cdot q_i \qquad (i = j, \dots, 5).$$
Equivalently, $q_{i+1}$ lies in the closed ball of diameter $[0, q_i]$:
$$\left|q_{i+1} - \frac{q_i}{2}\right| \le \frac{|q_i|}{2}.$$
Writing $q_i = r_i n_i$ (for $r_i > 0$) and $\alpha_i = \angle(n_i, n_{i+1}) \in [0, \pi/2]$, the weak-blocker condition becomes:
$$r_{i+1} \le r_i \cos \alpha_i.$$
(In the degenerate limit $r_{i+1} = 0$, $q_{i+1} = \dots = q_6 = 0$, which trivially contributes $0$ to $\max_{i \ge j} q_i \cdot V$; we verify below that the bound is always $\ge 0$.)

Let $V$ be any unit ray, $z = n_j \cdot V \in [-1, 1]$, $\theta = \arccos z \in [0, \pi]$, and let
$$\delta_5 = \angle(n_j, n_5) = \arccos(n_j \cdot n_5) \in [0, \pi], \qquad a = \cos\left(\frac{\delta_5}{k}\right).$$
We prove:
$$\max_{j \le i \le 6} q_i \cdot V \le r_j \max\left( G_k(z), \; a^k \frac{1 + \cos(\theta - \delta_5)}{2} \right), \qquad G_k(\cos \phi) = \cos^k\left(\frac{\phi}{k}\right).$$
(Note: $\cos(\theta - \delta_5)$ equals $\cos(|\theta - \delta_5|)$ since $\cos$ is even, and $\theta, \delta_5 \in [0, \pi] \implies |\theta - \delta_5| \in [0, \pi]$.)

### 1.2 Radius bound on $q_5$ and support bounds on $q_5, q_6$
Assuming $r_5 > 0$ (otherwise $q_5 = q_6 = 0$ and their dot products are $0$):
Each step satisfies $\alpha_i \in [0, \pi/2)$, so by the spherical triangle inequality on $S^2$:
$$\delta_5 = \angle(n_j, n_5) \le \sum_{i=j}^{4} \alpha_i \le k \frac{\pi}{2}.$$
Dividing by $k$ gives:
$$0 \le \frac{\delta_5}{k} \le \frac{1}{k} \sum_{i=j}^{4} \alpha_i \le \frac{\pi}{2}.$$
Since $\log \cos$ is concave on $[0, \pi/2)$ and $\cos$ is nonnegative and nonincreasing on $[0, \pi/2]$:
$$r_5 \le r_j \prod_{i=j}^{4} \cos \alpha_i \le r_j \cos^k\left(\frac{1}{k}\sum_{i=j}^{4} \alpha_i\right) \le r_j \cos^k\left(\frac{\delta_5}{k}\right) = r_j a^k.$$
Now bound $q_5 \cdot V$ and $q_6 \cdot V$:
1. By the spherical triangle inequality, $\angle(n_5, V) \ge |\angle(n_j, V) - \angle(n_j, n_5)| = |\theta - \delta_5| \in [0, \pi]$. Since $\cos$ is decreasing on $[0, \pi]$,
   $$n_5 \cdot V = \cos\angle(n_5, V) \le \cos(\theta - \delta_5).$$
2. For $q_6$, since $|q_6 - q_5/2| \le |q_5|/2$ and $|V| = 1$:
   $$q_6 \cdot V = \frac{q_5}{2}\cdot V + \left(q_6 - \frac{q_5}{2}\right)\cdot V \le \frac{r_5}{2}(n_5 \cdot V + 1) \le r_j a^k \frac{1 + \cos(\theta - \delta_5)}{2}.$$
3. For $q_5$ itself, since $c \le (1 + c)/2$ for every $c \in [-1, 1]$ and $r_5 \le r_j a^k$:
   $$q_5 \cdot V = r_5 (n_5 \cdot V) \le r_5 \cos(\theta - \delta_5) \le r_5 \frac{1 + \cos(\theta - \delta_5)}{2} \le r_j a^k \frac{1 + \cos(\theta - \delta_5)}{2}.$$
   (Note this holds regardless of the sign of $\cos(\theta - \delta_5)$.)

### 1.3 Support bounds on $q_i$ for $j \le i < 5$
Let $m = i - j \in \{0, \dots, k - 1\}$:
- **$m = 0$ ($i = j$):** $q_j \cdot V = r_j z = r_j G_1(z) \le r_j G_k(z)$ because $G_1(z) \le G_2(z) \le G_3(z)$ on $[-1, 1]$ (checked below).
- **$1 \le m < k$:** Let $\phi = \angle(n_j, n_i) \in [0, \min(\pi, m\pi/2)]$. By the same $\log\cos$ concavity argument over $m$ steps, $r_i \le r_j \cos^m(\phi/m)$, and $\angle(n_i, V) \ge |\theta - \phi| \in [0, \pi]$, so:
  $$q_i \cdot V \le r_j \cos^m\left(\frac{\phi}{m}\right) \cos(\theta - \phi).$$
  - If $\phi \le \theta$: whenever $\theta - \phi > \pi/2$, $\cos(\theta - \phi) < 0 \le G_k(z)$ (since $k \ge 2$ when $m \ge 1, m < k$, and $G_k \ge 0$ for $k \ge 2$). Otherwise $\phi/m, \theta - \phi \in [0, \pi/2]$, and $\frac{d}{d\phi} \ln(\cos^m(\phi/m)\cos(\theta - \phi)) = -\tan(\phi/m) + \tan(\theta - \phi)$ vanishes uniquely at $\phi = \frac{m}{m+1}\theta$, giving the maximum $\cos^{m+1}(\theta/(m+1)) = G_{m+1}(z) \le G_k(z)$.
  - If $\phi > \theta$: whenever $\phi - \theta \ge \pi/2$, $\cos(\theta - \phi) \le 0 \le G_k(z)$. Otherwise $\phi - \theta \in (0, \pi/2)$ and $\frac{d}{d\phi}\ln(\cos^m(\phi/m)\cos(\phi - \theta)) = -\tan(\phi/m) - \tan(\phi - \theta) < 0$, so the value is bounded by its endpoint $\phi = \theta$, namely $\cos^m(\theta/m) = G_m(z) \le G_k(z)$ (for $m=1$, $\theta \le \pi/2 \implies \cos\theta = G_1(z)$; for $m=2$, $k=3$, $\cos^2(\theta/2) = G_2(z)$).

To verify $G_1(z) \le G_2(z) \le G_3(z)$ on $[-1, 1]$:
- $G_1(z) = z \le (1 + z)/2 = G_2(z)$ on $[-1, 1]$.
- For $t \ge 2$ and $\theta \in [0, \pi]$, $u = \theta/t \in [0, \pi/2]$; with $h(u) = \ln\cos u + u\tan u$, we have $h(0) = 0$ and $h'(u) = u\sec^2 u \ge 0$ on $[0, \pi/2)$, so $\frac{d}{dt}(t\ln\cos(\theta/t)) = h(\theta/t) \ge 0$, hence $G_2(\cos\theta) \le G_3(\cos\theta)$.

Wait on the degenerate case $r_5 = 0$: for $k = 1$, $a^1(1+\cos(\theta-\delta_5))/2 \ge 0$; for $k \in \{2, 3\}$, $G_k(z) \ge 0$ and $a^k(1+\cos(\theta-\delta_5))/2 \ge 0$. Hence the bound is nonnegative for all $k \in \{1, 2, 3\}$, $z \in [-1, 1]$, $a \in A_{\text{RANGE}}[k]$.

### 1.4 Verification of `A_RANGE = {1: (0, 1), 2: (0, 1), 3: (1/2, 1)}`
- **$k = 1$ ($j = 4$):** One step $q_4 \to q_5$ gives $\delta_5 = \alpha_4 \in [0, \pi/2]$, so $a = \cos\delta_5 \in [0, 1]$.
- **$k = 2$ ($j = 3$):** Two steps $q_3 \to q_4 \to q_5$ give $\delta_5 \le \alpha_3 + \alpha_4 \le \pi$, so $\delta_5/2 \in [0, \pi/2]$ and $a = \cos(\delta_5/2) \in [0, 1]$.
- **$k = 3$ ($j = 2$):** Although the sum of the three step angles $\alpha_2 + \alpha_3 + \alpha_4$ can reach $3\pi/2 > \pi$, $\delta_5 = \angle(n_2, n_5) = \arccos(n_2 \cdot n_5)$ is the geodesic angle on $S^2$, which ALWAYS lies in $[0, \pi]$. Therefore $\delta_5/3 \in [0, \pi/3]$ and $a = \cos(\delta_5/3) \in [\cos(\pi/3), \cos 0] = [1/2, 1]$. As proved in §1.2, whenever $\alpha_2 + \alpha_3 + \alpha_4 \in (\pi, 3\pi/2]$, we still have $\delta_5/3 \le (\alpha_2+\alpha_3+\alpha_4)/3 \le \pi/2$, so $r_5 \le r_2 \cos^3(\delta_5/3) = r_2 a^3$ remains valid. Boundary cases $\delta_5 = 0$ ($a = 1$), $\delta_5 = \pi/2$ ($a = 0$ for $k=1$, $\sqrt{2}/2$ for $k=2$, $\sqrt{3}/2$ for $k=3$), and $\delta_5 = \pi$ ($a = 0$ for $k=2$, $a = 1/2$ for $k=3$) are all included in the closed intervals `A_RANGE[k]`.

---

## 2. Interval Splitting, Outward Rounding, and `incl_test5` Linearization

### 2.1 `Fifth`, `unit_bound`, and `ref_sup` (`tpk5.py:21-105`)
For each closed interval $[a_0, a_1] \subseteq A_{\text{RANGE}}[k]$, let $C = \cos\delta_5 = \cos(k \arccos a) = T_k(a) = \text{cheb}(k, a)$:
- `cheb(1, a) = a` (increasing on $[0, 1]$),
- `cheb(2, a) = 2a^2 - 1` (increasing on $[0, 1]$),
- `cheb(3, a) = 4a^3 - 3a` ($\frac{d}{da} = 3(4a^2 - 1) \ge 0$, increasing on $[1/2, 1]$).

Thus for $a \in [a_0, a_1]$, $C \in [C_0, C_1] = [\text{cheb}(k, a_0), \text{cheb}(k, a_1)] \subseteq [-1, 1]$ and $a^k \le a_1^k$.

In `Fifth.__init__` (`tpk5.py:49-64`):
- `c0lo = max(floorS(C0), -S)` satisfies $-1 \le c_{0,\text{lo}}/S \le C_0 \le C$.
- `s0up = min(sqrt_up(S - (c0lo * c0lo) // S + 1), S)` (or `0` when `abs(c0lo) == S`) satisfies $s_{0,\text{up}}/S \ge \sqrt{1 - (c_{0,\text{lo}}/S)^2}$.
- `c1hi = min(ceilS(C1), S)` satisfies $C \le C_1 \le c_{1,\text{hi}}/S \le 1$.
- `amul = ceilS(a1 ** k)` satisfies $a_{\text{mul}}/S \ge a_1^k \ge a^k$.

In `unit_bound(z, I)` (`tpk5.py:74-90`) with $z/S \ge z' = n_j \cdot V$:
1. **Case $z > c_{1,\text{hi}}$ (`tpk5.py:80-81`):** Since $z/S > c_{1,\text{hi}}/S \ge C_1 = T_k(a_1)$ and $k \arccos a_1 \in [0, \pi]$, we have $G_k(z/S) > G_k(C_1) = a_1^k \ge a^k \ge a^k(1 + \cos(\theta' - \delta_5))/2$, while $G_k(z') \le G_k(z/S) \le \text{gk\_up}(z)/S$. Returning `t1 = gk_up(z)` is valid.
2. **Case $z < c_{0,\text{lo}}$ (`tpk5.py:82-86`):** For any $z' \le z/S < c_{0,\text{lo}}/S \le C \le 1$, $\arccos z' > \arccos C$, so $\cos(\arccos z' - \arccos C) = C z' + \sqrt{1-C^2}\sqrt{1-z'^2}$ is decreasing in $C$ on $[z', 1]$ and increasing in $z'$ on $[-1, c_{0,\text{lo}}/S]$. Replacing $C$ by $c_{0,\text{lo}}/S$ and $z'$ by $z/S$ gives:
   $$\cos(\theta' - \delta_5) \le \frac{c_{0,\text{lo}}}{S}\frac{z}{S} + \sqrt{1 - \left(\frac{c_{0,\text{lo}}}{S}\right)^2}\sqrt{1 - \left(\frac{z}{S}\right)^2}.$$
   In code: `-((-c0lo * z) // S)` is $\lceil c_{0,\text{lo}} z / S \rceil$ (valid for all signs of `c0lo` and `z`), `sz = sqrt_up(S - (z*z)//S + 1)` bounds $S\sqrt{1 - (z/S)^2}$ from above, `mulu(s0up, min(sz, S))` rounds up, and `mm = min(mm, S)` safely clamps at $1$. Moreover `mm >= -S` always (since `c0lo*z >= -S^2` and `mulu >= 0`), so `S + mm >= 0`.
3. **Case $c_{0,\text{lo}} \le z \le c_{1,\text{hi}}$ (`tpk5.py:87-88`):** `mm = S` bounds $\cos \le 1$.
4. **Combination (`tpk5.py:89-90`):** `t2 = -((-amul * (S + mm)) // (2 * S)) = ceil(amul * (S + mm) / (2S))` is an exact upper bound for the second term, and `max(t1, t2)` bounds the maximum.

In `ref_sup(p, fifth, x_up, E_up, I)` (`tpk5.py:93-104`):
- Clamping `x_up` to `[-E_up, E_up]` is sound: if `x_up > E_up`, since $n \cdot P \le |P| \le E_{\text{up}}$, `E_up` remains a valid upper bound; if `x_up < -E_up`, raising `x_up` to `-E_up` only increases $z$ (and `unit_bound` is nondecreasing in $z$).
- **Perspective monotonicity in $E_{\text{up}}$:** Given $n \cdot P \le x_{\text{up}}$ and $|P| \le E_{\text{up}}$ (when $x_{\text{up}} > 0$, $x_{\text{up}}/E_{\text{up}}$ is smaller than $x_{\text{up}}/|P|$), we require $E \mapsto E \, B_{k,a}(x/E)$ to be nondecreasing in $E \ge |x|$.
  - For $G_k$: $E \cdot G_1(x/E) = x$ (constant in $E$), $E \cdot G_2(x/E) = (E+x)/2$ (increasing), and $G_3$ is concave and increasing on $[-1, 1]$ with $G_3(0) = 3\sqrt{3}/8 > 0$, so $\frac{\partial}{\partial E}[E G_3(x/E)] = G_3(z) - z G_3'(z) \ge G_3(0) > 0$.
  - For the second term: $E \cdot \frac{a^k}{2}(1 + C_0 \frac{x}{E} + \sqrt{1-C_0^2}\sqrt{1-(x/E)^2}) = \frac{a^k}{2}(E + C_0 x + \sqrt{1-C_0^2}\sqrt{E^2 - x^2})$ has derivative $\ge \frac{a^k}{2} > 0$ on $E > |x|$; on the flat branch $m = 1$, $E \cdot a^k$ has derivative $a^k \ge 0$.
  - Since both branches have nondecreasing perspective functions, their pointwise maximum does as well.
- `g <= 0` returns `0` (`ref_sup:102-103`); otherwise `mulu(mulu(p.rhi, E_up), g)` rounds up twice on nonnegative factors.
- Outward rounding helpers verified: `ceilS` (`tpk5.py:31-32`), `floorS` (`35-36`), `sqrt_up` (`39-44`), `tpk.muld`/`mulu`/`divd`/`divu`/`sqd`/`Gup` (`tpk.py:36-129`).

### 2.2 Ray ownership, linearization, and integer rounding in `incl_test5` (`tpk5.py:107-215`)
1. **Base calculation (`tpk5.py:111-160`):** Identical to `tpk.incl_test` (`tpk.py:711-757`), except allowing `rhoB` (`--tri2`, checked in §2.3) and writing `stat['tri2']` instead of `stat['inclA']`/`'inclB'`. All `X >= 0` on `ifan = tpk.Fan(24, 0)`.
2. **Disjoint ray ownership (`tpk5.py:179-186`):** Ray $i$ is owned by `'A'` if `sa >= sb`, else `'B'`.
   - When `own == 'A'`, only `sa` is refined to `min(sa, ref_sup(A, ...))` while `sb` is kept unrefined: `Hn = max(ea, s_new, sb, 1) >= max(ea, sa', sb', 1)`.
   - At a tie `sa == sb`, `'A'` owns ray $i$, `Hn = max(ea, s_new, sb, 1) = max(ea, sb, 1) = H`, so `dl = 0` (zero gain claimed by `'A'`), and `'B'` skips ray $i$ (zero gain claimed by `'B'`).
   - Thus every ray is modified by at most one arm, and `lam_n >= lam` (`dl >= 0`).
3. **Exact integer proof of linearized gain (`tpk5.py:190-194` vs `_direct_min` at `310-316`):**
   On each fan edge $e = (p, q)$ with $d = \text{fan.dets}[e] > 0$, $X_p, X_q \ge 0$, $\delta_p, \delta_q \ge 0$, $m_p = \lambda_p X_p$, $m_q = \lambda_q X_q$, let
   $$U = \left\lfloor \frac{d \lambda_p \lambda_q}{S} \right\rfloor, \quad V_p = \left\lfloor \frac{d \delta_p \lambda_q}{S} \right\rfloor, \quad V_q = \left\lfloor \frac{d \delta_q \lambda_p}{S} \right\rfloor, \quad W = \left\lfloor \frac{d (\lambda_p+\delta_p)(\lambda_q+\delta_q)}{S} \right\rfloor,$$
   $$Q_0 = m_p^2 + m_p m_q + m_q^2, \quad D_p = 3m_p^2 + 2m_p m_q + m_q^2, \quad D_q = 3m_q^2 + 2m_p m_q + m_p^2, \quad Q' = (m_p')^2 + m_p' m_q' + (m_q')^2.$$
   - If $V_p = V_q = 0$, the edge gains are $0$ and $W Q' \ge U Q_0$.
   - Otherwise $V_p + V_q \ge 1$. Let $\tilde{U} = d\lambda_p\lambda_q/S < U + 1$, $\tilde{V}_p = d\delta_p\lambda_q/S \ge V_p$, $\tilde{V}_q = d\delta_q\lambda_p/S \ge V_q$. Then $W \ge U + V_p + V_q$, and $r_p = \delta_p/\lambda_p = \tilde{V}_p/\tilde{U} \ge \hat{r}_p := \frac{V_p}{U+1}$, $r_q \ge \hat{r}_q := \frac{V_q}{U+1}$. Setting $\hat{Q} = Q'(\hat{r}_p, \hat{r}_q) \le Q'$ and $\hat{\Delta}_2 = m_p^2 \hat{r}_p^2 + m_p m_q \hat{r}_p \hat{r}_q + m_q^2 \hat{r}_q^2 \ge 0$:
     $$\frac{W Q' - U Q_0 - V_p D_p - V_q D_q}{U+1} \ge \frac{U(\hat{Q} - Q_0) + V_p(\hat{Q} - D_p) + V_q(\hat{Q} - D_q)}{U+1} = \hat{\Delta}_2 + \left(\hat{r}_p + \hat{r}_q - \frac{1}{U+1}\right)(\hat{Q} - Q_0) \ge 0,$$
     because $\hat{r}_p + \hat{r}_q = \frac{V_p + V_q}{U+1} \ge \frac{1}{U+1}$ and $\hat{Q} \ge Q_0$.
   - Since $\lfloor A \rfloor + \lfloor B \rfloor + \lfloor C \rfloor \le \lfloor A + B + C \rfloor$,
     $$\left\lfloor \frac{U Q_0}{S^2} \right\rfloor + \left\lfloor \frac{V_p D_p}{S^2} \right\rfloor + \left\lfloor \frac{V_q D_q}{S^2} \right\rfloor \le \left\lfloor \frac{W Q'}{S^2} \right\rfloor.$$
   Summing over all edges proves $N + \text{gain}_A + \text{gain}_B \le N_{\text{direct}}(I_A, I_B)$ **exact integer-for-integer**, with zero rounding leak.
4. **`SKIP_FRAC` (`tpk5.py:16, 166`) and early exit (`198-200`):** Both only skip/abort an exclusion attempt (`continue`/`break`), which is always sound.

### 2.3 Interaction with `cov4.py` inclined sections and `--tri2` (`incl_prep2`, `tpk5.py:219-293`)
- `_line1_lo` (`tpk.py:636-643`) and `incl_gain` (`tpk.py:646-703`) are unchanged and reused identically.
- `incl_prep2` (`tpk5.py:219-284`) implements the stronger second-pivot predecessor triangle for $q_2 = r(u e + w(c D + s E))$ with $0 \le u < r$, $z = 2r - u = \rho - u(1 - \rho) > 0$, $\delta = \sqrt{1-z^2}$, $w c > \delta$, and $H_{\text{other}}(1) \ge 0$:
  - On the line $q_2 \cdot Z = 1$, $q_1 \cdot Z \ge 1 \iff (q_1 - q_2)\cdot Z \ge 0$. Writing $q_1 = (r + t)n + \zeta_1 \hat{u} + \zeta_2 v^\perp$ ($\hat{u} = -w e + u v$, $v = c D + s E$), $|q_1|^2 \le q_1 \cdot e$ becomes $(\zeta_1 + w/2)^2 + \zeta_2^2 \le \delta^2/4 - t(2r - u + t)$, while $t (n \cdot Z) = t/r \ge 0$. The tightest $t = 0$ disk yields $\Delta - \delta\sqrt{\Delta^2/w^2 + (E_0 \Delta - D_0)^2/c^2} \ge 0$, i.e. $|D_0 - E_0 \Delta| \le F \Delta$ with $\Delta = r x - u$, $F = c\sqrt{w^2 - \delta^2}/(w\delta)$, $E_0 = \alpha + s u / w$, $D_0 = s w - \alpha u$.
  - At $x = 1$, parameterizing $\xi = Q/(1-P)$ in the disk $|\xi - \frac{w}{2(r-u)}v| \le \frac{\delta}{2(r-u)}$ gives the identical boundary condition $w c Y - \delta\sqrt{Y^2 + \alpha^2} \ge (2(r-u) - w s \alpha)_+$.
  - Every bound in `incl_prep2:226-284` rounds outward, and lines `251-256` directly verify the outward-rounded defining inequality for `Y` (catching any underestimation from using the lower bound `den` inside the square root).
  - In `incl_test5:128-135`, taking `max(incl_gain, incl_gain2)` is valid because both carve out disjoint-from-$A$ subsets of arm $B$'s own region in $x \in [0, 1]$, $-H_B(x) \le y \le 0$ ($H_A(1) \ge 0$, $H_B(1) \ge 0$, $Y_A \ge 0$, $Y_B \ge 0$).

---

## 3. the weak convention Audit (Boundary Contact Unstable)

Checked across `tpk5.py`, `cov4b.py`, and their `tpk.py` calls:
- All parameter boxes (`cov4b.py:68,71`) and `a`-intervals (`tpk5.py:18,54-55`) are **closed**.
- Weak comparisons ($|q_{i+1}|^2 = q_{i+1}\cdot q_i$, $\delta_5 = 0$, $\delta_5 = \pi/2$, $\delta_5 = \pi$, $r_5 = 0$) and ray-owner ties (`sa == sb`) are retained without exclusion.
- Every deciding exclusion comparison is **strict**: `143*p1 < 50*(1+u0)`, `A.rlo > rad_bound_up(...)`, `57*q1 < 20*(1+v0)`, `B.rlo > rad_bound_up(...)`, `3*sup < S`, `total*dl > 81*S2`, `N > 8*M`, `N5 > 8*M`.

---

## 4. `cov4b.py` Line-by-Line vs `cov4.py` and `gamma` Tiling

Diffing `cov4.py` (148 lines) against `cov4b.py` (162 lines) shows every change is intentional and sound:
- Adds `import tpk5`, CLI flags `--alphas`, `--fifth MA MB` (default `4 96`, `0 0` disables), and `--tri2` (default `False`).
- Instantiates `F5A = Fifth(1, MA5)` (4th pole, $k=1$), `F5B = Fifth(3, MB5)` (`c27up` 2nd pole, $k=3$), `F5B3 = Fifth(2, MB5)` (`c26up` 3rd pole, $k=2$).
- Replaces `tpk.incl_test(...)` (`cov4.py:95`) with `tpk5.incl_test5(..., F5A, F5B if second else F5B3, ..., rhoB=(Q0 if (second and TRI2) else None))` (`cov4b.py:108-109`).
- With `--fifth 0 0` (no `--tri2`, default `--alphas`), `cov4b.test` performs the exact same arithmetic as `cov4.test` (confirmed in `logs/chk_cov4b_off_c27up_g3.log` vs `logs/c27up_g3.log`: identical 769 nodes, identical leaf distribution, identical min gap `0.0002780271624942543`).
- **Tiling of `c27up` `gamma in [-1, 1]`:**
  - `g0a`: `[-1, -49/50]` (`cov4`),
  - `g0b`: `[-49/50, -4/5]` (`cov4b`),
  - `g0c`: `[-4/5, -3/4]` (`cov4`, PASS in `logs/c27up_g0c.log`),
  - `g1..g7`: `[-3/4, -1/2]`, `[-1/2, -1/4]`, `[-1/4, 0]`, `[0, 1/4]`, `[1/4, 1/2]`, `[1/2, 3/4]`, `[3/4, 1]` (all PASS in `logs/c27up_g1..g7.log`).
  Closed intervals share endpoints exactly and cover $[-1, 1]$ with zero gap.
