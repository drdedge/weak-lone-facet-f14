# lf48s PROOFS: 4+8 meridian semantics, M/N kernels, and transport quadrature (S48l)

Scope: K. Jiang, *The Lone Facet Theorem* (Zenodo 10.5281/zenodo.25196536), 4+8 tree `T7077`, upgrading `CLAIMS_LEDGER.md` item **`S48l`** (the three remaining items in `research/closeout/paths/lf48b/README.md` §2, plus a brief `z44angle` count-identity check).

Archives (read strictly **in memory** via `zipfile.ZipFile`; the archive policy — nothing extracted, imported, compiled, or executed):
- `Lone_Facet_sources.zip` — SHA-256 `fe3381ae1d89cef7634a21a9ae4ae8374b80d54fe7b1e143184f2c0a29953bcd`
- `proof-data.zip` — SHA-256 `1896f8d1297a7f9015bc83645c7ec4a53804e984c1e7ac671449244955dd063d`

Cited archive members (`member:line [sha256-16]`):
- `reproduction/arguments/arms.tex` [`4ad5da2d023ddf38`] (sources zip)
- `tmp/z41meridian.md` [`69c99100a6ab0ceb`], `tmp/z41prefix.md` [`d68fa19a89e7dc68`], `tmp/z41middle.md` [`70cfd7ef02012cab`]
- `tmp/e28low.md` [`87c38251f332fa46`], `tmp/e28high.md` [`7aa408997a312941`], `tmp/c22low.md` [`ff73ceaab0008c5e`], `tmp/e25third.md` [`3b332b737aa416dc`]
- `tmp/z41M.c` [`629ec00da225ab10`], `tmp/z41M.py` [`620e0cdd4bd5841b`], `tmp/z41N.c` [`14cfc234183cc814`], `tmp/z41N.py` [`ba38b40e51bd678f`], `tmp/z41MN.log` [`01aa84cb3432109e`]
- `tmp/z43radius.py` [`3f732bc92ccf424f`], `tmp/a51radius.py` [`078d622bb9f0e16a`]
- `tmp/z43integral.md` [`3da28c27a4ba3480`], `tmp/a43domain.md` [`cd1ab87d62fc109a`], `tmp/a52domain.md` [`38bbe72157830359`]
- `tmp/a16small.py` [`ff7ca035af42bc32`], `tmp/a16weights.py` [`6bf019a74cf8920e`], `tmp/a29weights.py` [`9e496b3eb9d2d7d6`]
- `tmp/a44weights.py` [`fd926c1758d387a6`], `tmp/a49weights.py` [`73c2e43bdcf5b8d2`], `tmp/h44wall.py` [`454e6fe1fd696da8`], `tmp/h44choice.py` [`0f4e3ee5391d6df7`]
- `tmp/a44group.c` [`d130c812091249c8`], `tmp/a46group.c` [`89a5419b43428cfe`], `tmp/h44mini.c` [`f1306014acdda068`], `tmp/a44group.py` [`156c202fdca67d38`], `tmp/a51pair.py` [`dfc0a36b588e3ea8`], `tmp/a51run.py` [`c2ece67f79eabd1d`]
- `tmp/z43weights.py` [`9d1e22a7502e40cc`], `tmp/z45weights.py` [`e307ceac652333e4`], `tmp/z43guards.py` [`5e3b0b4cbdb13fae`]
- `tmp/z43core.c` [`8813c908e69623fe`], `tmp/z43pack.c` [`f1f9bfb9c0d5c317`]
- `tmp/z43close.py` [`9c700e3acd3b7710`], `tmp/z44close.py` [`32738709fbfbd9bc`], `tmp/z45close.py` [`86b6098f62fd13cf`]
- `tmp/h44short.py` [`9a28ace955328767`], `tmp/h44duet.py` [`0e92d8272e0af27f`], `tmp/z44angle.py` [`37e3a6d8718c4b71`], `tmp/z44box.py` [`1beb5d7a04d9416a`]

**Findings summary (no unsound bugs found; one implicit invariant and explicit `S48k` dependencies documented):**
1. **Meridian box semantics (Item 1): P + E, conditional on `S48k` for the initial box bounds `.10 ≤ d_2^L`, `.78 ≤ a_2^L`, `.78 ≤ a_S`, `0 ≤ d_2^S`, `γ ≤ -.80`.** The coordinate map, `zbound` integer enclosures, `z41M`/`z41N` permutation, and containment of all 5,400 first-calc `z43radius` slots, 3,018 Z44 / 720 Z45 second-calc section boxes, 7 `a51` entries (97 slots), and 15 H23 cells are sound and verified exactly.
   - *Explicitly flagged non-implications (negative controls in `verify_lf48s.py`):* $b_L \ge .10$ alone gives $d_2^L \ge 1/\sqrt{101} < .10$; $k_L \le 1.285$ alone gives $a_2^L \ge 200/257 < .78$; $b_S \le 1.334$ alone gives $d^S \le 1.334/\sqrt{1+1.334^2} > .80$ (closed by pivot selection for $S_2$, and by $b_S \le .60$ for all 22 `a51`/`H23` entries).
2. **Meaning of `M`/`N` kernels (Item 2): P + E.** Every formula, support bound, predecessor/first-pole cut, opposite root cut, outward rounding, cube/octahedron volume bound, and strict acceptance check in `tmp/z41M.c`, `tmp/z41N.c`, and `lf48b/m41.py` implies Ball's factor-8 section inequality (`N > 8M`) or the simplex-tetrahedron inequality (`24 ∫ T_- > 81/|det|`) strictly on closed boxes, valid under weak comparisons `q_{i-1}·q_i ≥ |q_i|^2` and `-e·L_k ≥ 1/3`.
   - *Subtlety noted and proved:* In `tmp/z41N.c:74-75` (`lf48b/m41.py:511-512`), `gain()` omits an explicit `A < 0` check (unlike `predecessor()` at `tmp/z41N.c:114`). It is safe because `p.u > 0` forces `p.b ≤ L − 1`, giving `N_num ≥ 0` and `A ≥ 0` everywhere.
   - *Doc-vs-code note:* `tmp/z41meridian.md:33` states ball factor `1.17` for $L_4$ and `1.125` for $L_3$; `tmp/z41M.c:276` and `tmp/z41N.c:283` (`lf48b/m41.py:372,765`) use the larger (weaker, safe) values `1.335` and `1.250` corresponding to the lowered $2/3$ predecessor cutoff (`arms.tex:1914-1917`).
3. **Transport quadrature lower bounds (Item 3): P + E.** Both the first-calculation family (`a44weights`, `a49weights`, `h44wall`, `h44choice`; `lf48/w48.py`, `lf48b/w48b.py`) and the second-calculation family (`z43weights`, `z45weights`; `lf48/z48.py`, `lf48/z48c.py`) yield genuine **lower bounds** of `(L_1 + L_2)_+` and are fully compatible with `thm61/PROOF.md` Prop. 5.3. **No midpoint-quadrature flaw exists anywhere in 4+8** (`a16weights.py:65`'s Simpson formula is unused by 4+8 and is exact on piecewise-affine pieces after `ranges()` splits breakpoints).

---

## 1. Meridian Box Semantics (`z41meridian.md` / `a:meridian`)

### 1.1 Exact coordinate map

Let $e$ be the unit root, and let the chosen pivots on the long and short chains be $L_i = r_i^L n_i^L$ ($i \in \{2,3,4\}$) and $S_j = r_j^S n_j^S$ ($j \in \{2,3\}$), with $r_m = |q_m| > 0$, $|n_m| = 1$, polar angle $\theta_m \in (0, \pi)$, $d_m = e \cdot n_m = \cos\theta_m$, $w_m = \sin\theta_m = \sqrt{1 - d_m^2} > 0$, cotangent $b_m = \cot\theta_m = d_m / w_m$, normalized radius $a_m = r_m / G_m(d_m)$ where $G_m(u) = \cos^m(\arccos(u)/m)$ (`tmp/z41prefix.md:8`, `tmp/z41meridian.md:3`, `tmp/a52domain.md:15`), and length $k_m = 1/a_m$.

Write the unit transverse directions orthogonal to $e$ as (`tmp/a43domain.md:10`, `tmp/a52domain.md:15`, `arms.tex:2040-2041`):
$$v_L = c D + s w, \qquad v_S = -c D + s w, \qquad c, s \ge 0,\; c^2 + s^2 = 1,\; z = s^2,$$
where $(e, D, w)$ is orthonormal. (Any pair $(v_L, v_S)$ of unit vectors orthogonal to $e$ with $v_L \cdot v_S \le 0$ admits this representation via $w = (v_L + v_S)/|v_L + v_S|$ and $D = (v_L - v_S)/|v_L - v_S|$, with $s \le 1/\sqrt{2}$.)

The map $\Phi$ from a 4+8 cell $(b_L, k_L, b_S, z)$ to the 5-dimensional box coordinates $(d_L, a_L, d_S, a_S, \gamma)$ of `z41M`/`z41N` (`tmp/z41meridian.md:15-22`, `tmp/z41middle.md:107`, `tmp/z43radius.py:6-10`, `tmp/a51radius.py:4-8`) is:
$$d_L = \frac{b_L}{\sqrt{1 + b_L^2}}, \qquad a_L = \frac{1}{k_L}, \qquad d_S = \frac{b_S}{\sqrt{1 + b_S^2}}, \qquad a_S = \frac{1}{k_S}, \qquad \gamma = v_L \cdot v_S = -c^2 + s^2 = 2s^2 - 1 = 2z - 1.$$

Monotonicity on the real domain:
- $f(b) = b / \sqrt{1 + b^2}$ has $f'(b) = (1 + b^2)^{-3/2} > 0$, so $f$ is strictly increasing on all of $\mathbb{R}$ (note $d_S < 0$ when $b_S < 0$, and $v_S$ remains well-defined as long as $\theta_S \in (0, \pi)$, i.e. $|d_S| < 1$, which holds since $d_S \in [-.076, .80]$).
- $k \mapsto 1/k$ is strictly decreasing on $(0, \infty)$.
- $z \mapsto 2z - 1$ is strictly increasing on $[0, 1]$, mapping $[0, .10]$ onto $[-1, -.80]$.

### 1.2 Exact integer outer enclosures (`zbound`)

In `tmp/z43radius.py:6-10` and `lf48b/m41.py:795-799`, with $U = 10^6$ and integer parameters $(h, k, z)$ representing $(h/1000, k/1000, z/1000)$:
- `c = isqrt((h * U)^2 // (10^6 + h^2)) + 1`. Then $c^2 > \frac{(hU)^2}{10^6 + h^2} = U^2 \frac{(h/1000)^2}{1 + (h/1000)^2}$, so $c/U > \frac{h/1000}{\sqrt{1+(h/1000)^2}}$ strictly, and $c$ is the least integer with this property (`verify_lf48s.py` §1b checks `(c-1)^2 (10^6+h^2) <= (hU)^2`).
- `a = (U * 1000 + k - 1) // k` $= \lceil 1000 U / k \rceil$, so $a/U \ge 1/(k/1000)$ and `a` is the least such integer.
- `zbound(h, k, z)` returns `[100000, c, 780000, a, 0, 800000, 780000, U, 2*z*1000 - U, -800000]`.
- `a51radius.py:4-5` (`lf48b/m41.py:876-877`) starts from `zbound(200, 1165, 0)` and replaces entry 4 (`0`) with `-76000`.

Values verified against `lf48b/logs/m41.out:6-13` and `arms.tex:2378-2381`:

| Plan | `d_L` ($\times 10^{-6}$) | `a_L` ($\times 10^{-6}$) | `d_S` ($\times 10^{-6}$) | `a_S` ($\times 10^{-6}$) | $\gamma$ ($\times 10^{-6}$) | `z41M` / `z41N` nodes |
|---|---|---|---|---|---|---|
| `(300, 1165, 0)` (`z43radius`, `L2S2`) | `[100000, 287348]` | `[780000, 858370]` | `[0, 800000]` | `[780000, 1000000]` | `[-1000000, -800000]` | 4,299 / 4,461 |
| `(200, 1095, 0)` (`Z44/Z45`, `L2S2`) | `[100000, 196117]` | `[780000, 913243]` | `[0, 800000]` | `[780000, 1000000]` | `[-1000000, -800000]` | 6,785 / 7,065 |
| `(400, 1165, 0)` (`Z44/Z45`, `L2S2`) | `[100000, 371391]` | `[780000, 858370]` | `[0, 800000]` | `[780000, 1000000]` | `[-1000000, -800000]` | 43,747 / 48,773 |
| `a51radius` (`L2S3`) | `[100000, 196117]` | `[780000, 858370]` | `[-76000, 800000]` | `[780000, 1000000]` | `[-1000000, -800000]` | 37 / 43 |

### 1.3 Provenance of each box endpoint (separating semantics from `S48k`)

| Bound | Implied by cell cotangent / $k$ grid alone? | Exact source | Status |
|---|---|---|---|
| $d_2^L \ge .10$ | **No**: $.10/\sqrt{1.01} < .10$ (`1/101 < 1/100`) | `tmp/z41meridian.md:7` (runs `z41C`/`z41D`, row `d2`); `arms.tex:1906-1912,2384-2385` | **`S48k` (A)** |
| $d_2^L \le c/U$ | **Yes**: monotonicity of $b/\sqrt{1+b^2}$ | `zbound` (§1.2) | **P + E** |
| $a_2^L \ge .78$ | **No**: $1/1.285 = 200/257 < 39/50 = .78$ | `tmp/z41meridian.md:7` (runs `z41C`/`z41D`, row `r2`); `arms.tex:1909-1912` | **`S48k` (A)** |
| $a_2^L \le a/U$ | **Yes**: monotonicity of $1/k$ | `zbound` (§1.2) | **P + E** |
| $d_2^S \ge 0$ (`z43radius`) | Yes on `(2,2)` grid ($b_S \ge 0$); also proved directly | `tmp/z41prefix.md:15` (`z41A`/`z41B`) + grid `BS[0]=0` | **P + E** / **`S48k`** |
| $d_2^S \le .80$ (`z43radius`) | **No**: $1.334/\sqrt{1+1.334^2} > .80$ | Pivot-selection rule ($S_2$ iff $d_2^S < .80$, `tmp/a52domain.md:15`, `arms.tex:2038`) | **P** (definition) |
| $d_3^S \ge -.076$ (`a51radius`) | **Yes** from $b_S \ge -.076$ ($-.076/\sqrt{1+.076^2} > -.076$); $b_S \ge -.076$ itself needs $a_3^S > .78$ | `lf48d/PROOF.md` §6 D9 (`S48g`) + `tmp/z41prefix.md:11` (`S48k`) | **P + E** (mod `S48k`) |
| $d_3^S \le .80$ (`a51radius`) | **Yes** on all 22 residual cells: A51 has $b_S \le .40$, H23 has $b_S \le .60$, and $.60/\sqrt{1.36} < .80$ | `tmp/a51_2_{40,80}.json`, `tmp/h44duet_{40,80}_{2,3,5}.json` | **E** |
| $a_S \ge .78$ | **No**: $1/1.285 < .78$ | `tmp/z41prefix.md:11` (`z41A`/`z41B`) | **`S48k` (A)** |
| $a_S \le 1$ | Yes (from weak comparison) | `tmp/z41meridian.md:3` ($a_{i+1} \le a_i \le 1$), `lf48d/PROOF.md` §6 | **P** (`S48g`) |
| $\gamma \in [-1, -.80]$ | Yes from $z \in [0, .10]$ via $\gamma = 2z - 1$; $z < .10$ itself is `S48k` | `tmp/z41final.md`, `tmp/z41middle.md:107`, `arms.tex:2043-2044` | **P** (mod `S48k`) |

### 1.4 Coordinate permutation between `z41M` and `z41N`

`zbound` returns `[dL_lo, dL_hi, aL_lo, aL_hi, dS_lo, dS_hi, aS_lo, aS_hi, g_lo, g_hi]`.
- `z41M.verify` (`tmp/z41M.c:286-290`, `lf48b/m41.py:383-387`) reads pairs in order `(0, 1, 2, 3, 4)` = `(d_L, a_L, d_S, a_S, γ)`, forming `a = define(v[0], v[1], da)` and `b = define(v[2], v[3], db)`.
- `z41N.test` (`tmp/z41N.c:289-294`, `lf48b/m41.py:782-787`) appends `[da, db]` (`[2, 2]` or `[2, 3]`) and permutes pair indices via `(0, 2, 1, 3, 4)`, yielding `A/B = (d_L, d_S, a_L, a_S, γ)`, then forms `p = pivot(A[0], B[0], A[2], B[2])` = `(d_L, a_L)` and `q = pivot(A[1], B[1], A[3], B[3])` = `(d_S, a_S)`. Both map identically.

### 1.5 Containment of all residual cell slots

Verified directly from `proof-data.zip` JSONs in `verify_lf48s.py` §1e–f:
- **`z43radius` first calculation (5,400 slots):** For each $z \in \{0, 40, 80\}$ and `K[14..16]` ($[1.165, 1.285]$), each of `a44_bulk_{z}_14_10` (25 $v$-slots), `a46_bulk_{z}_14_10` (31 $v$-slots), `a48high_{z}_14_16` (1 slot), and `a49u_2_{z}_14_16_{0,1,2}` (3 slots) covers exactly 120 of the 150 `(2,2)` cells per slope-slot. The 30 missing cells per $(z,\text{slot})$ are $i \in \{0,1\}$ (`BL[i+1] ≤ 300`, i.e. $b_L \in [.10, .30]$) × 15 short cells ($b_S \in [0, 1.334]$), totaling $3 \times 30 \times (25 + 31 + 1 + 3) = 5{,}400$ slots. Every one maps into `zbound(300, 1165, 0)` (modulo the `S48k`/pivot-cut bounds in §1.3).
  - *Note:* The archive summary JSONs store counts `(n, b, t)` rather than cell indices; exact identity of the 30 missing cells as `BL[i+1] ≤ 300` comes from `lf48` regeneration and `lf48d/cover48.py` (G8, E).
- **`z43radius` second calculation:**
  - `Z43` (`tmp/z43close.py:124-129`, `arms.tex:2368`): all 1,250 meridian boxes have `phase = 14` ($k_L \in [1.165, 1.285]$) and `BL[i+1] ≤ 300`, hence lie in `(300, 1165, 0) ⊂ (400, 1165, 0)`.
  - `Z44` (`tmp/z44close.py:66,75`, `arms.tex:2369`): $3 \times 30 \times 31 = 2{,}790$ boxes at `phase = 14, BL[i+1] ≤ 300`, plus residual lists in `z44bulk_80_12_0.json` (`BL[i+1] ≤ 200`, `phase = 12`) and `z44bulk_80_14_0.json` (`BL[i+1] ≤ 400`, `phase = 14`), totaling **3,018** boxes (exact match to `arms.tex:2369`), all contained in `(200, 1095, 0)` or `(400, 1165, 0)`.
  - `Z45` (`tmp/z45close.py:40`, `arms.tex:2369`): $3 \times 4 \times (15 \times 2 + 30 \times 1) = 720$ boxes (`a ≥ 12, BL[i+1] ≤ 200` and `a ≥ 14, 200 < BL[i+1] ≤ 400`), all contained in `(200, 1095, 0)` or `(400, 1165, 0)`.
- **`a51radius` (7 A51 entries = 97 slots + 15 H23 cells):** Every entry is read with explicit cell indices directly from `tmp/a51_2_{40,80}.json` (`19 + 3\cdot 19 + 3\cdot 7 = 97` slots; `a51_2_0.json` has 0 holes) and `tmp/h44duet_{40,80}_{2,3,5}.json` (4 + 6 + 3 + 2 = 15 cells, after `h44finish` covers `K[12..14]`). All have $K \in [1.165, 1.285]$, $b_L \in [.10, .20]$, $b_S \in [.10, .40]$ (A51) or $[0, .60]$ (H23; `SHORT3 = [-76, 0, 100, ..., 1300, 1334]` from `tmp/h44short.py:9`), so all 22 lie in the `a51` box `[100000, 196117, 780000, 858370, -76000, 800000, 780000, 1000000, -1000000, -800000]`.

---

## 2. Meaning of the `M`/`N` Kernels (`lf48b/m41.py` vs `a:meridian`, `a:simplex`, `a:tetra`)

Both `z41M` (`tmp/z41M.c`, `tmp/z41M.py`, `lf48b/m41.py:60-388`) and `z41N` (`tmp/z41N.c`, `tmp/z41N.py`, `lf48b/m41.py:393-790`) work in fixed-point integer scale $U = L = 10^6$ with exact floor (`down`), ceiling (`up`/`divup`), truncating division (`cdiv`), and exact integer floor square root (`sq`/`rt`, asserted $r^2 \le x < (r+1)^2$). `lf48b/m41.py` matches `tmp/z41MN.log` 4/4 (`lf48b/logs/m41.out:2-5`).

### 2.1 Support envelope tables `G_j` and pivot intervals

For any unit-norm chain step $q_{k-1} \cdot q_k \ge r_k^2$ starting from pivot $q_p = r_p n_p$ ($r_p = |q_p|$), after $m$ steps to $q_{p+m}$ and projection onto any unit vector $v$, the triangle inequality on polar angles and concavity of $\log\cos$ on $[0, \pi/2)$ yield $q_{p+m} \cdot v \le r_p G_{m+1}(n_p \cdot v)$, where $G_j(u) = \cos^j(\arccos(u)/j) = (T_j^{-1}(u))^j$ on $[\cos(\pi/j), 1]$ (`tmp/z41prefix.md:21-26`, `lf48d/PROOF.md` §6). For $k \le m$, $G_{k+1}(u) \le G_{m+1}(u)$ by Jensen's inequality (increasing in order). If $\varphi_1 = \angle(n_p, n_{p+m}) \in [0, \pi]$ and $\varphi_2 = \angle(n_{p+m}, v) \in [0, \pi/2)$ satisfy $\varphi_1 + \varphi_2 > \pi$, then $\angle(n_p, v) \le 2\pi - (\varphi_1 + \varphi_2) < \pi < \varphi_1 + \varphi_2 < 3\pi/2 < (m+1)\pi/2$, so $\cos((\varphi_1+\varphi_2)/(m+1)) \le \cos(\angle(n_p,v)/(m+1))$ still holds; for $\varphi_2 \ge \pi/2$, $q_{p+m} \cdot v \le 0 \le r_p G_{m+1}(n_p \cdot v)$.

All 13 poles of the `4+8` tree are covered on every unit ray $v$ by
$$h_P(v) \le \max\bigl\{\lambda (1 + e \cdot v)/2,\; r_i^L G_{9-i}(n_i^L \cdot v),\; r_j^S G_{5-j}(n_j^S \cdot v)\bigr\},$$
with the ball factor $\lambda$ covering $e$, $L_1$, $S_1$, and all earlier pivots (diameter ball $[0, \lambda e]$):
- For $(L_2, S_2)$ (`da=6, db=4` in M; `da=2, db=2` in N): only $e, L_1, S_1$, so $\lambda = 1$ (`1000000` / `1000`).
- For $(L_2, S_3)$ (`db=3`): $S_2$ has $d_2^S \ge 4/5$, giving $r_2^S / d_2^S \le (5/4) G_2(4/5) = 9/8 = 1.125$ (`1125000` / `1125`).
- For $L_3$ (`da=5` in M; `3` in N): $L_2$ has $d_2^L \ge 2/3$, giving $r_2^L / d_2^L \le (3/2) G_2(2/3) = 5/4 = 1.250$ (`1250000` / `1250`, safe upper bound over `z41meridian.md:33`'s `1.125`).
- For $L_4$ (`da=7` in M; `4` in N): $L_3$ has $d_2^L, d_3^L \ge 2/3$, giving $r_3^L / d_3^L \le (3/2) G_3(2/3) < 1.335$ (`1335000` / `1335`, safe upper bound over `1.17`).

**Branch guard $\cos(\pi/j)$:** For $j = 3,4,5,6$, the starting values satisfy $2h = 1$, $2h^2 > 1$, $4h > 1 \land (4h-1)^2 > 5$, $4h^2 > 3$ (`tmp/z41M.py:19-22`, `tmp/z41N.py:19-22`). For $j = 7$, $T_4(z) + T_3(z) = (z+1)(8z^3 - 4z^2 - 4z + 1)$ (verified identically in `verify_lf48s.py` §2a); setting $p_7(z) = 8z^3 - 4z^2 - 4z + 1$, we have $p_7'(z) = 24z^2 - 8z - 4 > 0$ on $[0.9, 1]$, $p_7(0.9) < 0 < p_7(0.900969)$, and $p_7(1) = 1$, so $0.900969 > \cos(\pi/7)$ is the largest-root upper bracket.

**`z41M.caps` and `value(z, e, j)`** (`tmp/z41M.py:9-26`, `tmp/z41M.c:33-36`): For $j=2$, $G_2(t)=(1+t)/2$ and `1+(K+m)*U//(2*K) > U G_2(m/K)`. For $j \ge 3$, `h` increases monotonically on $[\cos(\pi/j), 1]$ until $T_j(h/U) \ge m/K$; since $T_j$ is strictly increasing there, `1+h^j//U^(j-1) > U G_j(m/K)`. Rounding `w = max(-K, min(K, up(K*z, U*e)))` up keeps `w/K >= min(1, max(-1, z/(U*e)))`, and `j` maps `(3, 4, 5, 6, 7) → (G_2, G_3, G_6, G_7, G_5)` = `(S_3, S_2, L_3, L_2, L_4)` (`tmp/z41M.c:35`).

**`z41N.table` and `G(E, z, off)`** (`tmp/z41N.py:10-29`, `tmp/z41N.c:32-35`): For $j \ge 3$, at any $z \in (\cos(\pi/j), 1]$ with $u_0 = T_j(z)$:
$$G_j'(u_0) = \frac{j z^{j-1}}{T_j'(z)} = \frac{z^{j-1}}{U_{j-1}(z)} =: d, \qquad G_j(u_0) - d u_0 = \frac{z^{j-1}(z U_{j-1}(z) - T_j(z))}{U_{j-1}(z)} = d\, U_{j-2}(z) =: a,$$
using the Chebyshev identity $T_j(z) = z U_{j-1}(z) - U_{j-2}(z)$. Because $U_{j-1}(z)/z^{j-1} = 2^{j-1} \prod_{1 \le k < j/2} (1 - \cos^2(k\pi/j)/z^2)$ is strictly increasing on $(\cos(\pi/j), 1]$ (`tmp/z41meridian.md:39`), $d(z)$ is strictly decreasing, so $G_j$ is strictly concave on $[-1, 1]$ and **every** tangent $a + d u$ satisfies $a + d u \ge G_j(u)$ for **all** $u \in [-1, 1]$ (independently of which table entry `j` is looked up!). Rounding $a$ up (`ceil(U*a)`) and $d > 0$ down (`floor(U*d)`) loses at most $u_+ \le 1$ in $U d u$, which `AC[j]+1` absorbs; C truncating division `+1` in `G(E, z, off)` ensures `G(E, z, off) > U G_j(z/E)` for all $z \in [-E, E]$. Offsets `(0, 4002, 8004, 12006, 16008)` store `(G_6, G_7, G_2, G_3, G_5)` = `(L_3, L_2, S_3, S_2, L_4)` (`tmp/z41N.c:242-243`); note `off % 8004 == 0` iff the pivot is 3rd/4th (`L_3, S_3, L_4`).

**Pivot intervals (`define`, `pivot`, `cubic`, `G3`):**
- $\sin\theta = \sqrt{1 - u^2}$: on $[c_l, c_h]$, $\max u^2 = \max(c_l^2, c_h^2)$ and $\min u^2 = (\max(0, c_l, -c_h))^2$, giving exact outward `[sq(U^2 - k), sq(U^2 - v^2) + 1]`.
- $G_2(u) = (1+u)/2$ (exact); $G_3(u) = (u + 3 T_3^{-1}(u))/4$ (`m_cubic` in `tmp/z41M.c:38-45`); in `tmp/z41N.c:231-238`, `G3(u)` floors $z^3/L^2$ at $z = \lfloor L T_3^{-1}(u/L) \rfloor$, and since $\frac{d}{dw} w^3 = 3w^2 \le 3$ on $[1/2, 1]$, $(z+1)^3 - z^3 = 3z^2 + 3z + 1 < 3L^2$ for $z \le L-1$, so `G3(u) + 4 > L G_3(u/L)`.
- $G_4(u) = \cos^4(\theta/4) = \bigl((1 + \cos(\theta/2))/2\bigr)^2 = \bigl(1 + \sqrt{(1+u)/2}\bigr)^2 / 4$ (`tmp/z41M.c:50-54`, `tmp/z41N.c:248-251`).

### 2.2 Positive moment upper bounds (`plane()` and `positive()`)

In pivot $a$'s meridian $(e, v_a)$ with $T(x, y) = x + \nu y$, $\nu = t/100 > 0$, assuming $w_a > \nu u_a$ (`100*Y > t*c.h` in M; `z > 0` in N), the triangle $\{x \le 1,\; r_a(u_a x + w_a y) \le 1,\; T \ge 0\}$ has vertices $(1, H)$, $(1, -1/\nu)$, $(-U_0, U_0/\nu)$ with $H = (1/r_a - u_a)/w_a$ and $U_0 = \nu / (r_a(w_a - \nu u_a))$ (`arms.tex:398-409`). Its twice-area is $D_2 = (1 + U_0)(H + 1/\nu)$, and the $T$-values at the vertices are $(1+\nu H, 0, 0)$, so:
$$12 \int_\Delta T_+^2\, dx\, dy = D_2 (1 + \nu H)^2 = (1 + U_0)(H + 1/\nu)(1 + \nu H)^2 = \frac{(1 + \nu H)^4}{\nu (1 - \nu u_a / w_a)}.$$
- `z41M.c:130-135` evaluates the middle expression with upper bounds `H`, `T > U_0`, `f >= 1 + νH` (plus `+1`). Note $r_a \le 1 \ge u_a$ ensures $1/r_a - u_a \ge 0$, so dividing by `Y = s.l <= w_a` rounds $H$ up.
- `z41N.c:120-126` evaluates the right-hand expression with upper bound `v >= 1 + νH` and positive lower bound `z <= 100*(1 - ν u_a/w_a)` (checking $w = u$ if $p.b \ge 0$ else $v$ gives $p.b/w \ge u_a/w_a$ for all signs of $u_a$), plus `+1`.

**Four disjoint removals subtracted from the triangle moment:**
1. **Opposite root cut ($\gamma < 0$):** In $(x, y)$ coords, $q_b \cdot X = p x - z y$ with $p = r_b u_b \ge p_{\text{lo}}$ and $z = (-\gamma) w_b r_b \ge z_{\text{lo}} > 0$. The triangle $\{x \le 1,\; T \ge 0,\; p_{\text{lo}} x - z_{\text{lo}} y \ge 1\}$ lies outside $P$ (since $q_b \cdot X \ge p_{\text{lo}} x - z_{\text{lo}} y \ge 1$), has vertices $(1, -1/\nu)$, $(1, (p_{\text{lo}}-1)/z_{\text{lo}})$, $(A_x, -A_x/\nu)$ with $A_x = \nu/(\nu p_{\text{lo}} + z_{\text{lo}})$, and has exact $12 \int T^2 = A V v_m^2$ where $A = 1 - A_x$, $V = 1/\nu - (1-p_{\text{lo}})/z_{\text{lo}}$, $v_m = \nu V$ (`tmp/z41M.c:136-148`). Setting $x_n = z_{\text{lo}} + \nu p_{\text{lo}}$, $c_n = x_n - \nu$, $z_0 = c_n/x_n = A$, $y_0 = c_n/z_{\text{lo}} = \nu V$, this equals $z_0 y_0^3 / \nu$ (`tmp/z41N.c:128-138`). Both floor the subtraction. Since $p_{\text{lo}} \le r_b u_b \le 1$, $(p_{\text{lo}}-1)/z_{\text{lo}} \le 0$, so the entire cut lies in $\{y \le 0\} \cap \{q_b \cdot X \ge 1\}$.
2. **2nd-pivot first-pole removal (`saving` in `z41M.c:59-90`; `gain` in `z41N.c:47-81`):** From `tmp/c22low.md:17-60`, given $q_2 = r(ue + wv)$, $g = v \cdot D > 0$, $0 < r > u$, $\delta = \sqrt{1-(2r-u)^2} < gw$, the predecessor $q_1$ satisfies $H_1(1) \le Y_* = \frac{2(r-u)}{gw - \delta} = \frac{gw + \delta}{2r - (1-g^2)w^2/(2(r-u))} = \frac{w+\delta}{2r}\bigl(1 + \frac{w(1-g)}{gw-\delta}\bigr)$ (since $w^2 - \delta^2 = 4r(r-u)$), and $H_1(x) \le H_2(x) = (1/r - ux)/(gw)$ for $x \in [x_*, 1]$, $x_* = \frac{u+\eta}{r(1+u\eta)}$, $\eta = \frac{\delta\sqrt{1-g^2}}{g\sqrt{w^2-\delta^2}} < 1$.
   - `z41M.c:67-68` uses the 3rd expression for $Y_*$; `z41N.c:53-55` takes the minimum of the 1st and 2nd expressions, evaluating the 2nd at $g = g_{\text{lo}}$ — sound because the 1st expression (equal to the 2nd at fixed $g$) is strictly decreasing in $g$.
   - Monotonicity of $(u+\eta)/(1+u\eta)$ for $0 \le \eta < 1, |u| \le 1$: partial derivatives are $(1-\eta^2)/(1+u\eta)^2 > 0$ and $(1-u^2)/(1+u\eta)^2 \ge 0$, so upper bounds on $u$ and $\eta$ yield a valid $x \ge \max(0, x_*)$ even for $u < 0$.
   - With `tot/U >= Y_*` and `tot < lo <= U*H_2(1)`, the removed triangle $\operatorname{conv}\{(x, H_2(x)), (1, H_2(1)), (1, \text{tot}/U)\}$ lies inside $\{H_1 \le y \le H_2\} \cap \{y \ge 0\}$ (so outside $P$, and $T \ge 0$ on the opposite side is enforced by $x \ge |\nu|/(r(gw+|\nu|u))$ and $T_1, T_2 > 0$). Its exact $12 \int T^2 = (1-x)(H_2(1)-\text{tot}/U)(T_0^2+T_1^2+T_2^2+T_0T_1+T_0T_2+T_1T_2)$ is rounded down. (Note for $t > 0$, using `tot/U` in $T_2$ bounds the *sub*-triangle ending at $(1, \text{tot}/U) \subset [(1, Y_*), (1, H_2(1))]$.)
   - **Implicit `A >= 0` subtlety in `tmp/z41N.c:74-75`:** `yl = cdiv((cdiv(L^2, p.R) - cdiv(p.b*x, L) - 1)*L, p.v)` uses a `-1` slack, and `gain()` does not explicitly check `A >= 0` before squaring `A` in `sum`. First, since $r \le 1, u \le 1, x < 1$, true $H_2(x) > 0$, so a negative `yl` still obeys `yl <= 0 < L H_2(x)`. Second, `p.u > 0` forces $p.b \le L - 1$ and $p.R \le L$; with $x \le L - 1$, $L^2/p.R - p.b\cdot x/L - 1 \ge L - (L-2) - 1 = 1 \ge 0$ for $p.b = L - 1$ (and larger as $L - p.b$ increases), so `yl >= 0` and `A >= 0` always (verified in `verify_lf48s.py` §2c).
3. **3rd/4th-pivot predecessor removal (`second_gain` in `z41M.c:92-124`; `predecessor` in `z41N.c:82-117`):** From `tmp/e25third.md:19-90`, the predecessor satisfies $a_p \ge B\sqrt{\sigma^2 + |z|^2}$ with $B = 0.8944 < 2/\sqrt{5} = \cot(\arccos(2/3))$ for $L_3, L_4$ and $B = 1.333333$ (or $1.333$) $< 4/3 = \cot(\arccos(4/5))$ for $S_3$. From $r \le a_p u + h\sigma + d|z|$ ($h = wg, d = w\sqrt{1-g^2}$):
   - `z41M` uses Cauchy–Schwarz eq. (3): $V_2(x) \le (h - \sqrt{p^2-d^2})/r$ for $p = B(rx-u) \ge d$, with crossing $x \ge \max(0, (u + d/J)/r)$, $J = \sqrt{B^2 - (u_+/h)^2} > 0$. If $\sigma \le 0$ at any $x \in [x_0, 1)$ (or $x=1$ with $p_1 > d$), then $0 \le r(1-a_p x) \le -(a_p/B)(B(rx-u)-d) \le 0$ (strict at $x<1$ or $p_1>d$), forcing $\sigma > 0$.
   - `z41N` uses affine eq. (2): $V_2(x) \le (h + Bu + d)/r - Bx$, crossing $V_3$ when $x \ge \max(0, (u+d/B)/r, 1 - d_0/(B - u/h))$ (at $g = 1, d = 0$, $V_3(1) - V_2(1) \ge \text{low} - Y > 0$ and $V_3(0) - V_2(0) > 0$ for $u < 0$ already guarantee $B - u/h > 0$ and $V_2 \le V_3$ on $[x, 1]$). `predecessor()` explicitly checks `A < 0` at `tmp/z41N.c:114`.
4. **Disjointness:** Each arm uses at most one of `saving`/`second_gain` (resp. `gain`/`predecessor`). Pivot $a$'s triangle lies in $\{y \ge 0\}$; pivot $b$'s triangle lies in $\{y \le 0\} \cap \{q_b \cdot X \le 1\}$; the opposite root cut lies in $\{y \le 0\} \cap \{q_b \cdot X \ge 1\}$. All three pairs have disjoint interiors.

### 2.3 Negative moment lower bounds (`compare()` and `check()`)

- `z41M.c:151-186,279-285`: $Q = 81$ rational unit rays $v_j = (-X_j/E_j, Y_j/E_j)$ with $X_j = N^2 - u^2, Y_j = 2Nu, E_j = N^2 + u^2$, $N=32$, $u = 32, \dots, -48$. Satisfies $X_j^2 + Y_j^2 = E_j^2$, sweeps CCW from $(0,1)$ to $(5/13, -12/13)$ ($< \pi$, no wrap-around), with `det > 0` asserted.
- `z41N.c:141-175,285-287`: $115 \le 154$ rays $(-x, y)$ around the square of half-side $D = 24$, from $(0, 24)$ through $(-24, 24), (-24, -24)$ to $(18, -24)$, with $0 \le \det \le D$ asserted.
- At each ray, `support` upper-bounds $h_P(v_j)$ (ball + pivot $a$ suffix + pivot $b$ suffix), so $\rho_j = 1/\max(1/8, \text{support})$ puts $P_j = \rho_j v_j \in P$. For consecutive rays with $y_{j-1} = -T(P_{j-1}) \ge 0$ and $y_j = -T(P_j) \ge 0$, the interior-disjoint triangles $\operatorname{conv}(0, P_{j-1}, P_j) \subset P \cap \{T \le 0\}$ contribute $12 \int T_-^2 \ge \det(P_{j-1}, P_j)(y_{j-1}^2 + y_{j-1} y_j + y_j^2)$ (`arms.tex:411-413`). Note `compare(b, a, g)` swaps the pivots' roles using the same ball support (depends only on $e \cdot v_j$) and symmetric $\gamma = v_a \cdot v_b$.
- Both kernels floor the sum and accept only on **strict** `negative > 8*M` (`tmp/z41M.c:180`) or `gn - 8*cost > 0` (`tmp/z41N.c:166`), contradicting Ball's factor-8 section inequality $N \le 8M$ (`CLAIMS_LEDGER.md` `L12c`, valid for any centred convex body including ties).

### 2.4 3-D cone-volume lower bounds (`cube()` and `solid()`)

For the three independent poles $u_1 = e, u_2 = q_a, u_3 = q_b$ with $T(X) = (e + q_a + q_b) \cdot X$ and orthonormal basis $(e, v_a, u_\perp)$ where $v_b = \gamma v_a + \sqrt{1-\gamma^2} u_\perp$:
- **Simplex upper bound (`a:simplex`, `arms.tex:371-374`):** Change variables to $s_i = 1 - u_i \cdot X \ge 0$ on $P$. Then $\{T \ge 0\} \cap \{s_i \ge 0\} = \{s_i \ge 0, s_1 + s_2 + s_3 \le 3\}$ has volume $3^3/3! = 27/6$, mean $T = 3 - 3(3/4) = 3/4$, and Jacobian $|\det(e, q_a, q_b)|^{-1}$, so $24 \int_P T_+ \le 24 (27/6)(3/4)/|\det| = 81/|\det|$. Here $|\det(e, q_a, q_b)| = r_a w_a r_b w_b \sqrt{1-\gamma^2}$, rounded down to `det` (`>= 20000` required).
- **Inner tetrahedra (`a:tetra`, `arms.tex:385-389`):** On each triangle $(Y_1, Y_2, Y_3)$ of the cube $[-3,3]^3$ (`z41M.c:199-239`, `|\det(Y_1,Y_2,Y_3)| = Z = 3`) or octahedron $|x|+|y|+|z|=5$ (`z41N.c:180-229`, 200 triangles, each `|\det(Y_1,Y_2,Y_3)| = 5`, verified in `verify_lf48s.py` §2b), scaling $X_k = \rho_k Y_k \in P$ via $\rho_k = 1/\max(1/8, h_P^{\text{hi}}(Y_k))$ gives disjoint cones inside $P$. By Jensen's inequality at the tetrahedron centroid $(X_1+X_2+X_3)/4$ (volume $|\det|/6$), $24 \int_P T_- \ge \sum |\det(X_1,X_2,X_3)| (-T(X_1)-T(X_2)-T(X_3))_+$.
- Centroid at $0$ gives $\int_P T_+ = \int_P T_-$, so strict `total * det > 81 * U^2` (`tmp/z41M.c:235`, `tmp/z41N.c:227`) contradicts centroid $0$.

### 2.5 Recursive cuts and tree accounting

- **Axial support cut** (`tmp/z41M.c:248`, `tmp/z41N.c:259`): Under the `4+8` hypothesis, some long pole $L_m$ has $e \cdot L_m \le -1/3$. All earlier long poles $L_1, \dots, L_{i-1}$ have $e \cdot L_k \ge 0$ (for $L_1$, $e \cdot L_1 \ge r_1^2 > 0$; for $L_2, L_3$ when skipped, $d \ge 2/3 > 0$), so $m \ge i$, forcing $3 r_i^L G_{9-i}(-u_i^L) \ge 1$. Strict `< 1` excludes the box (and preserves exact tie $3 r_i^L G_{9-i}(-u_i^L) = 1$, verified in `verify_lf48s.py` §2e).
- **Predecessor cuts** (`tmp/z41M.c:249-250`, `tmp/z41N.c:246,252,256`): From $q_{p-1}\cdot q_p \ge r_p^2$ and $r_{p-1} \le 1$, if $d_{p-1} \ge \alpha$ and $u_p \le \alpha$ then $r_p \le \cos(\theta_p - \arccos\alpha) = u_p \alpha + w_p \sqrt{1-\alpha^2}$. Checked with $\alpha = 666666/10^6 < 2/3$, $\sin_{\text{hi}} = 2236068/3\cdot 10^6$ (`2000000^2 + 2236068^2 > (3\cdot 10^6)^2`) for $L_3, L_4$, and $\alpha = 0.8$, $\sin = 0.6$ (`0.8^2 + 0.6^2 = 1`) for $S_3$.
- **Closed bisection:** `mid = l + (h - l)//2` splits $[l, h]$ into $[l, \text{mid}] \cup [\text{mid}, h]$ with zero gap; both halves must pass; full binary tree identities `r0 + 1 == 2*(r1 + r2)`, `r2 == sum(r[4:14]) + r23`, `out0 + 1 == 2*(out1 + out2)`, `out3 > 0` are asserted in `lf48b/m41.py:789,819`.

---

## 3. Transport Quadrature as a Lower Bound (`z43integral.md`, `a43domain.md`, `thm61` Prop. 5.3)

### 3.1 Partition, exact cell mass, and fibre monotonicity

Both schemes start from the closed triangle $\{(t, \ell) : t \ge 0,\; \ell \ge 0,\; t + T\ell \le T\}$ ($T = 4$ in `a29weights.py:13` / `lf48/w48.py:86`; $T \in \{2.25, 2.32\}$ in `z43weights.py:83` / `lf48/z48.py:128`), clip by a finite set of exact rational half-planes $h + dt - c\ell \ge 0$ (`polycut` in `tmp/a16small.py:52-64` and `clip` in `tmp/z43weights.py:54-63`, both keeping exact positive homogeneous denominators), and form the convex cells where each distinct rational line achieves the minimum. (Floats only choose the initial rational trial lines; by `thm61/PROOF.md` Lemma 6.2 Step 1, *any* rational trial partition inside the validity domain yields a valid lower bound of `(L_1 + L_2)_+`.)

- **Vertical walls:** `tmp/a49weights.py:44` (`(2048*T, -2048, 0)`), `tmp/h44wall.py:45`, `tmp/h44choice.py:45` (`(1000*end, -1000, 0)`), and `tmp/z45weights.py:12` (`(int(H), -10^9, 0)` with sort key `(0, 0)`) enforce $t \le t_{\text{wall}}$. Because a vertical line has zero area, it never creates a positive-mass cell (`value > 0` in `z43weights.py:93` and `m > 0` in `a16weights.py:22` filter it out). Vertical boundary edges have $dt = 0$ and are rightly skipped by `x == t` (`a44weights.py:101`) / `t*r == x*s` (`z43weights.py:124`).
- **Common domain per side $\sigma$:** Within each call, both arms share the exact same cell partition, outer polygon, and total mass $R$ (required by `thm61/PROOF.md` Lemma 6.2 Step 4 so the terminal terms cancel), while allowing distinct rank orders. Sign 0 and sign 1 are separate admissible trials (`thm61/PROOF.md` Theorem 6.1).
- **Exact cell mass $\iint_P 24 t \ell\, dt\, d\ell$:** On a triangle $(x_0,y_0),(x_1,y_1),(x_2,y_2)$ with signed twice-area $D_2 = \det(p_1-p_0, p_2-p_0) \ge 0$, using $\int_{\Delta_2} \lambda_0^a \lambda_1^b \lambda_2^c = \frac{a!b!c!}{(a+b+c+2)!}$ gives:
  $$\iint_\Delta 24 t \ell\, dt\, d\ell = 24 D_2 \left(\frac{2}{24}\sum x_i y_i + \frac{1}{24}\sum_{i \ne j} x_i y_j\right) = D_2\Bigl[\Bigl(\sum x_i\Bigr)\Bigl(\sum y_i\Bigr) + \sum x_i y_i\Bigr],$$
  which is `mass` (`tmp/z43weights.py:75-80`, `lf48/z48.py:119-124`) verbatim; setting $p_0 = (0,0)$ yields `cub` (`tmp/a16small.py:65-71`, `lf48/w48.py:50-58`) verbatim. Both assert $\sum_c m_c = R$.
- **Rank weights and fibre monotonicity:** Using $2^{-100}$ integer square-root enclosures $a_0 \le p^{3/2} < b_0$ and $c_0 \le q^{3/2} < d_0$ for rank interval $[p, q]$ ($m = q - p$), the true cell weight $w_c = (q^{3/2} - p^{3/2})/m$ lies in $[(c_0 - b_0)/m, (d_0 - a_0)/m]$, and the roof weight $\frac{3}{2}\sqrt{R}$ lies in $[\frac{3}{2}r_{\text{lo}}, \frac{3}{2}r_{\text{hi}}]$. Both schemes split all collinear non-vertical edges at every endpoint, assert exactly one cell above and one below (or roof above), and assert `dw_lo = w_hi[0] - w_lo[1] > 0` (`tmp/a44weights.py:118-121`, `tmp/z43weights.py:136-139`). By `thm61/PROOF.md` Prop. 5.3, strict positivity of every jump weight is equivalent to fibre monotonicity of the ordering.

### 3.2 Exact vertex-nodal quadrature rules (and midpoint-trap audit)

By `thm61/PROOF.md` Prop. 5.3, integrating (6.11) by parts in $\ell$ gives (for Lipschitz $f$ and fibre-monotone cells):
$$L_i(f) = \sum_c w_c \iint_c 24 t\, f(t, \ell)\, dt\, d\ell + \sum_E \Delta w_E \int_E 24 t \ell\, f(t, \ell)\, dt,$$
with $\Delta w_E > 0$ on every interior non-vertical crossing edge and roof edge (edges on $\ell = 0$ vanish). For any concave $f(t, \ell) = \min_j r_j(t, \ell)$ (a minimum of affine rows), its piecewise-affine interpolant $g$ on any triangulation refining the cells and any subdivision refining the edge pieces satisfies $g \le f$ pointwise everywhere, so $L_i(g) \le L_i(f)$. Computing $L_i(g)$ exactly distributes the integrals of the hat functions to the **vertices**:
1. **Interior sub-triangle** $\Delta = \operatorname{conv}(p_0, p_1, p_2)$, $p_k = (t_k, \ell_k)$, twice-area $D_2$:
   $$\iint_\Delta 24 t \lambda_k\, dt\, d\ell = 24 D_2 \left(\frac{2}{24} t_k + \frac{1}{24} \sum_{j \ne k} t_j\right) = D_2\Bigl(t_k + \sum_{j=0}^2 t_j\Bigr).$$
   Matches `tmp/a44weights.py:106-108` (`lf48/w48.py:306-309`) and `tmp/z43weights.py:148-156` (`lf48/z48.py:209-221`) identically.
2. **Non-vertical edge sub-segment** $[A, B]$ with $A = (t_0, \ell_0)$, $B = (t_1, \ell_1)$, $\Delta t = t_1 - t_0 > 0$:
   $$\int_A^B 24 t \ell (1-s)\, dt = 24 \Delta t \left(\frac{6}{24} t_0\ell_0 + \frac{2}{24}(t_0\ell_1 + t_1\ell_0 + t_1\ell_1)\right) = \Delta t\bigl[4 t_0\ell_0 + 2(t_0+t_1)(\ell_0+\ell_1)\bigr],$$
   and symmetrically for $B$. Matches `tmp/a44weights.py:124-126` (`lf48/w48.py:328-331`) and `tmp/z43weights.py:163-168` (`lf48/z48.py:229-236`) identically.
3. **1-D axial sub-interval** $[a, b]$, $h = b - a > 0$ (for $N_\sigma \ge 12 \int_0^{\text{end}} t^2 f(t)\, dt$, signed lower bound of end minima):
   $$\int_a^b 12 t^2 (1-s)\, dt = 12 h \left(\frac{6}{24} a^2 + \frac{2}{24}(2ab + b^2)\right) = h\bigl[2a^2 + (a+b)^2\bigr],$$
   and symmetrically for $b$. Matches `tmp/a29weights.py:86-90` (`lf48/w48.py:146-153`) and `tmp/z43weights.py:180-188` (`lf48/z48.py:251-259`) identically.

**Midpoint-quadrature audit (`thm61review` Prop. 5.3):**
- **First calculation** (`a44weights`, `a49weights`, `h44wall`, `h44choice`, `lf48/w48.py`, `lf48b/w48b.py`): Evaluates $f$ strictly at triangle vertices and edge/axial endpoints (rules 1–3 above). Zero midpoint evaluations.
- **Second calculation** (`z43weights`, `z45weights`, `lf48/z48.py`, `lf48/z48c.py`): Evaluates $f$ strictly at triangle vertices and edge/axial endpoints (rules 1–3 above). Zero midpoint evaluations.
- **`tmp/a16weights.py:65`:** Uses Simpson's rule `4*(u-x)*(r-l)*(eval1(l) + 4*eval1((l+r)/2) + eval1(r))` on the roof boundary. First, it is **not called** by any 4+8 weight generator (only `polycut`, `cub`, `ints`, `pieces`, `fixed`, `enclosure`, `mix`, `regular`, `rounded`, `axial` are reused). Second, even where `a16weights.weighted` is used, `ranges(arr)` (`tmp/a16weights.py:43-48,63`) splits every edge at all breakpoints so the active row `a + b*s` is genuinely **affine** (not merely concave) on `[l, r]`, making `eval1` a cubic polynomial for which Simpson's rule is exact (verified in `verify_lf48s.py` §3c).

### 3.3 Opposite-sign `w3` rounding, splitting, and integer evaluation

For each node $(x, y)$ with weight interval $[a, b]$ ($0 < a \le w \le b$, $x, y \ge 0$, $x + Ty \le T$) and scale $S = 10^{10}$, the two calculations pack 4-tuples `(w0, w1, w2, w3)` with **opposite** rounding on `w3` matching the sign of its coefficient in each C kernel:

| Scheme | Packed `(w0, w1, w2, w3)` | Kernel row formula | Lower-bound proof for every $w \in [a, b]$ |
|---|---|---|---|
| **1st calc** (`a44weights`, `a49weights`, `h44wall`, `h44choice`, `a44group.c:22-25`, `a46group.c:22-25`, `h44mini.c:8-12`) | $(\lfloor aS \rfloor,\; \lfloor axS \rfloor,\; \lceil bxS \rceil,\; \lceil byS \rceil)$ | `h*w0 - c*w3 + d*w[d<0?2:1]`, where `c = h` (assigned) or `max(0, h-g)` (unassigned), $h > 0, g \ge 0$ | $w_0 \le wS$, $-w_3 \le -wyS$, $c \ge 0$; if $h > g$, $hw_0 - (h-g)w_3 = (h-g)(w_0-w_3) + gw_0 \le wS(h(1-y)+gy)$; if $h \le g$, $hw_0 \le wS(h(1-y)+gy)$; $dw_{1/2} \le wSdx$ |
| **2nd calc** (`z43weights.py:204-207,213`, `z45weights.py:25-28,34`, `z43core.c:12-14`, `z43pack.c:66-72`) | $(\lfloor q a(1-y) \rfloor,\; \lfloor q ax \rfloor,\; \lceil q bx \rceil,\; \lfloor q ay \rfloor)$ (then `extra = 2^30` floor/ceil/floor) | `h*w0 + d*w[d<0?2:1] + g*w3`, where $h > 0, g \ge 0$ (`g = 0` when assigned) | $w_0 \le wS(1-y)$, $w_3 \le wyS$, $h>0, g\ge 0$, $dw_{1/2} \le wSdx$; sum $\le wS(h(1-y)+dx+gy)$ |

Additional rounding steps:
- **Node splitting:** `a44group.clip` (`tmp/a44group.py:19-23`, `lf48/w48.py:351-358`) splits any row exceeding $5\cdot 10^{10}$ into two copies of `(w0//2, w1//2, (w2+1)//2, (w3+1)//2)` (sum is $\le$ on cols 0,1 and $\ge$ on cols 2,3). `z43weights.emit` (`tmp/z43weights.py:170-179`, `lf48/z48.py:239-248`) splits into $n$ parts `[v*(j+1)//n - v*j//n]` that telescope exactly to `v`. Because $\min_j(\sum_s \text{row}_j(w_s)) \ge \sum_s \min_j \text{row}_j(w_s)$ (superadditivity of minimum), splitting only lowers the bound.
- **Right-shift and final floor:** `z43pack.c:65-72` shifts every signed term `>> 14` (asserted arithmetic shift = floor division by $16384$), multiplies the sum by $16384$, and floors by $10^9$ (`down`). `a44group.c:41-45` floors the exact 128-bit sum by $10^9$ (`round_dn`).
- **Node-wise minimum over concave rows:** Taking $\min_j (w_v \cdot \text{row}_j) \le S w_{\text{true}}(v) \min_j \text{row}_j(v)$ at every node $v$ and summing yields a valid integer lower bound of $S \cdot L_i(g) \le S \cdot L_i(f)$.
- **`z43guards.check`** (`tmp/z43guards.py:17-23`) independently verifies the $f \equiv 1$ and $f(t, \ell) = t$ column sums of every Z plan against exact Green's-formula moments of the outer polygon within `2*len(plan) + 1` units (also verified in `verify_lf48s.py` §3b for both `z43` and `z45` with vertical wall).

### 3.4 Brief `z44angle` count-consistency check

`tmp/z44angle.py:17-63` loops over `len(W) - 1 = 31` $W$-intervals (`tmp/z44box.py:25-26`, `len(W) = 32`) and `len(Y) - 1 = 36` $Y$-intervals (`len(Y) = 37`). Per table, `count[0] + count[1] == 31`, `count[2] == 31`, `count[3] + count[4] == 36 * 31 = 1116`, and `0 <= count[5] <= 1116`. Over all 30 `tmp/z44_*.json` tables in `lf48b/logs/ang48.out:1-31`, `verify_lf48s.py` §1h confirms every table obeys these identities and sums to `[22, 908, 930, 117, 33363, 22526]` ($22+908 = 930 = 30\cdot 31$; $930 = 30\cdot 31$; $117+33363 = 33480 = 30\cdot 1116$).

---

## 4. Weak-Comparison / the weak convention Check Table

Boundary contact counts as unstable; weak comparisons `q_{i-1}·q_i ≥ |q_i|^2` and `-e·L_k ≥ 1/3` hold everywhere below.

| Step | Source | Relation | Safe under weak ties? |
|---|---|---|---|
| Coordinate map $d(b)$, $a(k)$, $\gamma(z)$ | `z43radius.py:6-10`, `a51radius.py:4-8` | Closed box outer enclosure (`c` strict $>$, `a` weak $\ge$, $\gamma = 2z-1$ exact) | Yes (closed endpoints included) |
| `z41M.caps` / `z41N.table` | `z41M.py:9-26`, `z41N.py:10-29` | $T_j(z) \ge x$, $z \le 1$, outward-rounded `G_j` upper bounds | Yes |
| `z41M.define` / `z41N.pivot` | `z41M.c:46-56`, `z41N.c:36-39,244-256` | Closed outward enclosures of $(u, w, r)$ | Yes |
| `saving` / `gain` (`c22low` eqs. 1–2) | `z41M.c:59-90`, `z41N.c:47-81` | Derived from weak $|\xi|^2 \le P/(1-P)$ and $(r-u)|\xi|^2 - wv\cdot\xi + r \le 0$; returns 0 if any guard fails | Yes |
| `second_gain` / `predecessor` (`e25third` eqs. 2–3) | `z41M.c:92-124`, `z41N.c:82-117` | Derived from weak $r \le au + h\sigma + d|z|$; returns 0 if any guard fails | Yes |
| `plane` / `positive` opposite root cut | `z41M.c:136-148`, `z41N.c:128-138` | Subtracts only inside $\{q_b \cdot X \ge 1\}$; floored | Yes (zero area overlap at $q_b\cdot X = 1$) |
| Axial cut $3 r_i^L G_{9-i}(-u_i^L) < 1$ | `z41M.c:248`, `z41N.c:259` | **Strict `<`** (tie $= 1$ not excluded) | Yes |
| Predecessor cuts ($2/3$ and $0.8$) | `z41M.c:249-250`, `z41N.c:246,252,256` | **Strict `>`** (with `cut = 666666 < 2/3`) | Yes |
| Ball-8 section accept (`compare`/`check`) | `z41M.c:180`, `z41N.c:166` | **Strict `>`** (`negative > 8*M`, `gn - 8*cost > 0`) | Yes (Ball `N <= 8M` is weak) |
| Simplex-tetrahedron accept (`cube`/`solid`) | `z41M.c:235`, `z41N.c:227` | **Strict `>`** (`total*det > 81*U^2`) | Yes (`24 ∫ T_- <= 81/|det|` is weak) |
| Closed box bisection & tree count | `z41M.c:268-270`, `z41N.c:275-277` | `[l, mid] ∪ [mid, h] = [l, h]`, full binary tree | Yes (shared boundary covered twice) |
| Jump-weight positivity (fibre monotonicity) | `a44weights.py:121`, `z43weights.py:139` | **Strict `>`** (`dw_lo > 0`) | Yes (`>= 0` suffices, Prop. 5.3) |
| Vertex-nodal rules & `w0..w3` rounding | `a44weights`, `z43weights`, `a44group.c`, `z43core.c` | Weak `<=` lower bound on concave $f$ (`Q_int <= L_true`) | Yes (strictness applied only at final $\Phi_{\text{hi}} < 0$) |
| `a44group.clip`, `z43weights.emit`, `>> 14`, `down` | `a44group.py:23`, `z43weights.py:170`, `z43pack.c:65-72` | Weak `<=` lower bound | Yes |
