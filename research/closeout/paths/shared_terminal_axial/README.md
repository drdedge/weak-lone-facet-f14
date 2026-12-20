# A conditional obstruction for all transverse angles

**Start with [the common theorem](GENERAL.md) and its [all-angle extension](ANGLES.md).**
For the 6+6 fourth/second pivot test, the resulting exclusion covers the
full cosine, radius and angular ranges after applying the prefix and early
pole bounds below. The proof uses the same section argument for 5+7 and
4+8 at the marked depths in GENERAL.md. The B radius bound remains an
explicit hypothesis there. No axial supplier needs to be chosen.

This is a proof proposal for review. It is not a claim that every
configuration on any of these trees satisfies those hypotheses.
The section inequality and the reductions to the marked pivots are
external proof obligations. No prior cover logs or GCP results are
inputs to the certificates.

## Scope separation: closed `6+6` `c27up` vs conditional `5+7`/`4+8` transfers

- **Closed `6+6` (`c27up`) application:** Uses the audited pure-stdlib Python prover (`corners.py`, `python3 -IBS`) and the audited Rust `i128`/`U256`/`I256` prover (`shear.rs`, compiled with `rustc --edition 2021 -O -C overflow-checks=yes` outside the repo, zero floats, zero `unsafe`). This removes Node.js/V8 and `Number`/`Int32Array` from the `E` trust base (`shear.js` is retained only as a legacy cross-check reference).
  - **`c27up` hypothesis glue** (connecting this certificate to the `6+6` tree reduction):
    - `S66p2` / `e17prefix` (`rust66_r10deps_fix`): `k_i < 57/40` (`i <= 3`), `k_4 < 143/100`, giving `rho >= 40/57` and `p >= 50(1+u)/143`.
    - `e23m2` / `e23bound` (`lf66d`, `2,612,967` nodes, min gap `1.6e-6`): `2q/(1+v) > 4/5` on both arms.
    - `c22m0` / `c22low` (`lf66d`, `5,597,845` nodes, min gap `5.7e-10`; plus `c22m3`, `13,495` nodes): `u_2 > 1/10` on each arm.
    - `e25m2` / `e25third` (`lf66d`, `3,350,359` nodes, min gap `1.0e-6`; plus `e25m3`, `23,331` nodes): `cot theta_2 >= 1.2 => r_3 > 0.8 G_3(u_3)`.
  - **Early-ball reconciliation:** The outer-cosine checks (`corners.py`, `ordered.py`, `verify.py` and `CORNERS.md`, `LOW.md`, `ORDERED.md`) hold under the weaker diameter `1.4` ball (`0.7*(||Y||-1)`). The middle-cosine shear checks (`shear.rs`/`shear.js`, `GENERAL.md`, `SHEAR.md`) require the tighter diameter `1.175` ball (`0.5875*(||Y||-1)`). For the combined `6+6` theorem, the binding assumption is `1.175`, which strictly implies `1.4`.
- **Conditional `5+7` / `4+8` transfers:** Modes `free`, `prefix`, `opposed`, `span`, `join`, and `pair` (and `5`/`4` `main`/`angles`) are **conditional** on their stated radius and predecessor hypotheses. They do **not** replace `c28extra` or `S48k`, which remain on the verified Rust proofs (blocked by depth-3/4 `q <= G_2(v)` cap failures witnessed in `limits.py` `cap`, predecessor-cone mismatch at `S_1`/`S_2` witnessed in `limits.py` `4 8 cone`, and residual `(u, v, gamma)` regions).

## Complete replay

From this directory use Python 3.9+ (`python3 -IBS`, pure stdlib, zero floats)
and `rustc` (compiled to `/tmp/sta_build/shear_rs` with `-O -C overflow-checks=yes`;
leave zero binaries or `target/` directories inside the repository).

```sh
set -e
sha256sum -c SHA256SUMS
mkdir -p /tmp/sta_build
rustc --edition 2021 -O -C overflow-checks=yes shear.rs -o /tmp/sta_build/shear_rs

# Primary 6+6 (c27up) replay
python3 -IBS corners.py
/tmp/sta_build/shear_rs 6 | diff -u shear.log -
/tmp/sta_build/shear_rs 6 angles | diff -u angles66.log -

# Conditional 5+7 / 4+8 replays
/tmp/sta_build/shear_rs 5 | diff -u shear57.log -
/tmp/sta_build/shear_rs 5 angles | diff -u angles57.log -
/tmp/sta_build/shear_rs 4 | diff -u shear48.log -
/tmp/sta_build/shear_rs 4 angles | diff -u angles48.log -
/tmp/sta_build/shear_rs 5 free
/tmp/sta_build/shear_rs 4 free
/tmp/sta_build/shear_rs 5 prefix
/tmp/sta_build/shear_rs 4 prefix
/tmp/sta_build/shear_rs 5 opposed
/tmp/sta_build/shear_rs 4 opposed
/tmp/sta_build/shear_rs 5 span
/tmp/sta_build/shear_rs 4 span
/tmp/sta_build/shear_rs 5 join
/tmp/sta_build/shear_rs 4 join
/tmp/sta_build/shear_rs 5 pair
/tmp/sta_build/shear_rs 4 pair

# Supporting pure-stdlib rational checks
python3 -IBS verify.py
python3 -IBS ordered.py
python3 -IBS transfer.py
python3 -IBS limits.py
```

Legacy JavaScript reference (NOT in the `E` trust base): `node shear.js 6` and
`node shear.js 6 angles` produce identical output to `shear.rs` (with the same
raw-width positivity guard inside `raw(s, x)`).

## Checklist for the combined result

Use the centred setting below and the following inputs.

* Two steps remain after A and four after B. Actual radii are $p,q$,
  axial cosines $u,v$. The transverse dot product is $\gamma$.
* $-1\le u\le1$, $.10\le v\le.80$, $-1\le\gamma\le-.80$.
  Assume $143p\ge50(1+u)$ and $.8\le 2q/(1+v)\le1$.
* All pre-pivot rows satisfy $\|z\|^2\le1.175\,z\cdot e$ (the outer-cosine
  Python checks hold under the weaker diameter $1.4$ ball; $1.175$ is binding).
  The A predecessor has depth at most three and cosine at least .7926.
  The B predecessor satisfies $\|z\|^2\le z\cdot e$.
  In the 6+6 application this last property follows at depth one.
* The input section inequality and the prefix reductions need separate
  verification. No strict links or particular axial winner are required.

| Closed A cosine range | Proof | Replay |
|---|---|---|
| $[-1,0]$ | [Predecessor projection](LOW.md) | `python -B corners.py` |
| $[0,.65]$ | [Sheared section](SHEAR.md) | `node shear.js` |
| $[.65,1]$ | [Convex radius bounds](CORNERS.md) | `python -B corners.py` |

The proof includes $v=.7926$, both sides of $\gamma=-.98$, and the
antiparallel case. For the 5+7 and 4+8 depths below the result holds
under the same inputs. The extra unit B ball is removed in GENERAL. The B radius interval still needs justification for longer prefixes. Do not mark those trees
closed on the strength of this table.

The original seven-ray example and the ordered refinement below are
additional checks. Their runs are not dependencies of the table above.

## Original restricted example

**Partial theorem, independent of any running search.** This note excludes one
closed family of two-arm configurations for each of 6+6, 5+7 and 4+8.
It does not exclude an entire tree. It uses no external result log or archive.
Run `python -B verify.py` here with ordinary Python 3.9+ and no optimisation.
All certificate comparisons use rational arithmetic. Decimals below denote
exact rationals.

## Setting and inputs

Write $P$ for the polar hull of the poles, $K=P^\circ$ for the physical
body, and $h(Y)=\max_{q\in P}q\cdot Y$. Assume a bounded full-dimensional
body with volume centroid zero, a unit root $e$, and two arms of nonzero
poles starting there. The comparison condition for consecutive poles
$x,q$ is $q\cdot x\ge\|q\|^2$. No genericity or strict links are needed.

Two centroid consequences are used. The Minkowski–Radon bound gives
$-e/3\in P$, hence $h(-e)\ge1/3$. The central-section inequality
([local derivation, Lemma 5.2](../centring_ineq/README.md)) gives
$N=12\int_{K\cap E} x_-^2\le 8M$, $M=12\int_{K\cap E} x_+^2$ for any
plane $E$ through zero and linear coordinate $x$ in that plane.
Here $x_\pm=\max(\pm x,0)$. These are mathematical inputs, not proved
by the script. See also [the two-pivot kernel](../lf66c/README.md).

For a pivot $rn$ with unit $n$ and $m$ remaining steps, set
$$
U_{m+1}(Y)=r\|Y\|\cos^{m+1}\left(\frac{\arccos(n\cdot Y/\|Y\|)}{m+1}\right)
$$
and set $U_k(0)=0$. This bounds every pole from that pivot onwards.
For a positive dot product, each step contracts length by at least the
cosine rule $\|q\|\le\|x\|\cos\angle(x,q)$. Include the final angle to
$Y$, pad with zero angles, use the spherical triangle inequality and
concavity of log cosine. Nonpositive dot products are immediate for
$k\ge2$. The analogous bound for one fewer step excludes the last pole.

## Shared support with axial conditioning

Let $q$ be a terminal pole and $U$ its bound. Suppose all other poles
have support at most $B(Y)$ and $B(-e)<1/3$. The same $q$ must realise
$h(-e)$, so $q\cdot e\le-1/3$. For every $\lambda\ge0$,
$$
q\cdot Y\le U(Y-\lambda e)-\lambda/3.
$$
In particular any selected nonnegative shift is valid, including zero.

For any nonnegative weights $w_i$ and rays $Y_i$ the following bound holds:
$$
\sum_i w_i h(Y_i)\le
\max_{S\subseteq I}\left[
 \sum_{i\notin S}w_i B(Y_i)+
 \inf_{\lambda\ge0}\left\{
 U\left(\sum_{i\in S}w_iY_i-\lambda e\right)-\lambda/3
 \right\}\right].
$$
Indeed, take the set $S$ of rays supported by $q$ (assign ties either
way), collect their linear functionals **before** taking support, then
apply the shifted inequality. If the axial winner is not unique, one
may branch over all possible witnesses and condition only the selected
witness. A nonterminal witness requires retaining every later pole among
its competitors. Without conditioning use only zero shifts.

## Uniform exclusion on a closed parameter range

Take unit $a,b\perp e$, $\gamma=a\cdot b$, with pivots
$A=p(ue+\sqrt{1-u^2}a)$ and $B=q_0(ve+\sqrt{1-v^2}b)$.
The letter $B$ here denotes a pivot, not the competitor bound above.

| Split | Depth of A | Depth of B | Remaining steps |
|---|---:|---:|---:|
| 6+6 | 4 | 2 | 2 and 4 |
| 5+7 | 3 | 3 | 2 and 4 |
| 4+8 | 2 | 4 | 2 and 4 |

Depth counts edges from the root. Assume
$$
.70\le u\le.80,\quad .63\le p\le.93,\quad
.22\le v\le.25,\quad .49\le q_0\le.50,\quad -1\le\gamma\le-.80.
$$
Assume also every pole $z$ before its respective pivot (including the
root) satisfies $\|z\|^2\le1.4\,z\cdot e$. This last condition is explicit.
It is not inferred from the arm lengths. The smaller early ball of
diameter 1.175 in the 6+6 upper-end test suffices. No claim is made that
these ranges contain the last open search boxes.

**Theorem.** Under these assumptions $K$ cannot have volume centroid zero.

### Positive half of the section

In $E=\operatorname{span}(e,a)$ use coordinates $(x,y)$ along $(e,a)$.
On $0\le x\le1$ the two pivot half-planes bound the width by
$$
\frac{1/p-ux}{\sqrt{1-u^2}}+
\frac{1/q_0-vx}{(-\gamma)\sqrt{1-v^2}}.
$$
Multiply by $12x^2$ and integrate. The root rules out $x>1$. Thus
$$
8M\le8\left(\frac{4/.63-3(.70)}{.60}
+\frac{4/.49-3(.22)}{.80(.968)}\right)<134.2.
$$

### Negative half and the shared pair

For $Y=xe+ya$, $x<0$, bound every competitor of the B tip by the
maximum of $.7(x+\|Y\|)$, $U_3^A(Y)$ and $U_4^B(Y)$. This uses the early
diameter ball and the remaining step counts. The tip uses $U_5^B$.
The competitor maximum at $-e$ is strictly below $1/3$. Therefore the B
tip is forced. For $Y_s=-e+sa$ use the following upper bounds $h_s$ on
$h(Y_s)$, taking the displayed shift only for the tip.

| $s$ | $-3$ | $-1$ | $-1/2$ | $0$ | $1/2$ | $1$ | $2$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| shift | 3 | 1.4 | .2 | 0 | 0 | 0 | 0 |
| $h_s$ | 1.524 | .623 | .467 | .361 | .552 | .860 | 1.599 |

Since the tip supports $Y_0$, it either also supports $Y_{-1/2}$ or
a competitor does. The first case is bounded by $U_5^B(-2e-a/2)$,
the second by the competitor bound at $Y_{-1/2}$ plus $.361$.
Both are strictly below $.809$. Consequently the nonnegative losses
$d_s=h_s-h(Y_s)$ satisfy $d_{-1/2}+d_0\ge .019$.

For the rational checks, upper-bound $n_A\cdot Y$ by $.70x+cy$
using $c=.715$ for $y\ge0$ and $.60$ otherwise. For $n_B$ use
$.22x-cy$ with $c=.80(.968)$ for $y\ge0$ and $.976$ otherwise.
The verifier encloses lengths by integer square roots and finds a rational
upper bound on the cosine by testing the Chebyshev polynomial on its
increasing branch $[\cos(\pi/k),1]$. This avoids angle rounding.

### Converting losses to a strict moment gain

Put $l_s=1/h_s$. The actual radius along $Y_s$ is at least
$l_s+l_s^2d_s$ by the reciprocal identity. Consecutive rays form disjoint
triangle interiors with the origin, inside the section by convexity.
Their scaled negative moment at the baseline radii is
$$
F(l)=\sum_{s<t\ {\rm consecutive}}(t-s)l_sl_t(l_s^2+l_sl_t+l_t^2).
$$
The formula follows by integrating $12x^2$ on each triangle. Its
coefficients are nonnegative, so expanding in the nonnegative radial
increments and dropping terms of degree at least two gives
$$
N\ge F(l)+\sum_s c_sd_s,\qquad c_s=l_s^2\partial_{l_s}F(l).
$$
The script checks $F(l)>129.6$ and both relevant coefficients exceed
296. Hence $N>129.6+296(.019)=135.224>134.2>8M$, a contradiction.
All boundaries are included. This proof uses seven rays and no box
subdivision. The certificate is sufficient, with no assertion of optimality.

## What remains

This is one common sufficient condition, not an exhaustive reduction.
Other pivots, wider angles, missing early-ball bounds and alternate axial
winners still need treatment. A full tree proof would require an audited
cover or new inequalities outside this region. The same argument permits
other remaining step counts by changing the cosine powers and rechecking
every constant. No timing or novelty claim is made.

## Nonempty examples and the limit of axial tests

[Three exact comparison configurations](LIMITS.md) satisfy the pivot
hypotheses and even strict reflected-third containment. Each violates the
section inequality. Run `python -B limits.py` to verify them.

## Extension to either axial witness

[Ordered terminal intervals](ORDERED.md) enlarge the ranges for every
split and remove the forced-winner assumption. Run `python -B ordered.py`.

[Convex radius elimination](CORNERS.md) covers the full second-pivot
range for the upper part of the 6+6 test. Run `python -B corners.py`.

[Nonpositive A cosine](LOW.md) uses the immediate predecessor to cover
the opposite end of the fourth / second pivot range, also in `corners.py`.


## Rounding audit and negative controls

In the side test, multiply both slope endpoints by both transverse
coefficient endpoints before taking the upper bound. In particular
the interval [-3496133,-3496132] with coefficient -799000 has scaled
upper product 2793411. The guard on the sheared cut uses the minimum
sine over the original cosine interval, including its negative end.
The negative surrogate domain and its slack inequality are checked
in the verifier. Tilted fan factors subtract upper products.

Run these separately from the success commands (every control must exit 1):

```sh
# Audited Rust prover negative controls (all must exit 1)
/tmp/sta_build/shear_rs --control          # factor 8 -> 30
/tmp/sta_build/shear_rs --control-radius   # rho_min 0.80 -> 0.50
/tmp/sta_build/shear_rs --control-W        # W (-gamma_max) 0.80 -> 0.50
/tmp/sta_build/shear_rs --control-no-cap   # drop cap(A) -> 1.0
/tmp/sta_build/shear_rs --control-rho070   # rho_min 0.80 -> 0.70
/tmp/sta_build/shear_rs --control-k1       # cone slope k 1.2998 -> 1.0
/tmp/sta_build/shear_rs --control-pmin     # p_min 50/143 -> 0.20
/tmp/sta_build/shear_rs --control-ball     # early ball 1.175 -> 1.40
/tmp/sta_build/shear_rs --control-gap0     # the weak convention: reject gap=0 tie

# Pure-stdlib Python verifier negative controls (all must exit 1)
python3 -IBS corners.py --control
python3 -IBS corners.py --control-geom
python3 -IBS verify.py --control
python3 -IBS ordered.py --control
python3 -IBS transfer.py --control
python3 -IBS limits.py --control
```

Legacy JS controls: `node shear.js --control` and `node shear.js --control-radius`
produce the same diagnostics (`UNRESOLVED 30M` and `UNRESOLVED rho_min=0.50`
with gap −3704273 at scale one million).

Each control tests failure of the certificate on that mutated hypothesis or
boundary tie without asserting feasibility.

For the additional conditional regions see [FREE](FREE.md), [PREFIX](PREFIX.md),
[TRANSFER](TRANSFER.md), [OPPOSED](OPPOSED.md), [SPAN](SPAN.md), [JOIN](JOIN.md),
and [PAIR](PAIR.md) for their separate assumptions and replay lines.
