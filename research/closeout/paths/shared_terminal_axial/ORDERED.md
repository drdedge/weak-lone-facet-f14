# Either arm may supply the axial witness

The hypotheses and notation are those of the [section theorem](README.md),
with the same early ball of diameter 1.4 (strictly weaker than the 1.175
ball required by the combined [shear proof](SHEAR.md)) and with the ranges enlarged to
$$
.60\le u\le.80,\quad .63\le p\le.94,\quad
.18\le v\le.28,\quad .47\le q_0\le.54,\quad -1\le\gamma\le-.80.
$$
The conclusion still holds for **all three splits**. Here $q_0$ is the
actual length, not a radius normalised by an angular bound. This proof
does not require an axial winner at all. It applies if A supplies it, B
supplies it, several poles tie, or an earlier pole supplies it.
The theorem still uses the central-section inequality.

## Bisector plane and positive moment

Use the unit transverse direction $f=(a-b)/\|a-b\|$. Then
$a\cdot f=-b\cdot f=c=\sqrt{(1-\gamma)/2}$. Each pivot gives a width
bound as in the first proof, with its transverse component multiplied
by $c$. In particular
$$
8M\le\frac8c\left(
 \frac{4/p-3u}{\sqrt{1-u^2}}+
 \frac{4/q_0-3v}{\sqrt{1-v^2}}
\right).
$$
For the upper bound take lower endpoint radii, then maximise each term
at the two endpoints of its cosine interval. Its derivative has the
sign of $4d/r-3$, so no interior maximum is missed.

## Ordered winners

On $Y_s=-e+sf$, the support of each individual pole is affine in $s$.
The set on which it attains the maximum is an intersection of closed
half-lines, hence an interval, possibly empty or a single point.
The maximising set includes ties. Restriction to any ordered subsequence
preserves contiguity.

For each ray take the maximum $h_i$ of three safe bounds:

* the early ball and the preterminal bounds $U_2^A,U_4^B$ combined,
* the A tip bound $U_3^A$,
* the B tip bound $U_5^B$.

Use the same nonnegative moment coefficients $c_i$ and losses
$d_i=h_i-h(Y_i)$ as in the first proof. Fix a tip $T$ and let $b_i$
be the maximum of the two other bounds. Retain only indices where
$h_i>b_i$ and the downward-rounded weight $0<w_i\le c_i$ is positive.
Call this ordered subsequence $I_T$. The two subsequences are disjoint.

Let $J$ be the interval of retained indices at which the actual tip
attains the maximum. Outside $J$, use the competitor bound. Inside it,
collect the linear functionals before applying the tip bound. This proves
$$
\sum_{i\in I_T}c_i d_i\ \ge\
\sum_{i\in I_T}w_i(h_i-b_i)
-\max_{J\text{ interval in }I_T}
 \left[U_T\left(\sum_{i\in J}w_iY_i\right)
 -\sum_{i\in J}w_ib_i\right].
$$
Include the empty interval with value zero. The right side may safely
be replaced by zero if negative. Summing the two nonnegative credits
cannot double count any loss. This requires only quadratically many
intervals per arm. If a tip is known to be the axial supplier the shifted
bound in the original note is also valid on the combined vector.

## Arithmetic and audit

Run `python -B ordered.py`. The script uses 18 rays, three closed radius
intervals and exact integer and rational comparisons. For the cosine
bounds it encloses the increasing Chebyshev branch from above. Its
initial lower search point may lie slightly above the root. The upper
endpoint remains a valid upper bound throughout. The preterminal case
$k=2$ uses the exact half-angle identity. All support upper bounds are
rounded upwards and the loss weights downwards.

| A radius | Certified lower bound on $N-8M$ |
|---|---:|
| [.63,.75] | 16 |
| [.75,.84] | 10 |
| [.84,.94] | 1 |

In the third interval, dropping either credit prevents this particular
certificate from proving the strict test. The verifier checks this
regression condition. It does not imply necessity for other proofs.
No inference is made about how much of any outstanding computation is
covered by this result.
