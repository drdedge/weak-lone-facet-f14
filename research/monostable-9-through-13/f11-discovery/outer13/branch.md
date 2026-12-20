# Arbitrary extra leaves at the old root

Use the hypotheses and notation of [the two-radius proof](README.md).

**Theorem.** Family 1 with one advance remains impossible if the
old root $b$ has arbitrarily many additional children that are
leaves. Thus it suffices that all paths of length at least two start
through one child $r$ and that below $r$ the conditions of family 1
hold with zero further advances.

## The first turn forces three simultaneous bounds

Temporarily normalize $|b|=1$ and write $r=n u$ with $|u|=1$ and
$g=\angle(b,u)$. We claim
$$
 n\ge\max\{20/33,\ 4(1-\cos g),\ 5\sin g/4\}.
$$
The edge gives $n\le\cos g$ and $g<\pi/2$. The old height is at
most seven, so at most six edges remain below $r$. The only exterior
rows are $b$ and some of its children. They score nonpositively on
$-b$, so the stem test applies with seven factors below the anchor
including the final projection, and two factors outside. In
particular $1/n\le3 C_7(\pi-g)$.

For $g\le.9$ use also the direction $-u/\cos g$. Every exterior row
lies in the ball of diameter $[0,b]$. Its score is at most
$(\sec g-1)/2<1/3$ because $\cos(.9)>.6$. The point $-b/3$ has
score $1/3$, so some row in the anchor group reaches at least this
value. Its projection is bounded by $n C_7(\pi)/\cos g$. Hence
$1/n\le 3 C_7(\pi)/\cos g$. Up to $.4$ this proves the claim
directly by checking $.4$ since its right hand side is nondecreasing
and the lower bound on $n$ decreases.

On $[.4,2]$ suppose $n$ is no larger than the maximum in the claim,
including the tie for this comparison. Use the stem test on each
closed interval $[a,d]$ with radius cap the minimum of $\cos a$ and
the maximum in the claim evaluated at $d$. For $d\ge1$ use the
trivial upper bound 2 for the sine term instead. Use the second
reciprocal-radius inequality only when $d\le.9$. Ten terminal angle
intervals give a contradiction, by the same triangle and fan
calculation as before. This covers the entire remaining range.

## Why leaves fit

Switch to the new root coordinates and rescale to $|r|=1$. Then
$$
 b_z\ge1,\quad |b|\le1.65,\quad |b|-b_z\le.25,\quad
 |b_\perp|\le.8.
$$
The first bound is the edge and the rest are just the three
inequalities above divided by $n$. The old root and all additional
leaves still lie in the ball of diameter $[0,b]$. Their scores on
$-r$ are at most $.25/2<1/3$, as required for the pivot and last
tests. On the fan ray $w_d=(-\cos d,\sin d)$ with $|d|<\pi/2$
their scores are at most
$$
 (|b|-b_z\cos d+b_e\sin d)/2
 \le (1.65-1.4\cos d+b_e\sin d)/2 .
$$
Indeed the first two terms in the numerator are
$|b|(1-\cos d)+(|b|-b_z)\cos d$. No lower bound of 1.4 on $b_z$
is used.

Take the maximum of this allowance and the ordinary exterior bound
in each test. If $b_e\ge-.3$ replace the last term by
$\max(.8\sin d,-.3\sin d)$. Otherwise use $.8|\sin d|$. In the
latter case the old root itself forces $z-.3x\le1$ when
$z\ge0,x\le0$. Apply the wide correction of the original proof with
$\Delta=1/\lambda-1/(\lambda+.3)$. The code for the common factor
takes the slope to be $3/D$ with $D=10$ here and $D=2$ in the
previous test. In integers the factor is
$1-3T^4m/[u_1^4(DL+3T)]$ in the original notation.
The root change is now valid for both angle cases. All other steps
of family 1 apply without modification.

## Verification and overlap

From here run `python -IBS branch.py FRONTIER GEOMETRY` with the same
two files as [the main census](README.md). This verifies 160 terminal
intervals including empty cases. The original 199-interval calculation
remains separate. No finite leaf count appears in the geometry.

| Facets | Raw | After wider.py | New beyond the main census | Left against both |
|---|---:|---:|---:|---:|
| 12 | 1,935 | 174 | 18 | 246 |
| 13 | 4,921 | 898 | 99 | 1,279 |

These are research counts before any other concurrent tests.
The further cases with a second nonleaf child are open in this
argument. A grandchild of the old root need not lie in the first
blocker ball.
