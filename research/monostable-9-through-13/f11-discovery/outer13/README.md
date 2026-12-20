# Two radius endpoints and one positive triangle

**Theorem.** Take a bounded full-dimensional convex three-polyhedron
of constant density with volume centroid zero and facet rows
$a_i\cdot X\le1$. Root its rows in a tree in which each child $v$ and
parent $w$ satisfy $|v|^2\le v\cdot w$. Both families below are
impossible. Depth is distance from the indicated root, in edges.

1. Advance the root zero, one or two times, each time through its
   **only child**. Below the resulting root the height is four to six.
   Every path reaching depth four goes through one common depth-two
   vertex. All paths reaching depth six go through one common
   depth-three vertex.
2. In the original tree the height is seven. Paths reaching depth
   three share a depth-two vertex, paths reaching depth four share a
   depth-three vertex and paths reaching depth seven share a
   depth-four vertex.

There is no size, multiplicity, symmetry, shortest-path or genericity
assumption. Ties are included. Advancing the root only changes how
the rows are grouped. The solid, centroid and all facet inequalities
are kept.

The inspiration is the single-anchor section method of
[MoistGavin-1, PR 273321](../section/TRANSFER.md). Here a positive
triangle replaces the positive-side sector calculation. A
Brunn–Minkowski argument removes subdivision in the radius, including
the cap parameter of the parent. Accounting for a wide exterior
projection on **both** sides of the section permits the root changes.
A separate depth-seven comparison accepts unrestricted multiplicities
at all seven levels. The proof uses no public subdivision data or
classifier, no facet prices, and no projection cap on individual masses.

## Two centroid facts and one chain estimate

Normalize the current root $r$ to length one by common scaling. For
any facet row $v$, the point $-v/3$ belongs to the convex hull of the
rows. Indeed the nonnegative slack $1-v\cdot X$ has volume mean one
and maximum at most four. Contraction toward a maximizer of value $M$
gives volume fraction at least $(1-t/M)^3$ above $t$ and integration
gives $1\ge M/4$. Thus $-v/3$ evaluates to at most one on the solid,
which proves the assertion by polarity. In particular some row
projects at least $1/3$ along $-r$.

On a central plane with linear height $H$, let $I_\pm$ be the
integrals of $(\pm H)_+^2$ over the section. The
[opposite half-moment lemma](../section/README.md) gives
$I_-\le8I_+$. We use orthonormal coordinates on each plane.

Write $C_k(D)=\cos^k(D/k)$ for $k\ge2$, $0\le D\le\pi$.
The projection onto a unit vector $w$ of any row at most $k-1$ edges
below $v$ is at most $|v|C_k(D)$ if $D$ is a lower bound for the
angle from $v$ to $w$. For a positive projection multiply the cosines
of the successive edge angles and the final projection angle, using
the edge inequalities. These angles are acute or zero, their sum is
at least $D$, and we can pad with zeros before applying concavity of
log cosine. Nonpositive projections already satisfy the bound.
Omitting the last projection proves the analogous norm bound after
$k$ edges. In particular lengths do not increase. A depth-two row
of inclination $g$ from $r$ has norm at most $(1+\cos g)/2$.

## Common section test

Let the anchor be $n u$ with $|u|=1$ and $u=r\cos g+e\sin g$,
where $0<g<\pi$ and $e$ is a transverse unit vector. Use coordinates
$(z,x)$ in the plane of $r,e$, and write $s=\sin g$, $c=\cos g$,
$y=1/n$. Group the anchor and its descendants together, with at most
$k-1$ edges below it. Suppose every other row projects below $1/3$
along $-r$. Then
$$
 1\le y\le 3 C_k(\pi-g).
$$
For $H=z+\lambda x$, $\lambda>0$, $1-\lambda\cot g>0$, the positive
half is contained in the triangle
$$
 H\ge0,\quad z\le1,\quad cz+sx\le y .
$$
Its moment is
$$
 12 I_+\le Q(y,g)=
 \frac{(1+\lambda(y-c)/s)^4}{\lambda(1-\lambda\cot g)} .
$$
Indeed take distances in the affine coordinates $1-z,y-cz-sx$.
The Jacobian for area is $1/s$ and the height drops from its maximum
with coefficients $1-\lambda\cot g,\lambda/s$. Integrating its square
on that right triangle gives the formula.

Work on a closed angle interval $[a,b]$. Enclose $y$ by $y_0,y_1$
using the reciprocal of an upper bound on $n$ and the preceding
upper bound at $b$. Choose the same $\lambda$ for both endpoints.
A uniform upper bound is
$$
 U(y)=\frac{[1+\lambda\max_{g=a,b}(y-\cos g)/\sin g]^4}
 {\lambda(1-\lambda\cot a)}.
$$
The derivative of the ratio inside the maximum has sign
$1-y\cos g$, so the maximum is at an endpoint. The fourth root of
$U$ is convex and $U$ increases with $y$.

For rays $w_d=(-\cos d,\sin d)$ at $d=.13i$, $-12\le i\le12$,
let $A_d$ bound projections of all other rows along $w_d$. For
the anchor group divided by $n$ a simultaneous bound is
$$
 B_d=C_k\big(\max(0,\pi-\max(|a+d|,|b+d|))\big).
$$
Indeed $w_d\cdot u=-\cos(g+d)$. At each radius endpoint $y_j$ use
$r_d=\min(1/A_d,y_j/B_d)$, rounded down. Keep vertices $r_d w_d$
with certified negative height. Take the convex hull $P_j$ of these
vertices and zero. For consecutive retained grid indices the
triangle with zero contributes
$$
 r_d r_{d'}\sin(.13)(h_d^2+h_d h_{d'}+h_{d'}^2)
$$
to twelve times the negative moment, with $h_d=-r_d H(w_d)$.
This follows by integrating the squared affine function on a
triangle. These triangles have disjoint interiors. Skipping any
uncertain ray and its two incident triangles is safe.

**Why two radii suffice.** For the actual configuration fix all
other rows and divide the anchor group by its actual norm $n$.
Every point of $P_j$ evaluates to at most one on the other rows and
at most $y_j$ on the divided group. If $y=(1-t)y_0+ty_1$, the
Minkowski combination $(1-t)P_0+tP_1$ therefore lies in the true
negative half-section. No endpoint configuration need exist.
Lift each polygon by adjoining two coordinates both running from
zero to $-H$. These convex sets have four-volume equal to the
negative moment. Their Minkowski combination lies in the lift of
the true negative half-section by linearity of $H$.
Brunn–Minkowski in dimension four gives a lower bound on
$(12I_-)^{1/4}$ by interpolating the fourth roots of the two
certified sums. Thus strict endpoint comparisons against $8U(y_j)$
contradict the half-moment lemma throughout the interval. This also
works with a common positive factor multiplying both upper bounds.

## The five tests

The table specifies the lower angle limit, number $k$ of factors,
upper norm bound, and ordinary exterior bound $A$ evaluated at
$D=\pi-|d|$. The last two tests also allow the old roots described
below. All upper angle limits are 2 radians.

| Test | Lower angle | $k$ | Norm bound | $A$ |
|---|---:|---:|---|---|
| stem | .93 | 7 | $(1+\cos g)/2$ | $C_2(D)$ |
| outer | .50 | 6 | $(1+\cos g)/2$ | $C_3(D)$ |
| middle | .28 | 5 | $N(g)$ | $C_4(D)$ |
| pivot | .28 | 5 | $(1+\cos g)/2$ | $C_4(D)$ |
| last | .28 | 4 | $\cos(g-.28)$ | $C_4(D-.28)$ |

Here $N(g)=\cos^3(g/3)$ up to $.75$ and
$N(g)=\cos^2(.25)\cos(g-.5)$ thereafter. The two expressions agree
at $.75$. All caps decrease, so use the left endpoint. Nonpositive
caps discard the interval. The bound $C_4(\pi-.28)<1/3$ is used on
the axis. An anchor must have $n\ge1/3$ when its group supplies this
axis. For $g\ge2$ the two-edge cap is below $1/3$, the last cap is
negative, and even $\cos(2-.5)<1/3$ for the middle cap.

### Advancing the root and controlling the old rows

For two advances let the initial chain be $b,q,r$. First normalize
$b$ to unit length and use the stem test at anchor $r$. The old
height is at most eight and the only other labels outside the group
are $b,q$, of depth at most one. This proves $\angle(b,r)<.93$.

Now normalize $r$ to length one. In both the one- and two-advance
cases its immediate predecessor $q$ has $q\cdot r\ge1$. For just
one advance, choose $v$ along the transverse part of $q$, if nonzero.
Test $-q/3$ in direction $-r-v$. The projection is at least
$(1+|q_\perp|)/3$. The row $q$ scores negatively, and the remaining
rows score at most $\sqrt2 C_7(3\pi/4)<1$. Hence $|q_\perp|<2$.

For two advances use $-b/3$ in direction $-b/|b|$. Both $b,q$ score
negatively, so $|q|\le|b|\le3C_7(\pi-.93)<\sqrt5$. Thus
$|q_\perp|<2$. Also $b_z>0$ and
$|b_\perp|\le b_z\tan(.93)<1.5 b_z$. If $b_z\ge1$ then
$|b_\perp|<2$ by its norm bound. In all cases the old rows score
negatively on $-r$.

On our negative rays, rows with axial component at least one
contribute at most $-\cos d+2|\sin d|$. A row with $0<b_z<1$
contributes at most $\max(0,-\cos d+1.5|\sin d|)$.
If no old row has $e$-component below $-1.5$, increase $A$ only
to the maximum of its table value and
$-\cos d+\max(2\sin d,-1.5\sin d)$. Otherwise use
$-\cos d+2|\sin d|$ in that maximum and apply the following correction.

In the latter case the offending row has axial component at least
one. For $x\le0$ in the positive triangle we have $z\ge0$ and
$cz+sx\le y$ automatically. Indeed $z\le1$, $y\ge1$. The offending
row requires $z-1.5x\le1$. Replacing $z\le1$ by this inequality in
this portion reduces twelve times the positive integral by
$$
 \Delta=1/\lambda-1/(\lambda+1.5),
$$
by integrating at fixed $x$ from $H=0$ to the line. Thus
$12I_+\le U(y)-\Delta\le (1-\Delta/U(y_1))U(y)$.
The code uses this common positive factor in the wide case.
The adjustment is essential to this estimate. An upper support
allowance for old rows on the negative side alone discards information
available on the positive side.

### Applying the tests

For family 1 choose the common depth-two vertex $p$. If its angle is
at least $.28$, the pivot test applies. Otherwise all rows outside
the depth-six paths' common depth-three vertex and its descendants
have either depth at most three or lie at distance at most three
below $p$, apart from the old roots. Hence their ordinary bound is
$C_4(D-.28)$ by the triangle inequality, also valid at $D=\pi$.
If there are no depth-six paths this already contradicts the axis.
Otherwise take their common depth-three vertex for the last test.
It must have angle above $.28$, or its whole group also scores below
$1/3$ on the axis. Its norm is at most $\cos(g-.28)$ by the edge
from $p$. This proves family 1.

For family 2 call the indicated common vertices $p,b,v$ in depth
order. The outer test at $p$ forces its angle $x<.5$, since the
outside depth is at most two. The middle test at $b$ then forces its
angle $g<.28$, since outside depth is at most three. To verify its
norm bound, use the three-edge estimate for $g\le.75$. Otherwise
$|b|\le\cos^2(x/2)\cos(g-x)$. Feasibility requires $g-x<\pi/2$.
The log derivative in $x$ is $-\tan(x/2)+\tan(g-x)\ge0$ up to
$.5$, so take $x=.5$. Finally, outside the group at $v$, every row
has depth at most three or lies at distance at most three below $b$.
As before the axis forces the angle of $v$ above $.28$ and its edge
from $b$ provides the last norm bound. The last test finishes.

## Replay and coverage

Run `python -IBS triangle.py`. It checks the seven combinations of
tests and old-row cases with 11, 17, 37, 84, 21, 19 and 10 terminal
intervals respectively. The 199 intervals include empty boxes.
There is no radius grid. The reader bisects closed intervals at the
integer midpoint in units $1/T$, $T=10^9$. A box is accepted only by
an impossible cap or radius interval, or strict inequalities at
both endpoints. The positive integer slope numerator is a heuristic
using the cap and the sine at the interval midpoint. Only the checked
signs and inequalities matter. Weak edge ties and boundaries of
neighboring boxes are covered.

The code encloses $T\pi$ between consecutive integers using the
alternating arctangent series in Machin's identity. For arguments
between 0 and 2 it sums the cosine through degree 20 and sine through
degree 21 with every scaled term rounded upward. The alternating
remainders are less than one scaled unit and have negative sign.
Subtracting 12 gives lower bounds, and oddness gives sine for negative
angles. All cosine arguments in the chain bounds are rounded down
before raising to powers. The lower bound for $1-\lambda\cot a$
uses an upper cotangent with the denominator chosen by the numerator
sign. The endpoint numerators in $U$ are rounded up, with $y\ge1$.
Writing $L,m,u$ for the scaled slope, lower denominator factor and
upper fourth-root numerator, the upper triangle estimate is
$u^4/(L m T^2)$. In the wide case its multiplier uses this upper
estimate at $y_1$ in place of $U(y_1)$, which can only weaken the
subtraction. The fan sum before multiplication by the scaled sine
of $.13$ is in units $1/T^4$. Cross multiplication yields the
integer comparison in [triangle.py](triangle.py).

For the canonical census run
`python -IBS census.py FRONTIER GEOMETRY` with the two files in the
[research instructions](../README.md). It reuses the pinned
[wider.py](../wider.py) comparison. A common prefix is an equality
of actual label tuples. At each advance remove the unique first
label from all nonempty paths. The first matching number of advances
gets credit, then family 2 is tested on the original paths.

| Facets | Raw | Within post-162 | After wider.py | New here | Remaining against that baseline |
|---|---:|---:|---:|---:|---:|
| 12 | 3,648 | 366 | 614 | 350 | 264 |
| 13 | 9,227 | 2,355 | 3,383 | 2,005 | 1,378 |

| First applicable case | F12 new | F13 new |
|---|---:|---:|
| Direct | 94 | 885 |
| One advance | 44 | 394 |
| Two advances | 66 | 237 |
| Height seven, separate test | 146 | 489 |

These are whole-tree research exclusions relative to the stated
baseline. Other simultaneous investigations may overlap. The shape
reader does not reprove the older ledger. No production code changes
are needed. The [external routing counts](../section/TRANSFER.md)
are a separate diagnostic. Neither external classifier output nor
a claimed F12 closure is used here.

The remaining cases include trees with two independent deep arms.
The one-anchor bound loses accuracy if the residual depth is increased
without further constraints. In particular a free depth-four residual
has axial bound $C_5(\pi)>1/3$, so the anchor radius bound would no
longer follow. A useful extension is to choose shared height slopes
for several independently scaled groups. The same lifting argument
works on a convex polytope of reciprocal radii when the respective
upper fourth roots are convex in those radii.
