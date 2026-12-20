# Completing the transverse angle range

**Result.** In the [common theorem](GENERAL.md), replace
$-1\le\gamma\le-.8$ by $-1\le\gamma\le1$. All other hypotheses
are unchanged. This note proves the additional range. It requires
neither old angular logs nor outputs from another prover.

## Closed cover

In the table 'side' uses the meridian of B and 'shear' uses the
[sheared section](SHEAR.md) with the changes below. For $u\le-.45$
the prefix argument in [LOW.md](LOW.md) is independent of angle.

| A cosine $u$ | Shear range of $\gamma$ | Side range of $\gamma$ |
|---|---|---|
| $[-.45,-.05]$ | none | $[-.8,1]$ |
| $[-.05,0]$ | $[-.8,-.5]$ | $[-.5,1]$ |
| $[0,.85]$ | $[-.8,0]$ | $[0,1]$ |
| $[.85,1]$ | none | $[-.8,1]$ |

All joins are closed. For $u=1$ the A transverse direction is arbitrary.
The meridian proof needs no transverse basis for the pair, so it also
handles $\gamma=1$.

## Side test

Take physical coordinates along $e,b$, and $F=x+\tau y$. Keep only
the root and B pivot for the upper bound on the positive half moment.
For $v\in[v_0,V]$ and $W\le\sqrt{1-V^2}$, a positive tilt with
$\tau V<W$ gives the bound from [CORNERS.md](CORNERS.md):
$$
 8M\le 8\frac{(1+\tau(1/q-v_0)/W)^4}{\tau(1-\tau V/W)}.
$$
It is convex in $q$. Use the upper cap for $p$ throughout since $M$
does not use A and increasing A's scale cannot decrease the upper
envelope of the positive support. More precisely the root and other
poles stay fixed, the A tail support scales, and a nonpositive A
contribution cannot dominate the strictly positive true support.

The A component on $b$ is $\gamma\sqrt{1-u^2}$. Enclose the sine by
its extremal values on the interval, accounting for a crossing of zero,
and use signed interval multiplication. The B component is
$\sqrt{1-v^2}$. Use the 22 ordered rays $(-1,y_i)$, dropping every
edge with either $1-\tau y_i<0$. The moment and its two derivatives
are as in CORNERS.md with determinant $y_{i+1}-y_i$.
Every tilt and slope used makes $\tau y_i$ exact on the integer grid.
Use one common tilt and common tangent at both B radius endpoints.
The two ordered credits may be omitted if already strictly above the
required bound. The A cap and lower prefix inequality also permit
rejecting an empty cell before any support tests.

## Shear test

Here $t=(1+\gamma)/2$ can reach $.5$, so $c\ge1/\sqrt2$.
The [predecessor argument](SHEAR.md) uses only $t<1$ and its explicit
cut check. For the raw integral use a lower endpoint of $t$, weakened
to at most .30 for the arm whose upper cosine exceeds .8. The resulting
raw width majorant stays positive through $x=1$. Indeed for cosine
at most .8 and radius at most .95 the minimum of
$(1/r-d)/\sqrt{1-d^2}$ is at $r=.95,d=.8$, greater than .4.
For the uppermost A band the bounds $r\le .9625,d\le .85$ give
a minimum greater than .24. These lower estimates follow by differentiating
at the maximum radius. The actual B radius never exceeds .9.
Only the raw integral uses this weakened lower endpoint, not the cone.

One extra argument is needed when $-.05\le u\le0$, $.1\le t\le .25$.
For A retain the negative cosines for the raw width and the negative
moment. In the **cone bound only** use upper cosine zero, upper sine
strictly above one, and a reduced $k'=1.21$ instead of $k=1.2998$.
The sine is at least $\sqrt{1-.05^2}$, so $w/p-\beta x$ is positive.
Write $L=x-u/p$, $J=w/p-\beta x$. Beyond the rounded cut,
$k'L>\sqrt{t/(1-t)}J$ by the same strict upper-sine argument.
The issue is whether the actual raw cap can pass the far end of the
excluded interval when $u<0$. The actual radical satisfies
$$
 c\sqrt{k^2L^2-tJ^2}
 \ge c\sqrt{(k')^2L^2-tJ^2}+c(k-k')L
 > tJ+|u|L/w .
$$
The first step follows by rationalisation or by differentiating in
$k$. For the last step use $c\ge\sqrt{.75}$ and
$\sqrt{.75}(.0898)>.05/\sqrt{1-.05^2}$. The right side is precisely
the raw cap minus the centre. Thus the upper branch is impossible.
Replacing $u$ by zero, $k$ by $k'$ and $w$ by its upper enclosure
only enlarges the lower-end bound. Its convex radius proof uses the
surrogate cosine zero throughout. These substitutions are not made
for the ordinary nonnegative A range.

## Replay and counts

Run the additional cases with Node.js, using the number of edges of
the shorter arm as selector. Logs list method, angle parameter(s),
lower and upper $u$, nodes, leaves, empty leaves and minimum gap bound.
The side method prints the lower $\gamma$ with upper endpoint 1 implicit.
The shear method prints the two endpoints of $t$. Quantities other than
counts are in millionths. The counts below cover just the additional
angle range.

| Command | Log | Nodes | Leaves | Empty | Least gap bound |
|---|---|---:|---:|---:|---:|
| `node shear.js 6 angles` | [6+6](angles66.log) | 123,952 | 61,983 | 478 | .000002 |
| `node shear.js 5 angles` | [5+7](angles57.log) | 124,930 | 62,472 | 679 | .000031 |
| `node shear.js 4 angles` | [4+8](angles48.log) | 66,394 | 33,204 | 91 | .000019 |

Each row comprises four side roots and ten shear roots, so
nodes + 14 = twice leaves. There are no unresolved leaves.
The small margins are lower bounds from deliberately coarse arithmetic,
not estimates of the minimum physical gap.
