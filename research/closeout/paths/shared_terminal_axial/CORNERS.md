# Eliminating continuous pivot radii with convexity

This extends the [ordered proof](ORDERED.md). Use its notation, two and
four steps remaining and the same early diameter 1.4 (strictly weaker than
the 1.175 early ball required by [SHEAR](SHEAR.md) / `shear.rs`). All bounds are closed.
Write $p,q$ for the two actual radii, $u,v$ for the axial cosines.

**Theorem.** The following domain is excluded by the section inequality:
$$
 .65\le u\le1,\quad .10\le v\le.80,\quad -1\le\gamma\le-.80,
 \qquad \frac25(1+v)\le q\le\frac12(1+v).
$$
For $.65\le u\le.93$ impose $50(1+u)/143\le p\le(3+u)/4$.
For $.93\le u\le1$ any $0<p\le1$ suffices, and $\gamma\le0$ suffices.
There is no assumption on the axial supplier. In particular a transverse
direction may be chosen arbitrarily for A at $u=1$.

For comparison with the 6+6 fourth / second pivot test, its B coordinate
is $2q/(1+v)$, so this includes its full [.8,1] range and $v$ through
.7926, on the stated A domain. The lower A prefix inequality is an input
as in [the domain code](../rust66_s66p_tail/src/cov.rs), not proved here.
The upper bound follows for a depth at most four by the chain bound:
with $z=(1+u)/2$, $4G_4(u)=(1+\sqrt z)^2\le 2+2z=3+u$.
The theorem holds unchanged for 5+7 at depths 3,3 and 4+8 at depths 2,4
**when these radius and early-ball conditions hold**. In particular the
formula for a depth-two B radius is not automatic at depth three or four.

## Why the corners suffice

Fix all pole directions and all tail lengths relative to their respective
pivot. Keep early poles fixed. At arbitrary positive $p,q$ the support on
each ray is a maximum of affine functions of $(p,q)$, hence convex.
The virtual corner configurations need not be admissible bodies. Only
the homogeneous *post-pivot* comparisons, early ball and direction ranges
are used to bound their support. In particular we never impose a centroid
condition or a forced axial witness on a virtual corner.

Use $Y_i=(-8,y_i)$ with the 25 ordered integers in the script and linear
functional $F=x+ty$. Drop edges with either $m_i=-F(Y_i)<0$. With $H_i$
an upper bound on all corner supports (take both radii maximal), set
$l_i=1/H_i$. Each retained triangle contributes the baseline
$$
 D_i l_i l_{i+1} (a^2+ab+b^2),\quad
 D_i=8(y_{i+1}-y_i),\quad a=m_i l_i,\quad b=m_{i+1}l_{i+1}.
$$
Let their sum be $N_0$. As in the [first proof](README.md), one has
$$
 N\ge C_0-\sum_i w_i h(Y_i),\qquad
 C_0=N_0+\sum_i w_i H_i,\qquad
 0\le w_i\le l_i^2\partial_{l_i}N_0.
$$
The script rounds each weight down to a multiple of .001. The same
weights and intercept must be used at every corner. If $M^+$ is a convex
upper bound on $M$, then $\sum_i w_i h(Y_i)+8M^+$ is convex in both radii.
Its maximum over a rectangle is bounded by the largest corner value.
At each corner the ordered argument bounds the weighted support sum.
Indeed start with the sum of the weighted individual caps and subtract
the savings on the two disjoint subsequences. Each corner can use its
own winning intervals. The savings themselves need not be convex.

## Two positive-side estimates

For $.65\le u\le.93$ use the bisector meridian and $t=0$.
The [endpoint width bound](ORDERED.md) is a sum of maxima of functions
of the form $a/r-b$ with $a>0$, hence convex. Use closed intervals
of width .05 in $u$ (last .03), .02 in $v$, and cut $p$ at .77.
Enlarge each radius range using the extreme endpoints of the cosine
intervals. There are 420 rectangles with four radius corners each.

For $.93\le u\le1$ work in the plane of $e,b$ with $t>0$. Ignore the
positive-side A cut and enlarge its support bounds using $p=1$.
Since $0\in\operatorname{int}(P)$, every tested ray has $h(Y_i)>0$,
so scaling A from the mark onwards by $1/p\ge1$ cannot decrease
the maximum support and preserves the homogeneous tail comparisons
used by the saving bound.
The remaining constraints are $x\le1$ and
$y\le (1/q-vx)/\sqrt{1-v^2}$. Integrate $12(x+ty)_+^2$ first in $y$
and then in $x$. For $v\in[v_0,V]$ with $D\le\sqrt{1-V^2}$ positive,
$tV<D$, this gives
$$
 M\le \frac{(1+t(1/q-v)/\sqrt{1-v^2})^4}{t(1-tv/\sqrt{1-v^2})}
 \le \frac{(1+t(1/q-v_0)/D)^4}{t(1-tV/D)} .
$$
The last expression is convex in $q$ because the base is positive and
convex. For the negative fan, the transverse component of A along $b$
is between $-\sqrt{1-.93^2}$ and zero. No division by A's transverse
length occurs. Fourteen closed $v$ intervals of width .05 suffice.

## Independent replay

Run `python -B corners.py` (Python 3.9+, standard library).
The scale for cosines and radii is $10^7$, the scale for weights is
1000. Ray support caps have denominator $10^{14}$. For negative dot
products the upper length is used in dividing; for nonnegative ones
the lower length is used. A dot bound above the physical length causes
the Chebyshev search to return the upper endpoint 1, which is safe.
Only the $k=2$ case uses the direct half-angle formula. The running
minimum of the certified lower bounds on $N-8M$ exceeds .07 in the
middle and 2 in the high regime. This is a sufficient exclusion, not
a partition of every feasible polar configuration.
