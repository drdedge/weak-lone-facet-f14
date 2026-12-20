# One crossing and two coupled inequalities

**Theorem.** Consider the actual facet rows of a bounded full-dimensional
uniform convex three-polyhedron with volume centroid zero. Write the
inequalities as $v\cdot X\le1$. Give the rows a rooted tree with
$|v|^2\le v\cdot u$ at every child $v$ of $u$. Neither of the following
is possible, with arbitrary branching after the listed levels.

* Height nine, exactly one vertex at each depth two through six.
  There may be any number of additional leaves at depth one.
* Height ten, exactly one vertex at each depth one through seven.

This includes the F11 chain T1841 and T718. The
[public crossing and tridiagonal method](../audit-path/README.md)
inspired this proof. We use one fixed quadratic form for each crossing
depth. A coupled norm calculation and eight projections of the last
parent replace case-specific path tests. There is no external verifier,
archive, facet weight assumption, order or signature list.

## Where to cut the path

Normalize the root $e$ to unit length. Put
$F_k(t)=\cos^k(\arccos(t)/k)$ for $k\ge2$, $F_1(t)=\max(t,0)$.
Use the [chain inequality](../outer13/README.md). On a ray $W$ of
norm at most $r$, a row $n u$ with $|u|=1$ and all descendants at most
$k-1$ edges below it score at most $nr F_k(u\cdot W/r)$ for $k\ge2$.
The same function bounds the norm after $k$ edges given the turn
between the endpoints, omitting the final projection. See
[the perspective argument](../focus/pair.md) for monotonicity in $r$.

By centroid support, some marked row has root coordinate at most
$-1/3$. Its depth is at least four since $F_4(-1)=1/4$. On its path
write $a_j$ for the ancestor of depth $j$ and $z_j=e\cdot a_j$.
All norms on that path are at least $1/3$ and at most one.
In particular $z_1\ge1/9$. Take the first depth $i\ge2$ with
$z_i\le c_i$, using the following cutoffs multiplied by 100.

| Height $H$ | $c_1$ | $c_2$ | $c_3$ | $c_4$ | $c_5$ | $c_6$ | $c_7$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| 9 | 10 | 29 | 40 | 65 | 79 | 100 | |
| 10 | 10 | 23 | 15 | 19 | 33 | 52 | 100 |

The mark or the final cutoff ensures a crossing. All earlier coordinates
are bounded below by the corresponding cutoffs. By uniqueness at each
listed depth, the only rows outside the crossing subtree are ancestors
and any permitted depth-one leaves. This is why the proof can forget
which descendant was marked. Choose a central plane containing $e$ and
$a_i=n u$, with $u=(\cos g,\sin g)$ and $0\le g\le\pi$.
Any transverse direction suffices at a pole. Necessarily
$$
 n\le F_i(\cos g),\quad n\cos g\le c_i,\quad
 3n F_{H+1-i}(-\cos g)\ge1.
$$

Write $m\le n\le M$. For $\cos g<0$ the parent of $a_i$ gives
$n\le c_{i-1}\cos g+F_i(0)\sin g$ by the perpendicular projection.
Also $a_{i-1}\cdot u\ge n$. For $1\le t\le8$ project the same parent
against $4u+t e$ to get
$$
 4n+t c_{i-1}\le r F_i((4\cos g+t)/r),\qquad
 r=\sqrt{16+t^2+8t\cos g}.
$$
At $r=0$ use the zero support value, which is infeasible since $n>0$.
Use both upper bounds on each wholly obtuse box, rounding the bound
after division by four **up**. An early trial rounded down and was
discarded. The norm bound spans real radii.

## Enclosing each ancestor

For $j<i$, one quadratic completion gives a ball centered at
$A_j e+B_j a_i$. Use $q$ equal to 718, 816, 927, 953, 967 or 976
divided by 1000 for $i=2,\ldots,7$ respectively. Write $U_0=0$,
$U_1=1$, $U_{l+1}=2qU_l-U_{l-1}$. The coefficients are
$$
 A_j=q^j U_{i-j}/U_i,\qquad B_j=q^{j-i}U_j/U_i.
$$
Set
$$
 E=(U_{i-1}+2z_i/q^i-U_{i+1}n^2/q^{2i})/U_i.
$$
Then $E\ge0$ and the squared radius is $q^{2j} E U_j U_{i-j}/U_i$.

Here is a scalar proof for any $q>0$ for which $U_1,\ldots,U_i$
are positive. It recovers the tridiagonal ball without computing
a determinant, inverse or maximum. Put $y_l=q^{-l}a_l$ and define
$$
 D_k(x,y)=\frac{U_{k+1}|y|^2-2x\cdot y-U_{k-1}|x|^2}{U_k}.
$$
For $j+h=i$ and arbitrary vectors $x,w,y$ we have
$$
 D_j(x,w)+D_h(w,y)=D_i(x,y)
 +\frac{U_i}{U_jU_h}
 \left|w-\frac{U_h x+U_j y}{U_i}\right|^2 .
$$
To verify this, $U_{j+1}U_h-U_jU_{h-1}=U_{j+h}$ by the recurrence
in $h$ and its initial values at $h=1,2$. The same identity after
index shifts gives
$U_{i-1}U_j-U_i U_{j-1}=U_h$ and
$U_{h+1}U_i-U_h U_{i+1}=U_j$
(the left sides are unchanged on lowering both larger indices
and both smaller indices by one, by the recurrence). These are
exactly the three squared coefficients after expansion. The mixed
terms agree directly.

Blocking gives $D_1(y_{l-1},y_l)\le0$. Repeated composition with
$h=1$ therefore gives $D_k\le0$ on every path segment of length
$k\le i$. Use the displayed identity at $x=e,w=y_j,y=y_i$.
Since $D_i(e,y_i)=-E$, the claimed ball follows after scaling
by $q^j$. Equality in its radius requires both subpath inequalities
to be tight. This calculation also covers $E=0$, when the intermediate
point is forced. The constants in the reader have the required
positive $U$ values by direct rational recurrence.

Use the larger endpoint value in the quadratic term and an upper
bound for $z_i$. Discard a box if the ball misses $z_j\ge c_j$.
Rounding both center coefficients down in units $1/T$ costs at
most $2/T$ since both rows have norm at most one. The reader adds
three units to the floor of the radius, including the root rounding.

For a positive fan ray $W=(z,x)$ in the chosen plane we need a
lower score for the *same row* $a_j$ on both adjacent rays.
Write $s=|a_j|$, $h=i-j$. The chain gives
$$
 z_j\ge j s^2-(j-1)s,\qquad u\cdot a_j\ge h m-(h-1)s.
$$
For a single edge these are the blocker inequalities. For longer
paths use $F_k(t)\le( k-1+t)/k$, as follows.
Let $v=\arccos(t)/k$ and let $X$ be a sum of $k$ independent
uniform signs. Independence gives $\mathbb E\cos(Xv)=\cos^k v$
by the exponential addition formula. Concavity of sine on
$[0,\pi/2]$ gives
$$
 1-\cos(Xv)=2\sin^2(|X|v/2)
 \ge \frac{X^2}{k^2}(1-\cos(kv)).
$$
Take expectations and use $\mathbb E X^2=k$. This includes both
endpoints and is strict for $k>2$ and $t<1$ since some outcome
has $0<|X|<k$. Apply first to $s\le F_j(z_j/s)$ and
then to $m\le s F_h(u\cdot a_j/s)$.

For all rays a lower bound is $\min(z c_j,z)-|x|$, raising $c_1$
to at least $m^2$. For $x\ge0$ and $\sin g>0$ use
$$
 W\cdot a_j=(z-x\cos g/\sin g)z_j+(x/\sin g)u\cdot a_j .
$$
Substitute the cosine upper bound since $z_j\ge0$. With
$A=z-x\cos_{\rm up}/\sin g$ and $B=x/\sin g$, minimize
$A z_j+B(hm-h+1)$ over the coordinate interval. If $A\ge0$
throughout and $j\le2$, also minimize
$$
 jA s^2-[(j-1)A+(h-1)B]s+Bhm
$$
on $0\le s\le1$. Use the vertex or the endpoint 1, with the
linear case at $A=0$. In both calculations only endpoints of the
reciprocal sine interval are needed because for each fixed coordinate
or norm the expression is affine in reciprocal sine. If the interval
includes a pole, omit these divisions. The strongest available
lower bound, including the ball projection, is used separately on
each ray.

## Exact section comparison

Use [the positive and negative fan integrals](../focus/pair.md).
For $-N\le l\le N$ write $t=N-|l|$ and rotate and scale $(t,l)$
to $(16t-hl,16l+ht)$ for an integer tilt $h$. Height in these coordinates
is $t$, a linear functional. The common unsigned neighboring determinant
cancels. On each negative ray the support upper bound is the maximum
over the crossing group, the permitted outside leaves, the root and
the earlier ancestors. For each ancestor use the smaller of the
generic depth bound and the negation of its positive-ray lower bound.
On positive pairs take the best common positive witness from the root,
ancestors and crossing row. These yield the inner and outer triangles.
With scores scaled by $T=10^9$ and unscaled heights, multiply the
linked formula by $T^5$, taking floors for negative triangles and
floor plus one for positive triangles. A strict lower sum greater
than eight times the upper sum contradicts the
[central-plane lemma](../section/README.md).

In the reader $g$ uses the full continuous rational half-angle chart
of the linked fan proof, while the radius starts on
$[\lfloor T/3\rfloor/T,1]$. Every split includes both closed children.
The projection evaluator guesses a rational cosine $a/D$ with
$D=10^{12}$, then checks the Chebyshev identity and branch signs
entirely with integers. In detail, with $v=\arccos(a/D)$ the
recurrence yields $D^{l-1}\sin(lv)/\sin v$ for $1\le l\le k$.
Strict positivity keeps $kv<\pi$ since no step can skip a negative
half-period. The last comparison checks $\cos(kv)\ge x/r$.
It follows that $r(a/D)^k$ is an upper bound. A proposed cosine
at least one simply uses $r$. No floating-point sign is trusted.

Run `python -IBS check.py` and `python -IBS count.py`.
The five nine-level comparisons use 70, 138, 95, 43 and 19 closed
boxes. The six ten-level comparisons use 220, 349, 212, 107, 49 and
27. The two tests together use **1,329** terminal boxes. Trials
without ancestor balls still failed at depths two and three.
Across the 13-label census 38 shapes meet the conditions and
20 are new after the preceding tests in the [union](../relay/README.md).
