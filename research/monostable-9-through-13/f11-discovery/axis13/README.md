# A necessary turn by depth seven

Use a full-dimensional bounded convex three-polyhedron with uniform
volume centroid zero, distinct active inequalities $a_i\cdot X\le1$,
and a rooted tree satisfying $a_i\cdot a_{p(i)}\ge |a_i|^2$. Normalize
the root $e$ to unit length. No shortest path, ordering of competitors,
symmetry or strict blocking assumption is needed.

**Theorem.** Suppose the tree starts with one path from $a_0=e$ through
$a_7=m u$, $|u|=1$. Below this pivot allow any one of the following.

* Height at most three, with arbitrary branching.
* Height four, with at most two labels at depth four relative to the pivot.
* Height five, with just one label at each of depths four and five.

All labels belong to this path or the pivot subtree. Then either
$e\cdot a_j< -0.10$ for some $1\le j\le6$, or $\angle(e,u)>1.59$
radians. In particular **some label through depth seven has negative
root projection**. If arbitrary additional direct leaves at the root
are allowed, the alternative holds with $1.30$ in place of $1.59$.

This is a necessary condition. In the 13-label enumeration at
heights 9 through 12 the first result applies to T12467–T12485, including
the unique twelve-edge path. The extra-leaf version applies to 12 more
shapes, including the simple split 1+11. No whole tree is closed here.

## Two consecutive labels in a projection

Write $C_k(D)=\cos^k(D/k)$ for $0\le D\le\pi$, $k\ge2$.
A chain of at most $k$ edges turning by at least $D$ has end norm
at most $C_k(D)$ times its start norm. This follows by multiplying the
edge cosines, padding with ones and using concavity of log cosine.
A positive projection can be included as one final factor. Use the
[centroid squared-slack weights](../transfer165/README.md) at $a_7$.
They are between zero and one, sum to at most three, and have weighted
row sum $-a_7$. Hence the three largest nonnegative scores
$h_i=-u\cdot a_i/m$ sum to at least one, padding with zeros.

**Claim.** Some exterior row has $h_i>0.254$. At relative depth at
most three use $C_4(\pi)=1/4$. At depth four use $C_5(\pi)<0.347$,
and at depth five use $C_6(\pi)=27/64$. The only potentially
problematic sum if all exterior scores are at most $0.254$ uses both
the depth-four parent and its depth-five child.

For this pair let the parent have norm $mr$ and inclination $v$ from
$u$. The child lies in the diameter ball from zero to its parent, so
their combined signed score is at most $r(1-3\cos v)/2$. If the
parent is nonpositive in score use the single child bound. Otherwise
$r\le\cos^4(v/4)$. With $x=\cos^2(v/4)$ the pair sum is bounded by
$$
 x^2(12x(1-x)-1) < 0.746.
$$
On $[1/2,1]$ the maximum is at the larger root of
$48x^2-36x+2=0$. It lies between 0.6895764 and 0.6895765.
The bound is sharp before rounding under weak chain inequalities
alone. Take four equal coplanar angular steps with saturated ratios
and take the support point of the last diameter ball toward $-u$.
Thus $0.746+0.254=1$ suffices because the first bound is strict.
All other sums are smaller, proving the claim.

## Two preliminary angles

Suppose the first six root projections are at least $-0.10$. Put
$g=\angle(e,u)$ and choose a unit transverse $x$ with
$u=e\cos g+x\sin g$, arbitrary at a pole. By the centroid inclusion
$-e/3\in\operatorname{conv}\{a_i\}$, some row scores at least $1/3$
on $-e$, so $m\ge1/3$. Root leaves have nonnegative root projection.
On $w=-e-0.22x$ the first six and the root leaves score at most
$0.32$ since all norms are at most one. Hence the pivot or a descendant
must score at least $1/3$. The norm of $w$ is below $1.024$ and
$0.216<\alpha=\arctan(0.22)<0.22$.

If $g\le0.68$, the angle between $u,w$ is at least $\pi-0.464$,
so $3(1.024)m C_6(\pi-0.464)\ge1$ gives $m>0.60$. A root leaf
scores at most $(1-\cos g)/(2m)<0.254$ on the pivot test. Therefore
an ancestor must satisfy $-u\cdot a_j>0.254m$. Its inclination from
$u$ exceeds $\pi/2+0.152$, using $|a_j|\le1$ and $\sin t\le t$.
The entire path to the pivot turns by more than
$\pi+0.304-0.68$ by applying the spherical triangle inequality on
both sides of this ancestor. This forces
$m\le C_7(\pi+0.304-0.68)<0.60$, impossible.

In the no-extra-leaf case suppose $g\le1.59$. The root cannot be the
exterior row since $\cos g>-0.05$ and $m\ge1/3$. If $m\ge0.77$,
the path from that ancestor to the pivot has at most six edges and
turn exceeds $\pi/2+0.254(0.77)>1.766$. But $C_6(1.766)<0.77$.
Thus $m<0.77$. For the variant with extra leaves keep $m\le C_7(g)$.
In both cases, now $g>0.68$, the tilted test gives
$$
 3(1.024)m C_6(\pi-g+0.216)\ge1 .
$$

## One quadratic form for every prefix row

This specialization of the [path energy calculation](../audit-path/README.md)
uses a single rational $q=24/25$. Set $V_i=a_i/q^i$, $Q=m/q^7$,
$U_0=0$, $U_1=1$, $U_{i+1}=2qU_i-U_{i-1}$. All $U_1,\ldots,U_8$
are positive. The edge inequalities give
$$
 0\le 2\sum_{i=1}^7 (V_i\cdot V_{i-1}-q|V_i|^2).
$$
At fixed $V_0=e,V_7=Q u$, the negative quadratic part in the six
interior vectors has tridiagonal matrix $D$ with diagonal $2q$ and
off-diagonal $-1$. Its leading minors are $U_{i+1}$ by expansion.
Completing the square gives maximizing vectors
$V_j^*=(U_{7-j}e+U_j Q u)/U_7$, since they solve the tridiagonal
equations with those endpoints. Substitution gives the maximum
$$
 E=\frac{U_6+2Q\cos g-U_8 Q^2}{U_7}.
$$
The loss is the $D$ quadratic form of the deviations, at most $E$.
Cauchy–Schwarz in this form and the diagonal cofactor
$(D^{-1})_{jj}=U_j U_{7-j}/U_7$ give the enclosing balls
$$
 \left|a_j-\frac{q^j U_{7-j}}{U_7}e
              -\frac{q^{j-7}U_j}{U_7}mu\right|^2
 \le q^{2j} E U_j U_{7-j}/U_7 .
$$

## Section comparison and exact replay

Run `python -IBS check.py`. Use the [positive triangle and negative
ray formula](../outer13/README.md) in the plane $(e,x)$ with height
$H=z+\lambda X$, coordinates $(z,X)$. At each rectangle $[a,b]$
for $g$ and $[m_0,M]$ for $m$, clip the norm bounds as above. The
positive triangle from the root and pivot gives
$$
 12 I_+ \le
 \frac{(1+\lambda\max_{v=a,b}(1/m_0-\cos v)/\sin v)^4}
 {\lambda(1-\lambda\cot a)}
$$
when the denominator is positive. This uses the endpoint maximum of
the ratio since its derivative has sign $1-\cos v/m_0$.

On each unit ray $(-\cos d,\sin d)$ for $d=0.04i$, $-49\le i\le39$,
take the largest of the following support upper bounds.

* Root score $-\cos d$, replaced by $(1-\cos d)/2$ with root leaves.
* The maximum of the six ball bounds, clipped at
  $0.10\cos d+|\sin d|$ for $|d|\le1.56$, or at one otherwise.
* $M C_6((\pi-\max(|a+d|,|b+d|))_+)$ for the pivot and descendants.

The reciprocal gives an inner point. Use only consecutive rays with
certified negative heights. The sectors have disjoint interiors and
each triangle with zero contributes
$r r'\sin(0.04)(h^2+hh'+h'^2)$ to $12 I_-$ for radii $r,r'$ and
negative height magnitudes $h,h'$. Every nonempty accepted box proves
$I_->8I_+$ for some listed positive slope. This contradicts the
[central section theorem](../section/README.md).

For rounding, the script uses the earlier $10^9$ trigonometric bounds
on arguments up to two, reflecting the cosine or using one if the
angle interval reaches $\pi$. In $E$ take the larger linear and the
smaller squared term independently. Round each ball radius up by
integer square root plus one and add two units for flooring the two
center coefficients, since the corresponding projections have
absolute value at most one. Every radius of an inner ray and every
negative height magnitude rounds down. The divisions in the positive
bound round outward. All splits retain both closed children. Failure
at the resolution guard raises an exception. There are 98 and 50
terminal boxes, including empty ones. The independent geometric
hypotheses still need checking before applying either result to any
different family.
