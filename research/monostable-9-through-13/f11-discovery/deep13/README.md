# Reversing the height tilt at depth nine

**Theorem.** A bounded full-dimensional convex three-polyhedron of
uniform volume centroid zero cannot have a tree of facet rows
$v\cdot X\le1$ with the following properties.

* On every edge, the child $v$ and parent $u$ satisfy $|v|^2\le v\cdot u$.
* The root $O$ has one child $r$, and $r$ has one child $p$.
* Below $p$ the height is seven. Relative to $p$, all paths reaching
  depth three share a depth-two vertex, those reaching depth four
  share a depth-three vertex, and those reaching depth seven share
  a depth-four vertex.

There are no multiplicity or symmetry assumptions. The second old
ancestor can have axial coordinate below one. When its transverse
projection is large in the unfavorable direction we use it to bound
the *positive* moment by changing the sign of the tilt. The two
ancestors stay in the solid throughout.

## Keeping both old ancestors

Use the [chain estimate, triangle integral and two-radius lemma](../outer13/README.md),
with $C_k(D)=\cos^k(D/k)$. Normalize $O$ to length one and take $p$
as anchor, with inclination $g$ and reciprocal radius $y$. Its
group has eight projection factors, and outside rows $O,r$ use
$C_2(\pi-|d|)$ on ray $(-\cos d,\sin d)$. Consequently
$$
 1/y\le C_2(g),\qquad y\le3 C_8(\pi-g).
$$
This forces $g<2$ as $3C_2(2)<1$. The direct triangle test excludes
$1.23\le g\le 2$ in 25 closed intervals.

Now normalize $p$ to unit length, so $|O|=y$. Write $z$ for
the $p$ axis. By blocking and the preceding radius bound,
$$
 r_z\ge1,\qquad t=O_z=y\cos g\ge 2\cos g/(1+\cos g)>1/2.
$$
In direction $-p$ both old rows thus score negatively. Testing
$-O/3$ in the polar hull along this direction gives
$t\le3 C_8(\pi)<1.6$. If $g\le .38$ then
$|O|<1.6/\cos(.38)<1.75$ and $|O_\perp|<1.6\tan(.38)<1.45$.
This includes $g=0$. Otherwise failure of either bound would imply
$1/y\le\max(4/7,\sin(g)/1.45)$. The original triangle comparison
with this additional cap excludes $[.38,1.23]$ in five intervals,
using the right endpoint for the sine. Hence both bounds hold.
Also $|r|\le|O|$ gives $|r_\perp|\le\sqrt{|O|^2-1}<1.45$.

## Three anchor tests, three transverse cases

Use the [outer, middle and last tests](../outer13/README.md#the-five-tests)
at $p$ with the same thresholds $.50,.28$. The three common
vertices in the hypothesis are their anchors. The outer test either
contradicts the moment comparison or forces the depth-two inclination
below $.50$. Then the middle test either contradicts it or forces
the depth-three inclination below $.28$. In that case every label
outside the last anchor group is at depth at most three or descends
by at most three steps from the depth-three vertex, apart from $O,r$.
Thus the same $C_4(\pi-|d|-.28)$ bound applies, and as in the
linked argument the last inclination must exceed $.28$. Both old
labels have negative score on the negative axis, preserving every
reciprocal-radius bound.

In each section let $x$ point toward that anchor's transverse
direction and $w_d=(-\cos d,\sin d)$ for $d=.13i$, $|i|\le12$.
Increase the ordinary free support bound to include both old rows.
For a row with axial component at least $a$ and transverse component
in $[-b,c]$, its contribution is at most
$-a\cos d+\max(-b\sin d,c\sin d)$ since $\cos d\ge0$.

1. If $O_x,r_x\ge-.8$, use the original positive triangle and
   $H=z+\lambda x$. For $O,r$ use respectively $a=.5,1$ and
   $b=.8,1$, with $c=1.45$.
2. Otherwise, if $O_x\ge-1.06$, use $b=1.06,1.5$ and the same $a,c$.
   On $x\le0,z\ge0$ the row with transverse component below $-.8$
   forces $.5z-.8x\le1$. The portion violating this inequality
   inside $0\le z\le1$, $x\le0$, $H\ge0$ belongs to the original
   positive triangle since the anchor has nonnegative transverse
   component and axial component at most one. It contributes to
   twelve times the positive second moment a removable amount
   $$
     G/\lambda,\qquad
     G=\frac{(1-\lambda/1.6)^4}{1+\lambda/1.6}.
   $$
   Integrate first in $x$ from $-z/\lambda$ to $(.5z-1)/.8$ when
   the interval is nonempty, then in $z$ through 1. The slope in
   the reader satisfies $0<\lambda<1.6$. The call uses the rounded
   divisor $D=\lceil3(1/G-1)/\lambda\rceil$, so the fraction
   $3/(3+D\lambda)$ it removes in place of $G$ is conservative.
   As in the two-radius lemma the removal is computed as a fraction
   of the largest upper bound, hence a common factor at both endpoints.
3. If $O_x=-b<-1.06$, then
   $r_x\le(O_x+|O|)/2<.5$ by the blocker ball. At $d<0$ use
   $b\le1.45$ for $O$ and $-r_x\le1.5$ for $r$. At $d\ge0$ the
   $O$ term is negative, and $r$ contributes at most
   $-\cos d+.5\sin d$. Now **reverse the tilt** and take
   $H=z-Lx$ with $L=.45$. In place of the anchor use the two
   restrictions $z\le1$ and $tz-bx\le1$. Integration of the
   positive triangle as before gives
   $$
   12 I_+\le
   \frac{(1+L(1-t)/b)^4}{L(1-Lt/b)}
   \le \frac{(1+L/(2\cdot1.06))^4}{L(1-L/(2\cdot1.06))}.
   $$
   The denominator and numerator bases are positive. At fixed $b$
   the first expression decreases in $t$, since its logarithmic
   derivative has the sign of $L(1+3t)-3b<0$. At $t=.5$ it decreases
   in $b$. This upper estimate is independent of the anchor radius.
   On the negative side take just the largest possible anchor norm
   in its support bound. Use the same fan triangles with
   $-H(w_d)=\cos d+L\sin d$, retaining only strictly positive
   lower bounds. Thus this case requires no radius interpolation.

The three cases cover ties. The direct comparison in the third case
uses the same fixed-point scale and outward trigonometric estimates
as [the integer triangle reader](../outer13/triangle.py). With
$T=10^9$ the fan sum before the sine factor is scaled by $T^4$.
Multiplying by the lower sine, $L$ and the lower denominator factor,
all in units of $1/T$, gives scale $T^7$ on both sides of the
cross-multiplied comparison. All successful moment tests give
$I_->8I_+$, contradicting the [central-plane lemma](../section/README.md).

## Exact verification

Run `python -IBS ninth.py` here. The original two angle tests use
30 closed intervals. At the shifted pivot the counts in case order
are 21, 37, 22 for the outer test, 47, 30, 10 for the middle and
18, 13, 5 for the last. The total is **233**. No external archive,
classifier output or public verifier is required.

The path reader and an independent count of vertices at depth $i$
reaching depth $j$ agree on all trees. Relative to the
[815-open checkpoint](../focus/open.jsonl) this adds exactly
7 F11, 32 F12 and **117 F13** research exclusions, the same with
or without the central-transfer dependency. All 117 have height
nine. This leaves 134 of the original 251 height-nine shapes before
other advances. No production boundary changes.
