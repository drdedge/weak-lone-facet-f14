# A two-line dual for a side leaf

This is an analytic alternative to the parent norm bins in
[early.py](early.py) and [fifth.py](fifth.py). It gives a local support
certificate. It has not replaced either replay or changed the tree census.

## Setup

Use the weak blocker convention $b\cdot p\ge |b|^2$ for child $b$ of
parent $p$. The root $e$ is unit. Take a crossing at depth $i$ with
direction $u$ and norm at least $m>0$. A path ancestor $p$ at depth
$j\ge1$ has norm $s$, axial coordinate $a=e\cdot p\ge c\ge0$ and an
extra child $b$. Put $h=i-j>0$, $l=\max(c,m)$. We may assume $l\le1$.
Consider a ray $W=ze+xf$ with $f$ a transverse unit vector in the
crossing plane, $u=e\cos g+f\sin g$, $0\le g\le\pi$.
Suppose $r\ge|W|$ and $v\le W\cdot p$ are uniform on the current box.

Then $l\le s\le1$ by monotonicity. Set
$$
 Z(s)=\max\{c,j s^2-(j-1)s\},\qquad D(s)=hm-(h-1)s.
$$
We have $Z(s)\le a\le s$ and $D(s)\le u\cdot p\le s$.
Indeed the weak edge gives
$|p_{k-1}-p_k|^2\le |p_{k-1}|^2-|p_k|^2$, but the sharper bounds
used here follow from the [chain tangent](../stem10/README.md).
For completeness, along any $k$ consecutive steps with initial and
final norms $R,S>0$, the unit endpoint directions have separation
at most $k\arccos((S/R)^{1/k})$ by the cosine product and Jensen.
For $y=\arccos((S/R)^{1/k})$ and actual separation $d\le\min(ky,\pi)$,
$1-\cos d\le k^2(1-\cos y)$ alone is insufficient. Instead if
$ky\le\pi$, the function $\cos(ky)-k\cos^k y$ is nondecreasing. Indeed
$\sin(ky)\le k\sin y\cos^{k-1}y$ follows by induction from the
sine addition formula and $\cos((k-1)y)\le\cos^{k-1}y$ by Jensen.
If $ky>\pi$, freeze $d$ at $\pi$ and use monotonicity of $\cos^k y$.
Hence $\cos d\ge k S/R-(k-1)$. Apply this to both subpaths.

## No parent norm bins

If the sine is bounded away from zero, let $d$ run over the two
endpoints of a positive interval enclosing $1/\sin g$. Use an upper
bound $X$ on $\cos g$ for $x\ge0$, a lower bound for $x<0$. Write
$A=z-xXd$, $B=xd$, $t^+=\max(t,0)$, $t^-=\min(t,0)$ and define
$$
 F_d=A^+Z+A^-s+B^+D+B^-s,\qquad
 G=z Z-|x|\sqrt{s^2-Z^2}\quad(z\ge0),\qquad
 L_d=\max(v,F_d,G).
$$
Drop $G$ for $z<0$. If a pole is possible, use one branch with
$F_d$ omitted. Then
$$
 -W\cdot b\ \le\ \frac12\max_d\max_{l\le s\le1}(rs-L_d(s)).
$$
Indeed $W\cdot p=za+ x(u\cdot p-a\cos g)/\sin g$. Replacing
$\cos g$ by $X$ lowers this expression since $a\ge0$. At fixed
coordinates the minimum in reciprocal sine is at an endpoint.
Coordinate bounds give $\min_d F_d$. The transverse bound $G$
follows from Cauchy. Max with the common bounds commutes with the
finite minimum. Finally $|b-p/2|\le s/2$.

Every $L_d$ is convex and continuous. More precisely it is the
pointwise supremum of the following affine functions, all rational
for rational inputs and rational parameters.

* Include the constant $v$.
* In $F_d$ substitute either $c$ or $(2j t-j+1)s-j t^2$ for $Z$,
  with $t\in[0,1]$ rational.
* In $G$ use either of those same lines $P$ and include
  $zP-|x|[(1+w^2)s-2wP]/(1-w^2)$, $0\le w<1$ rational.

The second family is exact by tangency at $t=s$ and continuity.
The last family uses
$$
 \sqrt{s^2-Z^2}=\inf_{0\le w<1}\frac{(1+w^2)s-2wZ}{1-w^2}.
$$
The numerator is nonnegative and the difference of squares after
clearing the denominator is $[2ws-(1+w^2)Z]^2$. For $Z<s$ take
$w=Z/(s+\sqrt{s^2-Z^2})$, and for $Z=s$ take $w\uparrow1$.
The coefficient of $P$ in the line is nonnegative. Density of the
rationals therefore suffices, even at $s=1$.

**Dual certificate.** For any rational $U$ strictly above the displayed
support bound, choose at most two lines per branch such that their
maximum dominates $rs-2U$ throughout $[l,1]$. To verify this, test
the endpoints and their intersection if it is interior. Parallel or
repeated lines need only endpoint tests.

To see existence, on the compact interval each point is covered by
the strict inequality for some line. Each such set is a relative open
half-interval or the whole interval. A finite subcover reduces to the
furthest-reaching left interval and the furthest-reaching right
interval. This also covers $l=1$. At an exact equality the rational
certificate may require a limiting parameter. Any supplied lines
passing the non-strict checks still prove the claimed upper bound.

For comparison with the existing callbacks, on each old norm bin
$[a_0,R]$ the code replaces $s$ by $R$ in increasing upper bounds,
uses $Z\ge\max(c,j a_0^2-(j-1)a_0)$ on its chosen bins, and
uses $D(s)\ge D(R)$. These only enlarge the support bound, as
does outward rounding. Thus the continuous bound is at least as
strong. Whenever strict local slack is available, at most four
rational lines suffice in place of 32 or 22 norm bins. The lines
depend on the ray and crossing box. This argument supplies no
bound on the bit size of near-optimal rational parameters and
makes no claim about faster execution.
