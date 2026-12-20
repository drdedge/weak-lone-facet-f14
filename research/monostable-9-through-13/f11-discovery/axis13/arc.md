# A shared terminal label in the section test

**Theorem.** Let the rows be distinct active facets of a bounded
full-dimensional convex three-polyhedron of uniform density, with
volume centroid zero and inequalities $a_i\cdot X\le1$. They cannot
admit a rooted tree of height eleven with exactly one row at each
of depths one through seven and exactly one row at depth eleven,
satisfying $|a_i|^2\le a_i\cdot a_{p(i)}$ at every nonroot row.
There is no bound on the number of rows at depths eight through
ten. No symmetry or ordering of the other blockers is assumed.

Normalize the root $e$ to unit length. Pick a row with root
coordinate at most $-1/3$ by centroid support. As in the
[ten-edge crossing proof](../stem10/README.md), follow its path
and take the first depth $i\ge2$ with $z_i=e\cdot a_i\le c_i$.
Use $100(c_1,\ldots,c_7)=(10,16,5,13,35,55,75)$.
If the marked row occurs before depth seven there is a crossing.
Every row on the path has norm at least $1/3$ and $z_1\ge1/9$.

If the path reaches depth seven without a crossing then
$a_7=n u$ for a unit vector $u$ with $n>3/4$ and
$\angle(e,u)<\pi/4$. An ancestor scoring positively on $-u$
would make the sum of edge angles through depth seven exceed
$3\pi/4$, by the spherical triangle inequality on each side of
the ancestor. This would give $n\le C_7(3\pi/4)<3/4$, where
$C_k(\theta)=\cos^k(\theta/k)$. So no ancestor has positive score.
By the [squared-slack theorem](../transfer165/README.md), there
are row weights in $[0,1]$ with sum at most three and weighted
row sum $-a_7$. After division by $n$, the scores on $-u$ of all
descendants through depth ten are at most $C_4(\pi)=1/4$.
The unique deeper row has score at most $C_5(\pi)<1/2$.
The three greatest nonnegative scores thus sum to less than one.
This contradicts the weighted score, proving a crossing exists.

Use the same two continuous variables as in the ten-edge proof,
namely crossing inclination $g$ and radius $n$ with $m\le n\le M$.
All rows outside the crossing subtree are ancestors. Retain all
initial box restrictions, including the eight projections of the
parent. For each $i$ take three quadratic forms with rational $q$
proposed by rounding $\cos(v/i)$ to thousandths for
$v=1.32,1.54,1.85$, verifying the leading minors exactly.
The best bound for a given ancestor can vary between rays. The
row itself is the same at the two ends of each positive sector.
In the prefix estimates also clip the quadratic minimum to
$[m,1]$. For the reciprocal sine interval use the maximum of
$\sin g$ on the box as well as its minimum. When
$d=(i-j)m-(i-j-1)\ge \max(0,\cos_{\rm up})$, the transverse
coordinate of $a_j$ is at least $d-\max(0,\cos_{\rm up})$ by
$u\cdot a_j\ge d$. This bound is valid at a pole too when the
right side is strictly positive, since that case is infeasible.
At the pole $g=0$ equality requires $d=1$, hence $m=1$ and
all rows on the path coincide with the root. At $g=\pi$ the
combination $d\ge0$, $u\cdot a_j\ge d$ and $z_j>0$ is impossible.

### An interval instead of a terminal orientation

Fix one crossing box, a positive fan, and its opposite rays $w_t$ in
order from one boundary of a half-plane to the other. Let $H_t>0$ be
the true support on $w_t$ in the normalized geometry. Suppose a single label $B$
is left beyond the earlier tail. Take positive earlier-tail support
upper bounds $b_t$ from the crossing row and descendants through depth
ten using $k-1=11-i$ projection factors. Increase them, if needed,
by walking forward and
enforcing

$$
 b_{t-1}+b_{t+1}\ge
 \begin{cases}
    (2-2/N)b_t & t=0,\\
    2b_t & t\ne 0.
 \end{cases}
$$

Here $t=0$ denotes the middle ray. The ray vectors obey the same
relations with equality. Extend $b$ by linear interpolation on each
two-ray sector and positive homogeneity. The displayed inequalities
say that the next value is at least the linear extrapolation from the
previous sector. Thus the piecewise-linear function is convex on the
half-plane. Indeed along every line crossing the interior fan sectors
its slopes are nondecreasing at each crossing. Along the boundary
this holds by positivity. Therefore $E=\{t:B\cdot w_t>b_t\}$ is a
single interval of indices or empty. For any two non-opposite rays
of $E$, every intervening ray is a positive combination of them.
The two boundary rays cannot both be in $E$.

Let $f_t$ dominate $b_t$ and every earlier support. Then

$$
 H_t\le f_t+(B\cdot w_t-b_t)_+ .
$$

For any nonnegative prices $d_t$, the extra cost beyond
$\sum_t d_t f_t$ is bounded above by zero or by the largest value over
all nonempty intervals $I$ of

$$
 M |W| C_k(\angle(u,W))-\sum_{t\in I}d_t b_t,
 \qquad W=\sum_{t\in I}d_t w_t .
$$

The first term is zero for $W=0$. As in the crossing proof $M$ is an
upper bound for the crossing radius, $u$ its direction and $k$ counts
the remaining edges plus the final projection. This follows immediately
by applying the chain bound once, on $W$, to the common label. It
requires a single last label, with arbitrary multiplicity allowed at
earlier depths once their individual support bounds are justified.
There is no assumption of a planar chain and no azimuthal split.

### Prices from the negative integral

With common positive factors omitted the sector integral on adjacent
rays of heights $s,t$ and positive supports $y,w$ is

$$
 c(y,w)=\frac{s^2}{y^3w}+\frac{st}{y^2w^2}+\frac{t^2}{yw^3}.
$$

All coefficients are nonnegative. Every monomial is convex because
its logarithm is convex and exponentiation is convex increasing.
Tangent planes at any positive support guesses give global lower
bounds. The prices are the negatives of the derivatives of their sum.
In particular the contribution to the first price is

$$
 -c_y=\frac{3(sw)^2+2(sw)(ty)+(ty)^2}{y(yw)^3}.
$$

The second exchanges the two endpoints. We use guesses between
the earlier tail bound and the full tail bound and increase them to
the exterior support bound if necessary. They need not bound the
actual support. This is the only change to the negative integral.
The positive sector uses a common lower linear form on its two rays
as before. Specifically let $y_t$ be the guesses, let $L$ be the sum
of $c$ at the guesses, and let $P$ bound the positive sum above. Then
a lower bound on the negative sum minus eight times the positive
sum is
$$
 L-8P+\sum_t d_t(y_t-f_t)-\sum_{t\in E}d_t(B\cdot w_t-b_t).
$$
The code compares the last term's upper bound with the budget
given by the preceding terms, allowing for rounding as follows.

The code scales supports by $T$, sector costs by $T^7$ and then the
whole comparison by another factor $T$. Negative-side triangle costs
round down and the positive costs being subtracted round
up. Each derivative contribution is rounded down after scaling by
$T^8$. At most two per ray incur an error below one each. The absolute
support displacement is at most the maximum of the guess and
$100TN$, since all labels have norm at most one and each ray has
length at most $N\sqrt{16^2+h^2}$ with $|h|\le36$.

### Two additional prefix bounds

For a crossing at depth four use the following estimates in the
positive cone $w=Ae+Bu$, $A,B\ge0$. Write $m$ for the lower bound
on crossing radius. Every intermediate norm $r$ belongs to $[m,1]$.
For the depth-three row we have $u\cdot a_3\ge m$, and for $m\ge1/2$

$$
 e\cdot a_3\ge 4r^2-3r^{4/3}\ge4m^2-3m^{4/3}.
$$

The angle with the root is at most $3\arccos(r^{1/3})\le\pi$,
giving the first inequality by the triple-angle formula. The function
is increasing on $[1/2,1]$. For the depth-one row, use
$e\cdot a_1\ge r^2$ and the three remaining edges to obtain

$$
 u\cdot a_1\ge 4m-3m^{1/3}r^{2/3}.
$$

Indeed the angle is bounded by $3\arccos((m/r)^{1/3})\le\pi$
since $m\ge\lfloor T/3\rfloor/T>1/8$. Minimize
$Ar^2+B(4m-3m^{1/3}r^{2/3})$ on $[0,1]$. For $A>0$ the
unrestricted minimum is $4Bm-2B\sqrt{Bm/A}$, reached at
$r^4=B^3m/A^3$. If this radius exceeds one, the earlier linear
estimate $A+B(3m-2)$ is valid by concavity of the cube root.
For $A=0$ use the linear estimate directly. All these estimates
hold under weak edge comparisons and include ties.

### Replay and coverage

Run `python -IBS arc.py`. The sector estimates use the trigonometric
and Chebyshev comparisons from the ten-edge proof, checking every
rational guess including the upper cube root. No floating-point
sign is used. The ordinary fan is tried first. Crossings three,
four and five can also invoke interval pricing. Each accepted box
uses one common fan for every possible terminal label direction.

To verify all intervals efficiently, define $G(j)$ as the prefix
sum, on indices strictly below $j$, of
$d_t(\mathrm{cap}_t-b_t)_+$, where $\mathrm{cap}_t$ is the
full tail upper support. For an interval $[l,u)$, $l\in[a,b]$ and
$u\in[c,d]$, its gain is at most $G(d)-G(a)$ when $d>a$.
If $b<c$, the interval contains $[b,c)$, so replace
$G(c)-G(b)$ within this bound by the weighted projection estimate
on that common part. Split the integer endpoint ranges if necessary.
This covers all nonempty intervals. The empty interval requires the
unadjusted budget to be strictly positive. Actual label ties have
zero gain.

The crossing counts from depth two through seven are 107, 319,
2,827, 216, 90 and 61, totaling **3,620 closed boxes**, including
empty boxes. An early trial used the coarser upper bound one for
the sine even on small obtuse boxes and hit the resolution guard at
depth four. The final calculation checks both closed children of
each split. The [previous depth-seven condition](README.md)
was necessary and did not rule out a whole tree. In the thirteen-label enumeration
this theorem excludes **T12474, T12480 and T12483**, with the extra
label at depths eight, nine or ten, respectively. It also applies
to the unbranched eleven-edge path on twelve labels. It leaves the
two terminal labels of T12484 and the twelve-edge path T12485
unresolved. These are research certificates only. No trusted
verification code is changed.
