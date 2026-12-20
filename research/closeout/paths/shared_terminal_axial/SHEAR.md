# Sheared section with two predecessor cuts

## Scope

This is a **conditional exclusion**. It fills the middle interval of the
fourth/second pivot test for 6+6, independently of any output from that
test. It is not an audit of the reductions to the pivot test.

Use the [initial setting and central-section inequality](README.md).
Write the pivots as $r(de+w a)$ with $w=\sqrt{1-d^2}$, and similarly
on the other side. Denote their cosines by $u,v$, their lengths by $p,q$
and the dot product of their transverse unit vectors by $\gamma$.
Assume two and four steps remain on A and B. The numerical hypotheses are
$$
0\le u\le .65,\quad .10\le v\le .80,\quad
50(1+u)/143\le p\le(3+u)/4,\quad
.8\le\rho=2q/(1+v)\le1,\quad -1\le\gamma\le-.80 .
$$
Every earlier pole is in the diameter ball $[0,1.175e]$. The A
predecessor has depth at most three and cosine at least .7926.
The B predecessor is in the diameter ball $[0,e]$ (automatic at depth
one). In the standard 6+6 application the ball 1.175 follows for A
depths two and three when their cosines are at least .7926, since
$r_3/d_3\le(2+d_3)/(3d_3)$ and $r_2/d_2\le(1+d_2)/(2d_2)$.
The verifier uses the cap in [LOW.md](LOW.md) for upper cosines through
.6 and $(3+u)/4$ otherwise.

**Conclusion.** No such comparison configuration can have volume centroid
zero at the proposed origin. No axial witness is assumed or selected.
Together with [LOW.md](LOW.md) and [CORNERS.md](CORNERS.md) this covers
the two ranges of the
[6+6 c27up driver](../rust66_s66p_tail/src/main.rs) with the stated
geometric inputs, including both endpoints and their common face.
The proof does not cover other angular ranges by implication.

## Coordinates

Put $t=(1+\gamma)/2\in[0,.1]$, $c=\sqrt{1-t}$ and $\beta=.8$.
Choose orthonormal transverse directions $f,g$ with
$a=cf+\sqrt t\,g$ and $b=-cf+\sqrt t\,g$. At $t=0$ choose any
perpendicular completion. Use the section
$$
 X(x,y)=x(e+\beta\sqrt t\,g)+y f/c .
$$
The Jacobian is constant and cancels in the moment quotient. The
functional is $x$. In this note $N,M$ are the scaled integrals in
coordinate measure. For B reverse the sign of $y$ when analysing its
upper width. In each arm's local sign convention the pivot projection
on $X$ is $r[(d+\beta tw)x+wy]$. Thus at $0\le x\le1$ the raw upper
width from that side is
$$
 R(x)=(1/r-dx)/w-\beta tx.
$$
Both raw widths are positive in the tested range, including the enlarged
radius boxes. Integrating to $b_0$ gives
$b_0^3(4/r-3db_0)/w-3\beta t b_0^4$ after multiplication by $12x^2$.
An upper bound results from using the lower $t$ and maximising over
cosine endpoints by the derivative sign of $4d/r-3b_0$.

## Why the predecessor removes an interval

Let $z$ be a pivot predecessor, $z_e=z\cdot e$, with
$z_e\ge k\|z-z_e e\|$, $k>0$. The link says
$z\cdot(de+wa)\ge r$. For $x>d/r$ the point $X(x,y)$ therefore violates
$z\cdot X\le1$ whenever
$$
 |y-(1-t)w/r|<
 \sqrt{(1-t)\{k^2(x-d/r)^2-t(w/r-\beta x)^2\}} .
$$
Indeed subtract $(de+wa)/r$ from $X$ and apply Cauchy–Schwarz to the
transverse residual. Strict inclusion in the displayed interval makes
the residual dot product strictly positive. This alone does not rule out
the far side of the interval; the following cut check is essential.

For a cosine cell $[d_0,D]$, sine enclosure $[w_0,W]$, radii $[l,h]$,
and $t\in[t_0,t_1]$, skip the cut unless $w_0\ge\beta h$.
Choose $\zeta>\sqrt{t_1/(1-t_1)}$ and round upwards
$$
 b_0=\frac{kD+\zeta W}{l(k+\zeta\beta)}.
$$
Skip it if $b_0\ge1$. On $[b_0,1]$,
$k(x-D/r)\ge\zeta(W/r-\beta x)$, and $W$ strictly exceeds the actual
sine. For the true parameters this gives $k(x-d/r)>
\sqrt{t/(1-t)}(w/r-\beta x)$ and $x>d/r$. The radical thus strictly
exceeds $t(w/r-\beta x)$. The raw width minus the interval centre is
$t(w/r-\beta x)-(d/w)(x-d/r)$, no larger than that quantity before
the strict comparison. Hence no feasible point lies on or beyond
the upper end of the removed interval. The lower end is a valid
upper bound, including equality.

Replace $w,d$ by $W,D$ in that lower end. This enlarges its first term
and decreases its radical. Take its positive part, giving
$$
 Z(x,r,t)=\left[(1-t)W/r-
 \sqrt{(1-t)\{k^2(x-D/r)^2-t(W/r-\beta x)^2\}}\right]_+ .
$$
The cut check also ensures a nonnegative radicand with these replacements.
A negative lower end may safely be enlarged to zero.

## Convexity and integration

For fixed $t$ the radical is concave in $(x,1/r)$, being a positive
multiple of the geometric mean of the two nonnegative affine factors
$k(x-D/r)\pm\sqrt t(W/r-\beta x)$. For fixed $x,r$ it is concave in
$t$ by the same geometric-mean argument, now with factors $1-t$ and
$k^2(x-D/r)^2-t(W/r-\beta x)^2$. Consequently $Z$ is convex separately
in $t,x,1/r$. It is nondecreasing in $1/r$ since $D\ge0$ and
$W/r-\beta x\ge0$. Thus it is convex in $r$ as well.

Use the maximum at the two $t$ endpoints for each of $x=b_0,1$, calling
the values $A_0,A_1$. The chord between them bounds the whole interval.
Its scaled integral is
$$
 (1-b_0)[(1+2b_0+3b_0^2)A_0+(3+2b_0+b_0^2)A_1].
$$
Add the raw integral through $b_0$. The chosen bound for the whole
radius interval is either this formula or the raw integral through 1.
Both are convex functions of $r$. The choice is made once for both
endpoints, never by taking a pointwise minimum of convex functions.
Upward rounding at the endpoints preserves the chord bound.

## Obtaining the two cone constants

For A take $k=1.2998$ by the cosine test. On B write $z=(e+m)/2$
with $\|m\|\le1$. Its link gives $m\cdot n_B\ge 2q-v$ where $n_B$
is the unit B pivot. In a box, with lower normalised radius $\rho_0$
and upper cosine $V$, this is at least $h=\rho_0-(1-\rho_0)V>0$.
Resolve $m$ along and perpendicular to $n_B$. With lower cosine $v_0$,
$$
 z_e\ge X_0=(1+v_0 h-\sqrt{1-v_0^2}\sqrt{1-h^2})/2.
$$
Since $\|z\|^2\le z_e$, $k=\sqrt{X_0/(1-X_0)}$ is valid when
$X_0>0$. Otherwise skip the cut. This reasoning is for actual bodies
inside the cell. The rectangular enlargement of $q$ need not obey the
normalised lower bound at virtual corners. Only the resulting convex
majorant is evaluated there.

## Negative moment and arithmetic

Apply the [ordered terminal inequality](ORDERED.md) and the
[radius corner argument](CORNERS.md) to the 22 rays $X(-1,y_i)$.
There is no axial conditioning. In the local sign convention the dot
product of the pivot direction is $-d-\beta tw+wy_i$, and the squared
length is $1+\beta^2t+y_i^2/(1-t)$. For any nonempty weighted interval,
divide the vector sum by total weight and use the enclosing lower and
upper weighted mean slopes. The same formulas apply. The early diameter
ball gives support at most $.5875(\|X\|-1)$.

For a dot upper bound $D'$ and length upper bound $L$, evaluate
$L G_k(\min(1,D'/L))$. This is increasing in $D'$ and nondecreasing
in $L$. For angle $\theta$ the latter derivative at fixed dot is
$\cos^{k-1}(\theta/k)\sin((k-1)\theta/k)/\sin\theta\ge0$ in the
interior; endpoints follow by continuity. The $k=2$ formula is direct.

The verifier uses BigInt with scale $10^6$. The Chebyshev lookup tables
use a cosine step of .000020, starting on the increasing branch, rounding
the comparison threshold down and the returned power up. Number is used
only for bounded integer indices and storing exact table entries in
Int32Array. Geometry and comparisons use BigInt. Signed division is floor
or ceiling explicitly. The lower radial estimate, moment, weights and
savings round down. Competitor caps and the common-tip aggregate round up.
A negative rounded lower radicand is clipped to zero only after the
symbolic cut check establishes nonnegativity.

## Replay

Run `node shear.js` (ES2020 or newer). Compare stdout to
[shear.log](shear.log). The columns are lower and upper A cosines in
millionths, nodes, leaves, leaves empty by the prefix or radius cap, and
minimum certified moment gap in millionths over nonempty leaves.
Each split uses closed halves sharing the cut. Seven roots give
63,361 nodes and 31,684 leaves including 1,127 empty leaves.
The minimum lower bound on the strict gap is 8 millionths. The seven
per-root identities imply nodes + 7 = 2 times leaves; adding the six
initial joining nodes gives the usual single-tree identity.
