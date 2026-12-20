# The nonpositive A cosine regime

Use the [corner theorem](CORNERS.md) notation, early ball (diameter 1.4,
which is strictly weaker than the 1.175 ball required by the middle-cosine
shear test), and B range, with $-1\le\gamma\le-.8$. Now $-1\le u\le0$ and
$p\ge 50(1+u)/143$. Suppose the immediate predecessor of A is at depth
at most three and has axial cosine $d\ge c_0=.7926$.
Then **no centred configuration is possible**. This applies at depths
4,2 in 6+6 and at depths 3,3 or 2,4 for the other splits under the same
explicit hypotheses. It does not derive these hypotheses for those splits.

## A radius cap

That predecessor has length at most $G_3(d)\le(2+d)/3$. For
$t=\cos(\arccos(d)/3)$ the last inequality follows from
$2+t^3-3t=(1-t)^2(t+2)\ge0$. Applying the last comparison gives
$$
 p\le R(u)=\frac{2+c_0}{3}
 \left(c_0u+\sqrt{1-c_0^2}\sqrt{1-u^2}\right).
$$
Indeed the right side before substituting $d=c_0$ has derivative in $d$
with sign given by
$2(1+d)u-(2d+2d^2-1)\sqrt{1-u^2}/\sqrt{1-d^2}$.
This is negative for $u\le0$, and also for $0\le u\le .6$:
$(2d+2d^2-1)/(2+2d)=d-1/(2+2d)$ increases, so the test at $c_0,.6$
suffices. On $(-1,0]$,
$R'(u)=\frac{2+c_0}{3}(c_0-u\sqrt{1-c_0^2}/\sqrt{1-u^2})\ge\frac{2+c_0}{3}c_0>.737>50/143$,
so $R(u)-50(1+u)/143$ is strictly increasing on $[-1,0]$ (continuous at $-1$).
Since `corners.py` checks $R(-.45)<50(1-.45)/143$ explicitly, this eliminates
the entire closed interval $[-1,-.45]$. The cap increases up to $u=.6$ since
$.6<c_0$.

## Eliminating the unknown predecessor

Use the plane $e,a$ and $w=\sqrt{1-u^2}$. Write $X,Y$ for the axial and
$a$ components of the predecessor. For $k=1.2998$ the cosine hypothesis
gives $X\ge k|Y|$. The comparison gives $uX+wY\ge p>0$, hence $Y>0$,
$u+w/k>0$ and $X\ge p/(u+w/k)$. For $0\le x\le1$ we have
$1-Xx\ge0$ because pole lengths do not exceed one. Consequently
$$
 y\le\frac{1-Xx}{Y}\le\frac{w(1-Xx)}{p-uX}
 \le\frac{w+ku}{p}-kx .
$$
The derivative of the middle expression in $X$ has sign $u-px\le0$.
The other pivot gives $-y\le(1/q-vx)/((-\gamma)\sqrt{1-v^2})$.
Upon multiplying the width by $12x^2$ and integrating, an upper bound for
$M$ is
$$
 4\frac{w+ku}{p}-3k+\frac54\frac{4/q-3v}{\sqrt{1-v^2}} .
$$
In the calculation the numerator $w+ku$ is rounded up at the right endpoint
of each $u$ interval. Its quotient by $p$ is checked to be at least $k$ even
at the enlarged upper radius. Thus this width bound stays nonnegative.
As before the B term is maximised over the two cosine endpoints.

The negative-side argument uses [ordered terminal intervals](ORDERED.md)
and [convex radius elimination](CORNERS.md). Since $u\le0$, the transverse
sine increases with $u$; the sign choices for the support bound reflect this.
The A transverse component in this plane is $w$, the B one is
$\gamma\sqrt{1-v^2}$. No axial winner is prescribed.

Run `python -B corners.py`. The low part has 84 rectangles on $[-.45,-.15]$
and 350 on $[-.15,0]$, including both sides of every cut.
The smallest certified gap exceeds .007. The program treats the lower
prefix bound and the cosine restriction on the predecessor as inputs.
