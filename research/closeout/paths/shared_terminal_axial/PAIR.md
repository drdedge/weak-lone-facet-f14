# Coupled last two poles on central boxes

Use the marked centred problem and comparison links of [GENERAL](GENERAL.md).
Both immediate predecessor cosines are at least .8. No other early
cosine or axial witness hypothesis is imposed. Put $t=(1+\gamma)/2$.
For $0\le t\le1/(10^{10}+1)$ each closed box below is excluded.
The half width applies independently to each of the four coordinates.

| split | $u$ | $v$ | $p$ | $q$ | half width |
|---|---:|---:|---:|---:|---:|
| 4+8 | .45 | .45 | .72 | .83 | .005 |
| 5+7 | .45 | .45 | .80 | .80 | .00018 |

These are local statements around two previously unresolved points.
Neither requires the two-step long cap. They do not settle a whole tree.

## Negative moment

Use the coordinates of [SHEAR](SHEAR.md) with shear coefficient zero,
so the physical transverse length per unit $y$ is $1/\sqrt{1-t}$.
Use $F=x+\tau y$ with $\tau=-.25$ for 4+8 and $-.09$ for 5+7.
The volume centroid implies $N=12\int F_-^2\le8M=96\int F_+^2$
on the section in coordinate measure. Use [ANGLES](ANGLES.md) for
the tilted fan and [SPAN](SPAN.md) for the early support. The call
to the old arm routine has lower parameter zero (hence no change to
the dot product) and upper parameter one millionth. Its length bound
therefore dominates this unsheared length. The sharper squared length
bound $x^2+1.000001y^2$ also suffices.

Write $n$ for the unit pivot direction and normalise its length to
one. Let $z$ be the penultimate pole after $m=1$ or $3$ links, and
$b$ the terminal pole. For vector sums $A,T$ of weighted rays won
respectively by these two poles, the last link gives
$$
 2(A\cdot z+T\cdot b)\le (2A+T)\cdot z+\|T\|\|z\|
$$
by the ball of diameter $[0,z]$. To bound the norm term use
$\|z\|\le a(n\cdot z)+c$. For $m=1$, the link and a tangent to
the square give $a=1/(2s),c=s/2$ for $s>0$.
For $m=3$ let $r=\|z\|$. If $r\ge1/8$ the turn bound gives
$n\cdot z\ge f(r)=4r^2-3r^{4/3}$ by the triple-angle formula.
This is convex there since $f''(r)=8-(4/3)r^{-2/3}>0$.
Take its tangent at $s^3$, $.71\le s\le1$. Its slope
$D=8s^3-4s$ is positive. Below $1/8$ the same line lies below
$-r$ by its slope and its value at $1/8$. Thus use
$$
 a=1/D,\qquad c=(4s^6-s^4)/D .
$$
Round the slope $a$ upwards and add two millionths to the rounded
intercept to allow for the slope rounding
even when the axial dot product is negative, since $|n\cdot z|\le1$.

Use $\lambda$ an upper bound for $\|T\|$, $C=2A+T$ and
$V=C+a\lambda n$. The joint upper bound is
$$
 \tfrac12(\|V\|G_{m+1}(n\cdot V/\|V\|)+c\lambda).
$$
Enclose the squared length by expanding it using the upper dot
product. If the shifted coefficient is rounded up by one millionth,
add one millionth to the numerator for either sign of $n\cdot z$.
Take the best valid tangent bound and the separate single-pole bounds.
The shift uses a nonnegative slope and an upper norm, so the initial
replacement of $\|T\|$ by $\lambda$ is valid before the tangent step.

## Ordered winners and tangent rescaling

Start from the upper heights $H_i$ of the original fan using the upper
radii. For one arm retain only indices where its terminal envelope
strictly beats both the opposite envelope and the baseline formed by
early poles and its own poles strictly before the last two. The latter
use the pivot itself for $m=1$ and the order-three turn bound for
$m=3$. Skip zero weights. The retained sets for the two arms are
disjoint. The baseline on each retained ray includes the opposite
envelope.

Among the actual poles, break ties in fixed order. The winning set of
each affine function of slope is an interval, also after restriction
to the retained indices. Enumerate disjoint intervals in either order,
including empty intervals. On their complement the baseline suffices.
On them subtract the baseline cost from the joint weighted bound.
This argument uses actual winners, so rounded envelopes need not have
convex nodal values. All winning supports are positive. Consequently
the upper pivot radius may multiply the normalised weighted bound.
The excess over baseline is rounded up, the available budget down.
The resulting two nonnegative savings add.

For the fan function $J$ of support heights use $N_0\le J(H)$ and
downward weights $w_i\le-\partial_i J(H)$ as in ANGLES.
Let $E$ bound the weighted saving from below. The tangent at $sH$
is valid for any $s>0$ by convexity. Homogeneity of degree $-4$
gives the exact lower expression
$(5s-4)J(H)/s^5+E/s^5$. Set $s=1-E/(4N_0)$.
The checked $5E<4N_0$ permits substituting $N_0$ and yields
$N\ge N_0/s^4$. This improvement uses no floating-point optimiser.

## Positive moment

Use each arm's own meridian in its positive transverse half. For
$F>0$ the two pivot cuts give $|y|<3$ and $x>-1$: indeed
$x>-|\tau y|$ and $(w-d|\tau|)|y|\le1/r$ on the corresponding side
with pivot radius $r$, cosine $d$, sine $w$. The transverse vector
per unit $y$ differs from the local unit direction by
$\sqrt{t/(1-t)}\le10^{-5}$. All pole lengths are at most one.
Consequently dividing both coordinates by $1.00003$ makes all the
local meridian constraints valid. Multiply the ideal moment bound
by $1.00003^4$. The coordinate Jacobian cancels in the comparison.

With $y$ now the local nonnegative coordinate, use the two lines
$$
 y\le(1/r-dx)/w,\qquad y\le w/r+k(d/r-x),\quad k=1.333333 .
$$
The first is the pivot. For $x>d/r$ the second follows from the
predecessor cone as in SHEAR at zero tilt, and otherwise it dominates
the pivot bound since $k>d/w$. Both are evaluated at the lower radius.

For 5+7 both pivots have depth three. Let $b$ now denote the immediate
predecessor direction, $c=b\cdot e\ge.8$, and let the first pole be
$(e+m)/2$ with $\|m\|\le1$. Write $[d_0,D]$ for the cosine cell,
$[w_0,W]$ for the sine enclosure, and $r$ for the lower radius.
The two links give
$$
 m\cdot b\ge 2r/(Dc+W\sqrt{1-c^2})-c
 \ge a=2r/(.8D+.6W)-.8 .
$$
The denominator decreases and its negative derivative is at least
$4w_0/3-D$. The verifier checks that twice the lower radius times
this last quantity exceeds the squared maximum denominator.
For the local transverse unit vector $f$ the depth-two cap gives
$b\cdot f\ge(2r/(1+c)-Dc)/W$ whenever the numerator is positive.
It is positive here even at $c=1$. Hence for $X=xe+yf$,
$x\ge.85$, $0\le y\le.8x$,
$$
 b\cdot X\ge z=.8x+y(r/.9-.8D)/W .
$$
Indeed the lower expression increases in $c$ by the checked derivative
bound. Thus $m\cdot X\ge az-\sqrt{1-a^2}\sqrt{\|X\|^2-z^2}$.
If the latter exceeds $2-x$ the first pole cuts off $X$. Its transverse
slope must be positive since $x\le1$. Every accepted ordinate is a
certified upper bound. The search needs no monotonicity assumption.

On each strip of width .0025 the same pole line bounds both endpoints
of its chord. Integrate each available chord separately, keeping the
best whole-strip result. For the local tilt $s=\pm\tau$ integrate in
$y$ first. The two axis terms cancel. Each outer term is
$4/s$ times the integral of $(x+sY(x))_+^3$. For positive $s$ use the
chord of the clipped endpoint values before cubing. For negative $s$
use the exact cube integral when both endpoints are nonnegative and
zero otherwise, since this term is subtracted. A linear function with
endpoints $b,c$ has mean cube $(b+c)(b^2+c^2)/4$.

## Replay

Run `node shear.js 4 pair` and `node shear.js 5 pair`.
Columns give half width, original fan lower bound, the two savings,
rescaled lower bound, positive upper bound and strict gap at scale
one million. Each zero-width row retains the full stated angular range.

```text
0 58168650 1623086 3609942 63709690 7375620 4704730
5000 56058903 1553863 3536619 61451946 7565457 928290
0 49724944 1196089 3130849 54297848 6763966 186120
180 49661345 1193224 3128048 54228254 6774644 31102
```
