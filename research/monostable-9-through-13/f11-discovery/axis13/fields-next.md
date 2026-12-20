# Pricing one side leaf and a terminal jointly

This is an analytic refinement of the [crossing test](arc.md).
It applies, in particular, to T4765, T9561 and T11362. It gives an
alternative comparison on an individual crossing box. No complete
tree replay is claimed here.

## A lower hull gives upper bounds

Fix the fan plane, a crossing box, and the negative rays $w_t$ in
order over a half-plane including its boundary rays. Remove from
the negative support calculation the terminal $B$ and the single
extra leaf $D$. Do not remove their inequalities from the body.
Bound the positive part of the remaining support above on these
rays by any nonnegative numbers $U_t$, using the ancestor estimates
and the shorter projection count for the remaining tail.

Replace these bounds by
$$
 f_t=\min\left\{\sum_j \lambda_j U_j:
 \sum_j \lambda_j w_j=w_t,\quad \lambda_j\ge0\right\}.
$$
These are the values of the largest convex homogeneous minorant of
the data on the half-plane. Indeed the same formula on the entire
half-plane defines a nonnegative, finite, homogeneous and subadditive
function $f$ by scaling and combining representations. Every convex
homogeneous function below the data is below $f$ by subadditivity.
The positive part of the true remaining support is such a function.
Consequently $f_t$ are still upper bounds and $0\le f_t\le U_t$.
For exact arithmetic try the single ray and all bracketing pairs of
nonparallel rays with nonnegative coefficients. A feasible
representation with linearly dependent support can be reduced
without increasing cost by varying a dependence to a first vanishing
coefficient. If a nonzero dependence has just one sign, subtract it,
using nonnegativity of the costs. This proves the minimum formula
also at boundary rays. Keep the hull values rational until after the
interval comparison.

### Why the rays need not be collinear

Let $H$ be a linear height positive on the interior rays and zero
at both ends. In the tilted fan take the positive height on the
negative half-plane, reversing the original sign. Choose a second
linear coordinate $X$ increasing in projective order, so the ends
are $(-a,0),(b,0)$ in $(X,H)$ coordinates, $a,b>0$.
Every interior ray is $H_t^*(q_t,1)$ in these coordinates with
$H_t^*=H(w_t)>0$ and $q_t=X(w_t)/H_t^*$ strictly increasing.
The asterisk distinguishes the height from support. On the slice
$H=1$ the constraints are the ordinary upper obstacles
$U_t/H_t^*$, and $f(q,1)$ is convex. The left and right ends add
the lower and upper slope bounds $-U_0/a$ and $U_{\rm last}/b$,
respectively. Indeed adding the right ray permits translation by
$\Delta q\ge0$ for cost $\Delta q\,U_{\rm last}/b$, and the
left ray gives the reverse bound. Conversely these slope bounds
and the interior obstacles imply the same upper bound for every
representation by convexity on the slice followed by translation.
Never divide by either endpoint height. Only rays with zero height
can represent an end, so the nonnegative costs there give the
original two values exactly. On the entire boundary line convexity
holds because the left slope is nonpositive and the right one
nonnegative. This explains the lower hull even for tilted and
unequally scaled rays. Equivalently, for three ordered distinct
rays $w_l,w_k,w_r$ with the outer two non-opposite, the coefficients
expressing $w_k$ in the other two are
$\det(w_k,w_r)/\det(w_l,w_r)$ and
$\det(w_l,w_k)/\det(w_l,w_r)$, both positive, even if one outer
ray has zero height.

For a linear-time hull pass push the rays in order. As long as the
last three are $l,k,r$ with non-opposite outer rays, delete the middle
one when $U_k$ is at least the above positive combination of $U_l,U_r$.
Its constraint is redundant for every admissible function. Stop the
deletions whenever this condition fails or the outer rays are
opposite. Interpolate linearly on each surviving two-ray sector.
At every interior knot the surviving strict reverse inequality
means the next slope is greater, including the two end slope
constraints above. With just one interior ray, the only needed
comparison is $-U_0/a\le U_{\rm last}/b$. Thus the interpolant is
convex on the slice, obeys the end bounds and is an admissible
homogeneous minorant. Every other one lies below its sector
interpolations by subadditivity. Each ray is pushed once and
deleted at most once.

## Two labels cost two disjoint intervals

Take nonnegative ray prices $d_t$. In the maximum of $f_t$,
$B\cdot w_t$ and $D\cdot w_t$, give ties first to $f$, then to
$B$. The indices won by each label form an interval, possibly
empty. Indeed each label strictly beats $f\ge0$ where selected,
so cannot win at both opposite rays. For any two indices won by
that label every intervening ray is a positive combination of the
two rays. Subadditivity of $f$ and linearity preserve all strict
and weak inequalities of the tie rule. This also covers coincident
projected labels.

For an interval $I$ write
$W_I=\sum_{t\in I}d_t w_t$ and $V_I=\sum_{t\in I}d_t f_t$.
If $P_L(W)$ bounds $L\cdot W$ above for each $L=B,D$, put
$g_L(I)=P_L(W_I)-V_I$, and set empty gains to zero. Define
$A_L(j)$ as the maximum gain on indices strictly before $j$,
and $Z_L(j)$ as the maximum gain on indices at or after $j$,
taking all contiguous subintervals including the empty one.
For true supports $H_t$ the following bound holds.
$$
 \sum_t d_t(H_t-f_t)\le
 \max_j\max\{A_D(j)+Z_B(j),\ A_B(j)+Z_D(j)\}.
$$
Indeed the true supports are bounded by the three-way maximum.
A split between the winning intervals, in one of the two orders,
includes their gains in the right side. Include both exterior splits.
Compute every interval once by prefix sums, recording maxima by
first and last index and then taking running maxima. This takes
quadratically many projection evaluations, avoiding a four-endpoint
search. Insert the resulting bound into the [tangent comparison](arc.md)
in place of the one-label charge. Guesses must still be positive.
If replacing derivatives by smaller nonnegative prices, charge
rounding error against the distance from the guess to the actual
support as in that comparison.

For $B$ use the long-tail chain bound at $W_I$, including the
crossing radius and direction bounds. For a leaf of the unit root
$e$ in T4765 use
$$
 P_D(W)=(|W|+e\cdot W)/2.
$$
This is exact for the diameter ball, including $W=0$. The disjoint-interval proof uses a common baseline for both labels.
The construction imposes no sign restriction on any row's transverse
coordinate.

## One formula for a side parent of arbitrary depth

At a crossing $a_i=n u$, $n\ge m>0$, let the side leaf have parent
$p=a_j$ with $1\le j<i$, $h=i-j$, $s=|p|$ and $e\cdot p\ge c_j$.
For any $t,\lambda,\mu\ge0$ and any vector $W$ one can take
$$
 2P_D(W)=\max_{m\le s\le1}\{-jt s^2+L s\}
       -\lambda h m-\mu c_j,
 \qquad
 L=|W|+(j-1)t+(h-1)\lambda+
       |W+(t+\mu)e+\lambda u|.
$$
Use an upper bound on the last norm uniformly on the crossing box.
The maximum is at $s=1$ for $t=0$, otherwise at
$L/(2jt)$ clipped to $[m,1]$. Thus the estimate requires no
subdivision by parent norm. Use the minimum over any choices of
multipliers and the previous generic projection bound.

To prove it, start from $2D\cdot W\le |W|s+p\cdot W$.
Add the nonnegative terms
$$
 t(e\cdot p-js^2+(j-1)s),\quad
 \lambda(u\cdot p-hm+(h-1)s),\quad
 \mu(e\cdot p-c_j).
$$
The first two signs are the [chain tangents](../stem10/README.md).
Apply Cauchy–Schwarz to the coefficient of $p$ and maximize over
$s$. For $W=-Ae-Bu$, $A,B\ge0$, the choice $t=A,\lambda=B,\mu=0$
cancels the vector term. The argument includes $m=1$ and weak
blocker ties.

The same calculation can price the parent as an additional shared
linear label. To bound $2(D\cdot W_D+p\cdot W_p)$ replace
$|W|$ outside the final norm by $|W_D|$ and $W$ inside that norm
by $W_D+2W_p$. Use one common baseline omitting all priced labels.
The same interval proof applies with any fixed priority. The joint
bound must then be evaluated on the actual parent and child
intervals together before maximizing, so the two-label running
maxima need not apply to this extension.

### Scope of the multiplier optimization

For fixed $u$, the infimum over the three nonnegative multipliers
is **exact for the following convex relaxation**. Retain $m\le s\le1$,
$|p|\le s$, the three inequalities used as multipliers, and
$|2D-p|\le s$. Maximizing $2D\cdot W$ over $D$ first gives
$|W|s+p\cdot W$. Suppose this relaxation is nonempty. For a number
$K$ strictly above the relaxed maximum, form the set of four-vectors
bounded coordinatewise above by the three constraint slacks and the
objective minus $K$ at some $m\le s\le1$, $|p|\le s$. Here the
three slacks are the parenthesized expressions before multiplying
by $t,\lambda,\mu$. This set is convex by concavity of the slacks,
and closed by compactness of the parameter domain. It excludes zero.
Strict separation from zero gives a linear combination with strictly
negative supremum. Its coefficients must be nonnegative by downward
closure. The last coefficient is positive since the relaxation is
feasible, so scale that coefficient to one. Maximization of this
combination over $p$ in the ball gives exactly the displayed scalar
quadratic minus $K$. Thus some multipliers certify every such strict
bound, and rational approximations suffice by continuity. This
argument also works for the joint linear objective. It does not
assert exactness of replacing $|p|=s$ by $|p|\le s$, or of one
multiplier choice across an entire direction box. For another way
to preserve strict slack without bins see the
[two-line comparison](referee-next.md).

## Exact test on T4765

For the eleven-edge branch with one additional root leaf, the leaf
cannot be a negative-root mark. The crossing argument of
[the earlier-leaf proof](early.md) applies, including the stopping
lemma at $j=0$. At a crossing the earlier tail used in [arc.py](arc.py)
covers the long path through depth ten. Use the maximum of its
validated upper bounds, the ancestor bounds and the original root
bound as $U_t$. Use the old support guesses raised to at least
the root leaf's diameter-ball upper bound. Neither the root leaf nor
the terminal enters $U_t$. Removing them from that maximum does not
remove any positive witness used by the comparison.

Run `python -IBS joint.py`. Nine closed angle and radius boxes, three
each at crossings three, four and five, fail the ordinary test with
`free=1` and pass the joint test. The precise endpoints, fan sizes
and tilts are the integer data in `cases` of [joint.py](joint.py).
The test uses the same coordinate and height scales and derivative
rounding penalty as the [one-label comparison](arc.md). The correction
$\sum d_t(U_t-f_t)$ accounts exactly for replacing the baseline by its
rational lower hull. For each interval the vector sum is scaled
by $10^9$, its norm rounded upwards, and the crossing terminal
support uses $12-i$ factors. Round up both interval support estimates,
including the factor $1/2$ on the leaf. The script requires strict
surplus after paying the largest disjoint sum. A single interval
costing the entire surplus can reject that test immediately because
the other interval may be empty.

For a second calculation run `python -IBS joint_control.py`.
It uses the same box, fan, prices and trigonometry but recomputes the
minorant by all bracketing pairs. In place of prefix and suffix
maxima it uses the following dynamic program. For each prefix and
subset of labels available, permit the final ray to be unused or
append any interval ending at the final ray with one available
label. Add its rational gain to the best gain on the earlier prefix
without that label. These possibilities exhaust disjoint intervals
by their rightmost endpoint. All nine comparisons pass.

The original search used small fan menus. At each of the three
crossing depths, a first joint success was followed by a failed box
nearby, and increasing the resolution cleared that box. A further
round needed fans of size parameter 64 or 96. The nine successes
are individual box tests, not a cover of the continuous domain.
No claim is made that higher resolution always suffices.

A separate trial allowing arbitrary side leaves from depth two at
once using the norm intervals of the earlier-leaf comparison failed
at depth five with $(3242,3243,666341145,666666666)$. Allowing
only depth-two leaves still failed at depth four with
$(3505,3506,583007811,583333332)$. The root-leaf implementation
here does not cover those groups. An extension would need a bound
for the parent on the sum of the winning rays, as above.
