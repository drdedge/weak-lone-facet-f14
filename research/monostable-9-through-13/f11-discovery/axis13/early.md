# Side leaves starting at depth four

Use the [weak blocker hypotheses](crown.md) with height eleven,
one row at each depth one through three, one **nonleaf** at each
depth four through seven and exactly one row at depth eleven.
This is impossible, again allowing initial copies of the root.
There is no bound on the number of leaves at the indicated levels.
This removes T12052 directly and T11191 by copying the root once.

## A stopping lemma for all earlier leaf levels

Use the same crossing rule, with $e$ the unit root and $a_j$ the
main path. A leaf at depth at most three cannot supply the negative
root mark by the three-edge bound. At depth four write $p=a_3$,
$s=|p|$. Unless there has already been a crossing, $e\cdot p>.05$
and $e\cdot p\ge3s^2-2s$ by the [chain tangent](../stem10/README.md).
For $s\le.69$ this gives $s-e\cdot p\le.64$, and otherwise
$s-e\cdot p\le 3(.69)(.31)<2/3$. The diameter ball of $p$ thus
excludes a mark at any such leaf. Depths five through seven use the
[previous mark argument](crown.md).

**Lemma.** Suppose $e\cdot a_7>.8$. Write $a_7=n u$, $|u|=1$.
Every child of every $a_j$ for $0\le j\le6$ scores at most $.30$
along $-u$ after dividing by $n$, where $a_0=e$.

Indeed for $j=0$ this follows from $(1-e\cdot u)/(2n)<.125$.
For $1\le j\le6$ put $p=a_j$, $s=|p|$, $h=7-j$. Use the diameter
ball and $h$-step tangent to bound the score by
$$
 \frac{s-p\cdot u}{2n}\le\frac{h(s-n)}{2n}.
$$
This suffices for $h\le2$ or $s\le(1+.6/h)n$. Otherwise
$t=.8(1+.6/h)<s$. Then $e\cdot u>t/s$ and
$e\cdot p/s\ge1-j(1-s)>0$ by the $j$-step tangent. Decomposing
along $e$ and bounding the adverse transverse product gives
$$
 s-p\cdot u
 \le s-t+tj(1-s)+\sqrt{(s^2-t^2)2j(1-s)}
 \le (\max(1,tj)+\sqrt j)(1-t)<.48.
$$
For the second inequality use $s+t\le2$ and
$2\sqrt{(s-t)(1-s)}\le1-t$. The four rational checks in the
reader replace $\sqrt j$ by two. Since $2n>1.6$ this proves the
lemma, including ties and parallel directions.

Without a crossing this lemma covers every earlier leaf.
The terminal argument of [the previous proof](crown.md)
gives the same contradiction. The stopping lemma alone cannot
replace comparisons at any of the earlier crossing depths.

## Crossing comparisons

Depths two and three use the first two [arc comparisons](arc.md).
At depths four through seven include the diameter and chain bounds
for each eligible exterior leaf, with the [norm interval calculation](fifth.md)
at parent depths three and four. At parent depth $j$, replace $4$
by $j$ in the lower bound $j l^2-(j-1)l$ and use $i-j$ edges to
the crossing. The first norm interval runs from zero to $.69$ or
$.79$ respectively, followed by intervals of width $.01$ up to one.
The quadratic is increasing beyond each first interval. The
reciprocal sine endpoints, cosine signs and transverse bound work
without change. In particular the norm intervals are needed even
at crossing four. Using just the diameter bound there failed at
$(3104,3105,412760415,413085936)$ in the integer chart.

An interval with an axial floor larger than its upper norm $R$ is
empty. The same holds if $R$ is below the minimum crossing radius.
The latter pruning is optional and omitted for the first comparison.
Process intervals in decreasing order of $R$. If the existing
lower bound $v$ on the parent's score gives $(rR-v)/2$ no larger
than the current maximum, the remaining intervals cannot increase
it. Likewise a refined upper bound is unnecessary if the ordinary
leaf bound is already below another exterior allowance.

Run `python -IBS early.py` after `python -IBS arc.py`. The new
comparisons take 2,861, 319, 216 and 218 terminal boxes. Counting
subtrees and path prefixes separately gives 3,172 raw matches
with initial copies at thirteen facets. Most overlap previous tests.
