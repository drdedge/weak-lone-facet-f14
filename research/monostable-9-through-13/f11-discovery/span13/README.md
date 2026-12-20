# Two unequal groups at height six

Let a bounded full-dimensional convex three-polyhedron have uniform
volume centroid zero. Write its facet rows as $v\cdot X\le1$.
Assume they form a rooted tree with $|v|^2\le u\cdot v$ at each
child $v$ of $u$. Depth counts edges. **A tree of height six is
impossible in any of the following cases.**

1. **Pivot.** All paths reaching depth four pass through one depth-two row.
2. **Unique.** All paths reaching depth three pass through one of
   two depth-two rows $a,b$. Only paths through $a$ reach depth five.
   Exactly one row has depth six.
3. **Switch.** As in case 2, but replace the last condition by requiring
   all paths through $a$ reaching depth four to share a depth-three row.

No other multiplicities, distinct inclinations, strict blockers or
symmetry are required. In particular $a,b$ may have the same parent.

## Pivot

Use the [two planes argument](../height5-new/README.md) with the
following changes. Normalize the root $e$ to length one. The pivot
$q=n u$ at angle $g$ to $e$ now has $n\le C_2(g)=(1+\cos g)/2$,
where $C_k(t)=\cos^k(t/k)$. All exterior rows have depth at most
three. Since $C_4(\pi)<1/3$, projection of $-e/3$ along $-e$
forces $1/n\le3C_5(\pi-g)$ by the [chain bound](../outer13/README.md).
This excludes $g\ge2$ since $3C_2(2)<1$.
The ordinary pivot triangle comparison on $[.26,2]$ with this norm
cap, that reciprocal bound and exterior $C_4(\pi-|d|)$ gives
30 terminal intervals, excluding all of them.

For $g<.26$, project **both** $-e/3$ and $-q/3$ along $-u$.
An exterior row scores at most $C_4(\pi-.26)<\cos(.26)/3$.
Hence some descendant scores at least $\max(n,\cos g)/3$.
This step is needed because $n$ can exceed $\cos g$.
It gives $n\ge\cos g/(3C_5(\pi))>.92$. Divide all rows by $n$.
The first child on the winning path has angle $b$ and norm $m$
with $m\le\cos b$ and $1/m\le3 C_4(\pi-b)$, so $.25<b<1.3$.
As in the linked proof, the last triangle comparison now uses exterior
$$
 \max(C_5(\pi-|d|), C_4(\pi-|d|-.26)/.92)
$$
in addition to the ordinary last bound. The first term covers every
row at or below the pivot, the second all other rows. Sixteen
terminal intervals give the contradiction, including when $g=0$.

## Two groups

Use the coordinates, closed angle boxes, parent and anchor lower
scores, coupled product upper bound, negative thirds and triangular
moment comparisons of [the height-five proof](../focus/pair.md).
There is no ordering of the two inclinations and no old root here.
The free rows of depth at most two use $r F_3(z/r)$ for a direction
of norm at most $r$ with axial score $z$. Here $F_k(t)=C_k(\arccos t)$.
The groups anchored at $a,b$ use respectively $F_5,F_3$ with
their own axis and norm multiplier. The perspective is increasing
in $r$ as in the linked proof.

For $k=3,5$, put $w=\cos(\arccos(t)/k)$ and $t=T_k(w)$ with
$T_3=4w^3-3w$ and $T_5=16w^5-20w^3+5w$. For
$\cos(\pi/k)<w\le1$, $T'_k>0$ and the tangents of $F_k$ have
intercept and slope
$$
 (2w^3,w^2)/(4w^2-1),\qquad
 (4w^5(2w^2-1),w^4)/(16w^4-12w^2+1).
$$
Differentiate $w^k$ with respect to $T_k(w)$. The two slopes decrease
with $w$, their derivative numerators being $-2w$ and
$4w^3(1-6w^2)$ respectively. Thus these are global upper bounds,
including the left endpoint by continuity. Floating point only suggests
$w=j/2^{14}$. The reader checks the domain and recomputes both
coefficients independently using rational differentiation. At scale
$S=2^{32}$ both are rounded up with one additional intercept unit
to allow negative arguments. An early experiment with a wrong power
of the denominator in the quintic intercept was discarded.

### Unique terminal

For a support probe with $z=-S$, let $J$ bound all nonterminal
scores from above, increased to at least zero, and $H\ge J$ bound
all scores. Here nonterminal means every row except the unique
depth-six row $p$, so in the long group $J$ only needs $F_4$.
By [the squared-slack identity](../transfer165/README.md), $-e$
is a sum of rows with coefficients in $[0,1]$ of total at most
three. Consequently $H+2J\ge S$. Without uniqueness we only use
$3H\ge S$.

For a section, write $R_i=(N-|i-N|,i-N)$ for $0\le i\le2N$.
The actual negative rays are a common linear image of these
coordinates, including the scale. Write $H_i,J_i$ for the same
bounds on those rays, raised to at least one integer unit. Actual
support is at most $\max(J_i,p(R_i))$, with $p$ now denoting one
linear functional on the ray coordinates. Only indices with
$J_i<H_i$ can improve. If there are at least two, take the closed
index interval between the first and last such indices. Increase
the first coefficient of $p$ until one constraint $p(R_i)\le H_i$
in the interval binds. This is possible since every first coordinate
is nonnegative and some are positive. This only raises the bounds
inside, and we keep the original bounds outside.

Try every possible binding index $i$. For each other improving
index $j$, put $s=\operatorname{sign}(j-i)$ and $k=i+s$.
Since $\det(R_i,R_k)=sN$ and $s\det(R_i,R_j)\ge0$, expansion in
that basis gives
$$
 p(R_j)\le s\big(H_i\det(R_j,R_k)+H_k\det(R_i,R_j)\big)/N.
$$
Round up, take the smaller of this and $H_j$, then the larger
with $J_j$. Recompute only affected negative triangles, using
$S^6$ in place of $S^4$ because the heights in $R_i$ omit $S$.
The negative lower sum must strictly exceed eight times the positive
upper sum for **every** binding choice. This use of a single row
across a fan does not assume that it wins on any particular ray.

### Switching the anchor

Let $\alpha=2\arctan(768/4096)$. For inclination of $a$ at least
$\alpha$, use the ordinary two groups without the unique-row test.
Otherwise replace $a$ by the common depth-three child, using $F_4$.
Its inclination $\theta$ spans $[0,\pi]$. Its radius spans $[0,1]$
using the first delta index divided by $2P$ instead of an angle.
Use only its own lower score when positive, with no parent lower
score. Its radius is bounded by $C_3(\theta)$ and, for
$\theta>\alpha$, also by $\cos(\theta-\alpha)$.
When $\theta\ge2\alpha$ multiply the latter by $C_2(\alpha)$.
Indeed the edge gives $C_2(v)\cos(\theta-v)$ at inclination
$v\le\alpha$ of $a$. In the feasible positive range its logarithmic
derivative is $\tan(\theta-v)-\tan(v/2)\ge0$ in that last case.
Intervals entirely below the required radius are discarded.
The switch includes equality at the threshold.

All other children of $a$ are leaves. Their score is bounded by
$$
 \tfrac12\left(r+\max_{0\le v\le\alpha}
 (z\cos v+\sqrt{r^2-z^2}\sin v)\right)
$$
by the blocker ball with diameter $[0,a]$ and $|a|\le1$.
Take the maximum with the free bound. This last allowance covers
T7048, with an extra child on the long side. No extension to
unrestricted outside depth-three rows is claimed. A trial with
$F_4$ for all outside rows in the unique test exhausted its split budget.

## Reproduction

Run these commands here under Python with assertions enabled.

```
python -IBS pivot.py
python -IBS check.py
python -IBS count.py
python -IBS ../focus/pair.py
```

The untrusted probe suggestions and initial subdivisions came from
[records 23–25 of the pinned public calculation](../section/TRANSFER.md).
The three local files encode the refinements in the same preorder
format as [pair.json](../focus/pair.md). The reader checks
all leaves and full input consumption. The refinements include extra
splits and replacement probes where the suggested test was insufficient.
Only the standard library and readers are needed.

| Test | Discard | Support | Section | Split |
|---|---:|---:|---:|---:|
| Unique | 90 | 2,275 | 5,167 | 7,531 |
| High | 168 | 766 | 9,668 | 10,601 |
| Low | 107 | 362 | 1,121 | 1,589 |

Relative to [444d968d](../focus/open.jsonl) with central credit
the three conditions in theorem order add 7, 47 and 11 F13 trees.
Height six falls from 88 to 23. F12 falls from nine to zero at this
height. Without central credit the height-six counts remaining are
0, 2 and 25 for F11, F12 and F13 respectively. The path and recursive
tree predicates agree on the entire three censuses. No change to
production verification is involved.
