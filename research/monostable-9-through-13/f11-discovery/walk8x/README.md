# Four anchors at height eight

**Theorem.** In the [uniform centroid setting](../walk13/README.md),
a weak blocker tree of height eight is impossible under the following
conditions.

| All paths reaching depth | Pass through a shared vertex at depth |
|---:|---:|
| 3 | 2 |
| 4 | 3 |
| 6 | 4 |
| 8 | 5 |

Depth counts edges. Any number of depth-two branches from the original
root is allowed. These can violate the old-root hypothesis of the
[three-anchor test](../walk13/README.md). The proof here stays in the
original root coordinates. It requires no signature assumptions,
uniqueness of a deepest path or coefficient caps on facet weights.

## Proof

Use the [centroid, chain and opposite-moment estimates](../outer13/README.md),
including the positive triangle and interpolation in reciprocal radius.
Keep the unit root $r$ fixed, and select any depth-eight path. Its rows
at depths $i=2,3,4,5$ are the four shared anchors. For an anchor $n u$
at inclination $g$ write $k=9-i$. Its projection group consists of
itself and all descendants. It has at most $k-1$ further edges,
so its projection on a unit ray at angle $B$ to $u$ is at most
$n C_k(B)$ with $C_j(B)=\cos^j(B/j)$.

Set $G_2=.75$, $G_3=.55$, $G_4=.30$ in radians. Test the anchors
in increasing order, using $g\ge G_i$ for $i=2,3,4$ and
$g\ge G_4$ for $i=5$. Each contradiction allows us to assume the
strict upper inclination bound on that anchor at the next step.
For the negative rays at angle $|d|\le1.56$ from $-r$, write
$D=\pi-|d|$. The following bounds cover **all** rows outside the
current anchor group.

| Depth | Upper projection bound |
|---:|---|
| 2 | $C_3(D)$ |
| 3 | $\max\{C_3(D), C_2(G_2)C_2(D-G_2)\}$ |
| 4 | $\max\{C_4(D), C_3(G_3)C_3(D-G_3)\}$ |
| 5 | Maximum of the preceding row and $C_4(D-G_4)$ |

Indeed at the first step every exterior row is at depth at most two.
At the second step an additional exterior depth-three row is a child
of the preceding anchor. If the latter has angle $x<G_2$, the
projection is bounded by $C_2(x)C_2(D-x)$. At the third step the
exterior rows at depths four and five are at most two edges below
the depth-three anchor, hence use $C_3(x)C_3(D-x)$ with $x<G_3$.
Both products increase up to $x=D/2$ by differentiation, and
$D/2>G_2>G_3$ throughout the grid. At the fourth step additional
exterior rows at depths six and seven are at most three edges below
the depth-four anchor, giving the last term. This explains the gain
from retaining earlier inclinations when bounding side branches.

All four axis bounds are strictly below $1/3$. Consequently the
centroid support of $-r/3$ along $-r$ comes from the anchor group
and $1/n\le3 C_k(\pi-g)$. At the last step $g\le G_4$ is impossible
since $C_4(\pi-G_4)<1/3$ and $n\le1$. The upper inclination cutoff
2 is valid by $n\le C_2(g)$ for depth two and
$n\le\cos(g-G_{i-1})$ at later depths when $g\ge2$. These caps
are below $1/3$ there, already impossible. An edge with a nonacute
turn cannot occur.

The first norm cap is $C_2(g)$. At depths $i=3,4$ use $C_i(g)$
up to $g=iG_{i-1}/(i-1)$, then
$$
 C_{i-1}(G_{i-1})\cos(g-G_{i-1}).
$$
For a preceding inclination $x\le G_{i-1}$ the expression
$C_{i-1}(x)\cos(g-x)$ bounds $n$ in the second range by the
edge and increases in $x$ on the feasible interval $g-x<\pi/2$.
Both caps agree at the transition. At depth five use simply
$\cos(g-G_4)$.

Apply the [parent corner subtraction](../height5-new/FORK.md)
at every depth. Exactly as in the [three-anchor proof](../walk13/README.md),
the depth-two anchor uses the parent's diameter ball, and all later
anchors use $A=n\cos G_{i-1}/\cos(\max(0,g-G_{i-1}))$ as a lower
bound on the parent's axial component. The denominator is positive by
the edge condition. No old-root wedge is used. On each closed box the
same lower loss applies throughout, allowing Brunn–Minkowski
interpolation after the common factor correction. The strict
comparisons reject the tested inclinations successively. The last
step exhausts the axis possibilities, proving the theorem.
A parallel anchor in the first three steps already satisfies the
small-angle alternative and needs no plane.

## Verification

Run `python -IBS direct.py` for the integer enclosure using
[the same rounding conventions](../walk13/README.md#replay-and-comparison).
The negative rays are $.02$ apart. The four tests respectively use
51, 102, 81 and 13 terminal angle boxes. Including splits of the
reciprocal radius, their final box counts are 163, 432, 251 and 16,
including infeasible boxes. No external proof archive is needed.

Run `python -IBS count.py` for the two independent predicates by
path prefixes and recursive subtree heights. The frozen reference
is [open.jsonl](../focus/open.jsonl) at `444d968d` using central
credit. The final column subtracts both the three-anchor and
four-anchor theorems only, before any other concurrent results.

| Facets | Raw matches | Within frozen list | Additional after walk13 | Left after both |
|---|---:|---:|---:|---:|
| 11 | 41 | 9 | 1 | 10 |
| 12 | 166 | 50 | 9 | 78 |
| 13 | 580 | 215 | 50 | 493 |

These counts concern whole-tree research exclusions.
There is no production verifier change.
