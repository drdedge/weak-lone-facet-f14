# Three successive anchors with no terminal counts

**Theorem.** Suppose a bounded full-dimensional convex three-polyhedron
of uniform volume centroid zero has facet rows $v$ in inequalities
$v\cdot X\le1$ arranged in a rooted tree with
$|v|^2\le u\cdot v$ for every child $v$ of $u$. The following
trees are impossible.

* Height seven, with all paths reaching depth four through one depth-two
  vertex, all paths reaching depth five through one depth-three vertex,
  and all paths reaching depth seven through one depth-four vertex.
* Place a new root above any such tree. The new root can have any number
  of additional children that are leaves.

Depth counts edges. The statement allows arbitrary branching subject
to the listed conditions. Weak blocker ties are allowed throughout.
The second case is equivalent to requiring height eight and the pairs
of shared and target depths $(1,2),(3,5),(4,6),(5,8)$.

These conditions cover all three `walk12` alternatives of the
[pinned public calculation](../section/TRANSFER.md) and remove their
terminal count restrictions. No public subdivision or field data are
used. The proof combines the [positive triangle](../outer13/README.md),
[old-root ball](../outer13/branch.md), and
[parent corner subtraction](../height5-new/FORK.md). In particular
no individual facet mass bound or shortest-parent convention is needed.

## The old root

Use $C_k(D)=\cos^k(D/k)$ for $0\le D\le\pi$, $k\ge2$. The
linked triangle proof supplies three facts. A row with norm $n$ at
angle at least $D$ from a unit direction has descendants up to $k-1$
edges below it scoring at most $n C_k(D)$ in that direction. The
polar convex hull contains the negative third of every row. On every
central plane with linear height $H$, the squared half moments satisfy
$I_-\le8 I_+$.

For the second case first normalize the added root $O$ to unit length
and call its nonleaf child $r=n u$, $|u|=1$, $g=\angle(O,u)$.
We have $n\le\cos g$ and $g<\pi/2$. We claim
$$
 n>\max\{10/17,\ (5/2)(1-\cos g),\ \sin g\}.
$$
The old root and any additional leaves lie in the ball with diameter
$[0,O]$, so all score nonpositively on $-O$. Thus
$1/n\le3 C_8(\pi-g)$. For $g\le.9$, their scores on $-u$ are
at most $(1-\cos g)/2<\cos g/3$ since $\cos(.9)>.6$. Testing
$-O/3$ along $-u$ gives $1/n\le3C_8(\pi)/\cos g$. For $g\le.1$
this proves the claim directly. The reader checks the worst endpoint.
For $.1\le g\le2$ assume the opposite. On each interval use the
smaller of the edge cap and the upper bound on the displayed maximum
as norm cap. The upper sine bound is replaced by 2 on boxes ending
at or above 1. Apply the linked ordinary triangle with eight projection
factors at $r$, exterior $C_2(\pi-|d|)$, and the indicated reciprocal
bounds. Fourteen terminal angle intervals yield a contradiction.

Normalize now so that $r$ is unit, also calling the original root
$r$ in the height-seven case. In the second case we have
$$
 O_z=O\cdot r\ge1,\qquad |O|\le1.7,\qquad
 |O|-O_z\le.4,\qquad |O-O_zr|\le1.
$$
The edge gives the first bound, and the previous claim gives the rest.
All facets remain in place. On a ray $w_d=(-\cos d,\sin d)$ in the
plane of $r$ and a unit transverse direction $e$, the old root and
the additional leaves therefore score at most
$$
 E(d)=\tfrac12(1.7-1.3\cos d + (O\cdot e)\sin d).
$$
Indeed the ball bound has first two terms
$|O|(1-\cos d)+(|O|-O_z)\cos d$ in the numerator before applying
the estimates, for $|d|\le1.56$. In the height-seven case we can use
the same allowance with $O\cdot e=0$ and no subtraction.

## The three tests

Below $r$, select a path of length seven. Write $a,b,v$ for its
depth-two, three and four rows. Let $G=.55$ and $J=.28$.
On each test take the plane of $r$ and the chosen anchor $n u$,
$u=r\cos g+e\sin g$, with $g$ its inclination. The exterior bound
is the maximum of $E(d)$ and the listed terms, with $D=\pi-|d|$,
$$
 F(D)=C_2(G)C_3(D-G).
$$

| Anchor | Inclinations tested | Factors $k$ | Norm cap | Other exterior bounds |
|---|---|---:|---|---|
| $a$ | $[G,2]$ | 6 | $C_2(g)$ | $C_4(D)$ |
| $b$ | $[J,2]$ | 5 | $C_3(g)$ up to $3G/2$, then $C_2(G)\cos(g-G)$ | $C_4(D),F(D)$ |
| $v$ | $[J,2]$ | 4 | $\cos(g-J)$ | $C_4(D-J),F(D)$ |

At $a$ the other rows of the seven-level tree have depth at most three.
The test forces $\angle(r,a)<G$. At $b$, any exterior depth-four
row descends two steps from $a$. Writing $x=\angle(r,a)$, the
projection bound $C_2(x) C_3(D-x)$ increases for $x\le G$ because
$G<2D/5$ on the whole ray grid, by the log derivative. This proves
$F(D)$. The middle norm cap follows by maximizing
$C_2(x)\cos(g-x)$ for $x\le G$ when $g>3G/2$. The edge requires
$g-x<\pi/2$, and the product is increasing up to $x=2g/3$ there.
For smaller $g$ use the three-edge bound. This test forces
$\angle(r,b)<J$.

At $v$, all exterior rows below $b$ are at distance at most three
from it, hence use $C_4(D-J)$. The remaining exterior rows are
already covered by the previous bounds. In every test all exterior
bounds are below $1/3$ at $d=0$. Thus a row in the anchor group
supplies the required $1/3$ on $-r$, giving
$1/n\le3C_k(\pi-g)$. The norm caps exclude inclinations above 2
in the respective regimes. In the last test $g\le J$ would already
make the entire group score below $1/3$, since $C_4(\pi-J)<1/3$.
So the three strict comparisons exhaust the cases. At a parallel
early anchor with $g=0$ the corresponding small-angle alternative
applies without defining a transverse direction.

## Two disjoint subtractions

In each plane write $X=(z,x)$ along $(r,e)$, $c=\cos g$, $s=\sin g$,
$H=z+\lambda x$, $\lambda>0$, $1-\lambda c/s>0$. The ordinary
positive triangle is given by $H\ge0$, $z\le1$, $cz+sx\le1/n$.

For the outer and middle tests let $p$ be the parent of the anchor.
The [parent argument](../height5-new/FORK.md#a-corner-correction-valid-on-a-whole-parameter-box)
cuts this triangle by
$A z+(n-Ac)x/s\le1$ for a lower bound $A$ on $p\cdot r$, when
$0<A<1$, $n>c$ and $A>nc$. Two new choices of $A$ suffice.

1. For $a$, $p$ is a child of $r$, so $p\cdot r\ge|p|^2\ge n^2$.
   Write $p=(r+w)/2$, $|w|\le1$. The next edge gives
   $w\cdot u\ge2n-c$. If $c\ge0$ and $0<h\le2n-c$, resolve $r$
   along and perpendicular to $u$ to obtain
   $p\cdot r\ge(1+ch-s\sqrt{1-h^2})/2$. On an interval take
   $h=2N-c_{\max}$ using the norm lower bound $N$, applying this
   improvement only for $0<h<1$ and nonnegative cosine lower bound.
   The square root is rounded up by one integer beyond its floor.
2. For $b$, $p=a$ and $\angle(r,p)<G$. The edge into $b$ gives
   $|p|\cos(\max(0,g-G))\ge n$. Thus
   $A=n\cos G/\cos(\max(0,g-G))$ works, with norm and inclination
   rounded down in this expression.

In addition split $O\cdot e$ into closed intervals
$[-.1,1],[-.3,-.1],[-.6,-.3],[-1,-.6]$. For the first use the
upper endpoint 1 on positive rays in $E$. For the others one may use
zero there. Always use the lower endpoint on negative rays.
If $O\cdot e\le-\delta$ with $\delta=.1,.3,.6$ respectively
in the last three cases, the old root imposes
$z-\delta x\le1$ on $x\le0$ inside the positive triangle because
$z\ge0$. This removes $1/\lambda-1/(\lambda+\delta)$ from
$12I_+$ by the [wedge integral](../outer13/README.md).
The corner removed by the parent lies wholly at $x\ge0$.
Its full intercept vertices have $x=s/n$ and
$x=(1-A)s/(n-Ac)$, and the corner itself has $x=(1/n-c)/s$.
Shortening the intercepts preserves the sign. Hence the two
subtractions can be added, including when their boundaries touch.

## Replay and comparison

Run `python -IBS walk.py` and `python -IBS count.py` here.
The first uses the [same outward integer formulas](../height5-new/FORK.md#exact-replay)
for the parent corner, common factor and negative fan at both
reciprocal-radius endpoints. The wedge adds
$m\delta/(\lambda+\delta)$ to the scaled numerator of the removed
fraction, with $m$ the lower bound on $1-\lambda c/s$. Both losses
are uniform within each closed box. Multiplying the upper bound by
the remaining fraction preserves convexity of its fourth root.
The fourth root of the negative moment has the opposite interpolation
bound by the linked four-volume argument, so the strict endpoint
comparisons suffice. The three tests use 694 terminal angle intervals
and 2,943 terminal boxes after reciprocal splits, including empty boxes.
No external verifier or optimization package is used.

The census uses both path prefixes and recursive subtree heights, and
compares against [open.jsonl](../focus/open.jsonl) at `444d968d`
with its central credit. Counts are relative to this frozen input,
before taking unions with concurrent results.

| Facets | Raw 7 / 8 | New 7 / 8 | Remaining after this theorem alone |
|---|---:|---:|---:|
| 11 | 134 / 42 | 0 / 8 | 11 |
| 12 | 465 / 176 | 10 / 45 | 87 |
| 13 | 1,471 / 641 | 69 / 203 | 543 |

Among the 69 height-seven F13 additions, the independent routing test
finds 47 `walk1`, eight `walk2`, seven `walk3` and seven with no
`route12` match. Routing plays no role in the proof. The unrestricted
height-seven result also applies below the added root. The proof
does not allow a second nonleaf child of that root. Its grandchild
could escape the diameter ball used for $E(d)$. These are whole-tree
research exclusions with no production verifier changes.
