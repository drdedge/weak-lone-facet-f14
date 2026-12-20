# Why the section inequality matters

Run `python -B limits.py`. This exact rational construction has two purposes.

1. Each split really admits comparison configurations inside the parameter
   range of the [seven-ray theorem](README.md), even with a unique axial
   witness. This is a check against an empty parameter range.
2. Even requiring the entire reflected third $-P/3$ strictly inside the
   polar hull $P$, in addition to the comparison links and all valid
   shared-pole support bounds, does not exclude these configurations.
   Additional centroid information is essential. None of these examples
   has volume centroid at the proposed origin.

## Construction

Index the root by 0, the A arm by $1,\ldots,k$ and the B arm by
$k+1,\ldots,12$. Start each arm at $(x,y)=(1,0)$ and update
$$
(x,y)\gets \frac{999}{1000(1+t^2)}(x-ty,y+tx).
$$
The following entries are tangents, in step order. Negate them for B.
Powers in brackets indicate repetitions.

| $k$ | A | B |
|---|---|---|
| 6 | .2 [4], 1 [2] | .35, 1.6, .39 [4] |
| 5 | .26 [3], 1 [2] | .158 [2], 1.67, .39 [4] |
| 4 | .4 [2], 1 [2] | .102 [3], 1.69, .39 [4] |

Give pole $k-1$ height $.001$ and pole 11 height $-.001$.
All other heights are zero, including those of pivots $k-2$ and 8.
Thus $\gamma=-1$. All inequalities are checked on the lifted rows.

## What the checks certify

* Strict orientation against every projected polygon edge proves all 13
  rows are exposed. A nonzero tetrahedron determinant verifies dimension.
* For every ordered pair of distinct poles the sign of
  $p_i\cdot p_j-\|p_i\|^2$ is positive precisely when $j$ is the
  predecessor of $i$ and negative otherwise. The root has no predecessor.
* For each supporting triple orient its normal so the hull lies in
  $d\cdot x\le h$. The tests $h>0$ and $3h+\min_i d\cdot p_i>0$
  certify interior zero and $-P/3\subset\operatorname{int} P$.
  Every facet contains a spanning triple. The polar body is bounded.
* The exact pivot norms, cosines, early ball and sole supplier of axial
  support at least $1/3$ (pole 12) are checked. In 6+6 both A prefix
  cosines at depths two and three exceed $.7926$.
* Intersect consecutive projected constraints in the plane of the first
  two coordinates. The resulting polygon is the section of $K=P^\circ$
  at height zero. For a triangle from the origin to consecutive vertices
  with positive determinant $D$ and sorted linear values $a\le b$, its
  contribution to twelve times the positive squared moment is
  $D(a^2+ab+b^2)$ if $a\ge0$, zero if $b\le0$, and $Db^3/(b-a)$
  otherwise by clipping at zero. Applying this to both signs gives
  $N/M>25.96,27.52,28.48$ for $k=6,5,4$ respectively. All exceed 8.

The conclusion is limited to the stated relaxation. It does not refute
a method combining support bounds with section or volume moments. In fact
the common section certificate excludes all three examples at once.
