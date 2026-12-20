# One shift before the four-anchor test

**Theorem.** In the [same geometric setting](README.md), suppose a
tree has height nine, the root $O$ has just one child $r$, and the
tree at $r$ satisfies the [four-anchor conditions](../walk8x/README.md).
Such a tree is impossible. In original depths, paths of length
$4,5,7,9$ must respectively share a vertex at depth $3,4,5,6$.
No bound on the number of children of $r$ is required.

**Proof.** Normalize $O$ to unit length. The child $r$ has norm $n$
and makes angle $g$ with $O$. The edge gives $0<n\le\cos g$,
so $g<\pi/2$. Projection in direction $-O$ gives
$1/n\le3C_9(\pi-g)$ in the [triangle notation](../outer13/README.md).
We claim $\sin g/n<1.15$. For $g\le .3$ this follows from
$3\sin(.3)<1.15$. For the remaining range assume the contrary.
Test the triangle based at $O$ with $r$ as anchor, using nine
projection factors and exterior $C_2(\pi-|d|)$ for the single old
root. On an angle interval $[a,b]$ one may bound $n$ by
$\min(\cos a,\sin(b)/1.15)$ if $b\le\pi/2$ and by $\cos a$
otherwise. Eight terminal intervals exclude $[.3,2]$ under this
assumption.

Rescale so $r$ is unit. Now $O_z=O\cdot r\ge1$ by the edge
inequality and $|O_\perp|<1.15$ by the claim. The parallel case is
included. Apply the four-anchor test at $r$ with all its original
caps, thresholds and shared paths. In each selected plane let $x$
point toward the transverse side of the anchor. For the negative rays
$(-\cos d,\sin d)$, $|d|\le1.56$, increase the free projection bound
by taking its maximum with
$$
 -\cos d+\max(1.15\sin d,-\eta\sin d).
$$
If $O_x\ge-.75$ take $\eta=.75$. Otherwise take $\eta=1.15$.
This includes the old row in every support test and leaves the
negative axis bounds unchanged. In the second case $O$ also forces
$z-.75x\le1$ in the part of the positive triangle where $x\le0$,
since $H=z+\lambda x\ge0$ forces $z\ge0$ there. This permits
the [wedge removal](../walk13/README.md#two-disjoint-subtractions)
$1/\lambda-1/(\lambda+.75)$ from twelve times the positive moment.
It is disjoint in area from the parent corner at $x\ge0$. As for the
original corner, use the largest upper bound over the reciprocal
interval to compute a common removable fraction. Thus interpolation
still applies. Each modified comparison contradicts the central-plane
moment inequality on its prescribed range, exhausting the four steps.

**Replay.** Run `python -IBS advance.py` in this directory. The
[original reader](../walk8x/direct.py) accepts an optional pair
of extra support function and wedge coefficient in billionths.
Its original call with no extra argument reproduces the same four
counts as before. In the two cases above the numbers of terminal
angle intervals and boxes, in order of increasing anchor depth, are

| Case | Depth two | Depth three | Depth four | Depth five |
|---|---:|---:|---:|---:|
| $O_x\ge-.75$ | 59 / 213 | 102 / 432 | 81 / 251 | 13 / 16 |
| $O_x\le-.75$ | 11 / 26 | 21 / 53 | 15 / 29 | 7 / 7 |

The closed cases overlap safely at the boundary. A trial with
arbitrary additional root leaves replaced the old row's support by
the support of its whole diameter ball. This weakened the first
comparison too far. This proof requires a unique child of $O$.

The [frozen focus census](../focus/open.jsonl) gives the following
research counts, checked by path prefixes and subtree heights under
both dependency settings. The second column includes overlap with
[the two-shift proof](GENERAL.md).

| Facets | One shift | Additional after two shifts | Combined |
|---|---:|---:|---:|
| 11 | 8 | 1 | 8 |
| 12 | 41 | 9 | 43 |
| 13 | 166 | 49 | 183 |

Together these arguments leave 68 of the original 251 height-nine
F13 shapes. They do not use the pinned public proof program.
