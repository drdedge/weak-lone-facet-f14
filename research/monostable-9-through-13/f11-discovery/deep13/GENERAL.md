# Two shifts with one more free level at each early anchor

**Theorem.** Under the [height-nine theorem's hypotheses](README.md),
relax the common-vertex conditions below $p$. Relative to $p$, require
only that paths reaching depth four share a depth-two vertex, paths
reaching depth five share a depth-three vertex and paths reaching depth
seven share a depth-four vertex. The height remains seven below $p$.
The impossibility conclusion still holds.

**Proof.** Use the same bounds on the two ancestors $O,r$. Their
derivation uses only the original two unique-child conditions and
height seven below $p$. In the new frame at $p$ use exactly the
[three successive anchors and parent corner](../walk13/README.md)
with $G=.55$, $J=.28$. The new hypotheses are precisely those of its
unshifted seven-level argument. For instance on the middle test
any depth-four row outside the selected group descends in two steps
from the first anchor, whose inclination is at most $G$. Hence its
score on ray $w_d$ is at most $C_2(G)C_3(\pi-|d|-G)$, as in the
linked argument. In particular the score of every exterior label
on the negative axis remains below $1/3$ in all three tests. The
same thresholds, radius caps, reciprocal upper bounds and three
contradictions therefore suffice if the two added rows are included
in the exterior bounds.

Use the three transverse cases of [the two-shift proof](README.md).
The additional support function for each mode is `ninth.old`, taking
the maximum with the ordinary free bound. In the first mode apply
the positive triangle with only the parent-corner subtraction. In the
second mode add the wedge removal from the two-shift proof. The corner
lies in $x\ge0$ and the wedge in $x\le0$, so both subtractions can be
used simultaneously. Here the tilt $\lambda$ used by the walk reader
is at most $1/2$. Indeed if $n\le1$ is its midpoint norm, the starting
slope is bounded by $n(1+n)/4$ and the multiplier in the wedge mode
does not exceed one. Floors in the slope choice can only decrease it.

For the second mode a constant effective wedge parameter $1/10$
works for all such tilts. Specifically the fraction
$$
 A(\lambda)=\frac{(1-\lambda/1.6)^4}{1+\lambda/1.6}
$$
removed in units of $1/\lambda$ satisfies
$A(\lambda)\ge1/(1+10\lambda)$. Its reciprocal is convex on
$[0,.5]$ as a product of two positive increasing convex functions.
It equals one at zero, and at $.5$ it equals
$21\cdot16^3/11^4<6$. The secant gives the claim. Thus the walk
reader can use the same uniform fraction rule at both reciprocal
endpoints with effective parameter $.1$. This step compares the
*integrated losses* and does not assume that a pointwise inequality
$z-.1x\le1$ holds.

In the third mode retain the reverse slope $H=z-.45x$ and the same
positive bound from the two old restrictions $z\le1$ and
$O\cdot X\le1$. No positive corner subtraction is required. For
the negative fan take the largest norm from the new walk cap and
the new ordinary exterior bounds, together with those of the third
mode. The fan rays are a subset of the same angular range
$|d|\le1.56$ used for the walk estimates. This proves the claimed
extension using the verified strict comparisons below.

## Replay and coverage

Run `python -IBS general.py` here. It checks the predecessor including
the two old-ancestor norm and angle tests. Only the 30 intervals for
those initial restrictions are needed from the predecessor. The
remaining parts use the following counts of terminal angle intervals
and, after any reciprocal splits, boxes.

| Mode | Outer | Middle | Last |
|---|---:|---:|---:|
| Ordinary | 131 / 666 | 48 / 109 | 15 / 15 |
| Wedge | 115 / 501 | 30 / 70 | 9 / 9 |
| Reverse | 20 / 20 | 13 / 13 | 5 / 5 |

The two normal modes use [the walk reader](../walk13/walk.py)
with an optional third entry of the mode tuple specifying the
additional support function. A two-entry tuple retains its original
behavior. Its original replay still returns 694 intervals and 2,943
boxes. This change is limited to research readers.

The independent path-prefix and subtree implementations agree.
The [frozen focus ledger](../focus/open.jsonl) has **7, 34 and 134**
matching open shapes at F11, F12 and F13 respectively in either
dependency setting. These totals **include** the 7, 32 and 117 from
the earlier two-shift test. The extension therefore adds two F12
and 17 F13 research exclusions. It leaves 117 of the 251 height-nine
F13 shapes from that checkpoint.
