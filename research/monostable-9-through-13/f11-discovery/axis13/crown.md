# Arbitrarily many leaves at three successive levels

Consider the [uniform solid with weak blocker edges](arc.md).
Suppose the height is eleven, with exactly one row at each depth
one through four, exactly one nonleaf at each depth five through
seven, and exactly one terminal at depth eleven. Branching below
depth seven is unrestricted subject to that terminal condition.
**Such a tree is impossible.** Formal copies of the root in a chain
before the original root are allowed, counting toward the height.

### A stronger stopping estimate

Follow the [depth-five leaf proof](fifth.md) with the final cutoff
$4/5$. If no crossing occurs through the parent of an extra leaf,
its negative root score is strictly below $1/3$. For depth five
use the bound on $s-z_4$ of the linked proof for every such leaf.
At depths six and seven the parent has axial coordinate greater
than $.35$, so use its diameter ball. A mark on a leaf therefore
forces a crossing at or above its parent, just as in the single-leaf
case. This keeps the mark in the crossing subtree.

If no crossing occurs put $a_7=n u$ with $n>4/5$ and $|u|=1$.
The [ancestor argument](leaf.md) yields nonpositive scores on $-u$
for all ancestors. As there, after dividing by $n$ every extra leaf
at depth six or seven scores below $1/4$. For a leaf at depth five
put $p=a_4$, $s=|p|$. Its score after division is at most
$$
 (s-p\cdot u)/(2n)\le 3(s-n)/(2n)
$$
by the three-edge tangent bound. For $s\le.96$ or $n\ge.84$
this is at most $.30$. Otherwise $e\cdot p\ge4s^2-3s>.806$
and $e\cdot u>.80/.84>.95$. Their perpendicular lengths are
less than $.60$ and $.32$ respectively, so
$p\cdot u>.806(.95)-.60(.32)>.57$. This gives the same $.30$
bound even with $s=1$. Thus every row scores at most $.30$
except the unique terminal whose score is below $3/8$.
The three largest nonnegative scores sum to less than one,
contradicting the [squared-slack weights](../transfer165/README.md).
This argument removes the former limit of one depth-five leaf.

### The comparisons and the copies

At crossings two through four every leaf is below the crossing.
Reuse the first three [arc comparisons](arc.md). At crossings five
through seven take the maximum of the exterior bounds for *all*
permitted leaf levels. For the depth-four parent use exactly the
[norm intervals](fifth.md), and for subsequent parents the
[diameter bounds](leaf.md). The same parent bounds apply to any
number of children. The unique terminal and all positive witnesses
are unchanged. Run `python -IBS crown.py` for the last three
comparisons. They use 275, 111 and 146 closed boxes. The first of
these is unchanged from the depth-five proof.

A copied root contributes an equality edge. It preserves the support
function, sections and every mark from the original body. In a
weighted representation give the copies zero coefficient and retain
each actual coefficient once. Even when the row being represented is
a copy, apply the identity at its original facet. All the ancestor,
projection and stopping bounds use weak edges and allow parallel
rows. No integration counts a copy. This reasoning also permits
these initial copies in [the sixth-level test](six.md) and
[the sibling test](twin.md). It does not transfer arbitrary ordered
certificates to a padded tree.

### F13 census

Prepend $11-h$ copies for a tree of height $h\le11$. The direct
tests and equivalent original-depth prefix tests in
`python -IBS ../relay/latest.py` match on all 12,486 inputs.
Their union hits 3,609, with nine new hits compared with 44513015.

* One copy and the new leaf allowance remove T11881, T11985,
  T12024, T12041, T12047 and T12050. T12462 overlaps.
* The sixth-level stopping argument removes T12360 with two copies,
  and T12429 and T12462 with one each. T12462 also meets the sibling test.

The sibling test here requires unique levels through seven. T12051
has two deepest labels and an earlier side leaf, so it receives
no credit from this argument.
