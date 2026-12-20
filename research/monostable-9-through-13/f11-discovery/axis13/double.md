# Two deepest siblings with earlier side leaves

**Theorem.** In the [weak blocker setting](crown.md) at height eleven
keep the unique rows at depths one through four and the unique nonleaf
at each depth from five through seven. Require exactly one row at depth
ten and exactly two at depth eleven. This tree is impossible. The
statement allows arbitrarily many extra leaves at depths five through
seven and arbitrary branching at depths eight and nine consistent with
the conditions above. Initial copies of the root are allowed as in
the linked proof.

**Proof.** Use the same crossing cutoffs as in the
[side-leaf comparison](crown.md), including $c_7=4/5$. A marked row
with axial coordinate at most $-1/3$ belongs to the first crossing
subtree by the same argument. In the absence of a crossing through
depth seven, put $a_7=n u$ with $n>4/5$ and $|u|=1$. Score the rows on
$-u$ and divide by $n$. Each row other than the two deepest siblings
scores at most $3/10$ as before. Each sibling scores at most
$C_5(\pi)<7/20$ by the four edges followed by projection. The largest
three nonnegative scores therefore sum to strictly less than one. This
contradicts the [squared-slack representation](../transfer165/README.md)
of $-a_7$ with coefficients at most one and total at most three.

Every crossing now gives a contradiction.

* At depths two through four the entire collection of side leaves lies
  in the crossing subtree. Use the [common parent test](twin.md)
  unchanged. Only cutoffs up to the crossing depth enter the comparison.
* At depth five the same common parent test applies after enlarging the
  exterior bound. For a fan ray $W$ with length at most $r$ and a lower
  score $v$ on the fourth ancestor, the score of each extra child of
  that ancestor on $-W$ is at most $(r-v)/2$ by the blocker ball. Take
  the minimum with the ordinary depth-five chain bound. Include the
  result in the maximum over all exterior rows before pricing the
  common interval. The siblings and their parent remain inside the
  crossing group. The tangents, interval calculation and positive
  witnesses are unchanged.
* At depths six and seven the [combined leaf tests](crown.md) are
  ordinary fan comparisons. These branches of [the reader](arc.py)
  never use interval pricing. Their chain bounds apply separately to
  every terminal, regardless of multiplicity.

**Replay.** Run `python -IBS twin.py` for the first three crossings and
`python -IBS crown.py` for the last two. Run `python -IBS double.py`
for the sharper scalar estimate, the one additional comparison at
depth five (300 closed boxes) and the independent tree predicates.

On thirteen labels this adds **T12051** to the previous union. Its
original height is ten. One copy of the root puts the spare leaf at
depth five and the siblings at depth eleven. The copy carries zero
weight in the original facet identities. No change to the body or
the trusted verifier is involved.
