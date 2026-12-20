# Side leaves at depths six and seven

**Theorem.** Under the [eleven-edge theorem](arc.md), allow any number
of extra leaves at depths six and seven. Thus the first five levels
each have one row, depths six and seven each have one nonleaf, and
depth eleven has one row. The tree still has height eleven. As before, the body has
uniform volume centroid zero and weak blockers are sufficient.

**Proof.** Write $a_1,\ldots,a_7$ for the shared path below the unit
root $e$, and $z_i=e\cdot a_i$. Use the same first crossing, except
increase the depth-seven cutoff from $3/4$ to $4/5$. A row with
root coordinate at most $-1/3$ exists. If it is an extra leaf, its
parent $p=a_5$ or $a_6$ has already crossed or some earlier row has crossed.
Indeed, otherwise $e\cdot p>.35$ and the diameter ball $[0,p]$ gives
the leaf score on $-e$ at most $(|p|-e\cdot p)/2<1/3$.
Thus a crossing through depth five uses exactly the earlier tests,
with all extra leaves in the crossing subtree. If no crossing has
occurred by depth five, a mark at or below $a_6$ is required.
Likewise, if there is no crossing by depth six, a mark
at or below $a_7$ is required.

Suppose no crossing occurs through depth seven. Put $a_7=n u$ with
$|u|=1$. As in the earlier proof $n>4/5$ forces nonpositive scores
on $-u$ for the ancestors. Indeed, an ancestor more than
$\pi/2$ from $u$ would force a total turn above $3\pi/4$ because
$\angle(e,u)<\pi/4$. This contradicts $n\le C_7(3\pi/4)<3/4$.
The one or two edges from the parent $p$ of any extra leaf to
$a_7$ give
$n\le (|p|+p\cdot u)/2$. Each extra leaf therefore scores at most
$$
 \frac{|p|-p\cdot u}{2n}\le \frac{1-n}{n}<\frac14
$$
on $-u$ after division by $n$. All descendants through depth ten
score at most $1/4$ in these units, and the unique terminal row scores
at most $C_5(\pi)<1/2$. The [squared-slack weights](../transfer165/README.md)
for $a_7$ are at most one each and sum to at most three.
Their weighted score must equal one, contradicting those bounds.

For crossings six and seven apply the ordinary
[fan comparison](arc.md) without interval pricing, with the increased final
cutoff and side leaves at the fifth and sixth ancestors.
For a ray $W$ on the positive fan with $|W|\le r$, if $v$ bounds
$p\cdot W$ below, the diameter ball bounds every extra leaf's score
on $-W$ above by $(r-v)/2$. Take the smaller of this bound and the
generic chain bound at the leaf depth before taking the maximum with other groups.
The positive witnesses are unchanged. The additional comparisons
give the required strict contradictions.

**Replay.** Run `python -IBS arc.py` for the first four crossing
depths, then `python -IBS leaf.py`. The two replacement tests use
92 and 106 closed boxes. A trial with final cutoff one hit the
resolution guard. At thirteen labels this adds **T12418** to the
three earlier exclusions and independently covers [T12457](six.md). This is a research result only.
