# Stopping at depth six

The [one-terminal calculation](arc.md) also excludes a height-eleven
tree with a unique row at each of depths one through **six**, ten and
eleven. Depths seven through nine may branch arbitrarily subject to
these conditions. All geometric assumptions are unchanged.

Indeed, take the marked path and the same cutoffs. If the path ends
before depth six a crossing is guaranteed by its final negative
projection. Otherwise suppose no crossing has occurred through depth
six. Write $a_6=n u$ and $g=\angle(e,u)$, so $z_6=n\cos g>0.55$.
An ancestor with nonpositive dot product against $u$ forces at least
$\pi-g$ total turn through depth six by applying the spherical
triangle inequality before and after that ancestor. Appending the
final projection angle $g<\pi/2$ gives seven cosine factors whose
product bounds $z_6$ above. Concavity of log cosine gives
$$
 z_6\le C_7(\pi)<0.55,
$$
a contradiction.

Now score the rows against $-u$, dividing scores by $n$. Every
ancestor has nonpositive score. Every descendant except the unique
parent and child at depths ten and eleven has score at most
$C_4(\pi)=1/4$. By the [consecutive-label bound](README.md)
the two exceptional scores have positive parts summing to less
than $0.746$. If one score is nonpositive this uses the corresponding
single-row bound of at most $27/64$. The top three nonnegative
scores sum to at most $0.746+1/4<1$ if both exceptional rows
are used, and at most $27/64+2/4<1$ otherwise. This contradicts
the [squared-slack weights](../transfer165/README.md) at $a_6$.

Thus a crossing at depth two through six is mandatory. Every earlier
row outside its subtree is an ancestor, and the final label is unique.
Exactly the first five comparisons of `arc.py` apply, totaling
**3,559** boxes. Run `python -IBS arc.py` and `python -IBS six.py`.
The second script checks the constants and the independent census.
Among thirteen-label shapes this adds **T12457** and overlaps T12474
and T12480. For a twelve-edge path, the extra blocker comparison
$|a_8|^2\le a_8\cdot a_6$ is now impossible, since reparenting
$a_8$ to $a_6$ gives T12457. The twelve-edge path itself remains
open.
