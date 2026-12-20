# An extra leaf at depth five

**Theorem.** Under the [eleven-edge path assumptions](arc.md), take
the unbranched path of length eleven and add one leaf as a second
child of its depth-four row $p=a_4$. This tree is impossible.
It is T12314 in the thirteen-label enumeration.

Use the same crossing thresholds up to depth six. Raise the last
threshold to $c_7=0.80$. Crossings through depth four lie on the
common stem and are excluded by the first three tests of `arc.py`.
If there has been no such crossing, $z_4=e\cdot p\ge0.13$.
For $s=|p|$ we have $z_4\ge4s^2-3s$ by the
[chain tangent bound](../stem10/README.md). Thus
$$
 s-z_4\le
 \begin{cases}
 0.79-0.13 &s\le0.79,\\
 4s(1-s)\le 4(0.79)(0.21)&s\ge0.79 .
 \end{cases}
$$
Both are below $2/3$. The extra leaf lies in the diameter ball
from zero to $p$. Its score on $-e$ is therefore less than $1/3$.
Consequently the row marked by centroid support must lie on the
main path.

If the marked path reaches depth seven without a crossing then
$a_7=n u$ with $n>0.80$ and $u$ a unit vector. As in the previous
proof all ancestor scores on $-u$ are nonpositive. The three steps
after $p$ imply $u\cdot p\ge 3n-2s$. Dividing by $n$, the extra
leaf scores at most
$$
 (s-u\cdot p)/(2n)\le 3(1-n)/(2n)<3/8 .
$$
The final row scores less than $3/8$ by the depth-four projection
bound. Every other score is at most $1/4$. This contradicts
the top-three inequality. Hence a crossing always occurs.

### Bounding the extra support

For crossings five through seven only the extra leaf requires a
new estimate. Let $W=(z,x)$ be a positive fan ray. The earlier
proof supplies a lower bound $v$ for $p\cdot W$ in real units.
On $-W$ use the smaller of the depth-five score bound and
$(|W|-v)/2$. This already suffices at depth five.

At depth $i=6,7$ set $h=i-4$. Use the norm interval $[0,0.79]$
and the 21 intervals of width $0.01$ from $0.79$ to one. On any
such $[l,R]$ we have
$$
 z_4\ge Z=\max(0.13,4l^2-3l),\qquad
 u\cdot p\ge h m-(h-1)R
$$
with $m$ the lower bound on the crossing norm and $u$ now the unit
crossing direction. The quadratic is increasing on the latter 21
intervals and nonpositive at zero. Also $z_4,u\cdot p\le R$.
When $z\ge0$ use $p\cdot W\ge z Z-|x|\sqrt{R^2-Z^2}$.

If the inclination box avoids the poles, substitute
$$
 p\cdot W=(z-x\cos g/\sin g)z_4+(x/\sin g)(u\cdot p).
$$
Use the upper bound on $\cos g$ if $x\ge0$ and the lower one
otherwise, valid since $z_4>0$. Then take the minimum at both
endpoints of the reciprocal sine interval, since for fixed
coordinates the expression is affine in that parameter. Minimize
each coordinate over its indicated bounds, reversing the selected
endpoint for a negative coefficient. The greatest of all valid
lower bounds, including $v$, gives $v_{l,R}$. Finally the extra
leaf scores at most
$$
 \max_{[l,R]}(R|W|-v_{l,R})/2
$$
on the negative ray. The intervals bound just this one support.
The proof adds no continuous box dimension and uses no assumption
that an entire interval is attained. The reader rounds the lower
bounds down, the square root up and the diameter score up.

Run `python -IBS arc.py` and `python -IBS fifth.py`.
The first three crossings reuse $107+319+2827$ boxes and the last
three take $275+107+123=505$ additional boxes. The new callback
acts only on the depth-four parent of the extra leaf. The default
replay and the trusted verifier are unchanged. This is one additional
whole-tree research exclusion.
