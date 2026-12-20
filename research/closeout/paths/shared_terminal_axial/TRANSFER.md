# Transferring the radius and predecessor bounds

This is a reduction to [GENERAL](GENERAL.md) and [ANGLES](ANGLES.md).
It does not assume the desired exclusions. Use the same hypotheses as
the named prefix results, including the long-arm axial witness where
required. Those results are inputs, not reverified by this note.
Here $S,L$ mean short and long. The letters in the source specifications
can denote the opposite ordering. The common proof marks $S_3,L_3$ for
5+7 and $S_2,L_4$ for 4+8, not every first-crossing pair.

## Normalisation

Write $a_i=r_i/G_i(d_i)$, with $d_i$ the axial cosine. The condition on
the short radius is $143p\ge50(1+u)$. The long condition is
$.8G_2(v)\le q\le G_2(v)$. For $j>2$ the ratio $G_j/G_2$ is increasing
in the angle $\theta=\arccos v$ since the logarithmic derivative is
$\tan(\theta/2)-\tan(\theta/j)\ge0$. Thus $G_j\ge G_2$; for a
lower-bound conversion on an interval check only the upper cosine.
The endpoint $v=-1$ in the short floor follows directly by positivity.

* On 5+7 the floor $a_{S3}>.77$ in [e28angle](../spec57/e28angle.md)
  gives $p>.385(1+u)$. On 4+8, $a_{S2}>.78$ from
  [z41prefix](../spec48/z41prefix.md)
  gives $p>.39(1+u)$. Both suffice for the short floor.
* On 5+7 the basic $a_{L3}>.67$ suffices through $v=.2288$.
  When $d_{L2}\ge .8$, [e28high](../spec57/e28high.md)
  gives $a_{L3}>.78$, sufficient through $v=.8$.
* On 4+8 the basic $a_{L4}>.616$ suffices through $v=.2222$.
  If $d_{L2},d_{L3}\ge2/3$, [h42radius](../spec48/h42radius.md)
  supplies $a_{L4}>.8$ and $v<2/3$, hence the lower radius condition
  whenever this marking is in range. That result requires a long
  pole with axial component at most $-1/3$.

## Early rows

The first pole is in the unit diameter ball. The bounds $r_2\le(1+d_2)/2$
and $r_3\le(2+d_3)/3$ imply the 1.175 ball as soon as
$d_2\ge20/27$ and $d_3\ge80/101$, respectively. The short predecessor
condition $d_{S2}\ge.7926$ for 5+7 therefore handles its early ball;
$d_{S2}\ge.8$ is a sufficient branch. For 4+8 the short predecessor
is $S_1$ and membership of the unit ball alone does not give the
requested cosine. Similarly $2/3$ does not suffice for either long
threshold by this calculation.

A sufficient first-pole test uses $u,p$ rather than the unknown $S_1$.
Let $c=.7926$, $\alpha=\arccos c$, $\theta=\arccos u$. If
$\theta\le2\alpha$ and $2p-u\ge\cos(2\alpha-\theta)$, then
$d_{S1}\ge c$. Indeed $S_1=(e+m)/2$, $\|m\|\le1$, and
$m\cdot n_{S2}\ge 2p-u$. The right hand side is positive under these
hypotheses. The direction of $m$ is within $2\alpha-\theta$ of $n_{S2}$,
so its angle to $e$ is at most $2\alpha$. The direction of $e+m$ stays
within half that angle since $\|m\|\le1$.

## A sufficient cap for the long arm

For long pivot depth $j=3,4$ put $m=j-2$. If the preceding cosine is
$d$, the link implies
$$
q\le \frac{m+d}{m+1}\left(dv+\sqrt{1-d^2}\sqrt{1-v^2}\right).
$$
Divide by $G_2(v)$. On each rectangle $d\ge d_0$, $.10\le v\le V$
below, the result decreases in $d$ and increases in $v$. The first
derivative test is the one in GENERAL. For the second, the sign is
that of $d-\sqrt{1-d^2}\sqrt{(1+v)/(1-v)}$. The worst derivative
checks are both at $(d_0,V)$. At that corner the ratio is strictly
below one for both depths.

| $V$ | .10 | .30 | .50 | 2/3 | .80 |
|---|---:|---:|---:|---:|---:|
| Sufficient $d_0$ | .90 | .92 | .95 | .97 | .98 |

Consequently all such rectangles are excluded if the stated lower
floors, early rows, short predecessor and remaining common conditions
hold. In particular the full marked $v$ interval is excluded on 5+7
with $d_{S2}\ge.8$ and $d_{L2}\ge.98$ under the prefix results.
On 4+8 with $d_{L2}\ge20/27$, $d_{L3}\ge.97$ and the short cone test,
the selected $L_4$ branch is excluded for $.10\le v<2/3$ under
h42radius. The stronger ball and radius conditions may also be checked
directly even when these sufficient thresholds fail.

Replay `python -B transfer.py` for the rational endpoint comparisons.
The derivative tests are squared only after checking signs. The
Chebyshev tests use a rational lower abscissa on the increasing branch.

## Why this is still a partial transfer

The full selection in [z41ko](../spec48/z41ko.md)
permits six markings. A selected $L_2$ or $L_3$ does not imply the
early-ball assumptions through $L_3$, and $L_4$ need not have cosine
at least .10. On 5+7 the [short-arm cases](../spec57/l26short.md)
also distinguish $S_2$ from $S_3$. A common proof covering every
angle is not by itself a proof that every marking is admissible.


## Independent failures of the two transfer steps

Run `python -B limits.py`. For **each** of 5+7 and 4+8 the two extra
rational configurations satisfy the strict comparison tree (including
absence of extra comparisons), full dimension, exposed poles, strict
containment of the reflected third, and a long terminal axial witness.
The pivots have opposite transverse directions. Both radius floors,
the long cosine interval and every early ball hold. All long poles
before the mark have cosines above .8.

* In `cap` the short predecessor passes but $q>G_2(v)$.
* In `cone` the long cap passes but the short predecessor has cosine
  below .7926.

The script gives the coordinates by rational recurrence. It squares
the radius tests after multiplying through by the positive radius and
checking the sign. In all four examples the axial section moment ratio
exceeds 12, violating the necessary centred bound of 8. Thus neither
missing hypothesis follows from the listed geometric conditions even
with the other hypothesis imposed. These examples do not satisfy the
centred problem. One can still use centring to exclude the excess
radius or small predecessor directly.
