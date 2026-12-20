# Opposed directions through the intermediate cosines

Use the marked centred problem of [GENERAL](GENERAL.md) and
$-1\le\gamma\le-.8$. The following are **inputs** on the actual radii.

| split | short | long |
|---|---|---|
| 4+8 | $p\ge.78G_2(u)$ | $q\ge.80G_4(v)$ |
| 5+7 | $p\ge.77G_3(u)$ | $q\ge.78G_3(v)$ |

See [TRANSFER](TRANSFER.md) for branches supplying them. In particular,
dropping a predecessor condition in this proof does not extend the
domain of an imported radius result.

**Theorem.** Each row excludes the displayed closed rectangle on both
splits. Here $c_A,c_B$ bound the immediate predecessor cosines from
below. A dash means no constraint, even on the sign. No other early
cosines or early ball conditions are imposed.

| $c_A$ | $c_B$ | $u$ | $v$ |
|---|---|---|---|
| .91 | .91 | [0,.85] | [0,.80] |
| – | .85 | [.73,.85] | [0,.80] |
| – | .80 | [.60,.85] | [0,.24] |
| – | .80 | [0,.85] | [0,.05] |
| – | .85 | [0,.85] | [0,.13] |
| – | .91 | [0,.85] | [0,.40] on 4+8, [0,.26] on 5+7 |
| – | – | [.75,.85] | [.75,.80] |

## Removing the earlier cosine conditions

For each negative fan ray $Y$ with $Y\cdot e=-1$, put $l=\|Y\|$.
All poles through depth two have positive support at most
$lG_3(-1/l)$ by padding the turns. This suffices on 5+7.
On 4+8 the only additional earlier pole is $L_3$. If $c_B$ is
specified, $d_{L3}\ge.8$ implies $r_{L3}\le(2+d_{L3})/3\le4d_{L3}/3$.
Take the maximum of the depth-two bound and $.666667(l-1)$.
With no constraint use $lG_4(-1/l)$ for all earlier poles.
Each bound increases with $l$. This treats $L_2$ independently of
$L_3$ and avoids inferring a cone for a pole from a later pole.

## Radius caps and cuts

Always use the physical cap $G_j$ at the upper cosine endpoint $D$.
With a predecessor condition $c$, write $m=j-2$. Also use
$$
 \frac{m+c}{m+1}\big(cD+\sqrt{1-c^2}\sqrt{1-D^2}\big)
$$
when $D<c$ and
$(m+2c)D\sqrt{1-c^2}\le(mc+2c^2-1)\sqrt{1-D^2}$.
This is the [derivative test](GENERAL.md), so substituting the
smallest predecessor cosine and largest pivot cosine is valid.
The code rounds the left side up and the right down. A failed test
merely leaves the physical cap in place. For a specified predecessor
use the [shear cut](SHEAR.md) with $k=c/\sqrt{1-c^2}$ rounded down.
Otherwise use the raw width. Throughout, $.85+.8(.10)<1$.

For the short floor on 5+7 the routine first rounds $.78G_3(u)$
down at the lower endpoint, divides by .78 downwards, then multiplies
by .77 downwards. This uses no stronger hypothesis. The other floors
follow [PREFIX](PREFIX.md). Apply the four-corner tangent test and
ordered terminal saving as in [OPPOSED](OPPOSED.md). Only $u,v,t$
are subdivided. The joins are closed and each nonempty leaf requires
strict positive slack.

## Replay

Run `node shear.js 4 span` and `node shear.js 5 span`.
Columns give $c_A,c_B$ (zero encodes a dash), both $u$ endpoints,
both $v$ endpoints, nodes, leaves, empty leaves and least lower gap.
Scale is one million except for counts.

```text
910000 910000 0 850000 0 800000 9125 4563 6 313
0 850000 730000 850000 0 800000 8047 4024 1 409
0 800000 600000 850000 0 240000 661 331 0 103
0 800000 0 850000 0 50000 35 18 2 221779
0 850000 0 850000 0 130000 33 17 8 604
0 910000 0 850000 0 400000 921 461 9 334
0 0 750000 850000 750000 800000 63 32 0 29380
910000 910000 0 850000 0 800000 4021 2011 5 1360
0 850000 730000 850000 0 800000 2011 1006 0 2717
0 800000 600000 850000 0 240000 141 71 0 3489
0 800000 0 850000 0 50000 179 90 0 5706
0 850000 0 850000 0 130000 117 59 0 1805
0 910000 0 850000 0 260000 159 80 4 5433
0 0 750000 850000 750000 800000 15 8 0 2044953
```

The first row covers the entire stated cosine range with stronger
predecessor assumptions. The other rows trade cosine range for weaker
assumptions. In particular the table leaves open the central rectangle
near $u=v=.45$ with both predecessor cosines near .80.
