# Joining the two sections for every transverse angle

**Theorem.** In the centred comparison problem of [GENERAL](GENERAL.md)
on 4+8 or 5+7, assume the [SPAN](SPAN.md) floors on the actual radii,
and $v\le.8$. Each of the following two alternatives is impossible.

1. Both immediate predecessor cosines are at least .91.
2. The long predecessor cosine is at least .85 and $u\ge.73$.

No other predecessor conditions are used. There is no lower bound
assumed on $v$, no restriction on $\gamma$ and no choice of axial
supplier. In the first alternative there is no restriction on $u$.
The theorem is conditional on the floors at the specified marks.
Their separate provenance matters, especially where the required
long witness or earlier cosine hypothesis has not been proved.

## Negative pivot cosines

Write $z$ for a nonpositive pivot cosine and $j$ for its depth.
For predecessor cosine $d\ge c$ the link gives an upper radius
$$
 \frac{j-2+c}{j-1}\big(cz+\sqrt{1-c^2}\big).
$$
Indeed the bound using the actual $d$ and both sines decreases with
$d$ by the derivative in GENERAL, and the pivot sine is at most one.
A nonpositive right hand side is already impossible.

For $j=2$ we have $c=.91$. The intercept is below $.91(.415)<.39$
and the slope exceeds .39, contradicting the floor $.39(1+z)$.
For $j=3,4$ take the weaker $c=.85$. The intercept is below
$.95(.527)$ for depth four and $.925(.527)$ for depth three.
The slopes exceed .78. By the ratio monotonicity in TRANSFER the
depth-three floor is at least $.77(3\sqrt3/8)(1+z)>.49(1+z)$
for $-1<z\le0$. For depth four the floor is at least
$.80((1+1/\sqrt2)/2)^2(1+z)>.57(1+z)$.
These contradict the corresponding upper lines. At $z=-1$ the
link itself fails. This proves positivity without a numerical grid.

## Closed cover

Use the early support and radius caps of SPAN throughout. With
$t=(1+\gamma)/2$ use the shear test below the indicated join and
the side test of [ANGLES](ANGLES.md) above it. The side test uses
the physical upper short radius and both long radius endpoints.
A zero transverse component is handled by arbitrary completion.

| Alternative | $u$ | $\gamma$ join |
|---|---|---:|
| 1 | [0,.85] | −.40 |
| 1 | [.85,1] | side only |
| 2 | [.73,.88] | −.40 |
| 2 | [.88,.93] | −.75 |
| 2 | [.93,1] | side only |

The raw shear widths stay positive. For short cosine up to .88,
$d+.24\sqrt{1-d^2}$ increases up to .88 and is there below one.
For short cosine up to .93 in the last shear band use
$d+.10\sqrt{1-d^2}<1$. The long cosine is at most .8 throughout,
and both lengths are at most one. The cone checks and radius
convexity are unchanged. The side runs extend to $u=1$, overlapping
at the upper ends. All joins include both boundaries.

## Reproduction

Run `node shear.js 4 join` and `node shear.js 5 join`.
Each side line gives the long predecessor threshold, lower transverse
cosine, short cosine interval, nodes, leaves, empty leaves and least
gap. Unlabelled shear lines have the SPAN format with the upper
$t$ determined by the table. The first eight lines are 4+8.

```text
side 910000 -400000 0 1000000 277 139 7 30569
side 910000 -1000000 850000 1000000 231 116 7 15140
910000 910000 0 850000 0 800000 23669 11835 9 35
side 850000 -400000 730000 1000000 205 103 3 10974
0 850000 730000 880000 0 800000 21857 10929 2 5
side 850000 -750000 880000 1000000 309 155 4 1335
side 850000 -1000000 930000 1000000 261 131 3 188
0 850000 880000 930000 0 800000 10691 5346 1 120
side 910000 -400000 0 1000000 727 364 13 1709
side 910000 -1000000 850000 1000000 357 179 3 47915
910000 910000 0 850000 0 800000 9175 4588 27 475
side 850000 -400000 730000 1000000 301 151 0 9568
0 850000 730000 880000 0 800000 6787 3394 0 318
side 850000 -750000 880000 1000000 187 94 0 2601
side 850000 -1000000 930000 1000000 143 72 0 33429
0 850000 880000 930000 0 800000 1887 944 0 3918
```

This closes both stated branches. It does not prove that either
alternative is necessary. In particular neither includes two .80
predecessors with both pivot cosines .45.
