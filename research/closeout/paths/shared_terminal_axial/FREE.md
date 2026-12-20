# Direct exclusion without predecessor or radius inputs

Use the centred comparison problem of [README](README.md) and the marks
of [GENERAL](GENERAL.md). Impose **only** the cosine restrictions below
in addition to that problem. No early diameter, radius normalisation,
predecessor cone, first crossing rule or choice of axial witness is needed.

Each row excludes a closed rectangle from the indicated lower endpoints
up to $(u,v,\gamma)=(1,.80,1)$. For an axial A take any transverse unit
vector. The last four rows also apply to 5+7.

| split | minimum $u$ | minimum $v$ | minimum $\gamma$ |
|---|---:|---:|---:|
| 5+7 | .99 | .40 | -1 |
| 5+7 | .95 | .60 | -1 |
| 5+7 | .80 | .40 | 0 |
| 5+7 | .75 | .50 | 0 |
| all | .95 | .70 | -1 |
| all | .90 | .75 | -1 |
| all | .80 | .70 | 0 |
| all | .75 | .75 | 0 |

## Proof

A pole at depth $i$ contributes at most
$\|Y\|G_{i+1}(e\cdot Y/\|Y\|)$ to positive support in direction $Y$,
by the turn bound. Padding with zero turns permits a larger index.
Before the two marks the maximum depth is three, or two on 5+7.
Thus for $Y=-e$ the earlier support is at most $G_4(-1)=1/4$.
The A mark and its two successors supply at most
$pG_3(-u)\le G_3(-.75)<1/3$ (the verifier checks this strictly).
The reflected-third condition forces the B mark or its successors to
supply at least $1/3$. Consequently the actual long radius obeys
$$
 1/(3G_5(-v))\le q\le G_4(v).
$$
The upper bound uses depth at most four. This permits $q>G_2(v)$.
For A use $p\le G_4(u)\le(3+u)/4$.

Apply the [side test](ANGLES.md). On a cell with cosine intervals
$[u_0,U],[v_0,V]$, round $1/(3G_5(-v_0))$ down using an upper
denominator and round $G_4(V)$ up. Discard only inverted intervals.
Use the A upper bound at $U$ throughout. For each negative fan ray
replace the earlier ball estimate by the turn bound above with index
four (three on 5+7). It is independent of both radii, so the same
tangent and two endpoint tests apply. The possible B ratio above one
causes no change to the positive triangle calculation since $q\le1$
and $V\le.80$. The strict gaps below complete the finite check.

## Replay

Run `node shear.js 4 free`, `node shear.js 5 free` and `node shear.js 6 free`
in this directory. Each line after the mode gives the lower B cosine,
lower transverse cosine, A interval, nodes, leaves, empty leaves and
least lower gap, using scale one million except for counts. The 4 and
6 runs coincide as they use the same depth envelope.

```text
4
free 700000 -1000000 950000 1000000 1599 800 0 17193
free 750000 -1000000 900000 1000000 271 136 0 80627
free 700000 0 800000 1000000 4279 2140 0 972
free 750000 0 750000 1000000 261 131 0 26904
5
free 400000 -1000000 990000 1000000 59 30 0 30201
free 600000 -1000000 950000 1000000 41 21 0 169723
free 400000 0 800000 1000000 119 60 0 4001
free 500000 0 750000 1000000 71 36 0 59714
6
free 700000 -1000000 950000 1000000 1599 800 0 17193
free 750000 -1000000 900000 1000000 271 136 0 80627
free 700000 0 800000 1000000 4279 2140 0 972
free 750000 0 750000 1000000 261 131 0 26904
```

These exclusions leave smaller cosines open to other methods. In particular
the common rows start above the $v<2/3$ branch of h42radius. See
[TRANSFER](TRANSFER.md) for complementary conditional reductions.
