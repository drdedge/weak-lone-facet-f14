# Opposed directions at low long-pivot cosine

Use the centred problem and marks of [GENERAL](GENERAL.md). Assume
$0\le u\le.85$, $0\le v\le V_*$, $-1\le\gamma\le-.8$,
$143p\ge50(1+u)$ and the indicated conditions. Each row is excluded.

| split | $V_*$ | short predecessor cosine | long prefix | long radius floor |
|---|---:|---|---|---|
| 4+8 | .10 | unrestricted | $d_{L2}\ge2/3,\ d_{L3}\ge.8$ | $.8G_4(v)$ |
| 4+8 | .14 | $d_{S1}\ge.8$ | same | same |
| 5+7 | .11 | $d_{S2}\ge.7926$ | $d_{L2}\ge.8$ | $.78G_3(v)$ |
| 5+7 | .12 | $d_{S2}\ge.8$ | same | same |

There is no $q\le G_2(v)$ assumption. For instance at $v=.10$
the cap from the last link on 5+7 is
$.9(.08+.6\sqrt{.99})>.60$, whereas $G_2(.10)=.55$.
The floors are explicit inputs. See [TRANSFER](TRANSFER.md) for their
relation to the prefix specifications. Neither axial supplier is
selected by the section proof.

## Proof

Use the early diameter $4/3$ enlarged as in [PREFIX](PREFIX.md).
Set $t=(1+\gamma)/2$. Apply the [sheared section](SHEAR.md) on
$0\le t\le.10$. The raw widths are positive on $0\le x\le1$
since both radii are at most one and $.85+.8(.10)<1$.
A predecessor cosine of at least .8 gives the cone coefficient
$4/3$, rounded down to 1.333333. Apply that cut on B in every row.
For A use no cut in row one, the coefficient 1.2998 in row three,
and 1.333333 otherwise. The choice of raw or improved width is made
once for the entire radius interval on each arm.

For depth $j$ with predecessor cosine at least .8, put $m=j-2$.
At pivot cosine $z$ the additional upper radius used is
$$
 R_j(z)=\frac{m+.8}{m+1}(.8z+.6\sqrt{1-z^2}).
$$
Indeed the predecessor length is at most $(m+d)/(m+1)$ at cosine
$d$. Apply the last link and maximise over $d\ge.8$.
The [derivative test](GENERAL.md) reduces at $d=.8$ to
$(m+1.6)(.6)z\le(.8m+.28)\sqrt{1-z^2}$.
For $m=0$ this holds through .28 by equality there. For $m=1,2$
it holds through .55 by squaring. On those intervals $R_j$ increases.
Use this bound on B together with the physical $G_j$, and in rows
two and four on A when the whole cell meets the derivative test.
Otherwise retain $G_2$ for short depth two or the cap of GENERAL
for short depth three.

For each closed cell in $(u,v,t)$ use lower radius endpoints at the
lower cosines and upper endpoints at the upper cosines. The long floor
uses the outward construction of PREFIX. Discard an inverted interval.
The shear tangent and ordered terminal saving then reduce the entire
radius rectangle to four corners. The earlier support bound stays
independent of the radii. All splits share the cut face. Each nonempty
leaf needs a strictly positive gap and the binary tree count is checked.

## Replay

Run `node shear.js 4 opposed` and `node shear.js 5 opposed`.
Columns give upper $u,v,t$, nodes, leaves, empty leaves and minimum
gap, scaled by one million except for counts. Rows follow table order.

```text
850000 100000 100000 1347 674 8 2150
850000 140000 100000 2595 1298 0 10
850000 110000 100000 2529 1265 0 412
850000 120000 100000 27769 13885 0 8
```

These are local exclusions. The table leaves open larger $v$, negative
pivot cosines, other markings and cases without the required prefix
conditions.
