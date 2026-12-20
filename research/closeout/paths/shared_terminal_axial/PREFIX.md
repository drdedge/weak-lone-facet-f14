# Removing the short cone and the two-step long cap

Use the centred problem and marks of [GENERAL](GENERAL.md). In every
row take $0\le u\le1$, $v_0\le v\le.8$, $g\le\gamma\le1$.
No such body exists under the following explicit additional conditions.

* 4+8 requires $d_{L2},d_{L3}\ge2/3$ and $q\ge.80G_4(v)$.
  There is no restriction on the first short pole beyond the links.
* 5+7 requires $d_{S2},d_{L2}\ge.60$ and $q\ge.78G_3(v)$.

| split | $v_0$ | $g$ |
|---|---:|---:|
|4+8|.15|0|
|4+8|.20|−.10|
|4+8|.30|−.30|
|4+8|.40|−.40|
|4+8|.50|−.60|
|4+8|.60|−.70|
|5+7|.30|0|
|5+7|.40|−.10|
|5+7|.50|−.20|

Under the hypotheses of the specifications linked in [TRANSFER](TRANSFER.md),
h42radius supplies the first floor and e28high supplies the second when
$d_{L2}\ge.8$. These dependencies are conditional. The proof below
uses only the displayed inequalities and the centred comparison problem.

## Proof

For depth two with cosine $d\ge.6$, $(1+d)/2\le4d/3$.
For depth three with $d\ge2/3$, $(2+d)/3\le4d/3$.
Thus all earlier poles are in the ball with diameter $[0,4e/3]$.
Enlarge its radius to .666667, keeping the lower axial endpoint zero.
For negative fan rays $Y$ with axial component $-1$ the upper support
is $.666667(\|Y\|-1)$.

Apply the [side proof](ANGLES.md) with this earlier support. For
$u\in[u_0,U]$ use $P=G_{k-2}(U)$, the upper short radius.
The positive triangle does not involve the short pivot, so no lower
bound on its radius is needed. For $v\in[w,V]$ use the specified
floor at $w$ and the physical cap $G_{8-k}(V)$. These functions are
increasing. Evaluate the lower $G_4$ via two half angles,
$((1+\sqrt{(1+w)/2})/2)^2$, rounding down. For the lower $G_3$
bisect $4x^3-3x=w$ on $[1/2,1]$, where the cubic increases, and cube
the lower endpoint. The upper functions use the existing outward tables.
The tangent and endpoint argument is unchanged. Strict positive gaps
are certified on all leaves.

Replay `node shear.js 4 prefix` and `node shear.js 5 prefix`.
Columns follow [FREE](FREE.md).

```text
prefix 150000 0 0 1000000 501 251 0 1695
prefix 200000 -100000 0 1000000 451 226 0 2892
prefix 300000 -300000 0 1000000 933 467 0 1469
prefix 400000 -400000 0 1000000 527 264 0 7564
prefix 500000 -600000 0 1000000 2129 1065 0 1424
prefix 600000 -700000 0 1000000 1467 734 0 1875
prefix 300000 0 0 1000000 483 242 0 9145
prefix 400000 -100000 0 1000000 773 387 0 7098
prefix 500000 -200000 0 1000000 1995 998 0 87
```

The table does not reach opposed transverse directions. In particular
these rows alone do not settle either full tree.
