# Common exclusion for the three arm splits

Use the setting of [the main note](README.md). Take a first arm of length
$k=4,5,6$ and a second of length $12-k$. Select the A pivot at depth
$k-2$ and the B pivot at depth $8-k$. Thus two and four turns remain.

**Theorem (conditional on the stated geometry).** Suppose the A pivot
has axial cosine $-1\le u\le1$ and length $p$ satisfying
$143p\ge50(1+u)$. Suppose its predecessor has cosine at least .7926.
Suppose the B pivot has cosine $.1\le v\le.8$ and length $q$ satisfying
$.8\le 2q/(1+v)\le1$. Assume all earlier poles lie in the ball of
diameter $[0,1.175e]$ and the transverse dot product of the pivots lies
in $[-1,-.8]$. Assume the comparison links and the centred section
inequality from the main note. Then the configuration is impossible.

For the fourth/second pivot split the B predecessor is the first pole,
so its required unit diameter ball follows from its root comparison.
**There is no unit diameter ball hypothesis on the B predecessor for
the other two splits.** They use no B predecessor cut.

## Proof

[Nonpositive cosines](LOW.md) and [upper cosines](CORNERS.md) work
unchanged. The common upper bound $(3+u)/4$ follows by padding the A
prefix to four turns. For the middle interval apply [the sheared
argument](SHEAR.md), changing only the A radius cap and, for $k<6$,
using the uncut B width throughout. The new caps are justified below.

Set $m=k-4$, so the A predecessor has depth $m+1$. Its length is at
most $(m+d)/(m+1)$ at cosine $d$, by the root comparison for $m=0$,
the half-angle identity for $m=1$ and the cubic calculation in LOW for
$m=2$. For $c=.7926$, in the respective small-angle-parameter ranges
below, the link gives
$$
p\le\frac{m+c}{m+1}\left(uc+\sqrt{1-u^2}\sqrt{1-c^2}\right).
$$
To prove this, the derivative in $d$ before substituting $c$ has sign
given by
$$
 (m+2d)u\sqrt{1-d^2}-(md+2d^2-1)\sqrt{1-u^2}.
$$
Here $(md+2d^2-1)/(m+2d)=d-1/(m+2d)$ increases. Testing the right
endpoint of the $u$ range and $d=c$ suffices. The verifier checks all
three negative signs with outward square roots. The cap increases up
to the indicated endpoint since $u<c$. Above that endpoint the
depth-only bounds are used (also for cells crossing the threshold).

| Split | A depth | B depth | Use refined cap through | Depth-only bound |
|---|---:|---:|---:|---|
| 4+8 | 2 | 4 | .20 | $(1+u)/2$ |
| 5+7 | 3 | 3 | .55 | $(2+u)/3$ |
| 6+6 | 4 | 2 | .60 | $(3+u)/4$ |

## Exact middle-interval replays

| Split | Command | Nodes | Leaves | Empty leaves | Least positive gap bound |
|---|---|---:|---:|---:|---:|
| 4+8 | `node shear.js 4` | 10,541 | 5,274 | 54 | .000425 |
| 5+7 | `node shear.js 5` | 233,471 | 116,739 | 7,935 | .000009 |
| 6+6 | `node shear.js 6` | 63,361 | 31,684 | 1,127 | .000008 |

Each row is a forest with seven roots. The certificates for the outer
intervals are common to all rows. Compare stdout with [4+8](shear48.log),
[5+7](shear57.log) and [6+6](shear.log). The suffix-free command defaults
to 6+6. The integer proof was run in a V8 isolate with the stated selector
and captured output. The same script accepts the selector through Node.

## Boundary of the result

The $q$ condition is expressed relative to $(1+v)/2$ in all rows.
The root comparison chain supplies the upper bound automatically at
depth two. At depths three and four its general upper bound is $G_3(v)$
or $G_4(v)$, which can be larger. No automatic transfer of the radius
condition to all longer prefixes is claimed. In particular the two
depths 3,3 are not the same marking as a 4,3 pivot test. An assembly
argument must check each depth, cosine, early ball, angle and radius
before citing this exclusion. This result does not assert that every
case in a tree reduces to this common domain.
