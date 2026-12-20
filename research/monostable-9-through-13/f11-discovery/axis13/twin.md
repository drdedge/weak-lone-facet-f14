# Pricing all children of one parent

**Theorem.** Use the assumptions of the [eleven-edge proof](arc.md)
on the body and tree. Keep height eleven and exactly one row at
each depth one through seven. Require exactly one row at depth ten.
Allow one **or two** rows at depth eleven, with arbitrary branching at
depths eight and nine subject to these conditions. This is impossible.

The [first crossing](arc.md) exists with the same cutoffs. The only
change to the argument through depth seven uses $C_5(\pi)<3/8$.
In the absence of a crossing the two deepest rows can each score
less than $3/8$ in pivot units. Every other positive score is at most
$1/4$, so the sum of the top three is still below one. The remainder
of the proof does not use this multiplicity bound.

## One interval remains sufficient

As before write $a_i=n u$ for the crossing and $m\le n\le M$.
Write $\rho v$ for the depth-ten parent, $|v|=1$. Let $k=10-i$.
By the chain inequality $\rho\le M F_k(u\cdot v)$ for
$F_k(s)=\cos^k(\arccos(s)/k)$. All children lie in the closed diameter
ball from zero to $\rho v$, by the weak blocker inequality. The
parent itself belongs to this ball too.

Take the negative fan rays $w_t$ from the earlier proof, and
$r_t=\lceil T|w_t|\rceil$ with one extra unit allowed for an exact
square. In scaled support units a common upper bound on all rows of
depth ten and eleven is
$$
 q_t=\rho(r_t+Tv\cdot w_t)/2 .
$$
This height is at most the full tail support cap plus one. Indeed,
the support of the diameter ball uses at most $k+2$ cosine factors
including the final projection, and rounding up the radius term adds
at most $1/2$. Take $b_t$ to dominate the earlier tail through depth
nine using $k$ factors including the projection. Increase it by the
forward rule of the earlier proof, now imposing discrete convexity on
$b_t-Mr_t/2$. Here $M$ denotes a real upper radius, stored as $TM$
in the code. The script checks discrete convexity of $r_t$ as well,
so $b_t-q_t$ is discretely convex, since it is the sum of that first
convex sequence, $(M-\rho)r_t/2$ and a linear form. The boundary
check $b_{-N}+b_N\ge Mr_N$ excludes both opposite endpoints being
strictly improved at once. Thus $\{t:q_t>b_t\}$ is one interval or
empty. As in the preceding proof $f_t$ also dominates every exterior
row. The true support is bounded by $f_t+(q_t-b_t)_+$.

## An exact bound on the common interval

With the nonnegative derivative weights $d_t$ from the earlier
proof, put $R=\sum_I d_t r_t$ and $W=T\sum_I d_t w_t$ on a common
interval. Thus $|W|\le R$. A tangent upper bound
$F_k(s)\le a+b s$ with $b\ge0$ and any $\lambda>0$ give
$$
 \sum_I d_t q_t
 \le \frac{M}{2}(a+b u\cdot v)(R+W\cdot v)
 \le \frac{M}{8\lambda}(a+\lambda R+|bu+\lambda W|)^2 .
$$
The second step is the arithmetic-geometric mean inequality on
nonnegative terms followed by Cauchy–Schwarz. No direction for $v$
is assumed. If $W=0$ use $MR/2$ directly, including $R=0$.
Otherwise the reader takes $a=A/T$, $b=B/T$,
$\lambda=L/(TR)$, rounds the radical up and tests the cleared integer
inequality. It uses the box maximum of $u\cdot W$ in the radical.
As in the earlier proof the prices are fixed before considering any
orientation of the last rows. Within a block of intervals use this
joint estimate on their common part, subtract its earlier-tail costs,
and use individual gains elsewhere. The positive costs, tangent
rounding penalties and strict comparison against eight times the
positive sum do not change.

To justify the tangents, take $s=\cos(k\theta)$ and $x=\cos\theta$
with $0<\theta<\pi/k$. Then
$$
 F_k'(s)=x^{k-1}/U_{k-1}(x),\qquad
 U_{k-1}(x)=\sin(k\theta)/\sin\theta .
$$
The polynomial has leading coefficient $2^{k-1}$ by the sine
recurrence. Its roots $\cos(j\pi/k)$, $1\le j<k$, occur in opposite
pairs, possibly with zero. Consequently $U_{k-1}(x)/x^{k-1}$ is a
positive constant times the product over positive roots $r$ of
$1-r^2/x^2$. This increases weakly with $x$ above the largest root.
Hence $F_k$ is concave, extending by continuity at both endpoints.

For integer replay let $x=p/D$, $0<p<D$. The recurrence checks
$\sin(j\theta)/\sin\theta>0$ through $j=k$, so $k\theta<\pi$.
Let $c=D^{k-1}U_{k-1}(x)$ and $b_0=D^{k-2}U_{k-2}(x)$.
The proposed tangent has exact slope $p^{k-1}/c$ and intercept
$p^{k-1}D^2 b_0/(D^k c)$ by the cosine subtraction formula.
Round both upward in units of $1/T$ and add one more unit to the
intercept to cover a negative argument multiplying the rounded slope.
Floating-point iterations merely propose $p,L$. Their values need
only meet the integer guards.

## Scope

Run `python -IBS twin.py`. The ten-edge and eleven-edge scripts supply
the checked elementary bounds and the three Green balls. The six
crossing depths use 107, 245, 2,913, 240, 90 and 61 terminal boxes,
a total of **3,656**, including empty boxes. Of the thirteen-label
shapes T12474 and T12480 overlap the earlier proof. **T12484** is
new. Conversely T12483 has two rows at depth ten so still needs
the earlier theorem. Together these results handle all height-eleven
trees on thirteen labels with a single stem through depth seven.
Neither result covers the height-twelve path. No trusted reader is
changed.
