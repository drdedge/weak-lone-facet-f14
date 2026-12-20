"""w57: our own exact re-implementation of the 5+7 trial partitions and quadrature node weights
(the `pair(v, sign, tags, cut, n)` interface used by every 5+7 terminal kernel).

Nothing here is imported from the archive.  The construction was re-typed by hand from the
archive's text tmp/f37weights.py (read as a specification only) so that the packed integer node
rows can be compared bit for bit with what the stored records imply.

Pieces:
  * guess:   floats choose the rational trial lines only (two single-arm lists A (long, 5+1 lines)
             and C (short, 3+1 lines), all 24 sums, plus the cutting row t <= cut (1 - l)).
             A line is "active" for the given side when its tag bit matches; inactive lines get
             the reference ell-coefficient.
  * shape:   one cell per trial plane (where it is the minimum, exact Fractions), and two rank
             orders (by the A or C reference coefficient), cumulative masses of 24 t l dt dl.
  * weights: rank weight w = (s sqrt s - r sqrt r)/(s - r) enclosed with isqrt at 10^-37,
             terminal weight 3 sqrt(R)/2.
  * nodes:   (n+2)-lattice fan on each cell triangle (edge-midpoint rule for 24 t x affine),
             29 Simpson pieces on every interior/roof jump edge, 104 axial Simpson pieces on
             [0, end].
  * packing: (floor(lo B), floor(t lo B), ceil(t hi B), ceil(l hi B)), B = 10^10.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import cos, atan, hypot, isqrt, floor, ceil
from itertools import combinations, product
from collections import defaultdict
import numpy as np

END = Q(58, 25)
D = 10 ** 5
B = 10 ** 10


def single_lists(v, sign, tags):
    last = min(55., float(v) / max(.01, 1 - .07 * float(v)))

    def side(b, k, e, dirs, bits):
        a = (1 + .36 * .02) ** .5
        x = b + .012
        c = .98 ** .5
        g = hypot(1, b)
        r = (1 + b / g) / (2 * k)
        H = round(D * g / r / (c - e * x))
        out = [(H, round(D * x / (c - e * x)), H, True)]
        for j, (u, z) in enumerate(zip(dirs, bits, strict=True), 1):
            t = atan(u) + atan(x / (a * c))
            w = 1 + e * a * u
            h = round(D * hypot(1, u) / (w * r * cos(t / j) ** j))
            active = z < 0 or ((tags >> z) & 1) == sign
            out.append((h, round(-D * a * u / w), h if active else H, active))
        return out

    A = side(.657, 1.006, .07, [-.175, .22, .635, 1.355, last], [-1, -1, 1, 0, 4])
    C = side(.571, 1.009, -.07, [-.125, .372, .934], [-1, 3, 2])
    return A, C


def planes(v, sign, tags, cut):
    """dict (a, b, c) -> (refA, refC), meaning the plane a + b t + c l >= 0 ... the trial row
    a + b t - (refA + refC) l; plus the axis end (first zero of an active-active row)."""
    A, C = single_lists(v, sign, tags)
    assert int(1000 * D * cut) == 1000 * D * cut
    T = int(1000 * D * cut)
    H = {(T, -1000 * D, -T): (T, T)}
    end = cut
    for (h, d, b, on), (p, y, k, live) in product(A, C):
        key = (h + p, d + y, -b - k)
        assert key not in H and b + k > 0 and h + p > 0 and max(b, k) < T
        H[key] = (b, k)
        if on and live and d + y < 0:
            end = min(end, Q(h + p, -y - d))
    assert 0 < end <= cut
    return H, end


def det(a, b, c):
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def polygon(rows):
    """feasible polygon {a + b t + c l >= 0 for all rows}, t, l >= 0, as a strictly convex ccw
    vertex list rotated to start at the vertex of least summed squared distance (fan apex)."""
    assert all(type(v) is int for h in rows for v in h)
    V = set()
    for (a, b, c), (d, e, f) in combinations(rows, 2):
        den = b * f - e * c
        if den == 0:
            continue
        x, y = c * d - a * f, a * e - b * d
        if den < 0:
            x, y, den = -x, -y, -den
        if x < 0 or y < 0:
            continue
        if all(u * den + v * x + w * y >= 0 for u, v, w in rows):
            V.add((Q(x, den), Q(y, den)))
    if len(V) < 3:
        return []

    def chain(arr):
        P = []
        for p in arr:
            while len(P) > 1 and det(P[-2], P[-1], p) <= 0:
                P.pop()
            P.append(p)
        return P[:-1]
    U = sorted(V)
    poly = chain(U) + chain(list(reversed(U)))
    if len(poly) < 3:
        return []
    assert all(det(poly[i - 2], poly[i - 1], poly[i]) > 0 for i in range(len(poly)))
    p = min(poly, key=lambda a: sum((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 for b in poly))
    i = poly.index(p)
    return poly[i:] + poly[:i]


def triangles(P):
    return [(P[0], P[i - 1], P[i]) for i in range(2, len(P))]


def mass(P):
    """int_P 24 t l dt dl (fan sum, exact)."""
    tot = Q()
    for T in triangles(P):
        d = det(*T)
        assert d > 0
        tot += d * (sum(x for x, y in T) * sum(y for x, y in T) + sum(x * y for x, y in T))
    return tot


def shape(v, sign, tags, cut):
    H, end = planes(v, sign, tags, cut)
    axes = [(0, 1, 0), (0, 0, 1)]
    dom = polygon(axes + list(H))
    cells = []
    for i in H:
        P = polygon(axes + [i] + [tuple(a - b for a, b in zip(k, i)) for k in H if k != i])
        if not P:
            continue
        assert all(x >= 0 and y >= 0 and x + cut * y <= cut for x, y in P)
        assert all(a + b * x + c * y >= 0 for x, y in P for a, b, c in H)
        cells.append((i, P, mass(P)))
    R = mass(dom)
    assert R > 0 and R == sum(m for i, p, m in cells)
    ranks = []
    for s in (0, 1):
        rank = {}
        r = Q()
        for key, P, m in sorted(cells, key=lambda row: (H[row[0]][s], -row[0][2], row[0])):
            rank[key] = (r, r + m)
            r += m
        assert r == R
        ranks.append(rank)
    return dom, cells, ranks, R, end, H


def sqrt_box(x):
    n = 10 ** 37
    i = isqrt(x.numerator * n * n // x.denominator)
    assert i * i * x.denominator <= x.numerator * n * n < (i + 1) * (i + 1) * x.denominator
    return Q(i, n), Q(i + 1, n)


def weight(r, s):
    """enclosure of (s^{3/2} - r^{3/2})/(s - r)."""
    a, b = sqrt_box(r)
    c, d = sqrt_box(s)
    assert s > r >= 0
    return (s * c - r * b) / (s - r), (s * d - r * a) / (s - r)


def fan(T, n):
    a, b, c = T
    h = det(a, b, c) / (n * n)

    def row(j):
        return [tuple((x * (n - j - i) + y * i + z * j) / n for x, y, z in zip(a, b, c))
                for i in range(n - j + 1)]
    p = row(0)
    for j in range(1, n + 1):
        q = row(j)
        for i in range(len(q)):
            yield h, (p[i], p[i + 1], q[i])
            if i:
                yield h, (q[i - 1], p[i], q[i])
        p = q


def segments(dom, cells):
    """every projected edge segment with its lower and upper cell (None = outside)."""
    L = defaultdict(list)

    def add(P, key):
        for i, (x, y) in enumerate(P):
            a, b = P[i - 1]
            if a == x or b == y == 0:
                continue
            v = (b - y) / (a - x)
            L[v, y - v * x].append((min(x, a), max(x, a), key, (x > a) ^ (key is None)))
    add(dom, None)
    for key, P, m in cells:
        add(P, key)
    for (v, y), edges in L.items():
        cuts = sorted({t for l, r, k, h in edges for t in (l, r)})
        for l, r in zip(cuts, cuts[1:]):
            t = (l + r) / 2
            over = [(k, h) for a, b, k, h in edges if a < t < b]
            if not over:
                continue
            assert len(over) == 2
            lower, = [k for k, h in over if not h]
            upper, = [k for k, h in over if h]
            assert lower != upper and lower is not None
            yield lower, upper, l, r, v, y


def packed(U, cut):
    out = []
    for (x, y), (l, h) in U.items():
        assert x >= 0 and y >= 0 and x + cut * y <= cut and 0 < l <= h
        out.append((floor(l * B), floor(x * l * B), ceil(x * h * B), ceil(y * h * B)))
    assert max(map(max, out)) <= 5 * B and min(map(min, out)) >= 0
    return np.array(out, dtype=np.int64, order='C')


def nodes(v, sign, tags=5, cut=END, n=6, info=None):
    """exact node weights (Fraction intervals): [mixed rank-0 dict, mixed rank-1 dict, axial dict]"""
    cut = Q(cut)
    assert n > 0 and sign in (0, 1) and 0 < cut <= END
    dom, cells, ranks, R, end, H = shape(v, sign, tags, cut)
    W = {}
    for key, P, m in cells:
        W[key] = [weight(*rank[key]) for rank in ranks]
    W[None] = [tuple(x * 3 / 2 for x in sqrt_box(R))] * 2
    pts = [defaultdict(lambda: [Q(), Q()]) for _ in range(2)]

    def put(p, c, iv):
        assert c > 0
        for t, (lo, hi) in zip(pts, iv, strict=True):
            assert 0 < lo <= hi
            x = t[p]
            x[0] += c * lo
            x[1] += c * hi
    for key, P, m in cells:
        audit = Q()
        for T in triangles(P):
            for h, trip in fan(T, n + 2):
                t = sum(x for x, y in trip)
                for p in trip:
                    val = h * (p[0] + t)
                    audit += val * p[1]
                    put(p, val, W[key])
        assert audit == m
    jumps = []
    for low, high, l, r, sl, y in segments(dom, cells):
        iv = [(q - b, s - a) for (a, b), (q, s) in zip(W[low], W[high])]
        assert all(0 < a <= b for a, b in iv)          # every jump weight is positive
        jumps.append(min(a for a, b in iv))
        step = (r - l) / 29
        for j in range(29):
            t = l + step * j
            mid = t + step / 2
            for u in (t, t + step):
                put((u, sl * u + y), 4 * step * (u * (sl * u + y) + 2 * mid * (sl * mid + y)), iv)
    ax = defaultdict(lambda: [Q(), Q()])
    h = end / 104
    for j in range(104):
        mid = h * (j + Q(1, 2))
        for x in (j * h, (j + 1) * h):
            u = 2 * h * (x * x + 2 * mid * mid)
            ax[x, Q()][0] += u
            ax[x, Q()][1] += u
    assert sum(a for a, b in ax.values()) == 4 * end ** 3
    if info is not None:
        info.update(cells=len(cells), jumps=len(jumps), minjump=min(jumps), end=end, R=R)
    return pts[0], pts[1], ax, cut


@lru_cache(32)
def pair(v, sign, tags=5, cut=END, n=6):
    """packed int64 node rows (rank-0 mixed, rank-1 mixed, axial), as the kernels use them."""
    a, b, ax, cut = nodes(Q(v), sign, tags, cut, n)
    return tuple(packed(U, cut) for U in (a, b, ax))
