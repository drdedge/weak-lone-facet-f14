"""w48b: copy of ../lf48/w48.py with one added variant, kind='choice' (tmp/h44choice.py:
tags (e, b, d, mask, kl, ks, z[, end]); z/1000 replaces the fixed .01 of target(); the optional
end wall is tags[7], as in h44wall).  Everything else is byte-identical to w48.py.

w48: our own exact re-implementation of the 4+8 trial partitions and quadrature node weights
(the `pair(v, sign, tags, cut, n)` interface of the 4+8 bulk kernels).

Nothing here is imported from the archive.  It was re-typed by hand from the archive's text,
read only as a specification:
  tmp/a44weights.py  target, rows, plan, _ranks, _weights, pair
  tmp/a29weights.py  fixed (domain triangle T = 4), enclosure, mix, regular, rounded, axial
  tmp/a16weights.py  ints, pieces;   tmp/a16small.py  polycut, cub, G = 10^6
Floats choose rational trial lines only (rat: 10^-6 grid).  Everything after that is exact
(Fractions and integers).

Output of pair(): three int64 tables of node rows (w0, w1, w2, w3) =
  (floor(lo S), floor(lo x S), ceil(hi x S), ceil(hi y S)),  S = 10^10,
for the long-arm mixed rule, the short-arm mixed rule and the axial rule.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import hypot, cos, sin, atan, atan2, pi, floor, ceil, isqrt, gcd
from itertools import product
from collections import defaultdict
import numpy as np

G = 10 ** 6
S = 10 ** 10
T = F(4)
END = F('2.32')


# ------------------------------------------------------------------ exact polygon helpers

def polycut(P, u, v, w):
    """a16small.polycut: clip a homogeneous integer polygon by u x + v y + w z >= 0."""
    a, b, c = P[-1]
    d = u * a + v * b + w * c
    out = []
    for x, y, z in P:
        e = u * x + v * y + w * z
        if d * e < 0:
            X = e * a - d * x
            Y = e * b - d * y
            Z = e * c - d * z
            g = gcd(X, Y, Z) * (1 if Z > 0 else -1)
            out.append((X // g, Y // g, Z // g))
        if e >= 0:
            out.append((x, y, z))
        a, b, c, d = x, y, z, e
    return out


def cub(P):
    """a16small.cub: int_P 24 t l (homogeneous vertices)."""
    a, b, c = P[-1]
    q = F(0)
    for x, y, z in P:
        q += F((a * y - b * x) * ((a * z + x * c) * (b * z + y * c) + a * b * z * z + x * y * c * c), (c * z) ** 3)
        a, b, c = x, y, z
    assert q >= 0
    return q


def ints(rows):
    out = []
    for line in rows:
        z = tuple(v * G for v in line)
        assert all(int(v) == v for v in z)
        out.append(tuple(map(int, z)))
    return sorted(set(out))


def pieces(L, P):
    for h, a, b in L:
        p = P
        for H, A, B in L:
            if len(p) < 3:
                break
            p = polycut(p, A - a, b - B, H - h)
        if len(p) > 2:
            m = cub(p)
            if m > 0:
                yield (h, a, b), p, m


def fixed(Z):
    """a29weights.fixed (domain triangle (0,0), (4,0), (0,1)); the unused rank weight W of the
    archive is not computed.  Returns cells [(polygon, mass)], boundary, R, end."""
    P = [(0, 0, 1), (T.numerator, 0, T.denominator), (0, 1, 1)]
    L = ints([row[:3] for row in Z])
    for h, a, b in L:
        P = polycut(P, a, -b, h)
    use = sorted(pieces(L, P), key=lambda row: row[0][2])
    R = F(0)
    w = []
    for (h, a, b), p, m in use:
        w.append((p, m))
        R += m
    assert R == cub(P)
    boundary = []
    for (x, y, z), (a, b, c) in zip(P, P[1:] + P[:1]):
        if x * c > a * z:
            boundary.append((F(a, c), F(b, c), F(x, z), F(y, z)))
    assert boundary and min(u[0] for u in boundary) == 0
    end = min(-a / b for a, b, c, m in Z if m and b < 0)
    return w, boundary, R, min(end, T)


def enclosure(z):
    """sqrt(z) enclosed on the 2^-100 grid."""
    b = 1 << 100
    i = isqrt((z.numerator * b * b) // z.denominator)
    return F(i, b), F(i + 1, b)


def mix(p, r, i, n):
    return tuple((a * (n - i) + b * i) / n for a, b in zip(p, r))


def regular(a, b, c, n):
    det = ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])) / n ** 2
    assert det >= 0
    if not det:
        return

    def node(i, j):
        return tuple((x * (n - i - j) + y * i + z * j) / n for x, y, z in zip(a, b, c))
    for i in range(n):
        for j in range(n - i):
            u = node(i, j)
            v = node(i + 1, j)
            r = node(i, j + 1)
            yield det, (u, v, r)
            if i + j + 2 <= n:
                yield det, (v, r, node(i + 1, j + 1))


def rounded(weights):
    v = []
    for (x, y), (a, b) in weights.items():
        assert a > 0 and b >= a and x >= 0 and y >= 0 and x + T * y <= T
        v.append([floor(a * S), floor(a * x * S), ceil(b * x * S), ceil(b * y * S)])
    assert min(map(min, v)) >= 0 and max(map(max, v)) <= 10 * S
    return np.ascontiguousarray(v, dtype=np.int64)


def axial(end, n):
    z = defaultdict(lambda: [0, 0])
    for i in range(n):
        h = end / n
        a = i * h
        b = a + h
        for x in [a, b]:
            p = h * (2 * x * x + (a + b) ** 2)
            z[x, F(0)][0] += p
            z[x, F(0)][1] += p
    return rounded(z)


# ------------------------------------------------------------------ trial lines (floats choose)

def rat(x):
    return F(round(x * 10 ** 6), 10 ** 6)


def target(b, K, eps, V, last, z=.01):
    a = (1 + .36 * z) ** .5
    c = (1 - z) ** .5
    g = hypot(1, b)
    r = (1 + b / g) / 2 / K
    d = b + .6 * z
    x = d / (a * c)
    yield g / r / (c - eps * d), d / (c - eps * d)
    for i, u in enumerate(V):
        h = atan(x) + u - pi / 2
        g = sin(u) - eps * a * cos(u)
        assert g > 0
        yield 1 / (r * cos(h / (i + 1)) ** (i + 1) * g), a * cos(u) / g
    if last:
        v = float(last)
        angle = atan2(1 - eps * v, -v / a)
        if angle < 0:
            angle += 2 * pi
        h = atan(x) + angle - pi / 2
        yield hypot(1 - eps * v, v / a) / (r * cos(h / 6) ** 6), -v


def rows(v, s, tags, kind='a44'):
    """kind 'a44' (tmp/a44weights.py), 'wall' (tmp/h44wall.py), 'a49' (tmp/a49weights.py)"""
    zz = .01
    if kind == 'wall':
        e, b, d, mask = tags[:4]
        kl, ks = 1007, 1009
    elif kind == 'choice':
        e, b, d, mask, kl, ks, zt = tags[:7]
        zz = zt / 1000
    elif kind == 'a49':
        e, b, d, mask, kl, ks, _ = tags
    else:
        e, b, d, mask, kl, ks = tags
    e, b, d = e / 1000, b / 1000, d / 1000
    A = target(b, kl / 1000, e, [1.354, 1.704, 2.054, 2.405, 2.769], v, zz)
    B = target(d, ks / 1000, -e, [1.643, 2.08], None, zz)

    def tab(Tg, bits):
        Lst = list(Tg)
        for (h, q), j in zip(Lst, bits, strict=True):
            flag = j < 0 or ((mask >> j) & 1) == s or h <= Lst[0][0]
            yield rat(h), rat(q), rat(h if flag else Lst[0][0]), flag
    return (list(tab(A, [-1, -1, -1, 2, 1, 0, 5][:6 + int(bool(v))])),
            list(tab(B, [-1, 4, 3])))


def plan(v, sign, tags, cut, kind='a44'):
    A, B = rows(v, sign, tags, kind)
    Z = [(1000 * cut, F(-1000), 1000 * cut, True)]
    if kind == 'a49':
        Tt = tags[-1]
        assert 0 < Tt <= cut
        if Tt < cut:
            Z.append((2048 * Tt, F(-2048), F(0), True))
    if kind == 'choice' and len(tags) > 7:
        end = tags[7]
        assert 0 < end <= cut
        Z.append((1000 * end, F(-1000), 0, True))
    if kind == 'wall' and len(tags) > 4:
        end = tags[4]
        assert 0 < end <= cut
        Z.append((1000 * end, F(-1000), 0, True))
    for i, j in product(A, B):
        Z.append((*[i[r] + j[r] for r in range(3)], i[3] and j[3]))
    poly = fixed(Z)
    assert 0 < cut <= END and poly[-1] <= cut
    assert all(i + cut * j <= cut * r for p, _ in poly[0] for i, j, r in p)
    if kind == 'a49':
        assert all(i <= r * tags[-1] for p, _ in poly[0] for i, j, r in p)
    if kind == 'wall' and len(tags) > 4:
        assert all(i <= tags[4] * r for p, _ in poly[0] for i, j, r in p)
    if kind == 'choice' and len(tags) > 7:
        assert all(i <= tags[7] * r for p, _ in poly[0] for i, j, r in p)
    return poly


def _ranks(v, sign, tags, cut, cells, kind='a44'):
    A, B = rows(v, sign, tags, kind)
    keys = []
    for p, mass in cells:
        x = sum(F(a, c) for a, b, c in p) / len(p)
        y = sum(F(b, c) for a, b, c in p) / len(p)
        (ha, a), (hb, b) = [min((h + x * d - y * r, r) for h, d, r, _ in g) for g in (A, B)]
        if kind == 'a49':
            Tt = tags[-1]
            wall = min((ha + hb, 0), (1000 * (cut * (1 - y) - x), 1), (2048 * (Tt - x), -1) if Tt < cut else (ha + hb, 0))[1]
        else:
            wall = 1000 * (cut * (1 - y) - x) < ha + hb
            if kind == 'choice':
                if len(tags) > 7 and 1000 * (tags[7] - x) < min(ha + hb, 1000 * (cut * (1 - y) - x)):
                    wall = -1
                wall = int(wall)
            if kind == 'wall':
                if len(tags) > 4 and 1000 * (tags[4] - x) < min(ha + hb, 1000 * (cut * (1 - y) - x)):
                    wall = -1
                wall = int(wall)
        keys.append((wall, a, b))
    return keys


def _weights(R, cells, keys, j):
    intervals = [None] * len(cells)
    order = sorted(range(len(cells)), key=lambda i: (keys[i][0], keys[i][j], i))
    start = F(0)
    for i in order:
        mass = cells[i][1]
        end = start + mass
        a, b = enclosure(start ** 3)
        c, d = enclosure(end ** 3)
        lo, hi = (c - b) / mass, (d - a) / mass
        assert 0 < lo <= hi
        intervals[i] = (lo, hi)
        start = end
    assert start == R
    lo, hi = enclosure(R)
    intervals.append((3 * lo / 2, 3 * hi / 2))
    return intervals


def nodes(v, sign, tags, cut, n, info=None, kind='a44'):
    """exact node weight intervals: [long-arm mixed dict, short-arm mixed dict], end"""
    assert sign in (0, 1) and isinstance(n, int) and n >= 1
    cut = F(cut)
    v = F(v)
    cells, bd, R, end = plan(v, sign, tags, cut, kind)
    assert 0 < end <= cut <= END and R > 0
    keys = _ranks(v, sign, tags, cut, cells, kind)
    both = [_weights(R, cells, keys, j) for j in [1, 2]]
    pts = [defaultdict(lambda: [F(0), F(0)]) for _ in both]
    lines = defaultdict(list)

    def put(node, P, intervals):
        assert P > 0
        for sums, (Lw, Hw) in zip(pts, intervals, strict=True):
            sums[node][0] += P * Lw
            sums[node][1] += P * Hw

    def edge(x, y, t, e, above, i):
        assert t > x
        slope = (e - y) / (t - x)
        lines[slope, y - slope * x].append((x, t, above, i))
    for i, (P, mass) in enumerate(cells):
        assert cub(P) == mass > 0
        points = [(F(x, t), F(y, t)) for x, y, t in P]
        assert all(x >= 0 and y >= 0 and x + cut * y <= cut for x, y in points)
        for (x, y), (t, e) in zip(points, points[1:] + points[:1]):
            if x == t or y == e == 0:
                continue
            if x < t:
                edge(x, y, t, e, True, i)
            else:
                edge(t, e, x, y, False, i)
        w = [arm[i] for arm in both]
        for b, c in zip(points[1:], points[2:]):
            for det, tri in regular(points[0], b, c, n):
                sx = sum(p[0] for p in tri)
                for p in tri:
                    put(p, det * (sx + p[0]), w)
    for x, y, t, e in bd:
        edge(x, y, t, e, True, len(cells))
    l = 30
    minjump = None
    for (slope, offset), edges in lines.items():
        knots = sorted({u for x, t, _, _ in edges for u in [x, t]})
        for x, t in zip(knots, knots[1:]):
            live = [(side, i) for a, b, side, i in edges if a <= x < t <= b]
            if not live:
                continue
            assert len(live) == 2 and sum(int(flag) for flag, i in live) == 1
            lo, hi = [i for flag, i in sorted(live)]
            jumps = [(arm[hi][0] - arm[lo][1], arm[hi][1] - arm[lo][0]) for arm in both]
            assert all(0 < Lw <= Hw for Lw, Hw in jumps)       # every jump weight is positive
            mj = min(Lw for Lw, Hw in jumps)
            minjump = mj if minjump is None else min(minjump, mj)
            p, q = (x, slope * x + offset), (t, slope * t + offset)
            for i in range(l):
                A = mix(p, q, i, l)
                B = mix(p, q, i + 1, l)
                for y in [A, B]:
                    put(y, (t - x) / l * (4 * y[0] * y[1] + 2 * (A[0] + B[0]) * (A[1] + B[1])), jumps)
    if info is not None:
        info.update(cells=len(cells), end=end, R=R, minjump=minjump, nodes=len(pts[0]))
    return pts, end


@lru_cache(32)
def pair(v, sign, tags=(170, 657, 456, 13), cut=END, n=6, kind='a44'):
    pts, end = nodes(v, sign, tags, cut, n, kind=kind)
    tables = [rounded(P) for P in pts] + [axial(end, 80)]
    for W in tables:
        assert W.dtype == np.int64 and W.flags.c_contiguous and W.shape[1] == 4
        assert 0 <= W.min() and W.max() <= 10 ** 11
    assert tables[0].shape == tables[1].shape
    return tuple(tables)


LIMIT = 50 * 10 ** 9


def clip(w):
    """a44group.clip: split a node whose largest entry exceeds 5e10 into two halves
    (lower columns floored, upper columns rounded up)."""
    if w.max() <= LIMIT:
        return w
    assert w.max() <= 2 * LIMIT
    p = w.max(axis=1) > LIMIT
    return np.vstack([w[~p], np.repeat((w[p] + np.array([0, 0, 1, 1], np.int64)) // 2, 2, axis=0)])


@lru_cache(36)
def gen(cut, v, n, mask, kl=1007, b=810, s=490, ks=1009):
    """a44group.gen: [[long mixed, short mixed, axial] for sign 0, 1]"""
    return [[clip(w) for w in pair(F(v, 1000), u, (160, b, s, mask, kl, ks), F(cut, 1000), n)] for u in range(2)]
