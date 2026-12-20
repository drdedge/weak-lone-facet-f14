"""sixw: our own exact re-implementation of the 6+6 trial partitions ("six_weights") and of the
mixed / axial quadrature weights used for n_sigma and l_sigma.

Nothing here comes from the archive as code.  The construction follows the authors' written
specification (reproduction/replay/six_weights.md of Lone_Facet_sources.zip) and the paper
(article/volume.tex, eq. (trial), (trial-parts)); the algorithmic choices that fix the node set
(fan from the first vertex of each cell polygon, Sutherland-Hodgman clipping order, triangle
lattice n = 8, 25 Simpson pieces per jump edge, 80 axial pieces) were re-implemented by hand
from the archive's text (tmp/a23weights.py, tmp/a16weights.py, tmp/a16small.py) so that the
packed integer rows can be compared bit for bit with what the archive's records imply.

All arithmetic is in fractions.Fraction; square roots are enclosed with math.isqrt.
Coordinates: t (time, first) and l (= ell, second).  A plane (h, a, b) is the trial row
h + a t - b l.
"""
from fractions import Fraction as F
from math import isqrt, floor, ceil
from collections import defaultdict
from functools import lru_cache

S = 10 ** 10                       # packing scale of the node weights
TCUT = F(232, 100)                 # mixed-trial cutting row t <= 2.32 (1 - l)
T244 = F(244, 100)                 # outer triangle (0,0), (2.44,0), (0,1)

# six_weights.md lines 18-24: the five single-arm pairs (h, a) in millionths, in the md's order;
# first and last active, pairs 2..4 flagged by the three mask bits; b = h if active else 1584244.
PAIRS = [(1461977, 160956), (1606491, -243973), (2109549, -745923), (3386297, -1586407),
         (4828406, -1582159)]
RREF = 1584244
PLAN_MASK = (18, 21, 45)


def singles(bits3):
    out = []
    for i, (h, a) in enumerate(PAIRS):
        if i == 0 or i == 4:
            act = True
        else:
            act = bool(bits3 >> (i - 1) & 1)
        out.append((h, a, h if act else RREF, act))
    return out


def planes(m):
    """25 sums of the two single-arm lists plus the cutting row; integer (h, a, b, active),
    rows scaled by 10^6 (the cutting row 2320 - 1000 t - 2320 l in ordinary units, i.e.
    2320*10^6 in these units)."""
    mask = PLAN_MASK[m]
    lo, hi = singles(mask & 7), singles(mask >> 3)
    out = [(2320 * 10 ** 6, -1000 * 10 ** 6, 2320 * 10 ** 6, True)]
    for p in lo:
        for q in hi:
            out.append((p[0] + q[0], p[1] + q[1], p[2] + q[2], p[3] and q[3]))
    return out


def clip(P, u, v, w):
    """keep u t + v l + w >= 0; Sutherland-Hodgman on a closed polygon (list of (t,l))."""
    if not P:
        return P
    a = P[-1]
    d = u * a[0] + v * a[1] + w
    out = []
    for x in P:
        e = u * x[0] + v * x[1] + w
        if d * e < 0:
            out.append(((e * a[0] - d * x[0]) / (e - d), (e * a[1] - d * x[1]) / (e - d)))
        if e >= 0:
            out.append(x)
        a, d = x, e
    return out


def mass(P):
    """int_P 24 t l dt dl for a polygon (signed by orientation; ccw positive)."""
    tot = F(0)
    p0 = P[0]
    for p1, p2 in zip(P[1:], P[2:]):
        det = (p1[0] - p0[0]) * (p2[1] - p0[1]) - (p1[1] - p0[1]) * (p2[0] - p0[0])
        A = det / 2
        st = p0[0] + p1[0] + p2[0]
        sl = p0[1] + p1[1] + p2[1]
        sxy = p0[0] * p0[1] + p1[0] * p1[1] + p2[0] * p2[1]
        tot += 24 * A / 12 * (sxy + st * sl)
    return tot


def moment(P, f):
    """int_P f dt dl for f in {'1','t','tt','tl'} times 24 t (used for checks): returns
    (int 24t, int 24t^2) exactly."""
    a1 = F(0); a2 = F(0)
    p0 = P[0]
    for p1, p2 in zip(P[1:], P[2:]):
        det = (p1[0] - p0[0]) * (p2[1] - p0[1]) - (p1[1] - p0[1]) * (p2[0] - p0[0])
        A = det / 2
        ts = [p0[0], p1[0], p2[0]]
        a1 += 24 * A * sum(ts) / 3
        # int t^2 over triangle = A/6 (sum t_i^2 + sum_{i<j} t_i t_j)
        a2 += 24 * A / 6 * (sum(x * x for x in ts) + ts[0] * ts[1] + ts[0] * ts[2] + ts[1] * ts[2])
    return a1, a2


def enclose_sqrt(z):
    b = 1 << 100
    i = isqrt((z.numerator * b * b) // z.denominator)
    return F(i, b), F(i + 1, b)


@lru_cache(None)
def cells(m):
    """the trial partition of plan m: list of (plane, polygon, mass) ordered by (b, h, a);
    domain polygon; boundary (roof) edges; total mass R; axial endpoint."""
    Z = planes(m)
    L = sorted(set((h, a, b) for h, a, b, act in Z))
    P = [(F(0), F(0)), (T244, F(0)), (F(0), F(1))]
    for h, a, b in L:
        P = clip(P, F(a), F(-b), F(h))
    use = []
    for h, a, b in L:
        p = P
        for H, A, B in L:
            if len(p) < 3:
                break
            p = clip(p, F(A - a), F(b - B), F(H - h))
        if len(p) > 2:
            mm = mass(p)
            assert mm >= 0
            if mm > 0:
                use.append(((h, a, b), p, mm))
    use.sort(key=lambda r: r[0][2])          # stable: ties keep (h, a) order of L
    R = sum(u[2] for u in use)
    assert R == mass(P), 'cells do not exhaust the domain'
    bd = []
    for x, y in zip(P, P[1:] + P[:1]):
        if x[0] > y[0]:
            bd.append((y[0], y[1], x[0], x[1]))
    assert bd and min(u[0] for u in bd) == 0
    end = min(F(-h, a) for h, a, b, act in Z if act and a < 0)
    end = min(end, T244)
    return use, P, bd, R, end


def regular(a, b, c, n):
    det = ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])) / n ** 2
    assert det >= 0
    if not det:
        return
    def node(i, j):
        return tuple((x * (n - i - j) + y * i + z * j) / n for x, y, z in zip(a, b, c))
    for i in range(n):
        for j in range(n - i):
            u = node(i, j); v = node(i + 1, j); r = node(i, j + 1)
            yield det, (u, v, r)
            if i + j + 2 <= n:
                yield det, (v, r, node(i + 1, j + 1))


def mix(p, r, i, n):
    return tuple((a * (n - i) + b * i) / n for a, b in zip(p, r))


@lru_cache(None)
def weights(m, n=8, l=25):
    """exact node weights of the mixed trial quadrature: dict node -> [lower, upper] coefficient
    of f(node), with rank weights enclosed.  Also returns diagnostics."""
    use, P, bd, R, end = cells(m)
    z = defaultdict(lambda: [F(0), F(0)])
    edges = defaultdict(list)
    def put(node, Pw, A, B):
        assert Pw > 0 and B >= A > 0
        z[node][0] += Pw * A
        z[node][1] += Pw * B
    old = F(0)
    info = {'cells': len(use), 'masses': [], 'weights': []}
    for plane, pts, mm in use:
        a, b = enclose_sqrt(old ** 3)
        old += mm
        c, d = enclose_sqrt(old ** 3)
        Lw, Hw = (c - b) / mm, (d - a) / mm
        info['masses'].append(mm); info['weights'].append((Lw, Hw))
        for u, v in zip(pts, pts[1:] + pts[:1]):
            x, y = u; t, e = v
            if x == t or y == e == 0:
                continue
            if x < t:
                edges[x, y, t, e].append((Lw, Hw))
            else:
                edges[t, e, x, y].append((-Hw, -Lw))
        for u, v in zip(pts[1:], pts[2:]):
            for det, tri in regular(pts[0], u, v, n):
                sx = sum(p[0] for p in tri)
                for p in tri:
                    put(p, det * (sx + p[0]), Lw, Hw)
    assert R == old
    a, b = enclose_sqrt(R)
    for u in bd:
        edges[u].append((3 * a / 2, 3 * b / 2))
    jumps = 0
    for (x, y, u, v), pairs in edges.items():
        assert len(pairs) == 2 and min(t[0] for t in pairs) < 0, ('edge', (x, y, u, v), pairs)
        Lw, Hw = map(sum, zip(*pairs))
        assert Lw > 0, 'nonpositive jump'
        jumps += 1
        for i in range(l):
            A = mix((x, y), (u, v), i, l); B = mix((x, y), (u, v), i + 1, l)
            for p in [A, B]:
                put(p, (u - x) / l * (4 * p[0] * p[1] + 2 * (A[0] + B[0]) * (A[1] + B[1])), Lw, Hw)
    info.update(jumps=jumps, nodes=len(z), R=R, end=end, sqrtR=(a, b))
    return dict(z), info


def axial_weights(end, r):
    z = defaultdict(lambda: F(0))
    h = end / r
    for i in range(r):
        a = i * h; b = a + h
        for x in [a, b]:
            z[x] += h * (2 * x * x + (a + b) ** 2)
    return dict(z)


def pack_mixed(z):
    v = []
    for (x, y), (a, b) in z.items():
        assert a > 0 and b >= a and x >= 0 and y >= 0 and x + TCUT * y <= TCUT
        v.append((floor(a * S), floor(a * x * S), ceil(b * x * S), ceil(b * y * S)))
    assert min(map(min, v)) >= 0 and max(map(max, v)) <= 10 * S
    return sorted(v)


def pack_axial(z):
    v = [(floor(p * S), floor(p * x * S), ceil(p * x * S), 0) for x, p in z.items()]
    return sorted(v)


@lru_cache(None)
def packed(m, n=8, l=25, r=80):
    z, info = weights(m, n, l)
    return pack_mixed(z), pack_axial(axial_weights(info['end'], r)), info


def selfcheck(m, n=8, l=25, r=80):
    """exact checks of the weights (six_weights.md lines 49-56)."""
    z, info = weights(m, n, l)
    use, P, bd, R, end = cells(m)
    a1, a2 = moment(P, None)
    sa, sb = info['sqrtR']
    out = {}
    for name, f, target_lo, target_hi in [
            ('f=1', lambda p: 1, F(3, 2) * sa * a1, F(3, 2) * sb * a1),
            ('f=t', lambda p: p[0], F(3, 2) * sa * a2, F(3, 2) * sb * a2),
            ('f=l', lambda p: p[1], 2 * R * sa, 2 * R * sb)]:
        lo = sum(w[0] * f(p) for p, w in z.items())
        hi = sum(w[1] * f(p) for p, w in z.items())
        out[name] = (lo <= target_hi and hi >= target_lo, float(lo), float(target_lo), float(hi - lo))
    ax = axial_weights(end, r)
    out['axis sum=4d^3'] = sum(ax.values()) == 4 * end ** 3
    out['axis moment=3d^4'] = sum(p * x for x, p in ax.items()) == 3 * end ** 4
    return out, info
