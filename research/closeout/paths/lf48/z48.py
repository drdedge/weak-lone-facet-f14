"""z48: our own clean-room regeneration of the 4+8 second calculation, Z43 ledgers
(z43run / z43parts / z43fine / z43exact / z43hard), and our exact bound for every record.

Re-typed by hand from the archive's text (read only as a specification; nothing executed):
  generate (weights)          <- tmp/z43weights.py (trial, clip, fan, mass, pieces, roots,
                                 quant, scale, jumps, lattice, edge, emit, axis, generate)
  rows / raw / integers       <- tmp/z43core.py rows, tmp/z43pack.py raw, integers, knots
  pack                        <- tmp/z43pack.c pack (value, add from tmp/z43core.c)
  plant / judge / grading     <- tmp/z43pack.c plant, judge; tmp/z43core.c tree, grading
  score / correction          <- tmp/a35score.c rt, basic, basefee, score, correction
  batch / grouping / stage    <- tmp/z43pack.py batch, tmp/z43batch.py grouping, panels, stage
  ledger walk                 <- tmp/z43close.py Ledger
Our exact bound (E): at every stop of the regenerated search tree, lflib F_hi, G_hi (with the
square), root_lo at the node minima, ratios floored to 1/32768 and capped at 16 (lib57 tables),
maximum over the 16 sign maps (select = 65535).
"""
import sys, os, json, time
from fractions import Fraction as F
from math import atan, atan2, pi, hypot, sqrt, cos, sin, isqrt, gcd, lcm, ceil
from itertools import product, pairwise
from functools import lru_cache
from collections import defaultdict, Counter
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', 'lf57'))
import lib57          # noqa: E402
import lib48 as L48   # noqa: E402

S = 10 ** 10
W = 1 << 100
K = L48.K
X, Y, S3, S4x, V = L48.X, L48.Y, L48.S3, L48.S4x, L48.V43
Lrow, Srow, R7 = L48.L43, L48.S43, L48.R743
BL = [100, 200, 300, 400, 500, 600, 700, 750, 800, 850, 895]
BS = [0, 100, 200, 300, 400, 450, 500, 550, 600, 700, 800, 900, 1000, 1100, 1200, 1334]
ZZ = [0, 40, 80, 100]
ALL = list(product(range(10), range(15)))


# ------------------------------------------------------------------ z43weights
def trial(v, sign, mask, T, geom=None):
    b_l, b_s, k_l, k_s, z = (.81, .49, 1.007, 1.009, .01) if geom is None else [u / 1000 for u in geom]

    def pole(B, e, k, angles, bits):
        a = sqrt(1 + .36 * z)
        c = sqrt(1 - z)
        g = hypot(1, B)
        b = B + .6 * z
        r = (1 + B / g) / (2 * k)
        base = g / r / (c - e * b)
        tab = [(base, b / (c - e * b))]
        for j, angle in enumerate(angles, 1):
            scale = sin(angle) - e * a * cos(angle)
            diff = atan(b / (a * c)) + angle - pi / 2
            tab.append((1 / (scale * r * cos(diff / j) ** j), a * cos(angle) / scale))
        if e > 0 and v:
            d = float(v)
            y = 1 - e * d
            theta = atan2(y, -d / a) % (2 * pi)
            angle = atan(b / (a * c)) + theta - pi / 2
            tab.append((hypot(y, d / a) / (r * cos(angle / 6) ** 6), -d))
        for (h, d), i in zip(tab, bits, strict=True):
            chosen = i < 0 or h <= base or ((mask >> i) & 1) == sign
            yield round(h * 1e6), round(d * 1e6), round((h if chosen else base) * 1e6), chosen
    A = pole(b_l, .16, k_l, [1.354, 1.704, 2.054, 2.405, 2.769], [-1, -1, -1, 2, 1, 0] + ([5] if v else []))
    B = pole(b_s, -.16, k_s, [1.643, 2.08], [-1, 4, 3])
    q = 10 ** 9
    h = int(T * q)
    assert F(h, q) == T
    surface = {(h, -q, h): (q, q)}
    end = T
    A, B = list(A), list(B)
    for a, b in product(A, B):
        h, d, c = [a[j] + b[j] for j in range(3)]
        assert 0 < a[2] < q and 0 < b[2] < q and h >= c
        surface[h, d, c] = (a[2], b[2])
        if d < 0 and a[3] and b[3]:
            end = min(end, F(h, -d))
    assert 0 < end <= T
    return surface, end


def norm(x, y, r):
    assert r > 0
    g = gcd(x, y, r)
    return (x // g, y // g, r // g)


def clip(P, h, d, c):
    if not P:
        return []
    x, y, r = P[-1]
    u = h * r + d * x - c * y
    R = []
    for a, b, s in P:
        v = h * s + d * a - c * b
        if u * v < 0:
            R.append(norm(abs(u) * a + abs(v) * x, abs(u) * b + abs(v) * y, abs(u) * s + abs(v) * r))
        if v >= 0:
            R.append((a, b, s))
        x, y, r, u = a, b, s, v
    return R


def fan(P):
    for a, b in pairwise(P[1:]):
        A, B, C = P[0], a, b
        den = lcm(A[2], B[2], C[2])
        tri = [(x * (den // r), y * (den // r)) for x, y, r in (A, B, C)]
        (x, y), (a1, b1), (c1, d1) = tri
        det = (a1 - x) * (d1 - y) - (b1 - y) * (c1 - x)
        assert det >= 0
        if det:
            yield den, tri, det


def mass(P):
    value = F()
    for den, tri, det in fan(P):
        u = sum(x for x, y in tri) * sum(y for x, y in tri) + sum(x * y for x, y in tri)
        value += F(det * u, den ** 4)
    return value


def pieces(surface, T):
    P = [(0, 0, 1), (T.numerator, 0, T.denominator), (0, 1, 1)]
    for line in surface:
        P = clip(P, *line)
    R = mass(P)
    live = []
    for (h, d, c), sort in surface.items():
        poly = P
        for a, b, g in surface:
            poly = clip(poly, a - h, b - d, g - c)
            if len(poly) < 3:
                break
        value = mass(poly)
        if value > 0:
            assert all(0 <= x and 0 <= y and x + T * y <= r * T for x, y, r in poly)
            live.append((poly, value, sort))
    assert R > 0 and sum(cell[1] for cell in live) == R
    return P, live, R


def roots(y):
    v = isqrt(W * W * y.numerator // y.denominator)
    return F(v, W), F(v + 1, W)


def quant(x, y):
    assert 0 < x <= y
    return (int(x * W), ceil(y * W))


def scale(cells, R, arm):
    seq = sorted(range(len(cells)), key=lambda i: (cells[i][2][arm], sum(cells[i][2])))
    out = [None] * len(seq)
    start = F()
    a, b = roots(start)
    for i in seq:
        m = cells[i][1]
        start += m
        e, f = roots(start ** 3)
        out[i] = quant((e - b) / m, (f - a) / m)
        a, b = e, f
    assert start == R and min(v[0] for v in out) > 0
    out.append(quant(*(3 * u / 2 for u in roots(R))))
    return out


def jumps(outer, cells, values):
    lines = defaultdict(list)

    def add(P, i, wall):
        for (x, y, r), (t, z, s) in pairwise(P + [P[0]]):
            if t * r == x * s or y == z == 0:
                continue
            rise = t * r > x * s
            if wall and rise:
                continue
            a, b = sorted((F(x, r), F(t, s)))
            slope = F(z * r - y * s, t * r - x * s)
            lines[slope, F(y, r) - slope * F(x, r)].append((a, b, rise != wall, i))
    add(outer, len(cells), True)
    for i, (P, *_) in enumerate(cells):
        add(P, i, False)
    for (d, offset), rows in lines.items():
        for a, b in pairwise(sorted({t for x, y, u, v in rows for t in (x, y)})):
            seen = sorted((rise, i) for x, y, rise, i in rows if x <= a < b <= y)
            if not seen:
                continue
            assert [key for key, _ in seen] == [False, True]
            i, j = [v for _, v in seen]
            bounds = [(w[j][0] - w[i][1], w[j][1] - w[i][0]) for w in values]
            assert all(0 < l <= h for l, h in bounds)          # every jump weight positive
            yield a, d * a + offset, b, d * b + offset, bounds


def lattice(poly, n):
    for den, tri, det in fan(poly):
        A, B, C = tri
        r = n * den
        grid = {(i, j): tuple((n - i - j) * a + i * b + j * c for a, b, c in zip(A, B, C))
                for i in range(n + 1) for j in range(n - i + 1)}
        sums = defaultdict(int)

        def sub(*params):
            t = sum(x for x, y in params)
            for x, y in params:
                sums[x, y] += x + t
        for i in range(n):
            for j in range(n - i):
                p = grid[i + 1, j]
                q = grid[i, j + 1]
                sub(grid[i, j], p, q)
                if i + j + 2 <= n:
                    sub(grid[i + 1, j + 1], q, p)
        for (x, y), u in sums.items():
            yield x, y, r, det * u


def edge(a, c, b, d, n):
    den = lcm(*[v.denominator for v in (a, c, b, d)])
    l, h, t, u = (int(v * den) for v in (a, c, b, d))
    r = den * n
    assert t > l
    for i in range(n):
        x = l * n + (t - l) * i
        y = h * n + (u - h) * i
        Xx = x + t - l
        Yy = y + u - h
        val = 2 * (x + Xx) * (y + Yy)
        yield x, y, r, (t - l) * (4 * x * y + val)
        yield Xx, Yy, r, (t - l) * (4 * Xx * Yy + val)


def emit(rows):
    out = []
    for p in rows:
        assert all(v >= 0 for v in p) and p[1] <= p[2]
        n = max(1, (max(p) + 5 * S - 1) // (5 * S))
        for j in range(n):
            out.append([v * (j + 1) // n - v * j // n for v in p])
    m = np.array(out, dtype=np.int64)
    assert len(m) > 0 and m.shape == (len(m), 4) and 0 <= m.min() <= m.max() <= 5 * S
    return m


def axis(stop, n=96):
    r = n * stop.denominator
    a = stop.numerator
    rows = []
    for i in range(n + 1):
        x = a * i
        w = sum(a * (2 * x * x + (2 * x + j * a) ** 2) for j in (-1, 1) if 0 <= i + j <= n) * S
        rows.append((w // r ** 3, w * x // r ** 4, -(-w * x // r ** 4), 0))
    return emit(rows)


@lru_cache(12)
def generate(v, sign, mask, T, n, geom=None):
    assert 0 < T <= F('2.32') and sign in [0, 1] and 1 <= n <= 18
    model, end = trial(v, sign, mask, T, geom)
    outer, cells, m = pieces(model, T)
    Vv = [scale(cells, m, i) for i in (0, 1)]
    data = {}
    extra = 2 ** 30

    def put(values, x, y, r, w):
        assert 0 <= x and 0 <= y <= r and x + T * y <= T * r and w > 0
        dest = data.setdefault(norm(x, y, r), [0] * 8)
        den = W * r ** 4
        q = w * S * extra
        for i, (lo, hi) in enumerate(values):
            j = i * 4
            dest[j] += q * lo * (r - y) // den
            dest[j + 1] += q * lo * x // den
            dest[j + 2] += -(-q * hi * x // den)
            dest[j + 3] += q * lo * y // den
    for i, (P, *_) in enumerate(cells):
        for row in lattice(P, n):
            put([v0[i] for v0 in Vv], *row)
    for a, b, c, d, bounds in jumps(outer, cells, Vv):
        for row in edge(a, b, c, d, 34):
            put(bounds, *row)

    def chunk(j):
        return emit([[v[j] // extra, v[j + 1] // extra, -(-v[j + 2] // extra), v[j + 3] // extra] for v in data.values()])
    return axis(end), chunk(4), chunk(0)


# ------------------------------------------------------------------ weight invariants (z43guards)
def measures(points):
    """tmp/z43guards.py measures: Green formula on the outer polygon"""
    a = b = F()
    for (x, y, d), (u, v, e) in zip(points, points[1:] + points[:1]):
        t = F(x, d)
        p = F(u, e)
        height = F(v, e) - F(y, d)
        a += 4 * (t * t + t * p + p * p) * height
        b += 2 * (t ** 3 + t * t * p + t * p * p + p ** 3) * height
    assert a > 0 and b > 0
    return a, b


def check(plan, expected0, expected1):
    """tmp/z43guards.py check: column sums against the exact moments, within rounding"""
    assert plan.shape[1] == 4 and len(plan) <= 12000 and 0 <= plan.min() <= plan.max() <= 5 * S
    h, a, b, g = map(int, plan.sum(axis=0))
    low, high = expected0
    assert 0 <= S * low - h - g and S * high - h - g <= 2 * len(plan) + 1
    low, high = expected1
    assert a <= S * low <= S * high <= b and b - a <= 2 * len(plan) + 1


AUDITED = set()


def audited(v, sign, mask, T, n, geom):
    """tmp/z43guards.py audited (run on every plan we use)"""
    key = (v, sign, mask, T, n, geom)
    A, B, C = generate(v, sign, mask, T, n, geom)
    if key in AUDITED:
        return A, B, C
    surface, stop = trial(v, sign, mask, T, geom)
    polygon, cells, R = pieces(surface, T)
    a, b = measures(polygon)
    q = roots(R)
    for H in [B, C]:
        check(H, [3 * a * x / 2 for x in q], [3 * b * x / 2 for x in q])
    check(A, [4 * stop ** 3] * 2, [3 * stop ** 4] * 2)
    AUDITED.add(key)
    return A, B, C


# ------------------------------------------------------------------ tables and rows
def load(key):
    t = L48.table('a43_', key)
    assert t['key'] == t['positive'][0] == list(key)
    return t


def arr(data, shape):
    A = np.asarray(data, dtype=np.int64)
    assert A.shape == shape
    assert A.min() > -20000000 and A.max() < 50000000
    return np.ascontiguousarray(A)


@lru_cache(110)
def raw(arm):
    key, c = arm
    t = load(key)
    lng = key[-1]
    x, y = (X, Y) if lng else (S3, S4x)
    h, d, _ = t['pole'][c]
    forced = arr([(h, d, 0)] + [(u[c], m, 0) for u, m in t['base']], (1 + len(t['base']), 3))
    A = arr([[p[c], -v * 1000, g[c]] for p, g, v in zip(t['early'], t['gx'], x, strict=True)], (len(x), 3))
    B = arr([[[p[c], -v * 1000, g[c]] for p, g, v in zip(r, q, y, strict=True)] for r, q in zip(t['late'], t['gy'], strict=True)],
            (len(x), len(y), 3))
    assert A[:, 2].min() >= 0 and B[..., 2].min() >= 0
    if lng:
        E = np.array([[[xx[c], -v * 1000, yy[c]] for xx, yy, v in zip(a, b, V, strict=True)]
                      for a, b in zip(t['term'], t['gv'], strict=True)], np.int64)
        assert E.shape == (len(Y), len(V), 3) and E.max() < 50000000 and E[..., 2].min() > 0
    else:
        E = np.zeros((len(y), 0, 3), np.int64)
    M = np.array(t['positive'][1][c], np.int64)
    assert M.shape == (17,) and 0 < M.min() <= M.max() < 10 ** 9
    return forced, A, B, E, M


def knots(lng, high):
    return {-1: (0, 9), 0: (0, 12), 1: (12, 16), 9: (9, 12), 12: (12, 14), 14: (14, 16)}[high] if lng else (0, 16)


def integers(arm, high, lo, hi):
    force, A, B, Zt, m = raw(arm)
    lng = arm[0][-1]
    assert 0 <= lo < hi < len(V)
    E = np.ascontiguousarray(Zt[:, lo:hi + 1]) if lng else Zt
    price = K[knots(1, high)[0]]
    assert price * 2250 >= (2320000 if high not in (0, -1) else 2250000)
    fixed = Lrow if lng else Srow + [(u * price // 1000, d) for u, d in R7]
    return np.array([(u, d, 0) for u, d in fixed], np.int64), force, A, B, E, m


INF = np.iinfo(np.int64).max
MODE = {'low': False, 'fields': None}     # Z44: z44pack.c lowpack and z44box.fields


def _value(h, d, g, w):
    """value(h, d, g, w) = h w0 + d w[d<0 ? 2 : 1] + g w3, h, d, g (m,1) arrays, w (n,4)"""
    return h * w[None, :, 0] + np.where(d < 0, d * w[None, :, 2], d * w[None, :, 1]) + g * w[None, :, 3]


def _add(w, h, d, g, mix, arr2):
    """z43core.add on stacked rows: arr2 = (own (n,), alt (n,))"""
    a = _value(h, d, np.zeros_like(h), w)            # (m, n)
    b = np.where(g == 0, a, a + g * w[None, :, 3]) if mix else np.where(g == 0, a, INF)
    return np.minimum(arr2[0], a.min(axis=0)), np.minimum(arr2[1], b.min(axis=0))


def pack(sign, mix, w, R, X0, Y0, Z0, sx, sy, st, out):
    """z43pack.c pack(); writes out[index, 4 (j ^ 3 sign) + 2 sign + mix]."""
    n = len(w)
    nx, ny = Y0.shape[:2]
    nt = Z0.shape[1]
    assert 0 < n <= 12000 and 0 < len(R) <= 300 and 0 < nx <= 64 and 0 < ny <= 64 and 0 <= nt <= 32
    assert 0 < sx <= nx and 0 < sy <= ny and 0 < st <= 32
    assert w.min() >= 0 and w.max() <= 50000000000
    for G in (R, X0.reshape(-1, 3), Y0.reshape(-1, 3), Z0.reshape(-1, 3)):
        if len(G):
            assert ((0 < G[:, 0]) & (G[:, 0] < 55000000) & (np.abs(G[:, 1]) < 20000000) & (0 <= G[:, 2]) & (G[:, 2] < 55000000)).all()
    assert (R[:, 2] == 0).all() and ((Z0[..., 2] >= 0) if MODE['low'] else (Z0[..., 2] > 0)).all()
    Bv = _value(R[:, 0:1], R[:, 1:2], R[:, 2:3], w).min(axis=0)
    ntg = (nt + st - 1) // st if nt else 1
    slabs = {}
    for b in range(0, ny, sy):
        for c in range(ntg):
            slab = Bv.copy()
            if MODE['low'] or not (sign and not mix):
                for v in range(c * st, min(nt, (c + 1) * st)):
                    rr = Z0[b:min(b + sy, ny), v]
                    assert (rr[:, 1] == rr[0, 1]).all()
                    h, d, g = rr[:, 0].min(), rr[0, 1], rr[:, 2].min()
                    if MODE['low'] and sign and not mix and g > 0:
                        continue          # z44pack.c lowpack: skip only strictly positive gap groups
                    slab = np.minimum(slab, _value(np.array([[h]]), np.array([[d]]), np.array([[g if sign else 0]]), w)[0])
            slabs[b, c] = slab
    index = 0
    for a in range(0, nx, sx):
        xe = min(a + sx, nx)
        Xg = X0[a:xe]
        Aown, Aalt = _add(w, Xg[:, 0:1], Xg[:, 1:2], Xg[:, 2:3], mix, (Bv, Bv))
        for b in range(0, ny, sy):
            ye = min(b + sy, ny)
            Yg = Y0[a:xe, b:ye]                                      # (gx, gy, 3)
            assert (Yg[:, :, 1] == Yg[0:1, :, 1]).all()
            h = Yg[:, :, 0].min(axis=0)[:, None]
            d = Yg[0, :, 1][:, None]
            g = Yg[:, :, 2].min(axis=0)[:, None]
            Uown, Ualt = _add(w, h, d, g, mix, (np.full(n, INF, np.int64), np.full(n, INF, np.int64)))
            for c in range(ntg):
                slab = slabs[b, c]
                a0 = np.minimum(Aown, slab)
                a1 = np.minimum(Aalt, slab)
                sums = [int((np.minimum(a0, Uown) >> 14).sum()), int((np.minimum(a0, Ualt) >> 14).sum()),
                        int((np.minimum(a1, Uown) >> 14).sum()), int((np.minimum(a1, Ualt) >> 14).sum())]
                if MODE.get('upper'):
                    # test only: an upper value (no shift, ceiling division; heights rounded up)
                    sums = [sum(int(x) for x in np.minimum(u0, u1)) for u0, u1 in
                            ((a0, Uown), (a0, Ualt), (a1, Uown), (a1, Ualt))]
                for j in range(4):
                    if MODE.get('upper'):
                        out[index, 4 * (j ^ (3 * sign)) + 2 * sign + mix] = -(-sums[j] // 10 ** 9)
                        continue
                    tot = sums[j] * 16384
                    f = tot // 10 ** 9
                    assert -49000000000 < f < 49000000000
                    out[index, 4 * (j ^ (3 * sign)) + 2 * sign + mix] = f
                index += 1
    assert index == ((nx + sx - 1) // sx) * ((ny + sy - 1) // sy) * ntg
    return index


def prepare(fields, l, r, Wt, sx, sy, st, stride, interp=True):
    fixed, force, A, B, E, m = fields
    nx, ny, nt = len(A), len(E), E.shape[1]
    sx = min(nx, sx)
    sy = min(ny, sy)
    cnt = ((nx + sx - 1) // sx) * ((ny + sy - 1) // sy) * max(1, (nt + st - 1) // st)
    assert cnt <= 4096
    out = np.zeros((17, cnt, 16), np.int64)
    ids = list(range(l, r, stride)) + [r] if interp else list(range(l, r + 1))
    for j in ids:
        def mul(T):
            a = T.copy()
            if MODE.get('upper'):
                a[..., ::2] = -(-a[..., ::2] * K[j] // 1000)
            else:
                a[..., ::2] = a[..., ::2] * K[j] // 1000
            return a
        Zr = np.concatenate([fixed, mul(force)], axis=0)
        G, H, J = map(mul, [A, B, E])
        for sign, w in enumerate(Wt):
            for mix, U in enumerate([w[0], w[1 + int(nt != 0)]]):
                c = pack(sign, mix, U, Zr, G, H, J, sx, sy, st, out[j])
                assert c == cnt
    for a, b in pairwise(ids):
        for j in range(a + 1, b):
            out[j] = (out[a] * (K[b] - K[j]) + out[b] * (K[j] - K[a])) // (K[b] - K[a])
    return cnt, out, m


# ------------------------------------------------------------------ a35score tables
VV = 10 ** 7
Q = 8192
N = 32 * Q


def rt(p, q):
    assert 0 < p < 10000 * VV and 0 < q < 10000 * VV
    return lib57.iroot3(p * VV ** 3 // q)


def basic(m, n, p):
    w = rt(p, m)
    return 3 * VV + 2 * (1 + rt(m, n)) - (w * w // VV)


def basefee(m, n):
    d = rt(n, m)
    assert d >= VV
    if d >= 2 * VV:
        return 0
    p = VV + 2 + (3 * VV ** 3 // (d * d)) + (2 * VV ** 4 // (d * d * d))
    return 1 + (3 * (2 * VV - d) * (2 * VV - d) * p * p // (16 * VV ** 3))


_TAB = None


def tabs(cache=None):
    global _TAB
    if _TAB is not None:
        return _TAB
    names = ['M', 'P', 'C']
    if cache and all(os.path.exists(os.path.join(cache, f'z48_{x}.npy')) for x in names):
        _TAB = {x: np.load(os.path.join(cache, f'z48_{x}.npy'), allow_pickle=False) for x in names}
        return _TAB
    M = np.zeros(N, np.int64)
    P = np.zeros(N, np.int64)
    C = np.zeros(8 * Q, np.int64)
    for a in range(1, N):
        M[a] = 3 * VV + 2 * (1 + rt(Q, a))
        h = rt(a, Q)
        P[a] = h * h // VV
    for a in range(Q, 8 * Q):
        C[a] = basefee(Q, a)
    _TAB = dict(M=M, P=P, C=C)
    if cache:
        for x in names:
            np.save(os.path.join(cache, f'z48_{x}.npy'), _TAB[x], allow_pickle=False)
    return _TAB


def score_v(m, n, p):
    """a35score.score, vectorised (falls back to the exact basic() outside the tables)"""
    T = tabs()
    a = n * Q // m
    b = p * Q // m
    ok = (a >= 1) & (b >= 1) & (a < N) & (b < N)
    res = np.empty(len(m), np.int64)
    res[ok] = T['M'][a[ok]] - T['P'][b[ok]]
    for k in np.nonzero(~ok)[0]:
        res[k] = basic(int(m[k]), int(n[k]), int(p[k]))
    return res


def correction_v(m, n):
    T = tabs()
    a = n * Q // m
    res = np.zeros(len(m), np.int64)
    hi = a >= 8 * Q
    mid = (a >= Q) & ~hi
    res[mid] = T['C'][a[mid]]
    for k in np.nonzero(a < Q)[0]:
        res[k] = basefee(int(m[k]), int(n[k]))
    return res


# ------------------------------------------------------------------ trees and judge
def tree(rows, cnt):
    """z43core.c tree for each k: heap of node minima (17, 2 n, 16) and sizes (2 n)."""
    n = 1
    while n < cnt:
        n *= 2
    T = np.full((17, 2 * n, 16), INF, np.int64)
    sz = np.zeros(2 * n, np.int64)
    T[:, n:n + cnt] = rows[:, :cnt]
    sz[n:n + cnt] = 1
    for i in range(n - 1, 0, -1):
        sz[i] = sz[2 * i] + sz[2 * i + 1]
        T[:, i] = np.minimum(T[:, 2 * i], T[:, 2 * i + 1])
    assert sz[1] == cnt
    return n, T, sz


FAIL = 1000000000


def grading_v(m, U, Vv, exact, select=65535):
    """z43core.c grading for many node pairs: returns (bound, tag) and our exact bound
    (2^-40 fixed point, max over the selected sign maps) when requested.  A pair the kernel
    grades 1e9 (a + b < m, or x <= 0 or y <= 0 in a selected map) gets exact bound +inf."""
    a = U[:, 0:16:4].min(axis=1)
    b = Vv[:, 0:16:4].min(axis=1)
    bad = a + b < m
    mm = m
    nn = np.where(bad, m, a + b)
    delta = correction_v(mm, nn)
    best = np.full(len(m), np.iinfo(np.int64).min, np.int64)
    tag = np.full(len(m), -1, np.int64)
    neg = np.zeros(len(m), bool)
    eb = None
    big = np.iinfo(np.int64).max
    if exact:
        TT = lib57.tables()
        GR, LIM = lib57.GRID, lib57.LIMIT
        tiny = np.zeros(len(m), bool)

        me = mm if NEG.get('em') is None else mm * NEG['em'][0] // NEG['em'][1]

        def g(x):
            v = (np.maximum(x, 1) * GR) // me
            return np.minimum(LIM, v)
        vb = g(nn)
        eg = TT['EG'][np.maximum(vb, GR)]
        eb = np.full(len(m), np.iinfo(np.int64).min, np.int64)
    for i in range(0, 16, 4):
        for j in range(0, 16, 4):
            if not (select >> (i + j // 4)) & 1:
                continue
            val = delta.copy()
            ev = eg.copy() if exact else None
            for k in (0, 2):
                x = U[:, i + k] + Vv[:, j + k]
                y = U[:, i + k + 1] + Vv[:, j + k + 1]
                neg |= (x <= 0) | (y <= 0)
                xs = np.where(x > 0, x, 1)
                ys = np.where(y > 0, y, 1)
                val += score_v(mm, xs, ys)
                if exact:
                    gx, gy = g(xs), g(ys)
                    tiny |= (gx < 1) | (gy < 1)
                    ev += TT['EX'][np.maximum(gx, 1)] - TT['EY'][np.maximum(gy, 1)]
            up = val > best
            best = np.where(up, val, best)
            tag = np.where(up, 4 * (i // 4) + j // 4, tag)
            if exact:
                eb = np.maximum(eb, ev)
    best = np.where(bad | neg, FAIL, best)
    if exact:
        eb = np.where(bad | neg | tiny | (vb < GR), big, eb)
    return best, tag, eb


def judge(Aa, Bb, l0, l1, exact=True, select=65535):
    """z43pack.c judge: for l in l0..l1, r in 0..16, depth-first search with stack (children
    pushed 2i, 2i+1, so the right child is visited first), stop when bound < 0 or both nodes
    are leaves.  Breadth-first here; the depth-first first-maximum rule is recovered from path
    keys (stop rule has no running state, so the tree is the same).  Early return at a
    nonnegative peak is reproduced only as a sign (out[0] >= 0)."""
    (a, TA, sA, MA) = Aa
    (b, TB, sB, MB) = Bb
    ls = np.repeat(np.arange(l0, l1 + 1), 17)
    rs = np.tile(np.arange(17), l1 - l0 + 1)
    I = np.ones(len(ls), np.int64)
    J = np.ones(len(ls), np.int64)
    key = np.zeros(len(ls), np.int64)
    depth = 0
    peak = None
    pkey = None
    rec = None
    stops = 0
    covered = 0
    ebest = None
    MAXD = 40
    # Fast failure probe (sound): follow, for every (l, r), the child of larger kernel bound
    # while the bound is >= 0.  A leaf reached with bound >= 0 is a stop of the kernel's tree
    # with bound >= 0, so the kernel's result is >= 0 (it returns at its first such stop).
    pl, pr, pI, pJ = ls.copy(), rs.copy(), I.copy(), J.copy()
    while len(pl):
        m = MA[pl] + MB[pr]
        bnd, _, _ = grading_v(m, TA[pl, pI], TB[pr, pJ], False, select)
        leaf = (pI >= a) & (pJ >= b)
        hitp = leaf & (bnd >= 0)
        if hitp.any():
            return [int(bnd[hitp].max()), -1, -1, -1, -1, -1, -1, -1, -1], None
        go = (~leaf) & (bnd >= 0)
        pl, pr, pI, pJ = pl[go], pr[go], pI[go], pJ[go]
        if not len(pl):
            break
        sA_ = (pI < a) & ((pJ >= b) | (sA[pI] >= sB[pJ]))
        c0I = np.where(sA_, 2 * pI, pI)
        c0J = np.where(sA_, pJ, 2 * pJ)
        c1I = np.where(sA_, 2 * pI + 1, pI)
        c1J = np.where(sA_, pJ, 2 * pJ + 1)
        ok1 = np.where(sA_, sA[c1I], sB[c1J]) > 0
        c1I = np.where(ok1, c1I, c0I)
        c1J = np.where(ok1, c1J, c0J)
        m = MA[pl] + MB[pr]
        b0, _, _ = grading_v(m, TA[pl, c0I], TB[pr, c0J], False, select)
        b1, _, _ = grading_v(m, TA[pl, c1I], TB[pr, c1J], False, select)
        take1 = ok1 & (b1 >= b0)
        pI = np.where(take1, c1I, c0I)
        pJ = np.where(take1, c1J, c0J)
    while len(ls):
        m = MA[ls] + MB[rs]
        assert (m > 0).all() and (m < 10 ** 9).all()
        U = TA[ls, I]
        Vv = TB[rs, J]
        bound, tag, eb = grading_v(m, U, Vv, exact, select)
        leaf = (I >= a) & (J >= b)
        isstop = (bound < 0) | leaf
        if isstop.any():
            q = np.nonzero(isstop)[0]
            if (bound[q] >= 0).any():
                # the kernel returns at its first stop with bound >= 0: only the sign matters
                return [int(bound[q].max()), -1, -1, -1, -1, -1, -1, -1, -1], None
            stops += len(q)
            covered += int((sA[I[q]] * sB[J[q]]).sum())
            mx = int(bound[q].max())
            cand = q[bound[q] == mx]
            order = ((ls[cand] * 17 + rs[cand]) << MAXD) + (key[cand] << (MAXD - depth))
            w = cand[order.argmin()]
            wk = int(order.min())
            if peak is None or mx > peak or (mx == peak and wk < pkey):
                peak, pkey = mx, wk
                rec = [int(ls[w]), int(rs[w]), int(I[w] - a), int(J[w] - b), int(tag[w] // 4), int(tag[w] % 4)]
            if exact:
                e = int(eb[q].max())
                ebest = e if ebest is None else max(ebest, e)
        go = np.nonzero(~isstop)[0]
        if not len(go):
            break
        i, j = I[go], J[go]
        splitA = (i < a) & ((j >= b) | (sA[i] >= sB[j]))
        nl, nr, nI, nJ, nk = [], [], [], [], []
        for ch in (0, 1):            # ch 1 = child 2i+1 (visited first), key bit 0
            ci = np.where(splitA, 2 * i + ch, i)
            cj = np.where(splitA, j, 2 * j + ch)
            size = np.where(splitA, sA[ci], sB[cj])
            keep = size > 0
            nl.append(ls[go][keep]); nr.append(rs[go][keep]); nI.append(ci[keep]); nJ.append(cj[keep])
            nk.append((key[go][keep] << 1) + (1 - ch))
        ls, rs, I, J, key = (np.concatenate(x) for x in (nl, nr, nI, nJ, nk))
        depth += 1
        assert depth < MAXD
    out = [peak, *rec, stops, covered]
    if True:
        assert covered == (1 + l1 - l0) * 17 * int(sA[1]) * int(sB[1])
    return out, ebest


# ------------------------------------------------------------------ batch / grouping / stage / ledger
def keys(z, p):
    Z = ZZ[ZZ.index(z) + 1]
    return [[((a, b, z, Z, l), c) for a, b in pairwise(bp) for c in (p, p + 2)] for l, bp in [(1, BL), (0, BS)]]


NEG = {'n': 0, 'm': None}   # negative controls: quadrature order n + NEG['n']; budgets m * NEG['m']


def make(arm, high, lo, hi, l, r, W, sx, sy, st, stride, interp=True):
    fields = integers(arm, high, lo, hi) if MODE['fields'] is None else MODE['fields'](arm, high, lo, hi)
    cnt, out, m = prepare(fields, l, r, W, sx, sy, st, stride, interp)
    n, T, sz = tree(out, cnt)
    if NEG['m'] is not None:
        m = m * NEG['m'][0] // NEG['m'][1]
    return n, T, sz, m


def batch(z, p, high, lo, hi, plan, todo, select=65535, exact=True):
    n, v, mask, sx, sy, st, stride, *geom = plan
    T = F(232 if high not in (0, -1) else 225, 100)
    W = [audited(F(v, 1000), sign, mask, T, n + NEG['n'], tuple(geom) if geom else None) for sign in [0, 1]]
    Ls, Ss = keys(z, p)
    l, r = knots(1, high)
    chosen = sorted({b for a, b in todo})
    assert len(chosen) <= 30
    Tb = {b: make(Ss[b], high, lo, hi, 0, 16, W, sx, sy, st, stride) for b in chosen}
    results = []
    ex = {}
    for a in sorted({i for i, j in todo}):
        A = make(Ls[a], high, lo, hi, l, r, W, sx, sy, st, stride)
        for x, b in todo:
            if x == a:
                (q, *tail), e = judge(A, Tb[b], l, r, exact, select)
                results.append([q, a, b, *tail])
                ex[a, b] = e
        del A
    assert len(results) == len(todo)
    # the kernel's result list is in todo order of a then todo order within a
    return results, ex


def grouping(z, high, l, r, plan, todo, select=65535):
    assert 0 <= l < r <= (31 if MODE['low'] else 25) and len(set(todo)) == len(todo) and set(todo) <= set(ALL)
    complete = {}
    cex = {}
    stats = []
    for p in (0, 1):
        passed = []
        turns = [(2 * i + a, 2 * j + b) for i, j in todo for a, b in product(range(2), repeat=2)]
        hits = {}
        for settings in plan:
            if not turns:
                break
            rows, ex = batch(z, p, high, l, r, settings, turns, select)
            good = 0
            for row in rows:
                if row[0] >= 0:
                    continue
                key = tuple(row[1:3])
                assert key not in hits
                hits[key] = row
                cex[p, key[0], key[1]] = ex[key]
                good += 1
            passed.append([len(turns), good])
            turns = [(a, b) for a, b in turns if (a, b) not in hits]
        stats.append(passed)
        for (a, b), row in hits.items():
            complete[p, a, b] = row
        todo = [(i, j) for i, j in todo if all((p, 2 * i + a, 2 * j + b) in complete for a, b in product(range(2), repeat=2))]
    keys8 = [(p, 2 * i + a, 2 * j + b) for i, j in todo for p, a, b in product(range(2), repeat=3)]
    used = [complete[k] for k in keys8]
    assert len(used) == 8 * len(todo)
    exs = {(i, j): max(cex[p, 2 * i + a, 2 * j + b] for p, a, b in product(range(2), repeat=3)) for i, j in todo}
    return todo, [stats, max(used) if used else [], sum(v[-2] for v in used)], exs


def panels(seq):
    n, v, mask, *geo = seq[0]
    return [[n, v, mask, sx, sy, st, stride, *geo] for sx, sy, st, stride in seq[1:]]


EP = 40


def fl(e):
    return None if e is None else (float('inf') if e >= np.iinfo(np.int64).max else e / 2 ** EP)


class Ledger:
    """z43close Ledger walk; every stage is recomputed and compared with the stored record.
    On a difference the walk continues with the stored residual (and the step is flagged)."""

    def __init__(self, z, log, recompute=True):
        self.z = z
        self.log = log
        self.recompute = recompute
        self.cover = {}
        self.tally = Counter()
        self.diffs = []
        self.worst = None

    def add(self, phase, l, r, items, exs, method='integral'):
        for u in ([12, 14] if phase == 1 else [phase]):
            for x, y in items:
                for v in range(l, r):
                    row = (u, v, x, y)
                    assert row not in self.cover
                    self.cover[row] = (method, None if exs is None else exs[x, y])
                    self.tally[method] += 1

    def stage(self, phase, l, r, todo, spec, record):
        t0 = time.time()
        plan = panels(spec)
        passed, extra, exs = grouping(self.z, phase, l, r, plan, todo, record[1])
        rem = [u for u in todo if u not in set(passed)]
        actual = [spec, record[1], len(passed), extra]
        same = actual == record
        emax = max(exs.values()) if exs else None
        if emax is not None:
            self.worst = emax if self.worst is None else max(self.worst, emax)
        line = dict(z=self.z, phase=phase, l=l, r=r, spec=spec, n=record[2], ours=len(passed), equal=same,
                    peak=extra[1][0] if extra[1] else None, exact_max=emax, exact_max_float=fl(emax),
                    nonneg=[[i, j, fl(e)] for (i, j), e in exs.items() if e >= 0], sec=round(time.time() - t0, 1))
        if not same:
            line.update(stored=record, actual=actual)
            self.diffs.append(line)
        self.log.write(json.dumps(line) + '\n')
        self.log.flush()
        print(json.dumps({k: line[k] for k in ('z', 'phase', 'l', 'r', 'n', 'ours', 'equal', 'exact_max_float', 'sec')}), flush=True)
        return rem, exs, same

    def block(self, phase, l, r, initial, steps, left):
        assert steps or not initial
        pending = initial[:]
        count = len(initial)
        allex = {}
        for record in steps:
            spec, select, n, info = record
            assert select == 65535 and count >= n >= 0
            count -= n
            if self.recompute:
                rem, exs, same = self.stage(phase, l, r, pending, spec, record)
                allex.update(exs)
                pending = rem
            if n == 0:
                continue
            self.tally.update(steps=1, boxes=n, corners=8 * n)
        residual = [tuple(u) for u in left]
        assert len(residual) == count and set(residual) <= set(initial)
        if self.recompute and pending != residual:
            self.diffs.append(dict(z=self.z, phase=phase, l=l, r=r, residual_differs=True))
        self.add(phase, l, r, set(initial) - set(residual), allex if self.recompute else None)
        return residual

    def base(self, phase, initial):
        records, left = L48.rd(f'z43run_{self.z}_{phase}.json')
        return self.block(phase, 0, 25, initial, records, left)

    def parts(self, phase, initial):
        data = L48.rd(f'z43parts_{self.z}_{phase}_1.json')
        assert [(row[0], row[1]) for row in data] == [(0, 25), (0, 8), (8, 17), (17, 22), (22, 25)]
        for k, (l, r, n, steps, left) in enumerate(data):
            assert len(initial) == n
            result = self.block(phase, l, r, initial, steps, left)
            if k == 0:
                initial = result
            elif phase == 9:
                assert not result
            else:
                self.fine(l, r, result)

    def fine(self, l, r, initial):
        t = l
        for a, b, steps, left in L48.rd(f'z43fine_{self.z}_{l}_{r}.json'):
            assert t == a and a < b <= r
            result = self.block(-1, a, b, initial, steps, left)
            if result:
                self.exact(a, b, result)
            t = b
        assert t == r

    def exact(self, l, r, initial):
        sequence, openrows = L48.rd(f'z43exact_{self.z}_{l}_{r}.json')
        records = iter(sequence)

        def take(x, y, items):
            a, b, n, steps, left = next(records)
            assert (x, y, len(items)) == (a, b, n)
            return self.block(-1, a, b, items, steps, left)
        rem = []
        for a in range(l, r, 2):
            b = min(r, a + 2)
            left = take(a, b, initial)
            if not left:
                continue
            for j in range(a, b):
                for u, v in take(j, j + 1, left):
                    rem.append([j, u, v])
        assert not list(records) and rem == openrows
        for j, u, v in rem:
            assert (self.z, j, u, v) == (0, 3, 5, 6)
            [record] = L48.rd(f'z43hard_{j}_{u}_{v}.json')
            spec, mask, w, stops = record
            assert mask == 65535
            e = None
            if self.recompute:
                t0 = time.time()
                ours, e = hard(self.z, j, u, v, mask, spec)
                same = ours == record
                line = dict(z=self.z, phase='hard', l=j, r=j + 1, spec=spec, n=1, equal=same, peak=w[0],
                            exact_max=e, exact_max_float=fl(e), nonneg=[[u, v, fl(e)]] if e >= 0 else [],
                            sec=round(time.time() - t0, 1))
                if not same:
                    line.update(stored=record, actual=ours)
                    self.diffs.append(line)
                self.worst = e if self.worst is None else max(self.worst, e)
                self.log.write(json.dumps(line) + '\n')
                self.log.flush()
                print(json.dumps(line), flush=True)
            self.tally.update(steps=1, boxes=1, corners=8)
            self.add(-1, j, j + 1, [(u, v)], {(u, v): e} if self.recompute else None)

    def check(self, phases=None):
        remaining = self.base(1, ALL)
        assert not self.base(12, remaining)
        small = self.base(14, remaining)
        assert all(BL[i + 1] <= 300 for i, j in small)
        self.add(14, 0, 25, small, None, 'meridian')
        for phase in [9, -1]:
            self.parts(phase, self.base(phase, ALL))
        full = set(product([-1, 9, 12, 14], range(25), range(10), range(15)))
        assert set(self.cover) == full
        assert self.tally['integral'] + self.tally['meridian'] == 15000


def hard(z, i, a, b, select, spec):
    result = []
    ex = []
    X0 = panels(spec)
    assert len(X0) == 1
    for p in (0, 1):
        todo = [(2 * a + h, 2 * b + j) for h, j in product(range(2), repeat=2)]
        rows, e = batch(z, p, -1, i, i + 1, X0[0], todo, select)
        assert [(u[1], u[2]) for u in rows] == todo
        result += rows
        ex += [x for x in e.values() if x is not None]
        if max(result)[0] >= 0:
            break
    return [spec, select, max(result), sum(v[-2] for v in result)], max(ex)


def main():
    zp, lfdir, outp = sys.argv[1:4]
    rest = sys.argv[4:]
    skip = {rest.index(o) + 1 for o in ('--neg-m', '--neg-em') if o in rest}
    zs = [int(x) for k, x in enumerate(rest) if not x.startswith('--') and k not in skip]
    if '--neg-n' in sys.argv:
        NEG['n'] = 1
    if '--neg-m' in sys.argv:
        NEG['m'] = tuple(int(x) for x in sys.argv[sys.argv.index('--neg-m') + 1].split('/'))
    if '--neg-em' in sys.argv:      # exact bound only: budgets m * a/b (kernel untouched)
        NEG['em'] = tuple(int(x) for x in sys.argv[sys.argv.index('--neg-em') + 1].split('/'))
    one = '--one' in sys.argv
    L48.open_zip(zp)
    lib57.load_lflib(lfdir)
    lib57.tables(os.environ.get('LF57_CACHE'))
    tabs(os.environ.get('LF57_CACHE'))
    with open(outp, 'a') as log:
        if one:
            # negative-control mode: only the first stored stage of z43run_{z}_1
            for z in zs:
                recs, left = L48.rd(f'z43run_{z}_1.json')
                led = Ledger(z, log)
                rem, exs, same = led.stage(1, 0, 25, ALL, recs[0][0], recs[0])
            return
        for z in zs:
            t0 = time.time()
            led = Ledger(z, log)
            led.check()
            ex = [e for (m, e) in led.cover.values() if m == 'integral']
            line = dict(summary=z, cover=len(led.cover), tally=dict(led.tally), diffs=len(led.diffs),
                        exact_worst=led.worst, exact_worst_float=fl(led.worst),
                        cells_nonneg=sum(1 for e in ex if e is None or e >= 0), sec=round(time.time() - t0, 1))
            log.write(json.dumps(line) + '\n')
            log.flush()
            print(json.dumps(line), flush=True)


if __name__ == '__main__':
    main()
