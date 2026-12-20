"""lib57: our own clean-room regeneration library for the 5+7 (T7509) terminal records.

Nothing is imported or executed from the archive.  Stored row tables are read as JSON data
(zipfile).  The algorithms were re-typed by hand from the archive's text, read only as a
specification:
  rows / integrate   <- tmp/a39scan.py rows(), integrate()          (row builder)
  moment             <- tmp/f37audit.c moment()                     (integer quadrature kernel)
  walk / bound       <- tmp/f37audit.c build(), walk(), bound()      (grouped score search)
  fx, fy, fee        <- tmp/f37audit.c                               (integer F and G tables)
  pair3              <- tmp/s39bands.py build(), tmp/s39univ.py dual(), tmp/s39budget.py M()
  weights / scheme   <- tmp/a39scan.py weights(), tmp/a39outer.py scheme()
  t_for, small       <- tmp/a40core.py t_for(), tmp/a39outer.py small()
The trial partitions and node weights are ours (w57.py).

Our exact bound (labelled E): for every stop node of the search tree we evaluate
lflib.score_hi pieces (F_hi, G_hi, root_lo; ../lonefacet_reproof/lflib.py, G with the square)
at LOWER bounds of the ratios n/m, l/m, b/m (the group minima of the columns, floored to the
1/32768 grid and capped at 16), and sum them in fixed point rounded upward (2^-40).  Since
F and G are nonincreasing in every argument, this is an upper bound of the score of every
member of the group.
"""
import sys, os, json, zipfile, io
from fractions import Fraction as Fr
from math import ceil
from functools import lru_cache
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import w57  # noqa: E402

K = [1000, 1001, 1002, 1004, 1006, 1009, 1013, 1018, 1025, 1035, 1050, 1070, 1095, 1125, 1165, 1215, 1285]
V = [900, 1250, 1560, 1750, 1900, 2050, 2180, 2310, 2450, 2610, 2850, 3300, 4200, 6200, 9800, 14286]
END = Fr(232, 100)
REV = [(1950000, 180000), (2482000, -200000), (3366000, -720000), (6642000, -2400000), (19452000, -8500000)]
A2 = [100, 175, 250, 325, 400, 450, 500, 550, 600, 650, 700, 750, 800]
B2 = [80, 180, 280, 355, 430, 480, 530, 580, 630, 680, 730, 805, 880, 980, 1080, 1180, 1280, 1334]
Bq = 10 ** 9           # kernel divisor (moment totals / 10^9 -> units 10^-7 ... as stored)
GRID = 32768
UNIT = 10 ** 7
LIMIT = 16 * GRID

ZIP = None


def open_zip(path):
    global ZIP
    ZIP = zipfile.ZipFile(path)
    return ZIP


def rd(name):
    return json.loads(ZIP.read('tmp/' + name))


# ------------------------------------------------------------------ tables (stored data)

def pieces(z, x):
    y = (0, 40, 80)[(0, 40, 80).index(z) + 1]
    g = A2 if x else B2
    for l, h in zip(g, g[1:]):
        yield (l, h, z, y, x)


def key_name(k):
    return '_'.join(map(str, k)) + '.json'


@lru_cache(64)
def _a39d(k):
    t, log = rd('a39d_' + key_name(k))
    assert t['id'] == list(k)
    return json.dumps(t)


@lru_cache(64)
def _a40t(k):
    t = rd('a40t_' + key_name(k))
    assert t['id'] == list(k)
    return json.dumps(t)


def a39d(k):
    return json.loads(_a39d(k))


def a40t(k):
    return json.loads(_a40t(k))


def small(k):
    """a39outer.small: the early pole rows become forced rows; one x node."""
    t = a39d(k)
    assert all(u == t['late'][0] for u in t['late'])
    t['base'] += [(w, -1000 * m) for m, w in zip(t['x'], t['early'], strict=True)]
    t['x'] = t['x'][:1]
    t['early'] = t['early'][:1]
    t['f'] = [0]
    t['late'] = t['late'][:1]
    assert len(t['bud']) == 4 and all(len(b) == 17 for b in t['bud'])
    if k[-1]:
        assert min(t['term']['slope']) > 2140000
        t['term']['head'] = [(h, d) for h, d in t['term']['head'] if d >= -700000]
    return t


def t_for(k, i):
    """a40core.t_for."""
    t = a40t(k)
    assert len(t['bud']) == 4
    if k[-1]:
        assert len(t['term']['body']) == 15
        if i == 14:
            h = t['term']['body'][i]
            rows = [[[min(a, 38000000) for a in row] for row in q] for q in h]
            assert all(a > b[2] + 3 for q in rows for row in q for a, b in zip(row, t['pole'], strict=True))
            t = dict(t, term={'body': {i: rows}})
        if i == -1:
            g = a39d(k)
            head = [(h, d) for h, d in g['term']['head'] if -900000 <= d <= -700000]
            assert [d for h, d in head] == [-700000, -800000, -900000]
            t = dict(t, term={'head': head})
    return t


# s39negative / s39univ / s39bands constants (short third pivot, reverse pieces)
TS = [Fr(i, 10) for i in range(23)] + [Fr(232, 100)]
YS = [1203, 1232, 1254, 1270, 1279, 1283, 1280, 1272, 1259, 1241, 1218, 1189, 1155, 1115, 1070, 1019, 962, 898, 828, 750, 665, 571, 468, 330]
G2 = [1253, 1288, 1316, 1339, 1358, 1372, 1381, 1387, 1388, 1386, 1380, 1371, 1358, 1341, 1321, 1297, 1271, 1241, 1207, 1171, 1131, 1088, 1041, 981]
OUTER = [1204, 1233, 1255, 1272, 1284, 1291, 1294, 1292, 1286, 1276, 1261, 1242, 1219, 1192, 1161, 1126, 1081, 1011, 934, 849, 757, 657, 547, 397]
BANDS = [(-90, 200, 2250000, OUTER), (200, 950, 1575000, YS), (950, 1620, 2250000, OUTER)]
CAPU = 2300000
CM = [3060, 6180, 190, 550]


def Mbud(z, k):
    return (CM[0] + CM[1] * (k - 1) + z * Fr(25, 2) * (CM[2] + CM[3] * (k - 1))) / 1000


def dual(H):
    grid = []
    vals = []
    for (t, h), (u, j) in zip(zip(TS, H), list(zip(TS, H))[1:]):
        v = (h - j) / (u - t)
        r = 1000 * (h + t * v)
        assert v.denominator == r.denominator == 1 and r > 0
        grid.append(int(v))
        vals.append((int(r),) * 4)
    assert all(a < b for a, b in zip(grid, grid[1:]))
    f = [int(min(q[0] for q in vals[max(0, i - 1):i + 2]) > CAPU + 5) for i in range(len(vals))]
    return grid, vals, f


def third(i, z, Z):
    l, u, cap, h = BANDS[i]
    x, r, f = dual(G2)
    y, s, _ = dual(h)
    g = [int(min(q[0] for q in s[max(0, j - 1):j + 2]) > cap + 5) for j in range(len(s))]
    base = [(a, -1000 * v) for v, a in zip(x, r, strict=True)]
    pole = [(r[0][0], -1000 * x[0], cap)] * 4
    bud = [[ceil(10 ** 7 * Mbud(Fr(t, 1000), Fr(k, 1000))) for k in K] for t in (z, Z)] * 2
    return dict(x=x[:1], y=y, f=[0], g=g, fixed=[(1650000, 0), (1850000, 500000), (2160000, 100000)],
                pole=pole, base=base, early=r[:1], late=[s], bud=bud, id=[l, u, z, Z, 0])


def pair3(z, Z):
    return [third(i, z, Z) for i in (0, 1)]


# ------------------------------------------------------------------ weights

def weights(i, n, grid=V, mask=13):
    """a39scan.weights"""
    cut = END
    mid = Fr(2)
    if i == -2:
        cut = Fr('2.14')
    elif i == -1:
        mid = Fr('.8')
    elif i == len(grid) - 1:
        cut = Fr('2.14')
        mid = Fr(12)
    else:
        mid = Fr(grid[i] + grid[i + 1], 2000)
    w = [w57.pair(mid, s, mask, cut, n) for s in range(2)]
    if i == len(grid) - 1:
        w[1] = (*w[1][:2], w57.pair(mid, 1, mask, END, n)[2])
    return w


def scheme(i, j, n):
    """a39outer.scheme"""
    cut = END if i == -1 else min(END, Fr(K[j] * 214 // 100, 1000))
    mid = {-2: Fr(2), -1: Fr('.7'), 15: Fr(12)}[i]
    W = [w57.pair(mid, s, 13, cut, n) for s in range(2)]
    if i == 15:
        W[1] = (*W[1][:2], w57.pair(mid, 1, 13, END, n)[2])
    return W


# ------------------------------------------------------------------ rows and integration

def rows(t, c, i, grid=V, rev=None):
    lng = bool(t['id'][-1])
    fx = [tuple(r) for r in t['fixed']]
    if i == -2 and not lng:
        fx += rev
    h, d, H = t['pole'][c]
    force = [(h, d)] + [(w[c], u) for w, u in t['base']]
    if lng and i == -1:
        force.extend((w[c], u) for w, u in t['term']['head'])
    out = []
    for col in range(1 + int(lng and 0 <= i < len(grid) - 1)):
        for y, v in enumerate(t['y']):
            if lng and i >= 0:
                m = t['term']
                a = m['top'] if i == len(grid) - 1 else m['body'][i][y][col]
                end = (a[c], -grid[i + col] * 1000, 1)
            else:
                end = (0, 0, 0)
            for x, u in enumerate(t['x']):
                out.append((t['early'][x][c], -u * 1000, t['f'][x], t['late'][x][y][c], -v * 1000, t['g'][y], *end))
    return fx, force, H, np.array(out, np.int64)


def _chk(h, d, w, c):
    """h w0 - c w3 + d (d<0 ? w2 : w1); h, d, c broadcastable arrays, w the 4 term columns."""
    return h * w[0] - c * w[3] + np.where(d < 0, d * w[2], d * w[1])


def _blocks(w, hmax, dmax):
    """term blocks whose partial sums of |values| are < 2^62 (so int64 sums are exact)."""
    b = hmax * w[0].astype(object) + hmax * w[3].astype(object) + dmax * np.maximum(w[1], w[2]).astype(object)
    starts = [0]
    acc = 0
    for j, x in enumerate(b):
        assert x < 2 ** 62
        if acc + x >= 2 ** 62:
            starts.append(j)
            acc = 0
        acc += x
    return np.array(starts, np.intp)


def moment(side, mix, lng, terms, A, ref, E, L, N, out):
    """f37audit.c moment(), vectorised over the product structure of the rows:
    row index h = (col*ny + y)*nx + x with early row E[x], late row L[y, x], end row N[col, y]
    (each a triple (height, slope, flag)).  Writes out[h, 4m + 2 side + mix] = floor(total/10^9)."""
    assert side in (0, 1) and mix in (0, 1) and lng in (0, 1)
    n = len(terms)
    ncol, ny = N.shape[:2]
    nx = E.shape[0]
    assert L.shape == (ny, nx, 3)
    assert 0 < n <= 8000 and 0 < ncol * ny * nx < 16000 and 0 < len(A) < 1000 and 0 < ref < 3400000
    T = np.ascontiguousarray(terms.T)
    assert T.min() >= 0 and T.max() <= 50 * 10 ** 9 and (T[2] >= T[1]).all()
    w = [T[u] for u in range(4)]
    A = np.asarray(A, np.int64)
    assert (A[:, 0] > 0).all() and (A[:, 0] < 25000000).all() and (np.abs(A[:, 1]) < 20000000).all()
    pre = None
    for p0, p1 in A:
        v = _chk(np.int64(p0), np.int64(p1), w, np.int64(p0))
        pre = v if pre is None else np.minimum(pre, v)
    groups = [E, L.reshape(-1, 3)] + ([N.reshape(-1, 3)] if lng else [])
    for G in groups:
        v0, v1, v2 = G[:, 0], G[:, 1], G[:, 2]
        assert ((v0 > 0) & (v0 < 55000000) & (np.abs(v1) < 20000000)).all()
        assert ((v2 == 0) | ((v2 == 1) & (v0 > ref))).all()
    refv = np.int64(ref)
    hmax = int(max(int(A[:, 0].max()), int(ref), *(int(G[:, 0].max()) for G in groups)))
    dmax = int(max(int(np.abs(A[:, 1]).max()), *(int(np.abs(G[:, 1]).max()) for G in groups)))
    starts = _blocks(w, hmax, dmax)
    wr = [x[None, :] for x in w]

    def own(G):
        return _chk(G[:, 0:1], G[:, 1:2], wr, G[:, 0:1])

    def alt(G, base):   # value of a flagged row on the other side
        return np.minimum(base, _chk(G[:, 0:1], G[:, 1:2], wr, refv)) if mix else base
    Eo = own(E)                                        # (nx, n)
    # late rows: the slope depends on y only (asserted), so h w0 - c w3 + d w_sel splits into
    # an outer product in h plus a per-y vector (exactly the same integers as _chk)
    Ld = L[:, 0, 1]
    assert (L[:, :, 1] == Ld[:, None]).all()
    Dy = np.where(Ld[:, None] < 0, Ld[:, None] * w[2][None, :], Ld[:, None] * w[1][None, :])   # (ny, n)
    w03 = w[0] - w[3]
    Lo = L[:, :, 0][:, :, None] * w03[None, None, :]
    Lo += Dy[:, None, :]
    fE = (E[:, 2] != 0)[None, :, None]                 # (1, nx, 1)
    fL = (L[:, :, 2] != 0)[:, :, None]                 # (ny, nx, 1)
    for col in range(ncol):
        t = np.broadcast_to(pre[None, None, :], (ny, 1, n))
        if lng:
            G = N[col]
            o = own(G)[:, None, :]
            if side == 0:
                t = np.minimum(t, o)
            else:
                f = (G[:, 2] != 0)[:, None, None]
                t = np.where(f, alt(G, t[:, 0, :])[:, None, :] if mix else t, np.minimum(t, o))
        z = [[None, None], [None, None]]
        a = np.minimum(t, Eo[None, :, :])                      # (ny, nx, n)
        z[0][side] = a
        if mix:
            Er = _chk(E[:, 0:1], E[:, 1:2], wr, refv)[None, :, :]
            oth = np.minimum(t, Er)
        else:
            oth = np.broadcast_to(t, a.shape)
        z[0][side ^ 1] = np.where(fE, oth, a)
        a = np.minimum(t, Lo)
        z[1][side] = a
        if mix:
            Lrf = L[:, :, 0][:, :, None] * w[0][None, None, :]
            Lrf += (Dy - refv * w[3][None, :])[:, None, :]
            oth = np.minimum(t, Lrf)
        else:
            oth = np.broadcast_to(t, a.shape)
        z[1][side ^ 1] = np.where(fL, oth, a)
        base = col * ny * nx
        for m in range(4):
            val = np.minimum(z[0][m >> 1], z[1][m & 1]).reshape(ny * nx, n)
            part = np.add.reduceat(val, starts, axis=1).astype(object)
            tot = part.sum(axis=1)
            q = (tot // Bq).astype(np.int64)          # raises OverflowError beyond int64
            assert (np.abs(q) < 10 ** 11).all()
            out[base:base + ny * nx, 4 * m + 2 * side + mix] = q


def structure(m, ncol, ny, nx):
    """split the generic row list m (row index (col*ny + y)*nx + x) into early E[x], late L[y, x]
    and end N[col, y], and check exactly that m is their product."""
    assert m.shape == (ncol * ny * nx, 9)
    E = np.ascontiguousarray(m[:nx, 0:3])
    L = np.ascontiguousarray(m[:ny * nx, 3:6].reshape(ny, nx, 3))
    N = np.ascontiguousarray(m[::nx, 6:9].reshape(ncol, ny, 3))
    chk = np.concatenate([np.broadcast_to(E[None, None], (ncol, ny, nx, 3)),
                          np.broadcast_to(L[None], (ncol, ny, nx, 3)),
                          np.broadcast_to(N[:, :, None, :], (ncol, ny, nx, 3))], axis=3).reshape(-1, 9)
    assert (chk == m).all()
    return E, L, N


def integrate_rows(fx, force, H, m, dims, lngw, islast, bud, W, reflim=3000000):
    """integer moments of every row at every scale K: (17, N, 16) int64 (a39scan.integrate /
    h40outer.moments).  lngw selects the mixed weight list (long arm: rank 0, short: rank 1)."""
    res = np.empty((17, len(m), 16), np.int64)
    E0, L0, N0 = structure(m, *dims)
    for a, k in enumerate(K):
        F0 = np.array(list(fx) + [(k * h // 1000, d) for h, d in force], np.int64)
        E, L, N = E0.copy(), L0.copy(), N0.copy()
        for X in (E, L, N):
            X[..., 0] = k * X[..., 0] // 1000
        ref = (k * H + 999) // 1000
        assert ref < reflim
        for s, Bw in enumerate(W):
            for j, w in enumerate([Bw[2], Bw[1 - lngw]]):
                moment(s, j, islast, w, F0, ref, E, L, N, res[a])
    bud = np.array(bud, np.int64)
    assert bud.shape == (17,) and 0 < bud.min() <= bud.max() < 10 ** 9
    return res, bud


def integrate(t, c, i, W, grid=V, rev=None):
    """a39scan.integrate: (17, N, 16) int64 columns, and the arm budget row bud[c]."""
    lng = int(bool(t['id'][-1]))
    islast = int(lng and i >= 0)
    fx, force, H, m = rows(t, c, i, grid, rev)
    ncol = 1 + int(lng and 0 <= i < len(grid) - 1)
    return integrate_rows(fx, force, H, m, (ncol, len(t['y']), len(t['x'])), lng, islast, t['bud'][c], W)


# ------------------------------------------------------------------ integer F, G tables (archive semantics)

def iroot3(m):
    if m < 2:
        return m
    x = 1 << ((m.bit_length() + 2) // 3)
    while True:
        y = (2 * x + m // (x * x)) // 3
        if y >= x:
            break
        x = y
    while x ** 3 > m:
        x -= 1
    while (x + 1) ** 3 <= m:
        x += 1
    return x


def cbr(a, b):
    """largest l with l^3 b <= UNIT^3 a"""
    return iroot3(UNIT ** 3 * a // b)


_FX = {}
_FY = {}
_FG = {}


def fx(v):
    r = _FX.get(v)
    if r is None:
        r = _FX[v] = 3 * UNIT + 2 * (1 + cbr(GRID, v))
    return r


def fy(v):
    r = _FY.get(v)
    if r is None:
        c = cbr(v, GRID)
        r = _FY[v] = c * c // UNIT
    return r


def cdiv(a, b):
    assert a >= 0 and b > 0
    return (a + b - 1) // b


def fee(v):
    assert v >= GRID
    if v >= 8 * GRID:
        return 0
    r = _FG.get(v)
    if r is None:
        t = cbr(v, GRID)
        assert UNIT <= t < 2 * UNIT
        a = UNIT ** 3
        b = t ** 3
        u = UNIT + cdiv(a * (3 * t + 2 * UNIT), b)
        assert u <= 6 * UNIT
        r = _FG[v] = cdiv(3 * (2 * UNIT - t) ** 2 * u * u, 16 * a)
    return r


def gid(x, m):
    v = x * GRID // m if x >= 0 else -((-x * GRID) // m)   # C truncation
    assert v > 0, (x, m)
    return min(LIMIT, v)


# ------------------------------------------------------------------ our exact bound (E)

LF = None
EP = 40
_EX = {}
_EY = {}
_EG = {}


def load_lflib(d):
    global LF
    sys.path.insert(0, d)
    import lflib
    LF = lflib
    return lflib


def ceil_fix(q):
    return -((-q.numerator << EP) // q.denominator)


def floor_fix(q):
    return (q.numerator << EP) // q.denominator


def ex(v):
    """>= 2^EP (3 + 2 u^{-1/3}) for u >= v/GRID (lflib.F_hi with v-term 0, minus 0)."""
    r = _EX.get(v)
    if r is None:
        r = _EX[v] = ceil_fix(LF.F_hi(Fr(v, GRID), 0))
    return r


def ey(v):
    """<= 2^EP l^{2/3} for l >= v/GRID  (3 - F_hi(None, l) = root_lo(l^2, 3))."""
    r = _EY.get(v)
    if r is None:
        r = _EY[v] = floor_fix(3 - LF.F_hi(None, Fr(v, GRID)))
    return r


def eg(v):
    """>= 2^EP G(a) for a^3 >= v/GRID (lflib.G_hi(root_lo(.,3)), G with the square)."""
    r = _EG.get(v)
    if r is None:
        r = _EG[v] = ceil_fix(LF.G_hi(LF.root_lo(Fr(v, GRID), 3)))
    return r


# ------------------------------------------------------------------ grouped search (f37audit.c bound)

class Tree:
    """implicit segment tree over rows in index order, node = (start, n), min of 16 columns."""

    def __init__(self, R):
        self.R = R
        self.memo = {}

    def node(self, start, n):
        key = (start, n)
        r = self.memo.get(key)
        if r is None:
            if n == 1:
                r = tuple(int(x) for x in self.R[start])
            else:
                a = self.node(start, n // 2)
                b = self.node(start + n // 2, n - n // 2)
                r = tuple(min(x, y) for x, y in zip(a, b))
            self.memo[key] = r
        return r


def bound(R, S, X0, Y0, stop, exact=True):
    """returns (out9, eworst) : out9 the archive-style integer record
    [best, a_start, c_start, k, h, u, v, stops, count], eworst = max over stops of our exact bound
    (fixed point 2^-EP; with the location)."""
    r, s = R.shape[1], S.shape[1]
    assert R.shape == (17, r, 16) and S.shape == (17, s, 16)
    assert np.abs(R).max() < 10 ** 11 and np.abs(S).max() < 10 ** 11
    out = [None, 0, 0, 0, 0, 0, 0, 0, 0]
    best_all = None
    estate = [None, None]
    for i in range(17):
        TA = Tree(R[i])
        TA.node(0, r)
        for j in range(17):
            TC = Tree(S[j])
            m = int(X0[i]) + int(Y0[j])
            assert 0 < X0[i] < 10 ** 9 and 0 < Y0[j] < 10 ** 9
            stack = [((0, r), (0, s))]
            # depth-first, left before right, same order as the C recursion
            while stack:
                (a0, an), (c0, cn) = stack.pop()
                A = TA.node(a0, an)
                C = TC.node(c0, cn)
                x = min(A[0], A[4], A[8], A[12])
                y = min(C[0], C[4], C[8], C[12])
                vb = gid(x + y, m)
                delta = fee(vb)
                best = None
                u = v = -1
                for ii in range(4):
                    for jj in range(4):
                        sc = delta
                        for b in (0, 2):
                            p = 4 * ii + b
                            q = 4 * jj + b
                            sc += fx(gid(A[p] + C[q], m)) - fy(gid(A[p + 1] + C[q + 1], m))
                        if best is None or sc > best:
                            best, u, v = sc, ii, jj
                if best < stop or (an == 1 and cn == 1):
                    out[7] += 1
                    out[8] += an * cn
                    if out[0] is None or best > out[0]:
                        out[0:7] = [best, a0, c0, i, j, u, v]
                    if exact:
                        e = eg(vb)
                        eb = None
                        for ii in range(4):
                            for jj in range(4):
                                sc = e
                                for b in (0, 2):
                                    p = 4 * ii + b
                                    q = 4 * jj + b
                                    sc += ex(gid(A[p] + C[q], m)) - ey(gid(A[p + 1] + C[q + 1], m))
                                if eb is None or sc > eb:
                                    eb = sc
                        if estate[0] is None or eb > estate[0]:
                            estate[0] = eb
                            estate[1] = (a0, an, c0, cn, i, j)
                elif an >= cn:
                    stack.append(((a0 + an // 2, an - an // 2), (c0, cn)))
                    stack.append(((a0, an // 2), (c0, cn)))
                else:
                    stack.append(((a0, an), (c0 + cn // 2, cn - cn // 2)))
                    stack.append(((a0, an), (c0, cn // 2)))
    assert out[8] == 17 * 17 * r * s and out[7] > 0
    return out, estate


def efloat(e):
    return e / 2 ** EP


# ------------------------------------------------------------------ vectorised grouped search
# Same search tree, same stop rule and the same first-maximum rule as bound(); all 289 (k, k')
# walks are advanced together breadth first, and the depth-first order of the C recursion is
# recovered from the path bits (left before right), so the stored argmax is reproduced.

TAB = None


def tables(cache=None):
    """integer F, G tables of the kernel (archive semantics) and of our exact bound (2^-EP fixed
    point), for every grid ratio v = 1 .. LIMIT.  Optionally cached as .npy (our own data)."""
    global TAB
    if TAB is not None:
        return TAB
    names = ['FX', 'FY', 'FG', 'EX', 'EY', 'EG']
    if cache and all(os.path.exists(os.path.join(cache, f'tab57_{n}.npy')) for n in names):
        TAB = {n: np.load(os.path.join(cache, f'tab57_{n}.npy'), allow_pickle=False) for n in names}
        return TAB
    T = {n: np.zeros(LIMIT + 1, np.int64) for n in names}
    BAD = np.int64(-(1 << 62))
    for v in range(1, LIMIT + 1):
        T['FX'][v] = fx(v)
        T['FY'][v] = fy(v)
        T['EX'][v] = ex(v)
        T['EY'][v] = ey(v)
        if v >= GRID:
            T['FG'][v] = fee(v)
            T['EG'][v] = eg(v)
        else:
            T['FG'][v] = BAD            # the kernel asserts b/m >= 1; we assert it below
            T['EG'][v] = BAD
    T['FX'][0] = T['FY'][0] = T['EX'][0] = T['EY'][0] = BAD
    if cache:
        for n in names:
            np.save(os.path.join(cache, f'tab57_{n}.npy'), T[n], allow_pickle=False)
    TAB = T
    return T


def _levels(r):
    """nodes of the implicit split tree over [0, r), by depth: arrays start, n, parent index."""
    out = [(np.array([0]), np.array([r]))]
    while True:
        s, n = out[-1]
        keep = n > 1
        s, n = s[keep], n[keep]
        if len(s) == 0:
            break
        h = n // 2
        cs = np.stack([s, s + h], axis=1).reshape(-1)
        cn = np.stack([h, n - h], axis=1).reshape(-1)
        out.append((cs, cn))
    return out


def _node_mins(R, levels):
    """for every depth: (17, nodes, 16) minima of the rows of each node."""
    r = R.shape[1]
    pad = np.concatenate([R, R[:, :1]], axis=1)
    mins = []
    for s, n in levels:
        idx = np.stack([s, s + n], axis=1).reshape(-1)
        m = np.minimum.reduceat(pad, idx, axis=1)[:, 0::2, :]
        mins.append(m)
    return mins


def bound_fast(R, S, X0, Y0, stop, exact=True, check=None):
    T = tables()
    r, s = R.shape[1], S.shape[1]
    assert R.shape == (17, r, 16) and S.shape == (17, s, 16)
    assert np.abs(R).max() < 10 ** 11 and np.abs(S).max() < 10 ** 11
    X0 = np.asarray(X0, np.int64)
    Y0 = np.asarray(Y0, np.int64)
    assert (X0 > 0).all() and (X0 < 10 ** 9).all() and (Y0 > 0).all() and (Y0 < 10 ** 9).all()
    la, lc = _levels(r), _levels(s)
    ma, mc = _node_mins(R, la), _node_mins(S, lc)
    # index of a node's children inside the next depth: children of the q-th splittable node of
    # depth d are entries 2q, 2q+1 of depth d+1
    def child_index(levels):
        res = []
        for s_, n_ in levels:
            sp = n_ > 1
            pos = np.full(len(n_), -1, np.int64)
            pos[sp] = 2 * np.arange(sp.sum())
            res.append(pos)
        return res
    ca, cc = child_index(la), child_index(lc)
    I, J = np.meshgrid(np.arange(17), np.arange(17), indexing='ij')
    I, J = I.reshape(-1), J.reshape(-1)
    da = np.zeros(len(I), np.int64)
    xa = np.zeros(len(I), np.int64)
    dc = np.zeros(len(I), np.int64)
    xc = np.zeros(len(I), np.int64)
    path = np.zeros(len(I), np.int64)
    depth = 0
    stops = 0
    count = 0
    best_key = None
    best = None
    ebest = None
    eloc = None
    MAXD = 40          # path bits; (i*17 + j) < 2^9 above them, so keys stay below 2^49
    while len(I):
        M = X0[I] + Y0[J]
        A = np.empty((len(I), 16), np.int64)
        C = np.empty((len(I), 16), np.int64)
        na = np.empty(len(I), np.int64)
        nc = np.empty(len(I), np.int64)
        sa = np.empty(len(I), np.int64)
        sc = np.empty(len(I), np.int64)
        for d in np.unique(da):
            q = da == d
            A[q] = ma[d][I[q], xa[q]]
            na[q] = la[d][1][xa[q]]
            sa[q] = la[d][0][xa[q]]
        for d in np.unique(dc):
            q = dc == d
            C[q] = mc[d][J[q], xc[q]]
            nc[q] = lc[d][1][xc[q]]
            sc[q] = lc[d][0][xc[q]]

        def g(x):
            assert (x > 0).all()
            v = (x * GRID) // M
            assert (v > 0).all()
            return np.minimum(LIMIT, v)
        vb = g(A[:, 0:16:4].min(axis=1) + C[:, 0:16:4].min(axis=1))
        assert (vb >= GRID).all()
        delta = T['FG'][vb]
        sc16 = np.empty((len(I), 16), np.int64)
        e16 = np.empty((len(I), 16), np.int64) if exact else None
        for ii in range(4):
            for jj in range(4):
                v = delta.copy()
                e = T['EG'][vb].copy() if exact else None
                for b in (0, 2):
                    p, q = 4 * ii + b, 4 * jj + b
                    gn = g(A[:, p] + C[:, q])
                    gl = g(A[:, p + 1] + C[:, q + 1])
                    v += T['FX'][gn] - T['FY'][gl]
                    if exact:
                        e += T['EX'][gn] - T['EY'][gl]
                sc16[:, 4 * ii + jj] = v
                if exact:
                    e16[:, 4 * ii + jj] = e
        bi = sc16.argmax(axis=1)
        bv = sc16[np.arange(len(I)), bi]
        isstop = (bv < stop) | ((na == 1) & (nc == 1))
        if isstop.any():
            q = np.nonzero(isstop)[0]
            stops += len(q)
            count += int((na[q] * nc[q]).sum())
            # depth-first order key: (i, j, path bits padded)
            mx = bv[q].max()
            cand = q[bv[q] == mx]
            kc = (I[cand] * 17 + J[cand]) * (1 << MAXD) + (path[cand] << (MAXD - depth))
            w = cand[kc.argmin()]
            wk = int(kc.min())
            if best is None or mx > best or (mx == best and wk < best_key):
                best, best_key = int(mx), wk
                u = int(bi[w])
                bestrec = [int(mx), int(sa[w]), int(sc[w]), int(I[w]), int(J[w]), u // 4, u % 4]
            if exact:
                ev = e16[q].max(axis=1)
                k = ev.argmax()
                if ebest is None or ev[k] > ebest:
                    ebest = int(ev[k])
                    w = q[k]
                    eloc = (int(sa[w]), int(na[w]), int(sc[w]), int(nc[w]), int(I[w]), int(J[w]))
        go = ~isstop
        if not go.any():
            break
        q = np.nonzero(go)[0]
        splitA = na[q] >= nc[q]
        nI = np.repeat(I[q], 2)
        nJ = np.repeat(J[q], 2)
        nda = np.repeat(da[q], 2)
        nxa = np.repeat(xa[q], 2)
        ndc = np.repeat(dc[q], 2)
        nxc = np.repeat(xc[q], 2)
        npath = np.repeat(path[q] * 2, 2) + np.tile([0, 1], len(q))
        sA = np.repeat(splitA, 2)
        half = np.tile([0, 1], len(q))
        # split A
        for dd, xx, chi, sel in ((nda, nxa, ca, sA), (ndc, nxc, cc, ~sA)):
            for d in np.unique(dd[sel]):
                q2 = sel & (dd == d)
                pos = chi[d][xx[q2]]
                assert (pos >= 0).all()
                xx[q2] = pos + half[q2]
            dd[sel] += 1
        I, J, da, xa, dc, xc, path = nI, nJ, nda, nxa, ndc, nxc, npath
        depth += 1
        assert depth < MAXD
    assert count == 17 * 17 * r * s and stops > 0
    out = bestrec + [stops, count]
    return out, [ebest, eloc]
