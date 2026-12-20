"""lib48: our own clean-room regeneration library for the 4+8 (T7077) first calculation
(bulk ledgers A44, A46, A47 and their relatives).

Nothing is imported or executed from the archive.  Stored row tables are read as JSON data
(zipfile).  The algorithms were re-typed by hand from the archive's text, read only as a
specification:
  tables / group / inputs   <- tmp/a43core.py read, tmp/a43batch.py group, tmp/a44group.py inputs,
                               tmp/a46group.py newtable/inputs, tmp/a47group.py read/inputs
  block                     <- tmp/a44group.c block   (variant 'a46': tmp/a46group.c block)
  moment (k interpolation)  <- tmp/a44group.py moment (lines 57-59)
  layers / hit / score      <- tmp/a43batch.py layers, hit; tmp/a39scan.py score
  bound                     <- tmp/a44group.c walk/bound (stop rule best <= out[0] || best < stop || leaf)
  hits / specs / job        <- tmp/a44group.py hits, tmp/a44run.py, tmp/a46run.py, tmp/a47run.py
Weights: ours (w48.py).  Integer F, G tables, the breadth-first search and our exact bound
(lflib, G with the square, labelled E) come from ../lf57/lib57.py.
"""
import sys, os, json, zipfile
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import product, pairwise
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', 'lf57'))
import w48          # noqa: E402
import lib57        # noqa: E402

K = [1000, 1001, 1002, 1004, 1006, 1009, 1013, 1018, 1025, 1035, 1050, 1070, 1095, 1125, 1165, 1215, 1285]
assert K == lib57.K
# a43data
X = [-670, -310, -130, 80, 190, 290, 375, 455, 525, 590, 645, 695, 740, 780, 815, 850, 885, 920, 955, 990, 1025, 1060, 1100, 1140, 1190, 1245, 1310, 1390, 1490, 1610, 1760, 1960, 2200, 2600, 3250, 4400]
Y = [-650, -240, 60, 350, 550, 720, 860, 970, 1080, 1180, 1270, 1350, 1430, 1510, 1580, 1650, 1720, 1790, 1860, 1930, 2010, 2100, 2200, 2300, 2420, 2560, 2720, 2900, 3100, 3350, 3650, 4050, 4600, 5400, 6600, 8500, 12000]
S3 = [-690, -410, -255, -185, -135, -95, -65, -35, -5, 25, 55, 85, 115, 145, 180, 220, 270, 340, 450, 620, 840]
S4x = [-700, -430, -220, -80, 40, 140, 225, 295, 360, 415, 465, 505, 540, 575, 610, 645, 680, 715, 750, 790, 835, 890, 960, 1040, 1150, 1300, 1500, 1780, 2200]
V43 = [2250, 2500, 2700, 2900, 3100, 3300, 3500, 3700, 3900, 4100, 4300, 4500, 4750, 5000, 5250, 5500, 5800, 6100, 6500, 7000, 7700, 8700, 10000, 12000, 14500, 18000]
L43 = [(2030000, 470000)]
S43 = [(1690000, 500000), (1930000, 210000)]
R743 = [(1750000, 300000), (2150000, -70000), (3130000, -570000), (8750000, -3200000)]
# a46group
V46 = [-650, -350, -180, -60, 30, 110, 180, 250, 320, 390, 460, 530, 600, 670, 740, 810, 880, 950, 1000] + list(range(1050, 2251, 100))
# h44guard (a47)
L44 = [(1840000, 500000)]
S44 = [(1690000, 500000), (1900000, 250000)]
R744 = [(1690000, 320000), (2150000, -70000), (3130000, -570000), (8750000, -3200000)]
# grids (a43grid, h44grid)
LONG43 = [100, 200, 300, 400, 500, 600, 700, 750, 800, 850, 895]
SHORT = [0, 100, 200, 300, 400, 450, 500, 550, 600, 700, 800, 900, 1000, 1100, 1200, 1334]
LONG44 = [-51, 0, 100, 200, 300, 400, 500, 550, 600, 700, 800, 850, 900, 1000, 1101]

ZIP = None
NEG = {'n': 0, 'em': None}          # negative controls (rec48.py --neg-n / --neg-em a/b)


def open_zip(path):
    global ZIP
    ZIP = zipfile.ZipFile(path)
    return ZIP


def rd(name):
    return json.loads(ZIP.read('tmp/' + name))


def key_name(key):
    return '_'.join(map(str, key)) + '.json'


@lru_cache(160)
def _table(prefix, key):
    t = rd(prefix + key_name(key))
    assert tuple(t['key']) == tuple(key)
    return t


def table(prefix, key):
    return _table(prefix, tuple(key))


def lists(z, Z, long_grid=LONG43):
    return [[(l, r, z, Z, i) for l, r in pairwise(p)] for p, i in [(long_grid, 1), (SHORT, 0)]]


def full(z, long_grid=LONG43):
    a, b = lists(z, min(z + 40, 100), long_grid)
    return list(product(a, b))


# ------------------------------------------------------------------ variants

class Variant:
    """one bulk family: which tables, grids, fixed rows and kernel variant"""

    def __init__(self, name, kernel, V, L, S, R7, long_prefix, long_grid, term_prefix=None):
        self.name, self.kernel, self.V, self.L, self.S, self.R7 = name, kernel, V, L, S, R7
        self.long_prefix, self.long_grid, self.term_prefix = long_prefix, long_grid, term_prefix

    def read(self, key):
        t = table(self.long_prefix if key[-1] else 'a43_', key)
        if self.name == 'a47':
            assert list(key)[:4 if key[-1] else 5] == t['positive'][0]
        else:
            assert t['positive'][0] == list(key)
        return t

    @lru_cache(240)
    def inputs(self, key, c):
        """(forced rows, early triples (nx,3), late triples (nx,ny,3), terminal triples (nz,ny,3))"""
        t = self.read(key)
        o = key[-1]
        x, y = (X, Y) if o else (S3, S4x)
        h, d, H = t['pole'][c]
        force = [(h, d)] + [(a[c], b) for a, b in t['base']]
        a = np.array([(r[c], -1000 * u, g[c]) for r, u, g in zip(t['early'], x, t['gx'], strict=True)], np.int64)
        b = np.array([[(r[c], -1000 * v, g[c]) for r, v, g in zip(w, y, p, strict=True)]
                      for w, p in zip(t['late'], t['gy'], strict=True)], np.int64)
        assert a.shape == (len(x), 3) and b.shape == (len(x), len(y), 3)
        if o:
            tt = t
            if self.term_prefix:
                tt = table(self.term_prefix, key)
                assert tt['grid'] == self.V and len(tt['term']) == len(Y)
            end = np.array([[(v[j][c], -1000 * self.V[j], g[j][c]) for v, g in zip(tt['term'], tt['gv'], strict=True)]
                            for j in range(len(self.V))], np.int64)
            if self.kernel == 'a46':
                assert (end[:, :, 2] >= 0).all()
            else:
                assert (end[:, :, 2] > 0).all()
        else:
            end = np.empty((0, len(S4x), 3), np.int64)
        return np.array(force, np.int64), a, b, end


A44 = Variant('a44', 'a44', V43, L43, S43, R743, 'a43_', LONG43)
A46 = Variant('a46', 'a46', V46, L43, S43, R743, 'a43_', LONG43, term_prefix='z44_')
A47 = Variant('a47', 'a44', V43, L44, S44, R744, 'h44_', LONG44)


# ------------------------------------------------------------------ the block kernel (vectorised)

INF = np.iinfo(np.int64).max
Bq = 10 ** 9


def _shown(h, d, c, w):
    """checked(p, w, c) = h w0 - c w3 + d (d < 0 ? w2 : w1); h, d, c column vectors (m,1)."""
    return h * w[0][None, :] - c * w[3][None, :] + np.where(d < 0, d * w[2][None, :], d * w[1][None, :])


def _fee0(h, g):
    return np.where(h > g, h - g, 0)


def _exact_sum(v):
    """exact row sums of an int64 array along the last axis, as Python ints (object array)."""
    hi = v >> 32
    lo = v & 0xFFFFFFFF
    s_hi = hi.sum(axis=-1)          # |hi| < 2^31, n <= 8000: no overflow
    s_lo = lo.sum(axis=-1)          # lo < 2^32, n <= 8000: < 2^45
    return s_hi.astype(object) * (1 << 32) + s_lo.astype(object)


def block(kernel, sign, mix, w, A, early, late, end, sx, sz, R):
    """a44group.c / a46group.c block(); writes R[idx, 4m + 2 sign + mix] for every group
    idx = (gx*ny + y)*ng + gz."""
    n = len(w)
    nx, ny = late.shape[:2]
    nz = len(end)
    assert 0 < n <= 8000 and 0 < len(A) <= 300 and sign in (0, 1) and mix in (0, 1)
    assert 0 < nx <= 64 and 0 < ny <= 64 and 0 <= nz <= 64 and sx > 0 and sz > 0
    assert w.min() >= 0 and w.max() <= 50 * Bq
    W = [np.ascontiguousarray(w[:, r]) for r in range(4)]
    A = np.asarray(A, np.int64)
    assert ((A[:, 0] > 0) & (A[:, 0] < 25000000) & (np.abs(A[:, 1]) < 20000000)).all()
    base = _shown(A[:, 0:1], A[:, 1:2], A[:, 0:1], W).min(axis=0)
    for G in (early.reshape(-1, 3), late.reshape(-1, 3), end.reshape(-1, 3)):
        if len(G):
            assert ((G[:, 0] > 0) & (G[:, 0] < 55000000) & (np.abs(G[:, 1]) < 20000000)).all()
            assert ((G[:, 2] >= 0) & (G[:, 2] < 55000000)).all()
    ng = (nz + sz - 1) // sz if nz else 1
    if kernel == 'a44':
        use_t = bool(nz) and (not sign or mix)
    else:
        assert kernel == 'a46'
        use_t = bool(nz)
    tt = np.full((ny, ng, n), INF, np.int64)
    if use_t:
        for z0 in range(0, nz, sz):
            for k in range(z0, min(z0 + sz, nz)):
                a = end[k]                                   # (ny, 3)
                if kernel == 'a44':
                    assert (a[:, 2] > 0).all()
                    keep = np.ones(ny, bool)
                else:
                    keep = ~((sign and not mix) & (a[:, 2] > 0))
                f = _fee0(a[:, 0], a[:, 2])
                c = f if sign else a[:, 0]
                v = _shown(a[:, 0:1], a[:, 1:2], c[:, None], W)
                v = np.where(keep[:, None], v, INF)
                tt[:, z0 // sz] = np.minimum(tt[:, z0 // sz], v)
    ngx = (nx + sx - 1) // sx
    for gx in range(ngx):
        xs = range(gx * sx, min(nx, gx * sx + sx))
        E = early[list(xs)]
        fE = _fee0(E[:, 0], E[:, 2])
        u = np.minimum(base, _shown(E[:, 0:1], E[:, 1:2], E[:, 0:1], W).min(axis=0))
        va = _shown(E[:, 0:1], E[:, 1:2], fE[:, None], W)
        if not mix:
            va = np.where((E[:, 2] == 0)[:, None], va, INF)
        v = np.minimum(base, va.min(axis=0))
        Lg = late[list(xs)]                                   # (gsx, ny, 3)
        assert (Lg[:, :, 1] == Lg[0:1, :, 1]).all()
        a0 = Lg[:, :, 0].min(axis=0)
        a1 = Lg[0, :, 1]
        a2 = Lg[:, :, 2].min(axis=0)
        f = _fee0(a0, a2)
        p = _shown(a0[:, None], a1[:, None], a0[:, None], W)  # (ny, n)
        q = _shown(a0[:, None], a1[:, None], f[:, None], W)
        if not mix:
            q = np.where((a2 == 0)[:, None], q, INF)
        l = np.minimum(tt, u[None, None, :])                   # (ny, ng, n)
        h = np.minimum(tt, v[None, None, :])
        r0 = _exact_sum(np.minimum(l, p[:, None, :]))
        r1 = _exact_sum(np.minimum(l, q[:, None, :]))
        r2 = _exact_sum(np.minimum(h, p[:, None, :]))
        r3 = _exact_sum(np.minimum(h, q[:, None, :]))
        idx0 = gx * ny * ng
        cols = [0, 4, 8, 12] if not sign else [12, 8, 4, 0]
        for col, r in zip(cols, (r0, r1, r2, r3)):
            q9 = r // Bq                      # floor division of Python ints
            q9 = np.array(q9.reshape(-1).tolist(), dtype=np.int64)
            assert (np.abs(q9) < 10 ** 11).all()
            R[idx0:idx0 + ny * ng, col + 2 * sign + mix] = q9
    return ngx * ny * ng


def moment(var, a, b, term, fixed, forced, cost, W, l, r, sx, sz, stride, interp=True, nodes_out=None,
           rawcap=None, cap54=False):
    """a44group.moment: integer moments at the computed scales ids = range(l, r, stride) + [r],
    linear interpolation (floored) at the scales between (a44group.py:57-59), clipped to [l, r].
    With interp=False every scale l..r is computed (our check of the interpolation)."""
    nx, ny = b.shape[:2]
    nz = len(term)
    assert a.shape == (nx, 3) and b.shape == (nx, ny, 3) and term.shape == (nz, ny, 3)
    assert cost.shape == (17,) and 0 <= l < r <= 16 and sx > 0 and sz > 0 and stride >= 1
    count = ((nx + sx - 1) // sx) * ny * max(1, (nz + sz - 1) // sz)
    assert count <= 22000
    out = np.full((17, count, 16), 10 ** 12, np.int64)
    ids = list(range(l, r, stride)) + [r] if interp else list(range(l, r + 1))
    for u in ids:
        k = K[u]

        def norm(t):
            assert t.dtype == np.int64 and (not t.size or t.max() <= 50000000 and t.min() > -20000000)
            x = t.copy()
            x[..., ::2] = t[..., ::2] * k // 1000
            return x
        f = np.vstack([np.array(fixed, np.int64).reshape(-1, 2), norm(forced)])
        s0, s1, s2 = map(norm, [a, b, term])
        if cap54 and nx == len(X) and s2.size:          # a51pair.moment
            s2[..., ::2] = np.minimum(s2[..., ::2], 54000000)
        if rawcap is not None:                            # a49group/a49joint/a51pair.moment
            s2 = term.copy()
            if rawcap:
                s2[..., 2] = s2[..., 0] - (rawcap * k + 999) // 1000
                assert s2[..., 2].min() > 0
        kern = var if isinstance(var, str) else var.kernel
        for p, T in enumerate(W):
            for j, w in enumerate((T[2], T[0 if nx == len(X) else 1])):
                assert nx in ((len(X), 1) if cap54 else (len(X), len(S3))) and w.shape[1] == 4
                c = block(kern, p, j, w, f, s0, s1, s2, sx, sz, out[u])
                assert c == count
        assert np.abs(out[u]).max() < 10 ** 11
    if nodes_out is not None:
        nodes_out.update({u: out[u].copy() for u in ids})
    for x, y in pairwise(ids):
        for j in range(x + 1, y):
            out[j] = (out[x] * (K[y] - K[j]) + out[y] * (K[j] - K[x])) // (K[y] - K[x])
    pick = np.clip(np.arange(17), l, r)
    return out[pick], cost[pick]


def plain(var, key, c, W, l, r, i, j, sx, sz, stride, interp=True):
    f, a, b, e = var.inputs(key, c)
    cost = np.array(var.read(key)['positive'][1][c], np.int64)
    assert 0 <= i < j < len(var.V)
    if key[-1]:
        return moment(var, a, b, e[i:j + 1], var.L, f, cost, W, l, r, sx, sz, stride, interp)
    return moment(var, a, b, e, var.S + [(v * K[l] // 1000, d) for v, d in var.R7], f, cost, W, 0, 16, sx, sz, stride, interp)


def layers(u):
    R, m = u
    a = R.min(axis=1, keepdims=True)
    return [(a, m), u]


# ------------------------------------------------------------------ search: a44group.c bound

def bound_dfs(R, S, X0, Y0, stop, exact=True):
    """a44group.c bound(): depth-first, left before right, global running maximum out[0]
    (initially INT64_MIN) shared by all 289 (k, k') walks; a node pair stops when
    best <= out[0] or best < stop or both nodes are single rows.  Returns (out9, stops)
    with stops the list of (a0, an, c0, cn, i, j) for our exact bound."""
    T = lib57.tables()
    FX, FY, FG = T['FX'], T['FY'], T['FG']
    GRID, LIM = lib57.GRID, lib57.LIMIT
    r, s = R.shape[1], S.shape[1]
    assert R.shape == (17, r, 16) and S.shape == (17, s, 16)
    assert np.abs(R).max() < 10 ** 11 and np.abs(S).max() < 10 ** 11
    out = [-(1 << 63), 0, 0, 0, 0, 0, 0, 0, 0]
    stops = []

    def tree(M):
        memo = {}

        def node(st, n):
            key = (st, n)
            v = memo.get(key)
            if v is None:
                if n == 1:
                    v = [int(x) for x in M[st]]
                else:
                    a = node(st, n // 2)
                    b = node(st + n // 2, n - n // 2)
                    v = [min(x, y) for x, y in zip(a, b)]
                memo[key] = v
            return v
        return node
    for i in range(17):
        NA = tree(R[i])
        for j in range(17):
            NC = tree(S[j])
            m = int(X0[i]) + int(Y0[j])
            assert 0 < X0[i] < 10 ** 9 and 0 < Y0[j] < 10 ** 9
            n0 = out[8]

            def gid(x):
                v = x * GRID // m if x >= 0 else -((-x * GRID) // m)
                assert v > 0
                return v if v < LIM else LIM
            stack = [(0, r, 0, s)]
            while stack:
                a0, an, c0, cn = stack.pop()
                A = NA(a0, an)
                C = NC(c0, cn)
                x = min(A[0], A[4], A[8], A[12])
                y = min(C[0], C[4], C[8], C[12])
                vb = gid(x + y)
                assert vb >= GRID
                delta = int(FG[vb])
                best = None
                u = v = -1
                for ii in range(4):
                    for jj in range(4):
                        p, q = 4 * ii, 4 * jj
                        sc = (delta + int(FX[gid(A[p] + C[q])]) - int(FY[gid(A[p + 1] + C[q + 1])])
                              + int(FX[gid(A[p + 2] + C[q + 2])]) - int(FY[gid(A[p + 3] + C[q + 3])]))
                        if best is None or sc > best:
                            best, u, v = sc, ii, jj
                if best <= out[0] or best < stop or (an == 1 and cn == 1):
                    out[7] += 1
                    out[8] += an * cn
                    if best > out[0]:
                        out[0:7] = [best, a0, c0, i, j, u, v]
                    if exact:
                        stops.append((a0, an, c0, cn, i, j))
                elif an >= cn:
                    stack.append((a0 + an // 2, an - an // 2, c0, cn))
                    stack.append((a0, an // 2, c0, cn))
                else:
                    stack.append((a0, an, c0 + cn // 2, cn - cn // 2))
                    stack.append((a0, an, c0, cn // 2))
            assert out[8] - n0 == r * s
    assert out[8] == 17 * 17 * r * s and out[7] > 0
    return out, stops


def exact_stops(R, S, X0, Y0, stops):
    """our exact bound (E) at given stop node pairs: max over stops of the lflib score at the
    node minima (2^-40 fixed point, rounded up).  Vectorised over the stops."""
    T = lib57.tables()
    GRID, LIM = lib57.GRID, lib57.LIMIT
    if not stops:
        return None, None
    st = np.array(stops, np.int64)
    best = None
    loc = None
    # node minima via per-(i) prefix structure: compute directly with reduceat per stop (chunks)
    for lo in range(0, len(st), 4096):
        q = st[lo:lo + 4096]
        A = np.stack([R[i, a0:a0 + an].min(axis=0) for a0, an, c0, cn, i, j in q])
        C = np.stack([S[j, c0:c0 + cn].min(axis=0) for a0, an, c0, cn, i, j in q])
        M = np.asarray(X0, np.int64)[q[:, 4]] + np.asarray(Y0, np.int64)[q[:, 5]]

        def g(x):
            assert (x > 0).all()
            return np.minimum(LIM, (x * GRID) // M)
        vb = g(A[:, 0:16:4].min(axis=1) + C[:, 0:16:4].min(axis=1))
        assert (vb >= GRID).all()
        e16 = np.empty((len(q), 16), np.int64)
        for ii in range(4):
            for jj in range(4):
                e = T['EG'][vb].copy()
                for b in (0, 2):
                    p, qq = 4 * ii + b, 4 * jj + b
                    e += T['EX'][g(A[:, p] + C[:, qq])] - T['EY'][g(A[:, p + 1] + C[:, qq + 1])]
                e16[:, 4 * ii + jj] = e
        ev = e16.max(axis=1)
        k = int(ev.argmax())
        if best is None or ev[k] > best:
            best = int(ev[k])
            loc = tuple(int(x) for x in q[k])
    return best, loc


def score(R, S, X0, Y0, stop=-2000, exact=True, need_exact=True):
    """one bound() call: archive record [best, a, c, k, h, u, v, stops, count] reproduced
    exactly, plus our exact bound over the record's own stops (None if not requested).
    Fast path: the plain breadth-first search (lib57.bound_fast) has the same tree as the
    depth-first search with the running-maximum rule whenever its maximum is < stop (proof
    in README §3); otherwise the depth-first search is run."""
    out, eb = lib57.bound_fast(R, S, X0, Y0, stop, exact=need_exact)
    how = 'bfs'
    if out[0] >= 0:
        return out, None, 'bfs-fail'       # the sign of the maximum is the same for both rules
    if out[0] >= stop:
        out, stops = bound_dfs(R, S, X0, Y0, stop, exact=need_exact)
        how = 'dfs'
        eb = list(exact_stops(R, S, X0, Y0, stops)) if need_exact else None
    if NEG['em'] is not None and need_exact:
        # negative control: our exact bound with budgets * a/b (kernel result untouched)
        a, b = NEG['em']
        _, eb = lib57.bound_fast(R, S, np.asarray(X0, np.int64) * a // b, np.asarray(Y0, np.int64) * a // b, stop, exact=True)
    return out, eb, how


def hit(U, Tt, need_exact=True):
    """a43batch.hit: mode 0 (all rows merged), else mode 1 (rows); split > 16000 rows into
    parts of 9000 and keep the first part of maximal score.  Returns ([mode, *out9], exact,
    hows) with exact = max over every part evaluated in the chosen mode."""
    for mode, (u, t) in enumerate(zip(U, Tt, strict=True)):
        Yr, J = u
        if Yr.shape[1] > 16000:
            parts = [np.ascontiguousarray(Yr[:, j:j + 9000]) for j in range(0, Yr.shape[1], 9000)]
            res = [score(part, t[0], J, t[1], -2000, need_exact=need_exact) for part in parts]
            k = max(range(len(res)), key=lambda z: (res[z][0][0], -z))
            w = res[k][0]
            ex = None
            if need_exact and w[0] < 0:
                ex = max(r[1][0] for r in res)
            hows = [r[2] for r in res]
        else:
            w, eb, how = score(Yr, t[0], J, t[1], -2000, need_exact=need_exact)
            ex = eb[0] if (need_exact and eb is not None) else None
            hows = [how]
        if w[0] < 0:
            break
    return [mode, *w], ex, hows


def hits(var, z, test, rem, log=None, need_exact=True, cache=None):
    """a44group.hits / a46group.hits / a47group.hits.  Returns (rest, [count, max, total]) and
    appends one dict per accepted record to log."""
    l, r, i, j, sx, sz, stride, *geo = test
    cut = min(2320, 2250 * K[l] // 1000)
    if NEG['n']:
        geo = list(geo)
        geo[1] += NEG['n']             # negative control: quadrature order n + 1
    W = w48.gen(cut, *geo)
    done = rem.copy()
    scores = {}
    exacts = {}
    howall = {}
    for p in [0, 1]:
        todo = [(a, b, x, y) for a, b in done for x, y in product([p, p + 2], repeat=2)]

        def build(k, c):
            return layers(plain(var, k, c, W, l, r, i, j, sx, sz, stride))
        small = {(b, y): build(b, y) for b, y in sorted({(b, y) for a, b, x, y in todo})}
        failed = set()
        for a, x in sorted({(a, x) for a, b, x, y in todo}):
            v = build(a, x)
            for k, b, u, y in todo:
                if k != a or u != x or (a, b) in failed:
                    continue
                w, ex, hw = hit(v, small[b, y], need_exact=need_exact)
                scores[a, b, x, y] = w
                exacts[a, b, x, y] = ex
                howall[a, b, x, y] = hw
                if w[1] >= 0:
                    failed.add((a, b))
        done = [t for t in done if t not in failed]
        del small
    accepted = [(a, b, u, v) for a, b in done for u, v in product(range(4), repeat=2) if u % 2 == v % 2]
    assert len(accepted) == 8 * len(done) and all(scores[q][1] < 0 for q in accepted)
    if log is not None:
        for q in accepted:
            log.append(dict(test=list(test), long=list(q[0]), short=list(q[1]), c=[q[2], q[3]],
                            rec=scores[q], exact=exacts[q], how=howall[q]))
    rest = [t for t in rem if t not in set(done)]
    return rest, [len(done), max((scores[q][1] for q in accepted), default=None),
                  sum(scores[q][-2] for q in accepted)]
