"""h48: clean-room regeneration of the 4+8 (T7077) second-calculation ledgers of the other
three pivot pairs: H32 middle/head/high/reverse (h44sweep / h44outside / h44vertical /
h44reverse), H23 (h44duet + h44finish) and H33 (h44twin).

Nothing is imported or executed from the archive.  Stored row tables are read as JSON data
(zipfile).  The algorithms were re-typed by hand from the archive's text, read only as a
specification:
  origin / packed              <- tmp/h44mini.py origin, packed (h44duet.py / h44twin.py for S3)
  measure                      <- tmp/h44mini.py, h44outside.py, h44reverse.py, h44duet.py,
                                  h44twin.py measure (one function, per-family branches)
  grouped                      <- tmp/h44mini.c grouped (vectorised, exact 32-bit hi/lo sums)
  bound                        <- tmp/h44screen.c build/walk/bound with stop = 0
  plan / cutoff                <- tmp/h44batch.py plan, cutoff; h44vertical.py plan;
                                  h44reverse.py plan, cutoff; h44duet.py plan, cutoff;
                                  h44twin.py plan, cutoff
  test / hit / stage / batch   <- the same files (stage and test are copies in every file)
  weights                      <- ours: w48b.pair (kind 'a44' = tmp/a42weights.pair for v != 0,
                                  'wall' = tmp/h44wall.pair, 'choice' = tmp/h44choice.pair)
Our exact bound is the one of ../lf57/lib57.py (lflib F_hi and G_hi with the square, at the
node minima of every stop, 2^-40 fixed point rounded up, maximum over all 16 sign maps).
"""
import sys, os, json, zipfile, hashlib, time
from fractions import Fraction as F
from functools import lru_cache
from itertools import product, pairwise
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', 'lf57'))
import w48b         # noqa: E402
import lib57        # noqa: E402

ZIPSHA = '1896f8d1297a7f9015bc83645c7ec4a53804e984c1e7ac671449244955dd063d'
K = [1000, 1001, 1002, 1004, 1006, 1009, 1013, 1018, 1025, 1035, 1050, 1070, 1095, 1125, 1165, 1215, 1285]
assert K == lib57.K
# a43data
X = [-670, -310, -130, 80, 190, 290, 375, 455, 525, 590, 645, 695, 740, 780, 815, 850, 885, 920, 955, 990, 1025, 1060, 1100, 1140, 1190, 1245, 1310, 1390, 1490, 1610, 1760, 1960, 2200, 2600, 3250, 4400]
Y = [-650, -240, 60, 350, 550, 720, 860, 970, 1080, 1180, 1270, 1350, 1430, 1510, 1580, 1650, 1720, 1790, 1860, 1930, 2010, 2100, 2200, 2300, 2420, 2560, 2720, 2900, 3100, 3350, 3650, 4050, 4600, 5400, 6600, 8500, 12000]
S3 = [-690, -410, -255, -185, -135, -95, -65, -35, -5, 25, 55, 85, 115, 145, 180, 220, 270, 340, 450, 620, 840]
S4x = [-700, -430, -220, -80, 40, 140, 225, 295, 360, 415, 465, 505, 540, 575, 610, 645, 680, 715, 750, 790, 835, 890, 960, 1040, 1150, 1300, 1500, 1780, 2200]
V = [2250, 2500, 2700, 2900, 3100, 3300, 3500, 3700, 3900, 4100, 4300, 4500, 4750, 5000, 5250, 5500, 5800, 6100, 6500, 7000, 7700, 8700, 10000, 12000, 14500, 18000]
L43 = [(2030000, 470000)]
R743 = [(1750000, 300000), (2150000, -70000), (3130000, -570000), (8750000, -3200000)]
# h44guard
L44 = [(1840000, 500000)]
S44 = [(1690000, 500000), (1900000, 250000)]
R744 = [(1690000, 320000), (2150000, -70000), (3130000, -570000), (8750000, -3200000)]
R8_44 = [(1550000, 360000), (1660000, 140000), (1910000, -100000), (2430000, -400000), (3540000, -1000000),
         (7440000, -3000000), (17440000, -8000000)]
# h43outer
R8_43 = [(1670000, 340000), (1770000, 140000), (2010000, -100000), (2460000, -400000),
         (3540000, -1000000), (7440000, -3000000), (17440000, -8000000)]
# grids: h44grid, a43grid, h44short
LONG44 = [-51, 0, 100, 200, 300, 400, 500, 550, 600, 700, 800, 850, 900, 1000, 1101]
LONG43 = [100, 200, 300, 400, 500, 600, 700, 750, 800, 850, 895]
SHORT43 = [0, 100, 200, 300, 400, 450, 500, 550, 600, 700, 800, 900, 1000, 1100, 1200, 1334]
SHORT3 = [-76, *range(0, 1301, 100), 1334]
Z0 = [0, 40, 80, 100]
LIMIT = 50 * 10 ** 9
B = 10 ** 9
INF = np.iinfo(np.int64).max

ZIP = None
NEG = {'n': 0, 'm': None, 'em': None}   # negative controls: order n+1 / kernel budgets * m / exact budgets * em


def open_zip(path):
    global ZIP
    hs = hashlib.sha256()
    with open(path, 'rb') as fh:
        for blk in iter(lambda: fh.read(1 << 24), b''):
            hs.update(blk)
    h = hs.hexdigest()
    assert h == ZIPSHA, h
    ZIP = zipfile.ZipFile(path)
    return ZIP


def rd(name):
    return json.loads(ZIP.read('tmp/' + name))


def kname(prefix, key):
    return prefix + '_'.join(map(str, key)) + '.json'


# ------------------------------------------------------------------ families


class Fam:
    """one archive driver: which tables, grids, fixed rows, outer rows and weight variant"""

    def __init__(self, name, long_prefix, long_full_key, LONG, SHORT, short_kind, Lr, Sr, R7, R8, outer_prefix,
                 weights):
        self.name = name
        self.long_prefix, self.long_full_key = long_prefix, long_full_key
        self.LONG, self.SHORT, self.short_kind = LONG, SHORT, short_kind
        self.L, self.S, self.R7, self.R8 = Lr, Sr, R7, R8
        self.outer_prefix, self.weights = outer_prefix, weights
        self.ALL = list(product(range(len(LONG) - 1), range(len(SHORT) - 1)))

    # h44core.read / a43core.read / h44short tables
    def read(self, key):
        return _read(self.name, tuple(key))

    def outer(self, key):
        return _outer(self.outer_prefix, tuple(key))

    def lists(self, z, Zt):
        assert Zt == Z0[Z0.index(z) + 1]
        return [[(l, r, z, Zt, i) for l, r in pairwise(p)] for p, i in [(self.LONG, 1), (self.SHORT, 0)]]

    def pairs(self, z, p):
        a, b = self.lists(z, Z0[Z0.index(z) + 1])
        return [[(k, c) for k in x for c in [p, p + 2]] for x in (a, b)]

    def cutoff(self, i, l):
        n = self.name
        if n == 'reverse':
            assert i in (0, 1, 2)
            return min(2320, (2030 if i == 2 else 2250) * K[l] // 1000)
        if n == 'duet':
            if i == -4:
                return min(2320, 2030 * K[l] // 1000)
            return min(2320, (2030 if i == -6 else 2250) * K[l] // 1000)
        if n == 'twin':
            if i == -4:
                return min(2320, 2026 * K[l] // 1000)
            return min(2320, (2030 if i == -6 else 2250) * K[l] // 1000)
        # h44batch.cutoff (sweep, outside, vertical)
        return min(2320, (2026 if i == -4 else 2030 if i == -1 else 2250) * K[l] // 1000)


FAMS = {}
for nm in ('sweep', 'outside', 'vertical', 'reverse'):
    FAMS[nm] = Fam(nm, 'h44_', False, LONG44, SHORT43, 'a43', L44, S44, R744, R8_44, 'h44outer_',
                   'a44' if nm in ('sweep', 'outside') else 'wall')
FAMS['twin'] = Fam('twin', 'h44_', False, LONG44[1:LONG44.index(900) + 1], SHORT3, 's3', L44,
                   [(1500000, 500000), (1900000, 250000)], R744, R8_44, 'h44outer_', 'wall')
FAMS['duet'] = Fam('duet', 'a43_', True, LONG43, SHORT3, 's3', L43,
                   [(1500000, 500000), (1930000, 210000)], R743, R8_43, 'h43outer_', 'choice')
assert len(FAMS['sweep'].ALL) == 210 and len(FAMS['twin'].ALL) == 165 and len(FAMS['duet'].ALL) == 150


@lru_cache(64)
def _read(fam, key):
    f = FAMS[fam]
    if key[-1]:
        t = rd(kname(f.long_prefix, key))
        assert t['key'] == list(key)
        assert t['positive'][0] == (list(key) if f.long_full_key else list(key[:4]))
    elif f.short_kind == 'a43':
        t = rd(kname('a43_', key))
        assert t['key'] == list(key) and t['positive'][0] == list(key)
    else:
        t = rd(kname('h44s3_', key))
        assert t['key'] == list(key) and t['positive'][0] == list(key[:4])
    return t


@lru_cache(64)
def _outer(prefix, key):
    r = rd(kname(prefix, key))
    assert list(key) == r['key']
    return r


@lru_cache(240)
def origin(fam, key, c):
    f = FAMS[fam]
    tab = f.read(key)
    o = key[-1]
    if not o and f.short_kind == 's3':
        h, d, H = tab['pole'][c]
        force = np.array([[h, d, 0]], np.int64)
        yy = np.array([[[u[c], -1000 * v, g[c]] for u, v, g in zip(tab['early'], S4x, tab['gx'], strict=True)]], np.int64)
        return force, force, yy, np.zeros((len(S4x), 0, 3), np.int64), np.array(tab['positive'][1][c], np.int64)
    x, y = (X, Y) if o else (S3, S4x)

    def triple(hh, g, w):
        return (hh[c], -1000 * w, g[c])
    h, d, H = tab['pole'][c]
    force = [(h, d, 0)] + [(a[c], b, 0) for a, b in tab['base']]
    xx = np.array([triple(a, g, w) for a, g, w in zip(tab['early'], tab['gx'], x, strict=True)], np.int64)
    yy = np.array([[triple(a, g, w) for a, g, w in zip(aa, gg, y, strict=True)] for aa, gg in zip(tab['late'], tab['gy'], strict=True)], np.int64)
    if o:
        vv = np.array([[triple(a, g, w) for a, g, w in zip(aa, gg, V, strict=True)] for aa, gg in zip(tab['term'], tab['gv'], strict=True)], np.int64)
    else:
        vv = np.zeros((len(y), 0, 3), np.int64)
    assert xx.shape == (len(x), 3) and yy.shape == (len(x), len(y), 3)
    assert vv.shape == (len(y), len(V) * o, 3)
    if o:
        assert np.min(vv[:, :, 2]) > 0
    for arr in (xx, yy, vv):
        if arr.size:
            assert np.abs(arr).max() < 50000000 and np.min(arr[..., 2]) >= 0
    return np.array(force, np.int64), xx, yy, vv, np.array(tab['positive'][1][c], np.int64)


@lru_cache(256)
def packed(fam, key, c, bx):
    base, x, y, v, M = origin(fam, key, c)
    ny = y.shape[1]
    assert np.all(y[..., 1] == y[0, :, 1])
    z = np.minimum.reduceat(y, list(range(0, len(x), bx)), axis=0)
    assert z.shape == ((len(x) + bx - 1) // bx, ny, 3)
    return base, x, z, v, M


# ------------------------------------------------------------------ weights (plans)

def _cache_dir():
    d = os.environ.get('LF57_CACHE')
    if d:
        d = os.path.join(d, 'w48b')
        os.makedirs(d, exist_ok=True)
    return d


def wpair(v, sign, tags, cut, n, kind):
    """w48b.pair, with an optional on-disk cache of OUR OWN tables (keyed by the arguments)."""
    if NEG['n']:
        n = n + NEG['n']
    key = repr((str(F(v)), sign, tuple(str(t) for t in tags), str(F(cut)), n, kind))
    d = _cache_dir()
    if d:
        p = os.path.join(d, hashlib.sha256(key.encode()).hexdigest()[:32] + '.npz')
        if os.path.exists(p):
            z = np.load(p, allow_pickle=False)
            assert str(z['key']) == key
            return tuple(np.ascontiguousarray(z[f't{i}']) for i in range(3))
    kt = tuple(F(t) if isinstance(t, F) else t for t in tags)
    T = w48b.pair(F(v), sign, kt, F(cut), n, kind)
    if d:
        tmp = p + '.tmp.npz'
        np.savez(tmp, key=np.array(key), t0=T[0], t1=T[1], t2=T[2])
        os.replace(tmp, p)
    return T


def _clip(T):
    rows = []
    for w in T:
        if w.max() > LIMIT:
            assert w.max() <= 2 * LIMIT
            high = w.max(axis=1) > LIMIT
            w = np.vstack((w[~high], np.repeat((w[high] + np.array([0, 0, 1, 1], np.int64)) // 2, 2, axis=0)))
        w = np.ascontiguousarray(w)
        assert np.max(w) <= LIMIT
        rows.append(w)
    return rows


@lru_cache(128)
def plan(fam, i, l, n, mask):
    f = FAMS[fam]
    both = []
    if fam in ('sweep', 'outside'):                    # h44batch.plan (a42weights.pair)
        end = f.cutoff(i, l)
        slope = F(sum(V[i:i + 2]), 2000) if i >= 0 else F([18, 1, '1.7', 18][-1 - i])
        assert slope != 0                              # a42weights needs v != 0 (= w48 'a44')
        tg = (160, 810, 490, mask, 1007, 1009)
        for sign in (0, 1):
            T = wpair(slope, sign, tg, F(end, 1000), n, 'a44')
            if i == -4 and sign == 1:
                assert K[l] * 2250 >= 2250000
                e = min(2320, 2250 * K[l] // 1000)
                T = (*T[:2], wpair(slope, sign, tg, F(e, 1000), n, 'a44')[2])
            both.append(_clip(T))
    elif fam == 'vertical':                            # h44vertical.plan (h44wall.pair)
        end = f.cutoff(i, l)
        slope = F(sum(V[i:i + 2]), 2000) if i >= 0 else F([18, 1, '1.7', 18][-1 - i])
        if l >= 11:
            slope = F(0)
        tg = (160, 810, 490, mask)
        for sign in (0, 1):
            T = wpair(slope, sign, tg, F(end, 1000), n, 'wall')
            if i == -4 and sign == 1:
                assert K[l] * 2250 >= 2250000
                e = min(2320, 2250 * K[l] // 1000)
                T = (*wpair(F(0), sign, tg + (F(end, 1000),), F(e, 1000), n, 'wall')[:2],
                     wpair(slope, sign, tg, F(e, 1000), n, 'wall')[2])
            both.append(_clip(T))
    elif fam == 'reverse':                             # h44reverse.plan
        end = F(f.cutoff(i, l), 1000)
        full = F(f.cutoff(0, l), 1000)
        tg = (160, 810, 490, mask)
        for sign in (0, 1):
            T = wpair(F(0), sign, tg, end, n, 'wall')
            if i == 2 and sign:
                T = (*wpair(F(0), sign, tg + (end,), full, n, 'wall')[:2], wpair(F(0), sign, tg, full, n, 'wall')[2])
            both.append(_clip(T))
    elif fam == 'twin':                                # h44twin.plan
        end = F(f.cutoff(i, l), 1000)
        full = F(f.cutoff(0, l), 1000)
        slope = F(sum(V[i:i + 2]), 2000) if i >= 0 else F(18) if i == -4 and l < 11 else F(0)
        tg = (160, 810, 490, mask)
        for sign in (0, 1):
            T = wpair(slope, sign, tg, end, n, 'wall')
            if i in (-4, -6) and sign:
                T = (*wpair(F(0), sign, tg + (end,), full, n, 'wall')[:2], wpair(F(0), sign, tg, full, n, 'wall')[2])
            both.append(_clip(T))
    elif fam == 'duet':                                # h44duet.plan (h44choice.pair)
        end = F(f.cutoff(i, l), 1000)
        full = F(f.cutoff(0, l), 1000)
        slope = F(sum(V[i:i + 2]), 2000) if i >= 0 else F(18) if i == -4 and l < 11 else F(0)
        special = mask // 64
        mask %= 64
        if special == 2:
            slope = F(0)
        for sign in (0, 1):
            tg = (160, 180, 650, mask, 1200, 1010, 60) if (not special and l >= 12) or special == 2 else (160, 810, 490, mask, 1007, 1009, 10)
            T = wpair(slope, sign, tg, end, n, 'choice')
            if i in (-4, -6) and sign:
                T = (*wpair(F(0), sign, tg + (end,), full, n, 'choice')[:2], wpair(F(0), sign, tg, full, n, 'choice')[2])
            both.append(_clip(T))
    else:
        raise ValueError(fam)
    return both


# ------------------------------------------------------------------ h44mini.c grouped (vectorised)

def _chk(rows, Wc, c=None):
    """checked(p, w, c) = (h w0 - c w3) + d (d < 0 ? w2 : w1), for rows (m, 3) -> (m, n)"""
    h = rows[:, 0:1]
    d = rows[:, 1:2]
    cc = h if c is None else c[:, None]
    return (h * Wc[0][None, :] - cc * Wc[3][None, :]) + d * np.where(d < 0, Wc[2][None, :], Wc[1][None, :])


def _rel(rows, Wc, mix):
    """relaxed(r, w, m): gap 0 -> checked(r, w, h); else m ? checked(r, w, max(h - g, 0)) : INF"""
    g = rows[:, 2]
    if mix:
        # for g == 0 the fee max(h - g, 0) is h itself (h > 0 is asserted), so one formula serves
        return _chk(rows, Wc, np.where(rows[:, 0] > g, rows[:, 0] - g, 0))
    v = _chk(rows, Wc)
    return np.where((g == 0)[:, None], v, INF)


def _boundrow(r):
    r = r.reshape(-1, 3)
    assert ((0 < r[:, 0]) & (r[:, 0] < 55000000) & (-20000000 < r[:, 1]) & (r[:, 1] < 20000000)).all()
    assert ((0 <= r[:, 2]) & (r[:, 2] < 55000000)).all()


def _floor_hilo(hi, lo):
    """exact floor((hi * 2^32 + lo) / B) elementwise (int64 hi, lo partial sums) as int64"""
    tot = hi.astype(object) * (1 << 32) + lo.astype(object)
    q = tot // B
    out = np.array(q.reshape(-1).tolist(), np.int64).reshape(q.shape)
    assert (np.abs(out) < 100000000000).all()
    return out


NCH = 1024          # weight rows per chunk (memory only; the sums are exact and additive)


def grouped(side, mix, W, Fr, X0, Y0, V0, bx, bv, ans):
    n = len(W)
    nf = len(Fr)
    nx = len(X0)
    gx, ny, _ = Y0.shape
    nv = V0.shape[1]
    assert side in (0, 1) and mix in (0, 1) and 0 < n < 11000 and 0 < nf < 1000
    assert 0 < nx <= 64 and 0 < ny <= 64 and 0 <= nv <= 32 and 0 < bx <= 64 and 0 < bv <= 32
    assert gx == (nx + bx - 1) // bx
    gv = (nv + bv - 1) // bv if nv else 1
    assert gx * ny * gv < 16000
    _boundrow(Fr)
    assert (Fr[:, 2] == 0).all()
    _boundrow(X0)
    _boundrow(Y0)
    if nv:
        _boundrow(V0)
    assert W.min() >= 0 and W.max() <= 50 * B
    yy, gg = np.meshgrid(np.arange(ny), np.arange(gv), indexing='ij')
    hi = np.zeros((gx, ny, gv, 4), np.int64)
    lo = np.zeros((gx, ny, gv, 4), np.int64)
    Yr = Y0.reshape(-1, 3)
    for c0 in range(0, n, NCH):
        Wc = [np.ascontiguousarray(W[c0:c0 + NCH, k]) for k in range(4)]
        m_ = len(Wc[0])
        work = _chk(Fr, Wc).min(axis=0)
        XC = _chk(X0, Wc)
        XR = _rel(X0, Wc, mix)
        u = np.stack([np.minimum(work, XC[a * bx:min((a + 1) * bx, nx)].min(axis=0)) for a in range(gx)])
        u2 = np.stack([np.minimum(work, XR[a * bx:min((a + 1) * bx, nx)].min(axis=0)) for a in range(gx)])
        if nv:
            rows = V0.reshape(-1, 3)
            VV = (_rel(rows, Wc, mix) if side else _chk(rows, Wc)).reshape(ny, nv, m_)
            dg = np.stack([np.minimum(work[None, :], VV[:, g * bv:min((g + 1) * bv, nv)].min(axis=1)) for g in range(gv)], axis=1)
            del VV
        else:
            dg = np.broadcast_to(work[None, None, :], (ny, 1, m_))
        YC = _chk(Yr, Wc).reshape(gx, ny, m_)
        YR = _rel(Yr, Wc, mix).reshape(gx, ny, m_)
        for a in range(gx):
            c = np.minimum(dg, YC[a][:, None, :])
            e = np.minimum(dg, YR[a][:, None, :])
            for m, (p, q) in enumerate(((c, u[a]), (e, u[a]), (c, u2[a]), (e, u2[a]))):
                v = np.minimum(p, q[None, None, :])
                hi[a, :, :, m] += (v >> 32).sum(axis=-1)
                lo[a, :, :, m] += (v & 0xFFFFFFFF).sum(axis=-1)
    tot = _floor_hilo(hi, lo)                       # (gx, ny, gv, 4)
    for a in range(gx):
        idx = ((gg * ny + yy) * gx + a)
        for m in range(4):
            ans[idx, 4 * (m ^ (3 * side)) + 2 * side + mix] = tot[a, :, :, m]


# ------------------------------------------------------------------ measure (all families)

def measure(fam, key, c, l, r, Wt, v0, v1, bx, bv, stride):
    f = FAMS[fam]
    o = key[-1]
    assert 0 <= l < r < len(K) and 0 < bx <= 64 and 0 < bv <= 32 and stride > 0
    if fam == 'sweep':
        assert 0 <= v0 <= v1 < len(V)
    elif fam in ('outside', 'vertical'):
        assert -4 <= v0 == v1 <= -1
    elif fam == 'reverse':
        assert 0 <= v0 == v1 <= 2
    else:
        assert 0 <= v0 < v1 < len(V) or -6 <= v0 == v1 <= -1
    extra = f.R8 if (fam in ('outside', 'vertical') and v0 == -1) else []
    fixed = np.array([(h, d, 0) for h, d in (f.L if o else f.S + [(a * K[l] // 1000, b) for a, b in f.R7 + extra])], np.int64)
    base, X0, Y0, V0, M = packed(fam, key, c, bx)
    Href = None
    raw_gap = False          # V0 heights unscaled, gap recomputed per scale (reverse, duet/twin -5/-6)
    unscaled = False
    if fam == 'sweep':
        V0 = V0[:, v0:v1 + 1]
    elif fam in ('outside', 'vertical'):
        V0 = V0[:, :0]
        if o and v0 != -1:
            Q = f.outer(key)
            assert Q['pole'] == f.read(key)['pole']
            if v0 == -2:
                base = np.vstack([base, np.array([(h[c], u, 0) for h, u in Q['head']], np.int64)])
            else:
                H = Q['pole'][c][2]
                if v0 == -3:
                    line = Q['mid']
                else:
                    assert v0 == -4 and min(Q['slope']) * K[l] >= f.cutoff(v0, l) * 10 ** 6
                    line = [Q['top']]
                assert all(h[c] > H for h, u in line)
                V0 = np.array([[(h[c], u, h[c] - H) for h, u in line]] * Y0.shape[1], np.int64)
    elif fam == 'reverse':
        V0 = V0[:, :0]
        unscaled = True
        if not o:
            group = (f.R8[:5], f.R8[4:6], f.R8[-2:])[v0]
            if v0:
                Href = f.read(key)['pole'][c][2]
                assert min(a * K[l] // 1000 for a, b in group) > (max(K) * Href + 999) // 1000
                raw_gap = True
            V0 = np.array([[(a * K[l] // 1000, b, 0) for a, b in group]] * Y0.shape[1], np.int64)
    else:                                       # duet, twin
        V0 = V0[:, v0:v1 + 1] if v0 >= 0 else V0[:, :0]
        unscaled = not o
        if o and v0 < 0 and v0 in (-2, -3, -4):
            Q = f.outer(key)
            assert Q['pole'] == f.read(key)['pole']
            if v0 == -2:
                base = np.vstack([base, np.array([(h[c], u, 0) for h, u in Q['head']], np.int64)])
            else:
                H = Q['pole'][c][2]
                if v0 == -3:
                    line = Q['mid']
                else:
                    assert v0 == -4 and min(Q['slope']) * K[l] >= f.cutoff(v0, l) * 10 ** 6
                    if fam == 'duet':
                        line = [([min(v, 42700000) for v in Q['top'][0]], Q['top'][1])]
                    else:
                        line = [Q['top']]
                assert all(h[c] > H for h, u in line)
                V0 = np.array([[(h[c], u, h[c] - H) for h, u in line]] * Y0.shape[1], np.int64)
        if not o and v0 in (-1, -5, -6):
            group = {-1: f.R8[:5], -5: f.R8[4:6], -6: f.R8[-2:]}[v0]
            if v0 in (-5, -6):
                Href = f.read(key)['pole'][c][2]
                assert min(a * K[l] // 1000 for a, b in group) > (max(K) * Href + 999) // 1000
                raw_gap = True
            V0 = np.array([[(a * K[l] // 1000, b, 0) for a, b in group]] * Y0.shape[1], np.int64)
    a, b = (l, r) if o else (0, 16)
    nx = len(X0)
    gx, ny, _ = Y0.shape
    nv = V0.shape[1]
    gv = max(1, (nv + bv - 1) // bv)
    count = gv * ny * gx
    assert 0 < count < 16000
    res = np.empty((17, count, 16), np.int64)
    ids = [*range(a, b, stride), b]

    def scaled(A, j):
        U = A.copy()
        U[..., ::2] = U[..., ::2] * K[j] // 1000
        return U
    for j in ids:
        Z = np.vstack([fixed, scaled(base, j)])
        A0, B0 = scaled(X0, j), scaled(Y0, j)
        C0 = V0.copy() if unscaled else scaled(V0, j)
        if raw_gap:
            C0[..., 2] = C0[..., 0] - (K[j] * Href + 999) // 1000
            assert np.min(C0[..., 2]) > 0
        res[j].fill(-(1 << 62))
        for side, U in enumerate(Wt):
            for mix, w in enumerate([U[2], U[1 - o]]):
                grouped(side, mix, w, Z, A0, B0, C0, bx, bv, res[j])
        assert np.abs(res[j]).max() < 10 ** 11
    for i, j in pairwise(ids):
        for h in range(i + 1, j):
            res[h] = ((K[j] - K[h]) * res[i] + (K[h] - K[i]) * res[j]) // (K[j] - K[i])
    pick = np.clip(np.arange(17), a, b)
    R, Mb = res[pick], M[pick]
    if NEG['m'] is not None:
        Mb = Mb * NEG['m'][0] // NEG['m'][1]
    return [(R.min(axis=1, keepdims=True), Mb), (R, Mb)]


# ------------------------------------------------------------------ bound (h44screen.c, stop = 0)

def _levels(r):
    out = [(np.array([0]), np.array([r]))]
    while True:
        s, n = out[-1]
        keep = n > 1
        s, n = s[keep], n[keep]
        if len(s) == 0:
            break
        h = n // 2
        out.append((np.stack([s, s + h], axis=1).reshape(-1), np.stack([h, n - h], axis=1).reshape(-1)))
    return out


def _node_mins(R, levels):
    pad = np.concatenate([R, R[:, :1]], axis=1)
    mins = []
    for s, n in levels:
        idx = np.stack([s, s + n], axis=1).reshape(-1)
        mins.append(np.minimum.reduceat(pad, idx, axis=1)[:, 0::2, :])
    return mins


CAP = 200000       # frontier entries processed at once (memory only)


def bound(R, S, X0, Y0, ex_scale=None):
    """h44screen.c bound(r, s, R, S, X0, Y0, out, stop = 0).  The stop rule has no running state
    (a pair stops when its score is < 0 or both nodes are single rows; the walk returns at the
    first stop with score >= 0), so the breadth-first tree is the depth-first tree; the first
    maximum of the C recursion (left child first, all 289 (k, k') walks in order) is recovered
    from path keys.  Returns (accepted, out9 or None, exact) where exact = max over every stop of
    our exact bound (2^-40 fixed point, with its location) when accepted.  A rejection is
    returned as soon as one stop with score >= 0 exists (its sign is the kernel's)."""
    T = lib57.tables()
    GRID, LIM = lib57.GRID, lib57.LIMIT
    r, s = R.shape[1], S.shape[1]
    assert R.shape == (17, r, 16) and S.shape == (17, s, 16) and r <= 16000 and s <= 16000
    assert np.abs(R).max() < 10 ** 11 and np.abs(S).max() < 10 ** 11
    X0 = np.asarray(X0, np.int64)
    Y0 = np.asarray(Y0, np.int64)
    assert (X0 > 0).all() and (X0 < 10 ** 9).all() and (Y0 > 0).all() and (Y0 < 10 ** 9).all()
    if ex_scale is not None:
        EX0, EY0 = X0 * ex_scale[0] // ex_scale[1], Y0 * ex_scale[0] // ex_scale[1]
    la, lc = _levels(r), _levels(s)
    ma, mc = _node_mins(R, la), _node_mins(S, lc)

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
    z0 = np.zeros(len(I), np.int64)
    # a stack of frontiers (each at one depth); the order in which frontiers are processed does
    # not matter: the stop rule is stateless and the first-maximum rule uses global path keys
    stack = [(I, J, z0, z0.copy(), z0.copy(), z0.copy(), z0.copy(), 0)]
    stops = 0
    count = 0
    best = best_key = bestrec = None
    ebest = eloc = None
    MAXD = 40
    while stack:
        I, J, da, xa, dc, xc, path, depth = stack.pop()
        if len(I) > CAP:
            for k in range(0, len(I), CAP):
                sl = slice(k, k + CAP)
                stack.append((I[sl], J[sl], da[sl], xa[sl], dc[sl], xc[sl], path[sl], depth))
            continue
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

        def g(x, MM=M):
            assert (x > 0).all()
            v = (x * GRID) // MM
            assert (v > 0).all()
            return np.minimum(LIM, v)
        vb = g(A[:, 0:16:4].min(axis=1) + C[:, 0:16:4].min(axis=1))
        assert (vb >= GRID).all()
        sc16 = np.empty((len(I), 16), np.int64)
        delta = T['FG'][vb]
        for ii in range(4):
            for jj in range(4):
                v = delta.copy()
                for bb in (0, 2):
                    p, q = 4 * ii + bb, 4 * jj + bb
                    v += T['FX'][g(A[:, p] + C[:, q])] - T['FY'][g(A[:, p + 1] + C[:, q + 1])]
                sc16[:, 4 * ii + jj] = v
        bi = sc16.argmax(axis=1)
        bv = sc16[np.arange(len(I)), bi]
        del sc16
        isstop = (bv < 0) | ((na == 1) & (nc == 1))
        if isstop.any():
            q = np.nonzero(isstop)[0]
            if (bv[q] >= 0).any():
                return False, None, None             # the kernel's maximum is >= 0: rejected
            stops += len(q)
            count += int((na[q] * nc[q]).sum())
            mx = bv[q].max()
            cand = q[bv[q] == mx]
            kc = (I[cand] * 17 + J[cand]) * (1 << MAXD) + (path[cand] << (MAXD - depth))
            w = cand[kc.argmin()]
            wk = int(kc.min())
            if best is None or mx > best or (mx == best and wk < best_key):
                best, best_key = int(mx), wk
                u = int(bi[w])
                bestrec = [int(mx), int(sa[w]), int(sc[w]), int(I[w]), int(J[w]), u // 4, u % 4]
            # our exact bound at the node minima of these stops
            Aq, Cq = A[q], C[q]
            Mq = M[q] if ex_scale is None else EX0[I[q]] + EY0[J[q]]

            def ge(x):
                assert (x > 0).all()
                return np.minimum(LIM, (x * GRID) // Mq)
            vq = ge(Aq[:, 0:16:4].min(axis=1) + Cq[:, 0:16:4].min(axis=1))
            assert (vq >= GRID).all()
            e16 = np.empty((len(q), 16), np.int64)
            for ii in range(4):
                for jj in range(4):
                    e = T['EG'][vq].copy()
                    for bb in (0, 2):
                        p, qq = 4 * ii + bb, 4 * jj + bb
                        e += T['EX'][ge(Aq[:, p] + Cq[:, qq])] - T['EY'][ge(Aq[:, p + 1] + Cq[:, qq + 1])]
                    e16[:, 4 * ii + jj] = e
            ev = e16.max(axis=1)
            k = int(ev.argmax())
            if ebest is None or ev[k] > ebest:
                ebest = int(ev[k])
                w = q[k]
                eloc = (int(sa[w]), int(na[w]), int(sc[w]), int(nc[w]), int(I[w]), int(J[w]))
        go = ~isstop
        if not go.any():
            continue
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
        for dd, xx, chi, sel in ((nda, nxa, ca, sA), (ndc, nxc, cc, ~sA)):
            for d in np.unique(dd[sel]):
                q2 = sel & (dd == d)
                pos = chi[d][xx[q2]]
                assert (pos >= 0).all()
                xx[q2] = pos + half[q2]
            dd[sel] += 1
        assert depth + 1 < MAXD
        stack.append((nI, nJ, nda, nxa, ndc, nxc, npath, depth + 1))
    assert count == 17 * 17 * r * s and stops > 0
    return True, bestrec + [stops, count], (ebest, eloc)


def hit(U, Tt):
    """h44mini.hit: mode 0 (merged rows) first, mode 1 (all rows) if mode 0 is not < 0"""
    for m, ((R, a), (S, b)) in enumerate(zip(U, Tt, strict=True)):
        ok, out, ex = bound(R, S, a, b, NEG['em'])
        if ok:
            assert out[0] < 0 and out[8] == 17 ** 2 * R.shape[1] * S.shape[1]
            return m, out, ex
    return m, None, None


def test(fam, z, p, l, r, todo, spec, stat):
    f = FAMS[fam]
    v0, v1, idx, n, mask, bx, bv, stride = spec
    Wt = plan(fam, idx, l, n, mask)
    cut = f.cutoff(idx, l)
    if fam == 'sweep':
        assert 0 <= v0 <= v1 < len(V) and 0 <= idx < len(V) - 1
    elif fam in ('outside', 'vertical'):
        assert -4 <= v0 == v1 == idx <= -1
        if idx == -1:
            assert cut * 1000 <= 2030 * K[l]
    elif fam == 'reverse':
        assert 0 <= v0 == v1 == idx <= 2
        if idx == 2:
            assert cut * 1000 <= 2030 * K[l]
    else:
        assert 0 <= v0 < v1 < len(V) and 0 <= idx < len(V) - 1 or -6 <= v0 == v1 == idx <= -1
        if idx == -6:
            assert cut * 1000 <= 2030 * K[l]
    assert cut <= 2320 and cut * 1000 <= 2250 * K[l]
    A, Bk = f.pairs(z, p)

    def one(k, c):
        return measure(fam, k, c, l, r, Wt, v0, v1, bx, bv, stride)
    b0 = sorted({y for x, y in todo})
    cache = {b: one(*Bk[b]) for b in b0}
    rows = []
    for a in sorted({x for x, y in todo}):
        U = one(*A[a])
        for x, b in todo:
            if a != x:
                continue
            mode, out, ex = hit(U, cache[b])
            stat['tests'] += 1
            if out is None:
                rows.append([1, x, b, mode, None, None])        # rejected: score >= 0 (sign only)
            else:
                rows.append([out[0], x, b, mode, *out[1:], ex])
    assert sorted((x, y) for s, x, y, *_ in rows) == sorted(todo)
    return rows


def stage(fam, z, l, r, V0, V1, domain, weight, levels, stat, exlog):
    f = FAMS[fam]
    t0 = time.time()
    assert sorted(set(domain)) == domain and set(domain) <= set(f.ALL)
    before = len(domain)
    progress = []
    peaks = {}
    keep = domain[:]
    for p in (0, 1):
        req = [(2 * x + i, 2 * y + j) for x, y in keep for i, j in product(range(2), repeat=2)]
        log = []
        for lev in levels:
            if not req:
                break
            q = test(fam, z, p, l, r, req, [V0, V1, *weight, *lev], stat)
            for row in q:
                s, a, b = row[:3]
                assert (p, a, b) not in peaks
                if s < 0:
                    peaks[p, a, b] = row
            log.append([len(req), sum(a[0] < 0 for a in q)])
            req = [(a, b) for a, b in req if (p, a, b) not in peaks]
        keep = [(x, y) for x, y in keep if all((p, 2 * x + i, 2 * y + j) in peaks for i, j in product(range(2), repeat=2))]
        progress.append(log)
    used_full = [peaks[p, 2 * x + i, 2 * y + j] for x, y in keep for p, i, j in product(range(2), repeat=3)]
    used = [u[:12] for u in used_full]
    assert len(used) == 8 * len(keep) and all(a[0] < 0 for a in used)
    exs = [u[12][0] for u in used_full]
    left = [v for v in domain if v not in set(keep)]
    rec = [z, l, r, V0, V1, weight, levels, before, len(keep), progress, max(used, default=[]),
           sum(a[-2] for a in used), [list(v) for v in left]]
    if used_full:
        k = int(np.argmax(exs))
        worst = dict(exact=exs[k], exact_float=exs[k] / 2 ** 40, at=used_full[k][:4], loc=used_full[k][12][1])
    else:
        worst = None
    exlog.append(dict(n=len(keep), corners=len(used), exact_max=None if worst is None else worst['exact'],
                      nonneg=sum(e >= 0 for e in exs), worst=worst, sec=round(time.time() - t0, 1)))
    return left, rec
