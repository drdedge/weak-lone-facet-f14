"""rec3: regenerate the 5+7 (T7509) L3-pivot terminal records from the stored row tables with our
own code (lib57.py, w57.py), compare all 9 integers with the stored records, and bound every
record with our exact score (lflib pieces, outward rounded).

Families (archive ledgers, read as data; the drivers were read as specification only):
  core  : tmp/a41core_{z}_{p}_{i}.json    60 files x 1656 records  (spec a41core.py)
          long tables tmp/h40m_*.json, long budgets tmp/a41q_* / tmp/a41r_* (a41cone / a41sharp),
          short tables tmp/a40t_* (fixed rows replaced by S, S6), short reverse pieces (s39bands)
  outer : tmp/h41out_{z}_{i+2}_{j}.json   (spec h41outer.py; long budgets tmp/a41q_* only)
  high  : tmp/h40out_{mode}_{z}.json      (spec h40outer.py; tables tmp/h40high_*.json)

usage: python3 -IB rec3.py PROOF_DATA_ZIP LFLIB_DIR OUT_JSONL FAMILY [job ...] [--limit R]
       [--neg-m PERMILLE] [--neg-n]
Jobs: core z,p,i ; outer z,i,j ; high mode,z  (mode in head, body, flip).
"""
import sys, os, json, time
from fractions import Fraction as Fr
from itertools import product
from math import isqrt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lib57 as L  # noqa: E402
import w57  # noqa: E402

VALUED = ('--neg-m', '--limit')
ARGS = [a for i, a in enumerate(sys.argv) if i > 0 and not a.startswith('--') and sys.argv[i - 1] not in VALUED]


def opt(name, default=None):
    for i, a in enumerate(sys.argv):
        if a == name:
            return sys.argv[i + 1]
    return default


NEGM = int(opt('--neg-m', 0))
NEGN = '--neg-n' in sys.argv
LIMIT = int(opt('--limit', 10 ** 9))
SLOW = '--slow' in sys.argv          # plain recursive search instead of the vectorised one
CACHE = os.environ.get('LF57_CACHE')  # directory for our own F/G tables (.npy)

A3 = [-140, -80, -20, 40, 90, 130, 170, 200, 230, 260, 290, 320, 350, 380, 410, 440, 480, 520, 560, 600, 650, 700, 750, 800]
T3 = [800, 850, 900, 1000, 1100, 1200, 1300, 1400, 1500, 1600, 1700]
LROW = (1650000, 420000)      # s40cross L
SROW = (1450000, 550000)      # s40cross S
S6ROW = (1730000, 210000)     # s40cross S6
REVERSE = [(0, 1560), (400, 1710), (800, 1810), (1200, 1830), (1600, 1790), (1900, 1745), (2100, 1665), (2140, 1365)]
G6 = 10 ** 6
M20 = 10 ** 20


def lines40():
    """s40cross.lines(): reverse rows (intercept, slope) in millionths."""
    out = []
    for (a, h), (b, k) in zip(REVERSE, REVERSE[1:]):
        m = Fr(k - h, b - a)
        p = (h - m * a) / 1000
        assert p > 0 and (m * G6).denominator == (p * G6).denominator == 1
        out.append((int(p * G6), int(m * G6)))
    assert all(k > v for (_, k), (_, v) in zip(out, out[1:]))
    return out


def lo20(x):
    return Fr(isqrt(x * M20 ** 2 // 1), M20)


def cube(b):
    """h40mreview.cube: bracket [l, h]/10^20 of cos(arccos(b/g)/3)-type root (bisection)."""
    M = M20

    def below(p):
        v = (4 * p * p - 3 * M * M) * p
        if b >= 0:
            return v <= 0 or v * v * (1 + b * b) <= b * b * M ** 6
        return v < 0 and v * v * (1 + b * b) >= b * b * M ** 6
    l, h = 4 * M // 5, M
    assert below(l) and not below(h)
    while h - l > 1:
        m = (l + h) // 2
        if below(m):
            l = m
        else:
            h = m
    return Fr(l, M), Fr(h, M)


def kfloor(r, limit):
    """smallest admissible k index from the predecessor-angle corollary (a41core start /
    h41outer flooridx); limit 200 (a41core) or 215 (h41outer)."""
    if r > limit:
        return 0
    b = Fr(r, 1000)
    d = lo20(41)
    u = 2 * d * lo20(1 + b * b) * cube(b)[0] ** 3 / ((1 + 4 / d) * (5 + 4 * b))
    return max(o for o, v in enumerate(L.K) if v <= u * 1000)


def bud(m):
    return m if not NEGM else (m * (1000 + NEGM)) // 1000


def score(u, v, stop):
    (R, m), (S, n) = u, v
    return (L.bound if SLOW else L.bound_fast)(R, S, bud(m), bud(n), stop, exact=True)


def emit(fh, key, stored, ours, est):
    rec = dict(key=key, stored=stored, ours=ours, match=stored == ours,
               exact=est[0], exact_f=L.efloat(est[0]), loc=est[1])
    fh.write(json.dumps(rec, separators=(',', ':')) + '\n')
    fh.flush()


# ------------------------------------------------------------------ core (a41core)

def h40m(k):
    t = L.rd('h40m_' + L.key_name(k))
    assert t['id'] == list(k)
    return t


def long3(k, i):
    t = h40m(k)
    l, r, z, Z, s = k
    assert t['fixed'] == [list(LROW)] and s == 1
    f = 'a41r' if 40 <= l <= 440 else 'a41q'
    key, m, _ = L.rd(f'{f}_{l}_{r}_{z}.json')
    assert key + [1] == list(k)
    t['bud'] = m
    assert len(m) == 4 and all(len(x) == 17 for x in m) and min(min(x) for x in m) > 0
    if i == 14:
        src = t['term']['body'][i]
        new = [[[min(a, 38000000) for a in q] for q in row] for row in src]
        assert all(a > b[2] + 3 for row in new for q in row for a, b in zip(q, t['pole'], strict=True))
        t['term']['body'][i] = new
    t['start'] = kfloor(r, 200) if r <= 200 else 0
    return t


def coarse(t):
    add = [(w, -1000 * x) for w, x in zip(t['early'], t['x'], strict=True)]
    late = [[[min(q[a][b] for q in t['late']) for b in range(4)] for a in range(len(t['y']))]]
    return dict(t, base=t['base'] + add, x=t['x'][:1], early=t['early'][:1], f=[0], late=late)


def raw(t, c, i, W):
    Y, m = L.integrate(t, c, i, W)
    nx, ny = len(t['x']), len(t['y'])
    nc = 2 if t['id'][-1] and i >= 0 else 1
    assert Y.shape == (17, nc * ny * nx, 16)
    R = Y.reshape(17, nc * ny, nx, 16).min(axis=2)
    return [(R.min(axis=1, keepdims=True), m), (R, m), (Y, m)]


def entry(t, c, i, W, refine):
    t = t if refine else coarse(t)
    R = raw(t, c, i, W)
    j = t.get('start', 0)
    if not j:
        return R
    u = np.maximum(np.arange(17), j)
    return [(x[u], m[u]) for x, m in R]


def hit(X, Y):
    top = 1 if NEGM else 2              # controls stop at level 1 (no pruning: level 2 is huge)
    for lev in range(top + 1):
        out, est = score(X[lev], Y[lev], -2000)
        if out[0] < 0 or lev == top:
            return [lev] + out, est


def run_core(fh, z, p, i):
    n, stored = L.rd(f'a41core_{z}_{p}_{i}.json')
    if NEGN:
        n += 1
    want = {tuple(r[:4]): r for r in stored}
    W = L.weights(i, n, L.V, 13)
    X = {}
    Y = {}
    for a, b in zip(A3, A3[1:]):
        k = (a, b, z, z + 40, 1)
        v = long3(k, i)
        for c in (p, p + 2):
            X[k[0], c] = v
    for k in L.pieces(z, 0):
        for c in (p, p + 2):
            Y[k[0], c] = dict(L.a40t(k), fixed=[SROW, S6ROW])
    for j, t in enumerate(L.pair3(z, z + 40)):
        Y[-1 - j, p] = dict(t, fixed=[SROW, S6ROW, (1650000, 0)])
    assert len(X) == 46 and len(Y) == 36
    todo = list(product(X, Y))
    done = 0
    for mode in (0, 1):
        B = {b: entry(Y[b], b[1], i, W, mode) for b in sorted({v for u, v in todo})}
        fails = []
        for a in sorted({u for u, v in todo}):
            R = entry(X[a], a[1], i, W, mode)
            for u, v in todo:
                if u != a:
                    continue
                if done >= LIMIT:
                    return
                w, est = hit(R, B[v])
                if w[1] >= 0 and not mode and not NEGM:     # controls: no refinement pass
                    fails.append((u, v))
                else:
                    key = [*u, *v]
                    emit(fh, ['core', z, p, i] + key, want[tuple(key)][4:], [mode] + w, est)
                    done += 1
        del B
        if not fails:
            break
        todo = fails


# ------------------------------------------------------------------ outer (h41outer)

def short_tables(z):
    """h40outer.short: the 17 short second-pivot tables (a39d, one x node) and the two reverse
    third-pivot pieces."""
    for key in L.pieces(z, 0):
        t = L.a39d(key)
        assert t['id'] == list(key) and all(r == t['late'][0] for r in t['late'])
        t['base'] += [(w, -1000 * m) for m, w in zip(t['x'], t['early'], strict=True)]
        t['fixed'] = [SROW, S6ROW]
        t['x'] = t['x'][:1]
        t['f'] = [0]
        t['early'] = t['early'][:1]
        t['late'] = t['late'][:1]
        yield t
    for t in L.pair3(z, z + 40):
        t['fixed'] = [(1650000, 0), SROW, S6ROW]
        yield t


def long_outer(a, r, z, head, group=True):
    key = (a, r, z, z + 40, 1)
    t = h40m(key)
    p, m, _ = L.rd(f'a41q_{a}_{r}_{z}.json')
    assert p == list(key[:-1])
    t['bud'] = m
    assert len(m) == 4 and all(len(x) == 17 for x in m)
    assert min(t['term']['slope']) > 2140000
    assert head in (700, 800, 900)
    t['term']['head'] = [(h, d) for h, d in t['term']['head'] if d >= -head * 1000]
    if group:
        t['base'] += [(w, -1000 * m) for m, w in zip(t['x'], t['early'], strict=True)]
        t['x'] = t['x'][:1]
        t['f'] = [0]
        t['early'] = t['early'][:1]
        t['late'] = [[[min(X[i][j] for X in t['late']) for j in range(4)] for i in range(len(t['y']))]]
    return t


def integrate_outer(t, c, i, W, rev):
    """a39scan.integrate with h41outer.extra(): at i = 14 the long arm uses the i = -2 rows with
    the three head rows (slopes .7, .8, .9) as assignable end rows."""
    lng = int(bool(t['id'][-1]))
    if i != 14 or not lng:
        return L.integrate(t, c, i, W, L.V, rev)
    fx, force, ref, U = L.rows(t, c, -2, L.V, rev)
    assert len(t['x']) == 1
    parts = []
    for h, u in t['term']['head']:
        if not -900000 <= u <= -700000:
            continue
        assert h[c] - ref > 3
        Vv = U.copy()
        Vv[:, 6] = h[c]
        Vv[:, 7] = u
        Vv[:, 8] = 1
        parts.append(Vv)
    assert len(parts) == 3
    m = np.concatenate(parts, axis=0)
    return L.integrate_rows(fx, force, ref, m, (3, len(t['y']), 1), lng, 1, t['bud'][c], W)


def weights_outer(i, j, n, head):
    END = L.END
    cut = END if i in (-1, 14) else min(END, Fr(L.K[j] * 214 // 100, 1000))
    v = {-2: Fr(2), -1: Fr(head, 1000), 14: Fr('.8'), 15: Fr(12)}[i]
    W = [w57.pair(v, s, 13, cut, n) for s in range(2)]
    if i == 15:
        W[1] = (*W[1][:2], w57.pair(v, 1, 13, END, n)[2])
    return W


def outer_jobs():
    out = []
    for i in (-1, 14, -2, 15):
        for z in (0, 40):
            g = [0, 16] if i in (-1, 14) or z == 0 else [0, 6, 9, 12, 16]
            for j, k in zip(g, g[1:]):
                out.append((z, i, j, k))
    return out


def run_outer(fh, z, i, j, k):
    key0, n, head, stored = L.rd(f'h41out_{z}_{i + 2}_{j}.json')
    assert key0 == [z, i, j, k]
    if NEGN:
        n += 1
    want = {tuple(r[:4]): r for r in stored}
    rev = [(h * L.K[j] // 1000, d) for h, d in lines40()]
    W = weights_outer(i, j, n, head)
    done = 0
    for s in (0, 1):
        ends = [(b, c, integrate_outer(dict(t, bud=t['bud']), c, i, W, rev)) for b, t in enumerate(short_tables(z)) for c in (s, s + 2)]
        assert len(ends) == 38
        for a, r in zip(A3, A3[1:]):
            fl = kfloor(r, 215)
            if fl >= k:
                continue
            t = long_outer(a, r, z, 900 if i == 14 else head)
            for l in (s, s + 2):
                Xv, M = integrate_outer(t, l, i, W, rev)
                allowed = np.clip(np.arange(17), max(j, fl), k)
                U = (Xv[allowed], M[allowed])
                for b, c, Yv in ends:
                    if done >= LIMIT:
                        return
                    out, est = score(U, Yv, -4000)
                    key = [a, l, b, c]
                    emit(fh, ['outer', z, i, j] + key, want[tuple(key)][4:], out, est)
                    done += 1


# ------------------------------------------------------------------ high (h40outer)

def high_table(a, z):
    t = L.rd(f'h40high_{a}_{z}.json')
    assert t['id'] == [a, T3[T3.index(a) + 1], z, z + 40, 1]
    return t


def integrate_high(t, c, mode, W):
    lng = int(t['id'][-1])
    h, d, ref = t['pole'][c]
    fx = [tuple(x) for x in t['fixed']]
    if mode == 'flip' and not lng:
        fx += lines40()
    always = [(h, d)] + [(w[c], m) for w, m in t['base']]
    if mode == 'head' and lng:
        always.extend([(w[c], m) for w, m in t['term']['head']])
    tail = [(0, 0, 0)]
    if lng and mode == 'body':
        g = t['term']
        tail = [(hh[c], -v * 1000, 1) for hh, v in zip(g['rows'], g['mesh'], strict=True)]
    h0 = t['early'][0][c]
    d0 = -t['x'][0] * 1000
    assert len(t['x']) == len(t['late']) == 1 and t['f'] == [0] and (h0, d0) in always
    Yr = [(hh[c], -v * 1000, j) for hh, v, j in zip(t['late'][0], t['y'], t['g'], strict=True)]
    m = np.array([(h0, d0, 0, *y, *q) for q in tail for y in Yr], np.int64)
    extra = int(bool(lng) and mode == 'body')
    return L.integrate_rows(fx, always, ref, m, (len(tail), len(Yr), 1), lng, extra, t['bud'][c], W, reflim=3400000)


def weights_high(mode, n):
    v, cut = {'flip': (Fr(2), Fr('2.14')), 'head': (Fr('.8'), Fr('2.32')), 'body': (Fr('2.5'), Fr('2.32'))}[mode]
    return [w57.pair(v, s, 13, cut, n) for s in (0, 1)]


def run_high(fh, mode, z):
    n, stored = L.rd(f'h40out_{mode}_{z}.json')
    if NEGN:
        n += 1
    want = {tuple(r[:4]): r for r in stored}
    W = weights_high(mode, n)
    done = 0
    for s in range(2):
        B = [(j, c, integrate_high(t, c, mode, W)) for j, t in enumerate(short_tables(z)) for c in (s, s + 2)]
        assert len(B) == 38
        for a in T3[:-1]:
            t = high_table(a, z)
            for i in (s, s + 2):
                Xv = integrate_high(t, i, mode, W)
                for j, c, Yv in B:
                    if done >= LIMIT:
                        return
                    out, est = score(Xv, Yv, -4000)
                    key = [a, i, j, c]
                    emit(fh, ['high', mode, z] + key, want[tuple(key)][4:], out, est)
                    done += 1


MODES = {'head': 0, 'body': 1, 'flip': 2}


def main():
    zp, lfdir, outp, fam = ARGS[:4]
    L.open_zip(zp)
    L.load_lflib(lfdir)
    if not SLOW:
        L.tables(CACHE)
    raw_jobs = ARGS[4:]
    if fam == 'core':
        jobs = [tuple(map(int, a.split(','))) for a in raw_jobs] or list(product((0, 40), (0, 1), range(15)))
        run, size = (lambda fh, j: run_core(fh, *j)), 1656
    elif fam == 'outer':
        full = {j[:3]: j for j in outer_jobs()}
        jobs = [tuple(map(int, a.split(','))) for a in raw_jobs] or list(full)
        run, size = (lambda fh, j: run_outer(fh, *full[j])), None
    elif fam == 'high':
        jobs = [(a.split(',')[0], int(a.split(',')[1])) for a in raw_jobs] or [(m, z) for m in MODES for z in (0, 40)]
        run, size = (lambda fh, j: run_high(fh, *j)), 1520
    else:
        raise SystemExit('family?')
    have = {}
    if os.path.exists(outp):
        for line in open(outp):
            r = json.loads(line)
            kk = tuple(r['key'][1:4] if fam != 'high' else r['key'][1:3])
            have[kk] = have.get(kk, 0) + 1
    with open(outp, 'a') as fh:
        for job in jobs:
            if have.get(tuple(job), 0) and (LIMIT < 10 ** 9 or have[tuple(job)] >= (size or 1)):
                continue
            t0 = time.time()
            run(fh, job)
            print(fam, job, 'done', round(time.time() - t0, 1), flush=True)


if __name__ == '__main__':
    main()
