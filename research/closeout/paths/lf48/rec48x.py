"""rec48x: regenerate the remaining 4+8 first-calculation ledgers from stored tables:
  A48   a48high_{z}_{l}_{r}.json          (tmp/a48high.py outside/outside_hits, tmp/a48run.py)
  A49.3 a49_3_{z}_{l}_{r}_{zone}.json     (tmp/a49group.py)
  A49.2 a49u_2_{z}_{l}_{r}_{zone}.json    (tmp/a49joint.py, with the wall zones)
  A51   a51_{arm}_{z}.json                (tmp/a51pair.py, tmp/a51run.py)
All re-typed from the archive's text (read only as a specification).  Every step's
[count, max, total] and the whole ledger are compared with the stored file; every accepted
record gets our exact bound.

Usage (from /tmp): python3 -IB rec48x.py PROOF_DATA_ZIP LFLIB_DIR OUT.jsonl FAMILY ARGS...
  FAMILY a48: ARGS z ...            (all six (l, r) bands of a48run)
  FAMILY a49: ARGS arm,z ...        (all zones and bands of a49group/a49joint jobs())
  FAMILY a51: ARGS arm,z ...
"""
import sys, os, json, time
from fractions import Fraction as F
from functools import lru_cache
from itertools import product, pairwise
from math import isqrt
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import lib48 as L
import lib57
import w48

K = L.K
R8_43 = [(1670000, 340000), (1770000, 140000), (2010000, -100000), (2460000, -400000),
         (3540000, -1000000), (7440000, -3000000), (17440000, -8000000)]          # h43outer.R8
R8_44 = [(1550000, 360000), (1660000, 140000), (1910000, -100000), (2430000, -400000), (3540000, -1000000),
         (7440000, -3000000), (17440000, -8000000)]                                # h44guard.R8
S50 = [(1500000, 500000)]                                                          # a50guard.S
GRID50 = [-76, *range(0, 1301, 100), 1334]                                         # a50check.GRID
WALLS = {2060: 600, 2095: 500, 2145: 400, 2200: 300}                               # a49joint/a51pair


def outer43(key):
    return L.table('h43outer_', key)


def outer44(key):
    return L.table('h44outer_', key)


def short50(key):
    t = L.table('h44s3_', key)
    assert t['key'] == list(key) and t['positive'][0] == list(key[:4]) and not t['base']
    return t


def keys50(z):
    Z0 = [0, 40, 80, 100]
    for a, b in pairwise(GRID50):
        yield (a, b, z, Z0[Z0.index(z) + 1], 0)


# ------------------------------------------------------------------ h40mreview.cube / h40review.lo
M20 = 10 ** 20


def lo20(x):
    return F(isqrt(x * M20 ** 2 // 1), M20)


def cube(b):
    M = M20

    def below(p):
        v = (4 * p * p - 3 * M * M) * p
        if b >= 0:
            return v <= 0 or v * v * (1 + b * b) <= b * b * M ** 6
        return v < 0 and v * v * (1 + b * b) >= b * b * M ** 6
    l = 4 * M // 5
    h = M
    assert below(l) and not below(h)
    while h - l > 1:
        m = (l + h) // 2
        if below(m):
            l = m
        else:
            h = m
    return F(l, M), F(h, M)


@lru_cache(20)
def first(r):
    """a51pair.first"""
    if r > 692:
        return 0
    b = F(r, 1000)
    a = cube(b)[0] ** 3 * lo20(1 + b * b) / (F('.54') + F('.72') * b)
    return max(k for k in range(17) if K[k] <= 1000 * a)


# ------------------------------------------------------------------ generic hits loop

def hits_generic(build, rem, log, need_exact, meta):
    done = rem.copy()
    scores = {}
    exacts = {}
    howall = {}
    for p in [0, 1]:
        todo = [(a, b, x, y) for a, b in done for x, y in product([p, p + 2], repeat=2)]
        small = {(b, y): build(b, y) for b, y in sorted({(b, y) for a, b, x, y in todo})}
        failed = set()
        for a, x in sorted({(a, x) for a, b, x, y in todo}):
            v = build(a, x)
            for k, b, u, y in todo:
                if k != a or u != x or (a, b) in failed:
                    continue
                w, ex, hw = L.hit(v, small[b, y], need_exact=need_exact)
                scores[a, b, x, y] = w
                exacts[a, b, x, y] = ex
                howall[a, b, x, y] = hw
                if w[1] >= 0:
                    failed.add((a, b))
        done = [t for t in done if t not in failed]
        del small
    accepted = [(a, b, u, v) for a, b in done for u, v in product(range(4), repeat=2) if u % 2 == v % 2]
    assert len(accepted) == 8 * len(done) and all(scores[q][1] < 0 for q in accepted)
    for q in accepted:
        log.append(dict(meta, long=list(q[0]), short=list(q[1]), c=[q[2], q[3]], rec=scores[q],
                        exact=exacts[q], how=howall[q]))
    rest = [t for t in rem if t not in set(done)]
    return rest, [len(done), max((scores[q][1] for q in accepted), default=None),
                  sum(scores[q][-2] for q in accepted)]


# ------------------------------------------------------------------ A48 (a48high)

def cap48(key, mode):
    assert key[-1] == 1
    return min(2250, min(outer43(key)['slope']) // 1000) if mode else 2030


def outside(key, c, W, l, r, top, sx, stride):
    var = L.A44
    f, a, b, e = var.inputs(key, c)
    cost = np.array(var.read(key)['positive'][1][c], np.int64)
    if key[-1]:
        if top:
            h, w = outer43(key)['top']
            H = var.read(key)['pole'][c][2]
            assert h[c] > H + 4
            d = np.array([[(h[c], w, h[c] - H)] * len(L.Y)], np.int64)
        else:
            d = e[:0]
        return L.moment(var, a, b, d, var.L, f, cost, W, l, r, sx, 1, stride)
    rows = var.S + [(v * K[l] // 1000, d) for v, d in var.R7 + ([] if top else R8_43)]
    return L.moment(var, a, b, e, rows, f, cost, W, 0, 16, sx, 1, stride)


def outside_hits(z, test, rem, log, need_exact):
    l, r, top, sx, stride, t, *geo = test
    assert all(t <= min(2320, cap48(a, top) * K[l] // 1000) for a, b in rem)
    W = w48.gen(t, *geo)
    if top:
        T = w48.gen(min(2320, 2250 * K[l] // 1000), *geo)
        _, n, mask, kl, b, s = geo
        U = w48.pair(F(0), 1, (160, b, s, mask, F(t, 1000)), F(min(2320, 2250 * K[l] // 1000), 1000), n, 'wall')
        W = [W[0], [w48.clip(U[0]), w48.clip(U[1]), T[1][2]]]

    def build(k, c):
        return L.layers(outside(k, c, W, l, r, top, sx, stride))
    return hits_generic(build, rem, log, need_exact, dict(test=list(test)))


def job48(z, l, r, out, recs, need_exact):
    rem = [(a, b) for a, b in L.full(z) if not (l >= 14 and a[1] <= 300)]
    assert len(rem) == (120 if l == 14 else 150)
    log = []
    for edge, sx, n, mask, v, h in [(2030, 5, 4, 13, 14000, 710), (2140, 4, 4, 13, 13000, 490), (2030, 3, 5, 25, 10000, 750),
                                    (2030, 2, 6, 13, 17000, 780), (2030, 1, 6, 25, 14000, 740)]:
        if not rem:
            break
        t = min(2320, edge * K[l] // 1000)
        use = [u for u in rem if cap48(u[0], 1) * K[l] >= t * 1000]
        if not use:
            continue
        spec = [l, r, 1, sx, 2 if sx >= 4 else 1, t, v, n, mask, (K[l] + K[r]) // 2, h, 495]
        rl = []
        t0 = time.time()
        left, w = outside_hits(z, spec, use, rl, need_exact)
        rem = [u for u in rem if u not in use or u in left]
        log.append([spec, w])
        report(out, recs, rl, dict(fam='a48', z=z, l=l, r=r, step=len(log) - 1, spec=spec, res=w), t0)
    data = [log, [[a[0], b[0]] for a, b in rem]]
    return f'a48high_{z}_{l}_{r}.json', data


# ------------------------------------------------------------------ A49 (a49group arm 3, a49joint arm 2)

def weights49(arm, l, zone, v, n, mask, b=720, s=490, ks=1009, zones51=False):
    """a49group/a49joint.weights (zones51: a51pair.weights, the v rule differs)"""
    if zones51:
        assert arm in (2, 3) and (zone in (-5, -4, -3, -2, -1, 0, 1, 2) or zone in WALLS)
    else:
        assert arm in (2, 3) and (zone in (-4, -3, -2, 0, 1, 2) or zone in WALLS)
    end = zone if zone in WALLS else 2030 if zone == 2 else 2026 if zone == -4 else 2250
    large = F(min(2320, 2250 * K[l] // 1000), 1000)
    small = F(min(2320, end * K[l] // 1000), 1000)
    assert 0 < small <= large <= F('2.32') and small * 10 ** 6 <= end * K[l]

    def use(p, t, u):
        vv = v if (not p or (zones51 and zone in (-1, -5, -3, -2))) else 0
        return [w48.clip(w) for w in w48.pair(F(vv, 1000), p, (160, b, s, mask, K[l], ks, u), t, n, 'a49')]
    m = use(1, large, small)
    if small < large:
        m[2] = use(1, large, large)[2]
    return [use(0, small, small), m]


_W49 = {}


def W49(*args, **kw):
    key = (args, tuple(sorted(kw.items())))
    if key not in _W49:
        if len(_W49) > 8:
            _W49.clear()
        _W49[key] = weights49(*args, **kw)
    return _W49[key]


def plain49(arm, key, c, W, l, r, zone, sx, sz, stride):
    fn = L.A44 if arm == 2 else L.A47
    f, a, b, e = fn.inputs(key, c)
    t = fn.read(key)
    cost = np.array(t['positive'][1][c], np.int64)
    ref = t['pole'][c][2]
    term = e[:0]
    stop = None
    if key[-1]:
        if zone < 0:
            assert fn is L.A47
            q = outer44(key)
            assert q['pole'] == t['pole']
            if zone == -2:
                f = np.vstack([f, np.array([(h[c], d) for h, d in q['head']], np.int64)])
            else:
                if zone == -4:
                    assert min(q['slope']) >= 2026000
                rows = q['mid'] if zone == -3 else [q['top']]
                term = np.array([[(h[c], d, h[c] - ref)] * len(L.Y) for h, d in rows], np.int64)
                assert term[..., 2].min() > 0
        return L.moment('a46', a, b, term, fn.L, f, cost, W, l, r, sx, sz, stride)
    fixed = fn.S + [(v * K[l] // 1000, d) for v, d in fn.R7]
    if zone >= 0:
        guard = R8_43 if fn is L.A44 else R8_44
        assert all(y[1] < x[1] for x, y in pairwise(guard)) and tuple(v[1] for v in guard[-3:]) == (-1000000, -3000000, -8000000)
        rows = [guard[:5], guard[4:6], guard[-2:]][zone] if zone <= 2 else guard[5:6]
        term = np.array([[(h * K[l] // 1000, d, 0)] * b.shape[1] for h, d in rows], np.int64)
        stop = ref if zone else 0
        if stop:
            assert term[..., 0].min() * 1000 > stop * max(K)
    return L.moment('a46', a, b, term, fixed, f, cost, W, 0, 16, sx, sz, stride, rawcap=stop)


def hits49(z, test, rem, log, need_exact):
    arm, l, r, zone, sx, sz, stride, *geo = test
    if zone > 2:
        assert arm == 2 and all(a[1] <= WALLS[zone] for a, b in rem)
    W = W49(arm, l, zone, *geo)

    def build(k, c):
        return L.layers(plain49(arm, k, c, W, l, r, zone, sx, sz, stride))
    return hits_generic(build, rem, log, need_exact, dict(test=list(test)))


def full49(arm, z):
    return L.full(z) if arm == 2 else L.full(z, L.LONG44)


def job49(arm, z, l, r, zone, out, recs, need_exact):
    rem = [(a, b) for a, b in full49(arm, z) if not (arm == 2 and l >= 14 and a[1] <= 300)]
    assert len(rem) == (210 if arm == 3 else 120 if l >= 14 else 150)
    log = []
    v = {-4: 14000, -3: 1740, -2: 900}.get(zone, 0)

    def go(spec, use):
        rl = []
        t0 = time.time()
        left, w = hits49(z, spec, use, rl, need_exact)
        log.append([spec, w])
        report(out, recs, rl, dict(fam='a49', arm=arm, z=z, l=l, r=r, zone=zone, step=len(log) - 1, spec=spec, res=w), t0)
        return left
    for data in ([7, 4, 2, v, 4, 13], [4, 1, 2, v, 5, 25], [3, 1, 1, v, 6, 13, 785], [2, 1, 1, v, 7, 25, 680]):
        if not rem:
            break
        rem = go([arm, l, r, zone, *data], rem)
    if arm == 2 and rem and zone == 2:          # a49joint only
        for u in WALLS:
            use = [t for t in rem if t[0][1] <= WALLS[u]]
            for trial in ([4, 1, 2, 0, 5, 13, 675], [3, 1, 1, 0, 6, 25, 680]):
                if not use:
                    break
                left = go([arm, l, r, u, *trial], use)
                rem = [t for t in rem if t not in use or t in left]
                use = left
    data = [log, [[a[0], b[0]] for a, b in rem]]
    return f"{'a49u' if arm == 2 else 'a49'}_{arm}_{z}_{l}_{r}_{zone}.json", data


def jobs49(arm, z):
    for zone in ([0, 1, 2] if arm == 2 else [-2, -3, -4, 0, 1, 2]):
        bands = [0, 12, 16] if zone in (-2, -3) else [0, 6, 9, 11, 12, 14, 16] if zone in (2, -4) else [0, 9, 12, 14, 16]
        for l, r in pairwise(bands):
            yield arm, z, l, r, zone


# ------------------------------------------------------------------ A51 (a51pair, a51run)

def plain51(arm, key, c, W, l, r, zone, sx, sz, stride, loi, hii):
    fn = L.A44 if arm == 2 else L.A47
    if key[-1]:
        f, a, b, e = (L.A46 if zone == -5 else fn).inputs(key, c)
        t = fn.read(key)
    else:
        t = short50(key)
        h, v, H = t['pole'][c]
        f = np.array([[h, v]], np.int64)
        a = np.array([[h, v, 0]], np.int64)
        b = np.array([[(u[c], -1000 * d, g[c]) for u, d, g in zip(t['early'], L.S4x, t['gx'], strict=True)]], np.int64)
        e = np.empty((0, len(L.S4x), 3), np.int64)
    cost = np.array(t['positive'][1][c], np.int64)
    ref = t['pole'][c][2]
    term = e[:0]
    stop = None
    if key[-1]:
        if zone in (-1, -5):
            assert zone == -1 or fn is L.A44
            assert 0 <= loi < hii < len(e)
            term = e[loi:hii + 1]
        elif zone < 0:
            assert fn is L.A47 or zone == -4
            q = outer44(key) if fn is L.A47 else outer43(key)
            assert q['pole'] == t['pole']
            if zone == -2:
                f = np.vstack([f, np.array([(h[c], d) for h, d in q['head']], np.int64)])
            else:
                if zone == -4:
                    assert min(q['slope']) >= 2026000
                rows = q['mid'] if zone == -3 else [q['top']]
                term = np.array([[(h[c], d, h[c] - ref)] * len(L.Y) for h, d in rows], np.int64)
                assert term[..., 2].min() > 0
        return L.moment('a46', a, b, term, fn.L, f, cost, W, l, r, sx, sz, stride, cap54=True)
    fixed = fn.S + S50 + [(v * K[l] // 1000, d) for v, d in fn.R7]
    if zone >= 0:
        guard = R8_43 if fn is L.A44 else R8_44
        assert all(y[1] < x[1] for x, y in pairwise(guard)) and tuple(v[1] for v in guard[-3:]) == (-1000000, -3000000, -8000000)
        rows = [guard[:5], guard[4:6], guard[-2:]][zone] if zone <= 2 else guard[5:6]
        term = np.array([[(h * K[l] // 1000, d, 0)] * b.shape[1] for h, d in rows], np.int64)
        stop = ref if zone else 0
        if stop:
            assert term[..., 0].min() * 1000 > stop * max(K)
    return L.moment('a46', a, b, term, fixed, f, cost, W, first(key[1]), 16, sx, sz, stride, rawcap=stop, cap54=True)


def hits51(z, test, rem, log, need_exact):
    arm, l, r, zone, loi, hii, sx, sz, stride, *geo = test
    if zone > 2:
        assert arm == 2 and all(a[1] <= WALLS[zone] for a, b in rem)
    W = W49(arm, l, zone, *geo, zones51=True)

    def build(k, c):
        return L.layers(plain51(arm, k, c, W, l, r, zone, sx, sz, stride, loi, hii))
    return hits_generic(build, rem, log, need_exact, dict(test=list(test)))


def full51(arm, z):
    A0 = L.lists(z, min(100, z + 40), L.LONG43 if arm == 2 else L.LONG44)[0]
    if arm == 3:
        A0 = [k for k in A0 if k[0] >= 0 and k[1] <= 900]
    T0 = list(keys50(z))
    assert len(T0) == 15 and len(A0) == (10 if arm == 2 else 11)
    return list(product(A0, T0))


def jobs51(arm, z):
    for j in ([-5, -1, -4, 0, 1, 2] if arm == 2 else [-2, -3, -1, -4, 0, 1, 2]):
        bands = [0, 7, 9, 11, 12, 14, 16] if j in (-4, 2) and arm == 2 else [0, 9, 12, 14, 16] if arm == 2 else [0, 12, 16]
        intervals = [0, 19, 26, 31] if j == -5 else [0, 8, 16, 21, 25] if j == -1 else [0, 1]
        for l, r in pairwise(bands):
            for a, b in pairwise(intervals):
                yield (arm, l, r, j, a, b)


def run51(arm, z, out, recs, need_exact):
    all0 = full51(arm, z)
    log = []
    holes = []
    for key in jobs51(arm, z):
        _, l, r, j, a, b = key
        v = {-5: 1200 if a == 0 else 1980, -1: 3100 if a == 0 else 5100 if a == 8 else 9200, -2: 1000, -3: 1740, -4: 14000}.get(j, 0)
        rem = all0
        for trial in [[7, 4, 2, v, 4, 13], [4, 2, 2, v, 5, 25, 680], [2, 1, 1, v, 6, 13, 760]]:
            if not rem:
                break
            test = list(key) + trial
            rl = []
            t0 = time.time()
            rem, w = hits51(z, test, rem, rl, need_exact)
            log.append([test, w])
            report(out, recs, rl, dict(fam='a51', arm=arm, z=z, step=len(log) - 1, spec=test, res=w), t0)
        holes.extend([list(key), x[0], y[0]] for x, y in rem)
    return f'a51_{arm}_{z}.json', [log, holes]


# ------------------------------------------------------------------ reporting

def report(out, recs, rl, line, t0):
    ex = [q['exact'] for q in rl]
    emax = max(ex) if ex and all(e is not None for e in ex) else None
    hows = {}
    for q in rl:
        for h in q['how']:
            hows[h] = hows.get(h, 0) + 1
        q.update({k: line[k] for k in line if k not in ('res',)})
        recs.write(json.dumps(q) + '\n')
    recs.flush()
    line = dict(line, exact_max=emax, exact_max_float=None if emax is None else emax / 2 ** 40, nrec=len(rl),
                hows=hows, sec=round(time.time() - t0, 1))
    out.write(json.dumps(line) + '\n')
    out.flush()
    print(json.dumps(line), flush=True)


def main():
    zp, lfdir, outp, fam = sys.argv[1:5]
    args = [a for a in sys.argv[5:] if not a.startswith('--')]
    need_exact = '--noexact' not in sys.argv
    L.open_zip(zp)
    lib57.load_lflib(lfdir)
    lib57.tables(os.environ.get('LF57_CACHE'))
    with open(outp, 'a') as out, open(outp.replace('.jsonl', '') + '.recs.jsonl', 'a') as recs:
        todo = []
        for a in args:
            q = list(map(int, a.split(',')))
            if fam == 'a48':
                for l, r in pairwise([0, 6, 9, 10, 12, 14, 16]):
                    todo.append(('a48', (q[0], l, r)))
            elif fam == 'a49':
                todo.extend(('a49', j) for j in (jobs49(*q) if len(q) == 2 else [tuple(q)]))
            elif fam == 'a51':
                todo.append(('a51', tuple(q)))
        for f, q in todo:
            t0 = time.time()
            if f == 'a48':
                name, data = job48(*q, out, recs, need_exact)
            elif f == 'a49':
                name, data = job49(*q, out, recs, need_exact)
            else:
                name, data = run51(*q, out, recs, need_exact)
            stored = L.rd(name)
            line = dict(summary=name, steps=len(data[0]), left=len(data[1]), equal=stored == data,
                        sec=round(time.time() - t0, 1))
            if stored != data:
                line.update(first_diffs=[(k, s, d) for k, (s, d) in enumerate(zip(stored[0], data[0])) if s != d][:5],
                            left_stored=stored[1][:5], left_ours=data[1][:5])
            out.write(json.dumps(line) + '\n')
            out.flush()
            print(json.dumps(line), flush=True)


if __name__ == '__main__':
    main()
