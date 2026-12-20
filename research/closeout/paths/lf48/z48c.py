"""z48c: our own clean-room regeneration of the 4+8 reverse / high L8 second calculation, Z45
(z45bulk / z45fine / z45hard records, compared with z45close_{z}_{m}.json), and our exact bound.

Re-typed by hand from the archive's text (read only as a specification; nothing executed):
  vertical / planes        <- tmp/z45weights.py (z43weights with a vertical wall, z43guards checks)
  high / lines / calculate <- tmp/z45pack.py (h43outer_ tables, R8 rows, terminal rows per mode)
  prepare45 / caps / step  <- tmp/z45pack.py
  checkmode                <- tmp/z45bulk.py (mode 3 support: cert48 G3 replays z45support.prove)
  sweepall                 <- tmp/z45close.py (coverage over PHASES and the stored replay log)
Kernel: z43pack.c pack (z48.pack, MODE['low'] False), judge and a35score as in z48.
"""
import sys, os, json, time
from fractions import Fraction as F
from itertools import product, pairwise
from collections import Counter
from functools import lru_cache
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import z48                # noqa: E402
from z48 import L48, lib57, ALL, BL, ZZ, K, fl, S, W as WW   # noqa: E402

R8 = [(1670000, 340000), (1770000, 140000), (2010000, -100000), (2460000, -400000),
      (3540000, -1000000), (7440000, -3000000), (17440000, -8000000)]
PHASES = [0, 5, 9, 12, 14, 16]
assert [K[q] for q in PHASES] == [1000, 1009, 1035, 1095, 1165, 1285]
PAIRS = [(2250, 1580), (2190, 1370), (2130, 1330), (2090, 1220), (2060, 1200), (2040, 1190), (2030, 1200)]


@lru_cache(12)
def vertical(v, sign, mask, T, n, geom, wall):
    assert 0 < T <= F('2.32') and sign in [0, 1] and 1 <= n <= 18
    model, end = z48.trial(v, sign, mask, T, geom)
    assert 0 < wall <= T
    if wall < T:
        H = 10 ** 9 * wall
        assert int(H) == H
        model[(int(H), -10 ** 9, 0)] = (0, 0)
    outer, cells, m = z48.pieces(model, T)
    assert all(x <= wall * r for x, y, r in outer)
    V = [z48.scale(cells, m, i) for i in (0, 1)]
    data = {}
    extra = 2 ** 30

    def put(values, x, y, r, w):
        assert 0 <= x and 0 <= y <= r and x + T * y <= T * r and w > 0
        dest = data.setdefault(z48.norm(x, y, r), [0] * 8)
        den = WW * r ** 4
        q = w * S * extra
        for i, (lo, hi) in enumerate(values):
            j = i * 4
            dest[j] += q * lo * (r - y) // den
            dest[j + 1] += q * lo * x // den
            dest[j + 2] += -(-q * hi * x // den)
            dest[j + 3] += q * lo * y // den
    for i, (P, *_) in enumerate(cells):
        for row in z48.lattice(P, n):
            put([v0[i] for v0 in V], *row)
    for a, b, c, d, bounds in z48.jumps(outer, cells, V):
        for row in z48.edge(a, b, c, d, 34):
            put(bounds, *row)

    def chunk(j):
        return z48.emit([[u[j] // extra, u[j + 1] // extra, -(-u[j + 2] // extra), u[j + 3] // extra] for u in data.values()])
    p = z48.axis(end)
    b, c = chunk(4), chunk(0)
    f, g = z48.measures(outer)
    q = z48.roots(m)
    for B in [b, c]:
        z48.check(B, [3 * f * u / 2 for u in q], [3 * g * u / 2 for u in q])
    z48.check(p, [4 * end ** 3] * 2, [3 * end ** 4] * 2)
    return p, b, c


def planes(Tsmall, Tbig, config):
    assert 0 < Tsmall <= Tbig <= 2320
    n, v, mask, *geo = config
    geom = tuple(geo) if geo else None
    t, T = F(Tsmall, 1000), F(Tbig, 1000)
    return [vertical(F(v, 1000), 0, mask, t, n + z48.NEG['n'], geom, t),
            vertical(0, 1, mask, T, n + z48.NEG['n'], geom, t)]


@lru_cache(36)
def high(key):
    data = L48.rd('h43outer_' + '_'.join(map(str, key)) + '.json')
    assert data['key'] == list(key) and data['pole'] == z48.load(key)['pole']
    assert data['top'][1] == -18000000 and min(data['slope']) >= 2030000
    return data


def lines(arm, mode, l):
    key, c = arm
    lng = key[-1]
    forced, A, B, _, m = z48.raw(arm)
    H = z48.load(key)['pole'][c][2]
    k = K[l]
    fixed = z48.Lrow if lng else z48.Srow + [(u * k // 1000, d) for u, d in z48.R7]
    h = []
    if lng and mode == 4:
        t = high(key)['top'][0][c]
        assert t > H
        h = [(t, -18000000, t - H)]
    if not lng:
        if isinstance(mode, tuple):
            t, h0 = mode
            h = [((h0 + 3 * t) * k, -3000000, 1)]
            assert h[0][0] * 1000 > 1285 * H
        if mode == 0:
            fixed = fixed + [(u * k // 1000, d) for u, d in R8[:5]]
        if mode in [1, 2, 3]:
            h = [(u * k // 1000, d, 1) for u, d in R8[3 + mode:5 + mode]]
            assert min(row[0] for row in h) * 1000 > 1285 * H
    E = np.empty((B.shape[1], len(h), 3), np.int64)
    if h:
        E[:] = h
    if E.size:
        assert abs(E).max() < 50000000
    return (np.array([(u, d, 0) for u, d in fixed], np.int64), forced, A, B, E, m), H


def calculate(fields, l, r, W, sx, sy, st, stride, side, H):
    fixed, force, A, B, E, m = fields
    nx, ny, nt = len(A), len(E), E.shape[1]
    sx = min(nx, sx)
    sy = min(ny, sy)
    cnt = ((nx + sx - 1) // sx) * ((ny + sy - 1) // sy) * max(1, (nt + st - 1) // st)
    assert cnt <= 4096
    out = np.zeros((17, cnt, 16), np.int64)
    ids = list(range(l, r, stride)) + [r]
    for j in ids:
        def mul(T):
            a = T.copy()
            a[..., ::2] = a[..., ::2] * K[j] // 1000
            return a
        Z = np.concatenate([fixed, mul(force)], axis=0)
        G, Q = map(mul, [A, B])
        if side:
            J = mul(E)
        else:
            J = E.copy()
            if nt:
                J[:, :, 2] = J[:, :, 0] - (K[j] * H + 999) // 1000
                assert J[:, :, 2].min() > 0
        for sign, w in enumerate(W):
            for mix, U in enumerate([w[0], w[1 + side]]):
                c = z48.pack(sign, mix, U, Z, G, Q, J, sx, sy, st, out[j])
                assert c == cnt
    for a, b in pairwise(ids):
        for j in range(a + 1, b):
            out[j] = (out[a] * (K[b] - K[j]) + out[b] * (K[j] - K[a])) // (K[b] - K[a])
    n, T, sz = z48.tree(out, cnt)
    if z48.NEG['m'] is not None:
        m = m * z48.NEG['m'][0] // z48.NEG['m'][1]
    return n, T, sz, m


def prepare45(arm, mode, l, r, W, plan):
    fields, H = lines(arm, mode, l)
    side = arm[0][-1]
    return calculate(fields, *((l, r) if side else (0, 16)), W, *plan, side, H)


def caps(mode, l, bound):
    limit = min(2320, K[l] * 2250 // 1000)
    assert 2030 <= bound <= 2250
    return min(limit, K[l] * bound // 1000), limit


def assertcut(key, mode, bound):
    assert key[-1] == 1
    if isinstance(mode, tuple):
        assert len(mode) == 2 and mode[0] == bound and mode[1] > 0
        return
    if mode == 3:
        assert bound == 2030
    if mode == 4:
        assert bound * 1000 <= min(high(key)['slope'])
    assert 0 <= mode <= 4


def step(z, mode, l, r, bound, geo, plan, rem, select=65535):
    W = planes(*caps(mode, l, bound), geo)
    done = rem[:]
    accepted = {}
    exact = {}
    stats = []
    for p in [0, 1]:
        if not done:
            break
        A, B = z48.keys(z, p)
        T = {j: prepare45(B[j], mode, l, r, W, plan) for j in sorted({2 * j + b for i, j in done for b in [0, 1]})}
        failed = set()
        count = 0
        for i in sorted({i for i, j in done}):
            for a in (0, 1):
                assertcut(A[2 * i + a][0], mode, bound)
                M = prepare45(A[2 * i + a], mode, l, r, W, plan)
                for u, j in done:
                    if i != u or (i, j) in failed:
                        continue
                    for b in (0, 1):
                        w, e = z48.judge(M, T[2 * j + b], l, r, True, select)
                        count += 1
                        if w[0] >= 0:
                            failed.add((i, j))
                            break
                        accepted[i, j, p, a, b] = [w[0], i, j, p, a, b, *w[1:]]
                        exact[i, j, p, a, b] = e
                del M
        stats.append([len(done), len(failed), count])
        done = [t for t in done if t not in failed]
        del T
    success = [accepted[i, j, p, a, b] for i, j in done for p, a, b in product(range(2), repeat=3)]
    exs = {(i, j): max(exact[i, j, p, a, b] for p, a, b in product(range(2), repeat=3)) for i, j in done}
    assert len(success) == 8 * len(done)
    return [t for t in rem if t not in set(done)], [stats, len(done), max(success) if success else [], sum(q[-2] for q in success)], exs


SUPPORT = {}


def support(t, h, i):
    key = (t, h, i)
    if key not in SUPPORT:
        import cert48
        n, mm = cert48.check(F(t, 1000), F(h, 1000), 7, F(BL[i], 1000), F(BL[i + 1], 1000))
        assert mm > 0                  # check() raises Fail unless every margin is positive
        SUPPORT[key] = float(mm)
    return SUPPORT[key]


def checkmode(z, m, mode, t, todo):
    assert todo
    if m in [0, 1]:
        assert mode == m and t == 2250
    elif m == 3:
        assert type(mode) == tuple and mode[0] == t
        # z45support.prove(BL[i], BL[i+1], mode)[-1] < 1: replayed by cert48.check (as in G3)
        for i in sorted({i for i, j in todo}):
            support(mode[0], mode[1], i)
    else:
        assert m == mode == 4
        for i in sorted({i for i, j in todo}):
            key = z48.keys(z, 0)[0][2 * i][0]
            assert min(high(key)['slope']) >= t * 1000


def blocks(z, m):
    res = []
    B, left = L48.rd(f'z45bulk_{z}_{m}.json')
    res.extend(B)
    C, left = L48.rd(f'z45fine_{z}_{m}.json')
    res.extend(C)
    if m == 4:
        E, left = L48.rd(f'z45hard_{z}_{m}.json')
        res.extend(E)
    assert not left, (z, m, left)
    return res


def sweepall(z, m, log, diffs):
    records = blocks(z, m)
    logged = L48.rd(f'z45close_{z}_{m}.json')
    assert len(logged) == len(records)
    stats = Counter()
    worst = None
    covered = {}
    for a, b in pairwise(PHASES):
        for i, j in ALL:
            if a >= 12 and BL[i + 1] <= 200 or a >= 14 and BL[i + 1] <= 400:
                covered[a, i, j] = ('section', None)
                stats['section'] += 1
    for idx, (l, r, mode, t, geo, plan, X0) in enumerate(records):
        todo = list(map(tuple, X0))
        assert todo and sorted(set(todo)) == todo and set(todo) <= set(ALL)
        assert l in PHASES and r in PHASES and l < r
        if type(mode) == list:
            assert len(mode) == 2 and all(type(x) == int for x in mode)
            mode = tuple(mode)
        checkmode(z, m, mode, t, todo)
        assert 2030 <= t <= 2250
        assert len(plan) == 4 and all(type(u) == int and u > 0 for u in plan)
        assert len(geo) in [3, 8] and all(type(u) == int for u in geo)
        d, e = caps(mode, l, t)
        assert 0 < d <= e <= 2320 and 1000 * d <= t * K[l] and 1000 * e <= 2250 * K[l]
        t0 = time.time()
        remain, rec, exs = step(z, mode, l, r, t, geo, plan, todo)
        same = (not remain) and logged[idx] == rec
        emax = max(exs.values()) if exs else None
        if emax is not None:
            worst = emax if worst is None else max(worst, emax)
        for a, b in pairwise(PHASES):
            if not l <= a < b <= r:
                continue
            for i, j in todo:
                assert (a, i, j) not in covered
                covered[a, i, j] = ('integral', exs.get((i, j)))
                stats['integral'] += 1
        progress, n, peak, stops = logged[idx]
        assert n == len(todo) and progress == [[n, 0, 4 * n]] * 2
        assert len(peak) == 14 and peak[0] < 0 and 0 < peak[-2] <= stops
        stats.update(steps=1, boxes=n, corners=8 * n, stops=stops)
        line = dict(fam='z45', z=z, m=m, l=l, r=r, mode=mode, t=t, geo=geo, plan=plan, n=n, ours=rec[1], equal=same,
                    peak=peak[0], exact_max=emax, exact_max_float=fl(emax),
                    nonneg=[[i, j, fl(x)] for (i, j), x in exs.items() if x >= 0], sec=round(time.time() - t0, 1))
        if not same:
            line.update(stored=logged[idx], actual=rec, remain=remain)
            diffs.append(line)
        log.write(json.dumps(line) + '\n')
        log.flush()
        print(json.dumps({k: line[k] for k in ('z', 'm', 'l', 'r', 'n', 'ours', 'equal', 'exact_max_float', 'sec')}), flush=True)
    assert set(covered) == set(product(PHASES[:-1], range(10), range(15)))
    assert stats['integral'] + stats['section'] == 750
    return stats, covered, worst


def main():
    zp, lfdir, outp = sys.argv[1:4]
    jobs = [tuple(map(int, a.split(','))) for a in sys.argv[4:] if not a.startswith('--')]
    if '--neg-n' in sys.argv:
        z48.NEG['n'] = 1
    L48.open_zip(zp)
    lib57.load_lflib(lfdir)
    lib57.tables(os.environ.get('LF57_CACHE'))
    z48.tabs(os.environ.get('LF57_CACHE'))
    with open(outp, 'a') as log:
        for z, m in jobs:
            t0 = time.time()
            diffs = []
            st, cov, worst = sweepall(z, m, log, diffs)
            ex = [e for (k, e) in cov.values() if k == 'integral']
            line = dict(summary=[z, m], support=sorted([list(k) + [v] for k, v in SUPPORT.items()]), cover=len(cov), tally=dict(st), diffs=len(diffs),
                        exact_worst=worst, exact_worst_float=fl(worst),
                        cells_nonneg=sum(1 for e in ex if e is None or e >= 0),
                        section=sum(1 for (k, e) in cov.values() if k == 'section'), sec=round(time.time() - t0, 1))
            log.write(json.dumps(line) + '\n')
            log.flush()
            print(json.dumps(line), flush=True)


if __name__ == '__main__':
    main()
