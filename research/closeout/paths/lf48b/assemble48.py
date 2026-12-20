"""assemble48: data-only global assembly of the 4+8 case (item 4).

Re-typed by hand from tmp/a52audit.py (audit: bulk, short, other, hrow, hside), read as text only.
Nothing from the archive is imported or executed; ledgers are read as JSON with zipfile.

On top of a52audit's own identities we check:
  (a) every label's (groups, max score) against table a:48scores of arms.tex;
  (b) for every pivot pair and every last-row zone, the length bands partition K[0..16] and the
      v segments partition [0, 25] (or [0, 31] for zone -5 of A51), so the expected key sets are tilings;
  (c) the cell grids against the domain table of a52domain.md (long / short cotangent intervals and
      the number of rectangles per azimuth band: 150, 210, 150, 165);
  (d) the 30 cells per z of K[14..16] missing from the (2,2) first calculation (120 instead of 150)
      are exactly the cells with b_L <= .30 (the z43radius plan (300, 1165, 0));
  (e) the meridian holes (7 A51 boxes, 15 H23 cells) all lie in 1.165 <= k_L, .10 <= b_L <= .20,
      i.e. inside the a51radius box checked by m41.py.
Only pivot pairs (3,2), (2,3), (3,3) are tiled from H ledgers here; (2,2) second calculation (Z43/44/45)
is lf48's (its coverage identities were re-asserted there).

usage: assemble48.py ZIP [--neg]
  --neg: drop one A49 record and widen one A51 meridian entry; both must FAIL.
"""
import sys, os, json, zipfile, hashlib
from collections import defaultdict
from itertools import product, pairwise

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
ZIPSHA = '1896f8d1297a7f9015bc83645c7ec4a53804e984c1e7ac671449244955dd063d'
K = [1000, 1001, 1002, 1004, 1006, 1009, 1013, 1018, 1025, 1035, 1050, 1070, 1095, 1125, 1165, 1215, 1285]
BL = [100, 200, 300, 400, 500, 600, 700, 750, 800, 850, 895]          # tmp/z43pack.py (pair (2,2) long grid)
Z = [0, 40, 80]
ARMS = {'A44': (77521289, -97), 'A46': (11495075, -73), 'A47': (20681506, -59), 'A48': (12072172, -88),
        'A49.2': (24606020, -31), 'A49.3': (38249980, -1369), 'A51.2': (49936113, -2007),
        'A51.3': (22888800, -2379441), 'H32.head': (7659858, -1), 'H32.mid': (11229996, -1),
        'H32.high': (7744452, -9), 'H32.rev': (16270120, -5), 'H23': (27200968, -75), 'H33': (29755440, -814693)}
NEG = []
ZIP = None
seen = set()
stats = defaultdict(lambda: [0, 0, 0, -10 ** 18])
TILES = []        # (label, z, zone, [(l, r)], [(i, k)], vmax) for check (b)
MER = []          # meridian holes for check (e)
A47HOLE = []


def read(f):
    seen.add(f)
    d = json.loads(ZIP.read('tmp/' + f))
    if 'drop' in NEG and f == 'a49_3_40_0_12_-2.json':
        d[0] = d[0][:-1]
    if 'wide' in NEG and f == 'a51_2_80.json':
        d[1][0][1] = 0                      # one meridian hole claimed for a long cell starting at b_L = 0
    return d


def add(k, res):
    n, b, t = res
    assert type(n) is int and n >= 0 and type(t) is int
    if n:
        assert type(b) is int and b < 0 and t >= 8 * n
        z = stats[k]
        z[0] += 1
        z[1] += n
        z[2] += t
        z[3] = max(z[3], b)
    else:
        assert b is None and t == 0
    return n


def bulk(num, z, l, need, v):
    depth = 0 if num == 44 and (z, l) == (80, 0) else 10
    logs, left = read(f'a{num}_bulk_{z}_{l}_{depth}.json')
    assert not left
    covered = [0] * v
    for i, j, s, r in logs:
        assert 0 <= i < j <= v
        n = add('A' + str(num), r)
        for k in range(i, j):
            covered[k] += n
    assert covered == [need] * v, (num, z, l, covered)


def partition(cuts, lo, hi):
    return cuts[0] == lo and cuts[-1] == hi and all(a < b for a, b in pairwise(cuts))


def short(z):
    for num, v in [(44, 25), (46, 31), (47, 25)]:
        ls = [0, 12] if num == 47 else [0, 9, 12, 14]
        assert partition(ls + [16], 0, 16)                       # (b): bands l..next cover K[0..16]
        for l in ls:
            bulk(num, z, l, 210 if num == 47 else 120 if l == 14 else 150, v)
    for l, r in pairwise([0, 6, 9, 10, 12, 14, 16]):
        a, left = read(f'a48high_{z}_{l}_{r}.json')
        assert not left and all(u[:3] == [l, r, 1] for u, w in a)
        assert sum(add('A48', w) for u, w in a) == (120 if l == 14 else 150)
    for arm in (2, 3):
        for zone in ([0, 1, 2] if arm == 2 else [-2, -3, -4, 0, 1, 2]):
            con = [0, 12, 16] if zone in (-2, -3) else [0, 6, 9, 11, 12, 14, 16] if zone in (-4, 2) else [0, 9, 12, 14, 16]
            assert partition(con, 0, 16)
            for l, r in pairwise(con):
                p = 'a49u' if arm == 2 else 'a49'
                rows, left = read(f'{p}_{arm}_{z}_{l}_{r}_{zone}.json')
                assert not left
                for u, w in rows:
                    assert u[:3] == [arm, l, r] and (u[3] == zone or arm == zone == 2 and u[3] in (2060, 2095, 2145, 2200))
                assert sum(add('A49.' + str(arm), w) for u, w in rows) == (210 if arm == 3 else 120 if l == 14 else 150)


def other(arm, z):
    rows, mer = read(f'a51_{arm}_{z}.json')
    expected = {}
    for j in ([-5, -1, -4, 0, 1, 2] if arm == 2 else [-2, -3, -1, -4, 0, 1, 2]):
        bands = [0, 7, 9, 11, 12, 14, 16] if j in (-4, 2) and arm == 2 else [0, 9, 12, 14, 16] if arm == 2 else [0, 12, 16]
        assert partition(bands, 0, 16)
        for l, r in pairwise(bands):
            expected[j, l, r] = [0] * (31 if j == -5 else 25 if j == -1 else 1)
    for a, r in rows:
        u, l, h, j, i, k = a[:6]
        n = add('A51.' + str(arm), r)
        goal = expected[j, l, h]
        assert u == arm and 0 <= i < k <= len(goal)
        for b in range(i, k):
            goal[b] += n
    assert len(mer) == len(set(tuple(a + [x, y]) for a, x, y in mer))
    for (q, l, h, j, i, k), x, y in mer:
        assert q == arm == 2 and l == 14 and h == 16 and x == 100 and y in range(100, 301, 100)
        for b in range(i, k):
            expected[j, l, h][b] += 1
        # x, y are the lower ends of the long (LONG43 = BL) and short (SHORT3) cells, as a51run writes them
        MER.append(dict(src=f'a51_{arm}_{z}', K=(K[l], K[h]), bL=(x, BL[BL.index(x) + 1]), short_lo=y, zone=j,
                        v=(i, k), slots=k - i))
    assert all(all(i == (150 if arm == 2 else 165) for i in q) for q in expected.values())
    return len(mer)


def hrow(z, lab, files, expected, n):
    pending = {}
    for file, top in files:
        a = read(file)
        left = None
        if not top:
            a, left = a
            if left:
                assert lab == 'H23' and len(left) == 1
        for q, l, r, i, j, w, levels, before, count, hist, best, stops, rest in a:
            assert q == z and len(hist) == 2 and 0 <= count <= before
            key = l, r, i, j
            assert key in expected
            domain = pending.get(key, set(product(range(n // 15), range(15))))
            tail = set(map(tuple, rest))
            assert len(domain) == before and tail <= domain and len(tail) == len(rest) == before - count
            pending[key] = tail
            if count:
                assert best and best[0] < 0
                add(lab, [count, best[0], stops])
        if not top and left:
            [(l, r, i, j, cells)] = left
            assert (l, r) == (12, 16) and i == j and i in (-2, -3, -5)
            assert pending[l, r, i, j] == set(map(tuple, cells)) and all(x == 0 for x, y in cells)
            [row] = [w for tag, w in read('h44finish.json') if tag == [z, i, cells]]
            assert row[:5] == [z, 12, 14, i, j] and row[7] == row[8] == len(cells) and not row[-1]
            add(lab, [row[8], row[10][0], row[11]])
            pending[l, r, i, j] = set()
            for x, y in cells:   # long index 0 of LONG43 = [.10, .20]; K[14..16] left to the meridian
                MER.append(dict(src=file, K=(K[14], K[16]), bL=(BL[x], BL[x + 1]), zone=i, short_cell=y, slots=1))
    assert set(pending) == expected and not any(pending.values()), (z, lab, expected - set(pending))
    # (b) tiling: for each zone, the K bands of the expected keys partition [0, 16] and, inside each
    # band, the v segments partition [0, 25] (negative zone keys are single slots (j, j))
    zones = defaultdict(lambda: defaultdict(list))
    for l, r, i, j in expected:
        zone = 'v' if i >= 0 and (lab == 'H32.mid' or (lab in ('H23', 'H33') and i != j) or (lab in ('H23', 'H33') and i == j == 0)) else i
        zones[zone][l, r].append((i, j))
    for zone, bands in zones.items():
        cuts = sorted({c for lr in bands for c in lr})
        assert partition(cuts, 0, 16) and len(bands) == len(cuts) - 1, (lab, zone, sorted(bands))
        for lr, segs in bands.items():
            if zone == 'v':
                vs = sorted({c for s in segs for c in s})
                assert partition(vs, 0, 25) and len(segs) == len(vs) - 1, (lab, lr, segs)
            else:
                assert segs == [(zone, zone)]
        TILES.append((lab, z, zone, sorted(bands)))


def hside(z, arm):
    if arm == 0:
        e = {(0, 12, a, b) for a, b in pairwise([0, 6, 12, 18, 22, 25])} | {(12, 16, 0, 25)}
        hrow(z, 'H32.mid', [(f'h44sweep_{z}_{l}_{r}.json', False) for l, r in [(0, 12), (12, 16)]], e, 210)
        for j in [2, 3]:
            hrow(z, 'H32.head', [(f'h44outside_{z}_{j}.json', False)], {(l, r, -j, -j) for l, r in [(0, 12), (12, 16)]}, 210)
        hrow(z, 'H32.high', [(f'h44vertical_{z}.json', True)], {(l, r, -4, -4) for l, r in pairwise([0, 8, 11, 13, 14, 16])}, 210)
        for j in range(3):
            ls = [0, 8, 11, 13, 14, 16] if j == 2 else [0, 8, 12, 16]
            hrow(z, 'H32.rev', [(f'h44reverse_{z}_{j}.json', False)], {(l, r, j, j) for l, r in pairwise(ls)}, 210)
    else:
        stem = 'h44duet' if arm == 2 else 'h44twin'
        for j in range(7):
            ls = [0, 8, 11, 13, 14, 16] if j in (4, 6) else [0, 8, 12, 16] if j in (1, 5) else [0, 12, 16]
            seq = [(-j, -j)] if j else list(pairwise([0, 12, 20, 25]))
            hrow(z, 'H' + str(arm) + '3', [(f'{stem}_{z}_{j}.json', False)],
                 {(l, r, x, y) for l, r in pairwise(ls) for x, y in seq}, 150 if arm == 2 else 165)


def grids():
    import h48
    F = h48.FAMS
    tab = {'(3,2)': (F['sweep'], (-51, 1101), (0, 1334), 210), '(2,3)': (F['duet'], (100, 895), (-76, 1334), 150),
           '(3,3)': (F['twin'], (0, 900), (-76, 1334), 165)}
    out = {}
    for name, (f, lo, so, n) in tab.items():
        ok = (f.LONG[0], f.LONG[-1]) == lo and (f.SHORT[0], f.SHORT[-1]) == so and len(f.ALL) == n
        ok &= all(a < b for a, b in pairwise(f.LONG)) and all(a < b for a, b in pairwise(f.SHORT))
        out[name] = dict(long=[f.LONG[0], f.LONG[-1]], short=[f.SHORT[0], f.SHORT[-1]], cells=len(f.ALL), ok=ok)
        assert ok, name
    for v in ('outside', 'vertical', 'reverse'):
        assert F[v].LONG == F['sweep'].LONG and F[v].SHORT == F['sweep'].SHORT
    # (2,2): z43pack BL x 15 short cells = 150
    assert (BL[0], BL[-1]) == (100, 895) and (len(BL) - 1) * 15 == 150
    out['(2,2)'] = dict(long=[BL[0], BL[-1]], cells=150, ok=True, note='short grid of (2,2) not re-typed here (lf48)')
    return out


def main():
    global ZIP
    zp, *opts = sys.argv[1:]
    for o in opts:
        NEG.append(o.lstrip('-').replace('neg-', ''))
    hs = hashlib.sha256()
    with open(zp, 'rb') as fh:
        for blk in iter(lambda: fh.read(1 << 24), b''):
            hs.update(blk)
    assert hs.hexdigest() == ZIPSHA
    ZIP = zipfile.ZipFile(zp)
    m = 0
    for z in Z:
        short(z)
        for arm in (2, 3):
            m += other(arm, z)
        for arm in [0, 2, 3]:
            hside(z, arm)
    assert m == 7
    res = {}
    for k, (g, n, t, b) in sorted(stats.items()):
        res[k] = dict(records=g, cells=n, groups=t, max=b, arms=list(ARMS[k]), equal=(t, b) == ARMS[k])
        print(k, json.dumps(res[k]))
    assert set(res) == set(ARMS) and all(v['equal'] for v in res.values())
    # (d) K[14..16] of the (2,2) first calculation: 150 - 120 = 30 cells per z = b_L <= .30 (i = 0, 1)
    gap = sum(1 for i, j in product(range(10), range(15)) if BL[i + 1] <= 300)
    assert gap == 150 - 120 == 30
    # (e) meridian holes inside the a51radius box: K >= 1.165, .10 <= b_L <= .20
    assert len(MER) == 7 + 15, len(MER)
    for h in MER:
        assert h['K'][0] >= 1165 and h['K'][1] <= 1285 and 100 <= h['bL'][0] < h['bL'][1] <= 200, h
    g = grids()
    for k, v in g.items():
        print('grid', k, json.dumps(v))
    print(json.dumps(dict(assembly='a52audit.audit + tilings', raw_records=len(seen), meridian_supplements=m,
                          meridian_holes=len(MER), a51_slots=sum(h['slots'] for h in MER if h['src'].startswith('a51')), tilings=len(TILES), r22_gap_cells=gap, result='PASS')))
    for h in MER:
        print('meridian', json.dumps(h))


if __name__ == '__main__':
    main()
