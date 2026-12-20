"""summ48b: fold the run48b logs into the a52audit.hrow totals and check coverage at set level.

usage: summ48b.py ZIP RUNDIR
For every H ledger file: every stage of our replay is equal to the stored record and the whole
file is equal (so the coverage identities below, evaluated on the stored ledgers, hold for our
records too).  Then a re-typed a52audit.hrow / hside (tmp/a52audit.py:73-115) is run, the
per-label totals [records, cells, stops, max] are compared with arms.tex Table a:48scores, and
the worst exact bound over all accepted records is reported.
"""
import sys, os, json, zipfile, glob, hashlib
from itertools import product, pairwise
from collections import defaultdict

ZIPSHA = '1896f8d1297a7f9015bc83645c7ec4a53804e984c1e7ac671449244955dd063d'
ARMS = {'H32.head': (7659858, -1), 'H32.mid': (11229996, -1), 'H32.high': (7744452, -9),
        'H32.rev': (16270120, -5), 'H23': (27200968, -75), 'H33': (29755440, -814693)}   # arms.tex:2352-2357
ZIP = None


NEG = []


def rd(name):
    d = json.loads(ZIP.read('tmp/' + name))
    if 'drop' in NEG and name == 'h44sweep_0_0_12.json':
        d[0] = d[0][:-1]                  # negative control: one accepted stage removed
    if 'cell' in NEG and name == 'h44twin_40_0.json':
        rec = d[0][0]                        # negative control: one cell of the first record is left
        rec[8] -= 1                          # uncertified (count one less, cell (0, 0) in its residual
        rec[12] = [[0, 0]]                   # list) and no later record covers it
    return d


stats = defaultdict(lambda: [0, 0, 0, -10 ** 18])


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


SEEN = set()
CELLS = defaultdict(int)        # label -> number of (key, cell) pairs covered by an accepted record
MERID = []                      # H23 cells whose K[14..16] part is left to the meridian test (a51radius)


def hrow(z, lab, files, expected, n):
    pending = {}
    for file, top in files:
        SEEN.add(file)
        a = rd(file)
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
                CELLS[lab] += count
        if not top and left:
            [(l, r, i, j, cells)] = left
            assert (l, r) == (12, 16) and i == j and i in (-2, -3, -5)
            assert pending[l, r, i, j] == set(map(tuple, cells)) and all(x == 0 for x, y in cells)
            SEEN.add('h44finish.json')
            [row] = [w for tag, w in rd('h44finish.json') if tag == [z, i, cells]]
            assert row[:5] == [z, 12, 14, i, j] and row[7] == row[8] == len(cells) and not row[-1]
            add(lab, [row[8], row[10][0], row[11]])
            CELLS[lab] += row[8]
            MERID.append([z, i, cells])
            pending[l, r, i, j] = set()
    assert set(pending) == expected and not any(pending.values()), (z, lab, expected - set(pending))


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


def main():
    global ZIP
    zp, rundir = sys.argv[1:3]
    NEG.extend(a[6:] for a in sys.argv[3:] if a.startswith('--neg-'))
    hs = hashlib.sha256()
    with open(zp, 'rb') as fh:
        for blk in iter(lambda: fh.read(1 << 24), b''):
            hs.update(blk)
    assert hs.hexdigest() == ZIPSHA
    ZIP = zipfile.ZipFile(zp)
    # 1. our replay: every stage and every file equal
    files = {}
    worst = None
    nstage = ncorner = nonneg = 0
    for p in sorted(glob.glob(os.path.join(rundir, '*.jsonl'))):
        for line in open(p):
            d = json.loads(line)
            if 'summary' in d:
                assert d['summary'] not in files
                files[d['summary']] = d
                continue
            nstage += 1
            assert d['equal'], (p, d['stage'])
            ncorner += d['corners']
            nonneg += d['nonneg']
            if d['exact_max'] is not None and (worst is None or d['exact_max'] > worst[0]):
                worst = (d['exact_max'], d['file'], d['stage'], d['worst'])
    want = ([f'h44sweep_{z}_{l}_{r}.json' for z in (0, 40, 80) for l, r in [(0, 12), (12, 16)]] +
            [f'h44outside_{z}_{j}.json' for z in (0, 40, 80) for j in (2, 3)] +
            [f'h44vertical_{z}.json' for z in (0, 40, 80)] +
            [f'h44reverse_{z}_{j}.json' for z in (0, 40, 80) for j in range(3)] +
            [f'h44{s}_{z}_{j}.json' for s in ('duet', 'twin') for z in (0, 40, 80) for j in range(7)] + ['h44finish.json'])
    missing = [f for f in want if f not in files]
    bad = [f for f in want if f in files and not (files[f].get('equal') and files[f].get('stage_diffs') == 0)]
    print(json.dumps(dict(files=len(want), replayed=len(files), missing=missing, not_equal=bad,
                          stages=nstage, corners=ncorner, exact_nonneg=nonneg,
                          worst_exact=worst[0], worst_exact_float=worst[0] / 2 ** 40, worst_at=worst[1:])))
    assert not missing and not bad and nonneg == 0 and worst[0] < 0
    # 2. a52audit.hrow / hside on the (equal) ledgers
    for z in (0, 40, 80):
        for arm in (0, 2, 3):
            hside(z, arm)
    out = {}
    for lab in ARMS:
        rec, n, t, b = stats[lab]
        out[lab] = dict(records=rec, cells=n, stops=t, max=b, arms_stops=ARMS[lab][0], arms_max=ARMS[lab][1],
                        equal=(t, b) == ARMS[lab])
        print(lab, json.dumps(out[lab]))
    assert all(v['equal'] for v in out.values())
    assert SEEN == set(want), sorted(set(want) ^ SEEN)
    print(json.dumps(dict(coverage='a52audit.hrow', files=len(SEEN), stops_total=sum(v['stops'] for v in out.values()),
                          meridian_left=dict(cells=sum(len(c) for z, i, c in MERID), groups=MERID), result='PASS')))


if __name__ == '__main__':
    main()
