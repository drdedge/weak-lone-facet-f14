"""outer48: our exact replay of h43outer.verify on the 30 stored h43outer_ tail tables (L2, j = 7).

Re-typed by hand from tmp/h43outer.py verify() (read as text only).  It uses our own rational
re-typing of h43angular.Review from ang48.py (Review.mesh with cut = 0, Review.plane, enough,
integers); nothing from the archive is imported, executed or compiled.

For each key (b_L cell of BL, z band, long = 1) with its stored plans:
  - the head rows on HEAD (or the special grid for key 850,895,80,100) are certified by mesh(7);
  - the low entry at v = -.65 is >= the chart's lower bound lo;
  - the mid rows on MID (1.05 .. 2.25) are certified by mesh(7);
  - the top row at v = 18 is <= the plane bound fn(18) on the TOP plan (18, 34);
  - the slope claim is <= fn(1, der=True) and min(slope) >= 2.030000;
  - min over mid + top rows of (row - ref) > 10 (in 1e-6), ref = the chart's reference intercepts.
With --l3 the same is done for the 42 h44outer_ tables (L3, j = 6, LONG44 x 3 z bands) with our
re-typing of h44angular.Review44 (review44.py): the mid grid is MID[2:] and the head grid gains
1.15, 1.25 when b_L > .9; the poles are compared with the h44_ charts; min(slope) >= 2.026295.

usage: outer48.py ZIP OUT.jsonl [--l3] [--neg]
  --neg on key (800,850,0,40,1): one mid claim raised, the top claim raised, the slope raised,
        the low entry raised (each by 3% of its value); each must FAIL.
"""
import sys, os, json, time, hashlib, zipfile
from fractions import Fraction as R
from itertools import pairwise

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ang48 as A      # noqa: E402
import review44        # noqa: E402

HEAD = [-650, -350, -180, -60, 30, 110, 180, 250, 320, 390, 460, 530, 600, 670, 740, 810, 880, 950, 1000, 1050]
MID = list(range(1050, 2251, 100))
TOP = (18000, 34000)
LONG = [100, 200, 300, 400, 500, 600, 700, 750, 800, 850, 895]
Z = [0, 40, 80, 100]


L3 = '--l3' in sys.argv
LONG44 = [-51, 0, 100, 200, 300, 400, 500, 550, 600, 700, 800, 850, 900, 1000, 1101]


def grids(key):
    if L3:
        if key[1] > 900:
            return HEAD + [1150, 1250], MID[2:]
        return HEAD, MID
    if tuple(key) == (850, 895, 80, 100, 1):
        return HEAD[:-1] + [1100], [1100] + MID[1:]
    return HEAD, MID


def verify(r, plans):
    key = r['key']
    assert A.integers(r) and key[-1] == 1
    source = dict(key=key, pole=r['pole'])
    name = ('h44_' if L3 else 'a43_') + '_'.join(map(str, key)) + '.json'
    try:
        info = A.ZIP.getinfo('tmp/' + name)
        if info.file_size:
            assert source['pole'] == A.rd(name)['pole']
            same_pole = True
        else:
            same_pole = None
    except KeyError:
        same_pole = None
    c = review44.Review44(source, plans) if L3 else A.Review(source, plans)
    j = 6 if L3 else 7

    def mesh(rows, grid):
        assert all(w == -1000 * v for (h, w), v in zip(rows, grid, strict=True))
        c.mesh(j, grid, [[h for h, w in rows]], cut=0)
    headgrid, midgrid = grids(key)
    assert headgrid[-1] == midgrid[0] and midgrid[-1] == A.V[0] and TOP[0] == A.V[-1]
    mesh(r['head'][:-1], headgrid)
    h, w = r['head'][-1]
    assert w == -1000 * HEAD[0] and A.enough(h, [c.lo] * 4)
    mesh(r['mid'], midgrid)
    fn, _ = c.plane(j, *TOP)
    u, w = r['top']
    assert w == -1000 * TOP[0] and A.enough(u, fn(R(18)))
    assert A.enough(r['slope'], fn(1, True))
    assert min(r['slope']) >= (2026295 if L3 else 2030000)
    gap = min(y - z for h, w in r['mid'] + [r['top']] for y, z in zip(h, c.ref, strict=True))
    assert gap > 10
    return gap, min(r['slope']), same_pole, list(c.cnt[:3])


def main():
    zp, outp, *opts = sys.argv[1:]
    hs = hashlib.sha256()
    with open(zp, 'rb') as fh:
        for blk in iter(lambda: fh.read(1 << 24), b''):
            hs.update(blk)
    assert hs.hexdigest() == A.ZIPSHA
    A.ZIP = zipfile.ZipFile(zp)
    out = open(outp, 'a')

    def emit(d):
        out.write(json.dumps(d) + '\n')
        out.flush()
        print(json.dumps(d), flush=True)
    t0 = time.time()

    def load(key):
        stem = ('h44outer_' if L3 else 'h43outer_') + '_'.join(map(str, key))
        r = A.rd(stem + '.json')
        assert list(key) == r['key']
        return r, A.rd(stem + '.plans.json')
    if '--neg' in opts:
        key = [800, 850, 0, 40, 1]

        def up(v):
            return [x + max(1, abs(x) * 3 // 100) for x in v]
        tests = []
        for name in ('mid', 'top', 'slope', 'low'):
            r, p = load(key)
            r = json.loads(json.dumps(r))
            if name == 'mid':
                r['mid'][5][0] = up(r['mid'][5][0])
            elif name == 'top':
                r['top'][0] = up(r['top'][0])
            elif name == 'slope':
                r['slope'] = up(r['slope'])
            else:
                r['head'][-1][0] = up(r['head'][-1][0])
            tests.append((name, r, p))
        for name, r, p in tests:
            try:
                verify(r, p)
                res = 'PASS (control did not fail!)'
            except (AssertionError, KeyError, ValueError) as e:
                res = 'FAIL ' + type(e).__name__
            emit(dict(neg=name + ' +3%', key=key, result=res))
        return
    worst_gap, worst_slope, n = None, None, 0
    for z, zt in pairwise(Z):
        for l, r in pairwise(LONG44 if L3 else LONG):
            key = [l, r, z, zt, 1]
            rec, plans = load(key)
            gap, slope, same, cnt = verify(rec, plans)
            n += 1
            worst_gap = gap if worst_gap is None else min(worst_gap, gap)
            worst_slope = slope if worst_slope is None else min(worst_slope, slope)
            emit(dict(key=key, gap=gap, min_slope=slope, pole_equals_chart=same, intervals=cnt[0], ok=True,
                      sec=round(time.time() - t0, 1)))
    emit(dict(summary='h44outer.verify' if L3 else 'h43outer.verify', tables=n, min_gap=worst_gap, min_slope=worst_slope, ok=True,
              sec=round(time.time() - t0, 1)))


if __name__ == '__main__':
    main()
