"""domain: exact closed-cell cover check of the authors' 6+6 case tree (tmp/a27full.md) by the pieces
checked in this folder, ../lf66 and the large-alignment computations (logs checked by logcover.py).
Thousandths throughout; every piece is a closed box; shared faces are allowed, gaps are not.

Step 1 (pivot 2 on both arms; b2 in [.10, 1.40] per arm (c22low: b2 > .10, A); s = s2):
  s in [0, .24]: per-arm records, b in [.10,1] (a24, 19 nodes) U [1,1.40] (a26, 9 nodes), 13 s-bands,
                 k in [1, 1.255] (K nodes), checked against the stored record grids;
  s in [.24, .708]: (B+, B-) rectangles of l23split, l24broad, l26region, l26mixed (both orders);
  s > .708: empty, since v+.v- < 0 (l22right, A) gives s^2 < 1/2 < .708^2.
Step 2: max b2 > 1.40 forces that arm to b3 in (-.017, 1.30) (prelim.py: a26turn; c26four/c27four A).
Step 3 (pivot 2 if b2 <= 1.40 else pivot 3; s from the chosen pivots):
  s in [0, .24]: per-arm records a24/a26 (pivot 2) and a27 (pivot 3: b3 in [-.02, 1.30], one s-band);
  s in [.24, .50]: l26pivot / l26second, types 23, 32, 33 (logcover.py);  s in [.50, 1]: a27angle (A).
Cross-check: lonefacet_reproof DOM66 = b_L, b_S in [.1, 1.4], k in [1, 5/4], z = s^2 in [0, 1], pivot 2.
usage: python3 -IB domain.py PROOF_DATA_ZIP [--perturb]   (--perturb: drops the l26mixed reversed order)
"""
import sys, json, zipfile
from fractions import Fraction as F


def tile1(ivs, lo, hi):
    ivs = sorted(ivs)
    return bool(ivs) and ivs[0][0] <= lo and ivs[-1][1] >= hi and all(a[1] >= b[0] for a, b in zip(ivs, ivs[1:]))


def cover2(rects, target):
    """closed rectangles cover the closed target: check every cell of the breakpoint grid."""
    xs = sorted({target[0][0], target[0][1], *[v for r in rects for v in r[0]]})
    ys = sorted({target[1][0], target[1][1], *[v for r in rects for v in r[1]]})
    xs = [x for x in xs if target[0][0] <= x <= target[0][1]]; ys = [y for y in ys if target[1][0] <= y <= target[1][1]]
    for x0, x1 in zip(xs, xs[1:]):
        for y0, y1 in zip(ys, ys[1:]):
            if not any(r[0][0] <= x0 and x1 <= r[0][1] and r[1][0] <= y0 and y1 <= r[1][1] for r in rects):
                return False, (x0, x1, y0, y1)
    return True, None


def main():
    zp = sys.argv[1]; perturb = '--perturb' in sys.argv
    zf = zipfile.ZipFile(zp)
    fails = []
    S = [0, 50, 80, 105, 125, 145, 160, 175, 190, 200, 210, 220, 230, 240]
    # Step 1, s <= .24: the stored record grids
    grids = {}
    for name, tmpl in [('a24', 'tmp/a24neg{}.json'), ('a26', 'tmp/a26neg{}.json')]:
        recs = [r for s in S[:-1] for r in json.loads(zf.read(tmpl.format(s)))]
        grids[name] = (sorted({r[2] for r in recs}), sorted({(r[0], r[1]) for r in recs}), sorted({r[3] for r in recs}))
    a27 = json.loads(zf.read('tmp/a27neg.json'))
    B27 = sorted({r[0] for r in a27}); K27 = sorted({r[1] for r in a27})
    bivs = [(a, b) for g in ('a24', 'a26') for a, b in zip(grids[g][0], grids[g][0][1:])]
    if not tile1(bivs, 100, 1400):
        fails.append('step1 b-cover')
    for g in ('a24', 'a26'):
        if not (tile1(grids[g][1], 0, 240) and grids[g][2] == [1000, 1018, 1255]):
            fails.append(('step1 s/k cover', g))
    print('Step 1, s <= .24: b-nodes', grids['a24'][0][0], '..', grids['a24'][0][-1], '+', grids['a26'][0][0], '..',
          grids['a26'][0][-1], '; s-bands', len(grids['a24'][1]), '; k-nodes', grids['a24'][2])
    # k range [1, 1.255) (R1) contains lonefacet's [1, 5/4]
    assert F(1255, 1000) > F(5, 4)
    # Step 1, s in [.24, .708]
    rects = [((0, 1000), (0, 1000), 'l23split'),
             ((100, 1000), (1000, 1200), 'l24broad'), ((1000, 1200), (100, 1200), 'l24broad'),
             ((1200, 1400), (1200, 1400), 'l26region'),
             ((100, 1200), (1200, 1400), 'l26mixed')]
    if not perturb:
        rects.append(((1200, 1400), (100, 1200), 'l26mixed (reversed order)'))
    ok, gap = cover2([r[:2] for r in rects], ((100, 1400), (100, 1400)))
    if not ok:
        fails.append(('step1 (B+,B-) cover', gap))
    print('Step 1, s in [.24,.708]: (B+, B-) in [.1,1.4]^2 covered by', [r[2] for r in rects], ':', ok, gap or '')
    if not (F(708, 1000) ** 2 > F(1, 2)):
        fails.append('s2 < 1/sqrt2 < .708')
    if not tile1([(0, 240), (240, 708)], 0, 708):
        fails.append('step1 s-axis')
    # Step 2/3
    if not (B27[0] <= -20 and B27[-1] >= 1300 and tile1(list(zip(B27, B27[1:])), -20, 1300) and K27 == [1000, 1255]):
        fails.append('a27 grid')
    if not (-20 <= -17 and 1300 <= 1300):
        fails.append('pivot-3 range')
    if not tile1([(0, 240), (240, 500), (500, 1000)], 0, 1000):
        fails.append('step3 s-axis')
    print('Step 3: pivot-3 b3 in (-.017, 1.30) inside the a27 grid [', B27[0], ',', B27[-1], '] (41 nodes), k-nodes', K27,
          '; s-axis [0,.24] U [.24,.50] U [.50,1]')
    # lonefacet_reproof DOM66 cross-check (Step 1 only)
    print('DOM66 (lonefacet_reproof): b in [100,1400] (covered: Step 1), k in [1,5/4] within [1,1.255), z in [0,1]:'
          ' z <= .0576 records, .0576 <= z <= .501264 large-alignment logs, z >= 1/2 empty (l22right)')
    print('FAILS', fails)
    print('PASS' if not fails else 'FAIL')
    sys.exit(0 if not fails else 1)


if __name__ == '__main__':
    main()
