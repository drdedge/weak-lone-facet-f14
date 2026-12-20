"""lf48d/cover48.py -- global coverage of the 4+8 first calculation against the reduced domain (S48g).

Stdlib only.  Run:  python3 -IB cover48.py PROOF_DATA_ZIP LF48_DIR [--neg]
Inputs: lf48's own regenerated record list (logs/first_records.tsv.gz: one line per accepted record
and corner, all with exact bound < 0) and, as JSON data only, the archive's meridian-hole lists
(a51_{arm}_{z}.json, second component).  Nothing from the archive is executed.

For each pivot pair, z band, L8 case and slope cell we form the union, over all accepted records,
of (long length band) x (long cotangent cell) x (short cotangent cell) and compare it with the
reduced domain of arms.tex:2033-2042 (README §5).  Short lengths are covered inside each record
(all 17 nodes, or from the start node of dom48 D12 for S3).
"""
import sys, json, gzip, zipfile
from fractions import Fraction as F
from collections import defaultdict

NEG = '--neg' in sys.argv
OK = []


def check(name, cond, info=''):
    OK.append((name, bool(cond)))
    print(('PASS ' if cond else 'FAIL ') + name + ('  ' + str(info) if info != '' else ''), flush=True)


K = [1000, 1001, 1002, 1004, 1006, 1009, 1013, 1018, 1025, 1035, 1050, 1070, 1095, 1125, 1165, 1215, 1285]
LONG43 = [100, 200, 300, 400, 500, 600, 700, 750, 800, 850, 895]
LONG44 = [-51, 0, 100, 200, 300, 400, 500, 550, 600, 700, 800, 850, 900, 1000, 1101]
LONG33 = [0, 100, 200, 300, 400, 500, 550, 600, 700, 800, 850, 900]
SHORT = [0, 100, 200, 300, 400, 450, 500, 550, 600, 700, 800, 900, 1000, 1100, 1200, 1334]
GRID50 = [-76, *range(0, 1301, 100), 1334]
ZB = [(0, 40), (40, 80), (80, 100)]
cells = lambda g: list(zip(g, g[1:]))

# reduced domain, arms.tex:2033-2042 (cotangents in 1e-3); z in [0,.10]; k in [1,1.285] both sides
PAIRS = {'L2S2': (LONG43, SHORT), 'L2S3': (LONG43, GRID50), 'L3S2': (LONG44, SHORT), 'L3S3': (LONG33, GRID50)}
PAPER = {'L2S2': ((100, 895), (0, 1334), 150), 'L2S3': ((100, 895), (-76, 1334), 150),
         'L3S2': ((-51, 1101), (0, 1334), 210), 'L3S3': ((0, 900), (-76, 1334), 165)}
# L8 cases (README §4): same side low/head/mid (v <= 2.25), main (2.25 <= v <= 18, 25 V cells), top (v >= 18);
# reversed rev0 (v <= 1), rev1 (1 <= v <= 3), rev2 (v >= 3).
CASES = {'L2S2': {'low': 31, 'main': 25, 'top': 1, 'rev0': 1, 'rev1': 1, 'rev2': 1},
         'L2S3': {'low': 31, 'main': 25, 'top': 1, 'rev0': 1, 'rev1': 1, 'rev2': 1},
         'L3S2': {'head': 1, 'mid': 1, 'main': 25, 'top': 1, 'rev0': 1, 'rev1': 1, 'rev2': 1},
         'L3S3': {'head': 1, 'mid': 1, 'main': 25, 'top': 1, 'rev0': 1, 'rev1': 1, 'rev2': 1}}
ZONE = {-5: 'low', -1: 'main', -2: 'head', -3: 'mid', -4: 'top', 0: 'rev0', 1: 'rev1', 2: 'rev2',
        2060: 'rev2', 2095: 'rev2', 2145: 'rev2', 2200: 'rev2'}


def parse(f):
    fam = f[0]; job = json.loads(f[1]); test = json.loads(f[2])
    lk = tuple(int(x) for x in f[3].strip('()').split(','))
    sk = tuple(int(x) for x in f[4].strip('()').split(','))
    z = lk[2]
    if fam in ('a44', 'a46', 'a47'):
        pair = 'L3S2' if fam == 'a47' else 'L2S2'
        case = {'a44': 'main', 'a46': 'low', 'a47': 'main'}[fam]
        l, r, i, j = test[:4]
    elif fam == 'a48':
        pair, case = 'L2S2', 'top'; l, r = test[:2]; i, j = 0, 1
    elif fam == 'a49':
        arm, l, r, zone = test[:4]
        pair = 'L2S2' if arm == 2 else 'L3S2'; case = ZONE[zone]; i, j = 0, 1
    elif fam == 'a51':
        arm, l, r, zone, loi, hii = test[:6]
        pair = 'L2S3' if arm == 2 else 'L3S3'; case = ZONE[zone]
        i, j = (loi, hii) if zone in (-1, -5) else (0, 1)
    else:
        raise ValueError(fam)
    return pair, z, case, (l, r), (i, j), (lk[0], lk[1]), (sk[0], sk[1]), lk[3], sk[3]


def main():
    zp, lf48 = sys.argv[1], sys.argv[2]
    # paper's table against the grids
    for p, (lg, sg) in PAIRS.items():
        (bl, bh), (sl, sh), n = PAPER[p]
        check(f'{p}: grids span the paper box b_L {bl/1000}..{bh/1000}, b_S {sl/1000}..{sh/1000}; {n} rectangles',
              lg[0] == bl and lg[-1] == bh and sg[0] == sl and sg[-1] == sh and (len(lg) - 1) * (len(sg) - 1) == n)
    # union of accepted records
    cov = defaultdict(list)          # (pair, zband, case, slope cell, long cell, short cell) -> [length bands]
    n = 0
    for line in gzip.open(lf48 + '/logs/first_records.tsv.gz', 'rt'):
        f = line.rstrip('\n').split('\t')
        pair, z, case, lr, ij, lc, sc, zl, zs = parse(f)
        assert zl == zs == {0: 40, 40: 80, 80: 100}[z]
        for s in range(*ij):
            cov[(pair, z, case, s, lc, sc)].append(lr)
        n += 1
    check('records read (8 corners each)', n == 561680, n)
    if NEG:   # drop every record of one A49.2 length band: coverage must fail
        for key in list(cov):
            if key[0] == 'L2S2' and key[2] == 'rev1':
                cov[key] = [b for b in cov[key] if b != (9, 12)]
    # meridian holes: L2S2, k_L >= K[14] = 1.165 and b_L <= .30 (z43radius, arms 2368-2372);
    # L2S3 holes listed by the archive (a51_2_z.json) and closed by a51radius (arms 2378-2389)
    ar = zipfile.ZipFile(zp); names = {m.split('/')[-1]: m for m in ar.namelist()}
    mer = set(); nent = 0
    for arm in (2, 3):
        for z, _ in ZB:
            rows, holes = json.loads(ar.read(names[f'a51_{arm}_{z}.json']))
            for (q, l, h, j, i, k), x, y in holes:
                nent += 1
                sc = [c for c in cells(GRID50) if c[0] == y][0]
                lc = [c for c in cells(LONG43) if c[0] == x][0]
                for s in range(i, k):
                    mer.add(('L2S3' if q == 2 else 'L3S3', z, ZONE[j], s, lc, sc, (l, h)))
    check('archive meridian holes: all L2S3, length band (14,16), b_L cell [.10,.20], b_S cells starting .1/.2/.3',
          all(m[0] == 'L2S3' and m[6] == (14, 16) and m[4] == (100, 200) and m[5][0] in (100, 200, 300) for m in mer),
          len(mer))
    check('archive meridian hole entries = 7 (arms.tex:2375 "the first calculation leaves seven trial boxes")', nent == 7, nent)
    # a51radius box (arms 2380-2385) contains every such hole
    d_hi = F(196117, 10 ** 6); a_hi = F(858370, 10 ** 6)
    check('a51radius box: cos(arccot .20) = .2/sqrt(1.04) <= .196117 and 1/1.165 <= .858370',
          F(2, 10) ** 2 / F(104, 100) <= d_hi ** 2 and F(1000, 1165) <= a_hi)
    # second-calculation meridian boxes (z44energy.md): (u_L, a_L) upper (.196117,.913243) for b_L <= .20,
    # k_L >= 1.095 and (.371391,.858370) for b_L <= .40, k_L >= 1.165: cos(arccot b) = b/sqrt(1+b^2), a = 1/k
    cosb = lambda b: b * b / (1 + b * b)   # squared
    check('second-calculation meridian boxes: cos(arccot .2)<=.196117, 1/1.095<=.913243, cos(arccot .4)<=.371391, 1/1.165<=.858370',
          cosb(F(2, 10)) <= F(196117, 10 ** 6) ** 2 and F(1000, 1095) <= F(913243, 10 ** 6)
          and cosb(F(4, 10)) <= F(371391, 10 ** 6) ** 2 and F(1000, 1165) <= F(858370, 10 ** 6))
    holes_used = defaultdict(int); bad = []
    for p, (lg, sg) in PAIRS.items():
        for z, _ in ZB:
            for case, ns in CASES[p].items():
                for s in range(ns):
                    for lc in cells(lg):
                        for sc in cells(sg):
                            bands = cov.get((p, z, case, s, lc, sc), [])
                            # length coverage: union of node intervals must be [0,16]
                            reach = 0
                            for a, b in sorted(bands):
                                if a <= reach: reach = max(reach, b)
                            if reach >= 16 and min((a for a, b in bands), default=99) == 0:
                                continue
                            # allowed holes
                            if p == 'L2S2' and lc[1] <= 300 and reach >= 14 and min(a for a, b in bands) == 0:
                                holes_used['z43radius'] += 1; continue
                            if (p, z, case, s, lc, sc, (14, 16)) in mer and reach >= 14:
                                holes_used['a51radius'] += 1; continue
                            bad.append((p, z, case, s, lc, sc, sorted(bands)))
    check('every (pair, z band, L8 case, slope cell, b_L cell, b_S cell) covered for k_L in [1,1.285] '
          'or a listed meridian hole', not bad, (len(bad), bad[:3]))
    print('meridian holes used:', dict(holes_used))
    # z43radius holes: exactly 2 b_L cells x 15 b_S x 3 z x (31+25+1+3) slope/zone cells
    check('z43radius holes = 2 x 15 x 3 x 60 = 5400 (k_L >= 1.165, b_L <= .30)', holes_used['z43radius'] == 5400,
          holes_used['z43radius'])
    nf = sum(1 for nm, c in OK if not c)
    print('SUMMARY', len(OK), 'checks', nf, 'failed')


if __name__ == '__main__':
    main()
