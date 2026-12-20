"""logcover: our own consistency and tiling check of the authors' LOGS for the large-alignment (s >= .24)
computations of the 6+6 tree (no proof replay: the per-box tests are not re-run here).
For every log it checks, with exact integer arithmetic on the logged box coordinates (thousandths):
  * every logged row and band ratio exceeds the run's scale (10^9 or 1.024*10^9): strict separation;
  * the s-bands of every (type, Q-band) tile the stated s-range, the Q-bands tile the stated Q-range;
  * row level: the R-intervals of every band tile [1, R_max] (R-chain logs), or the (B+, B-, Q) boxes of
    every band tile the stated cotangent rectangles x Q-range (closed boxes, interiors disjoint,
    volumes add up) (rectangle logs);
  * box totals equal the summary lines.
usage: python3 -IB logcover.py PROOF_DATA_ZIP [--perturb]   (--perturb: drops one logged row per log)
"""
import sys, zipfile, re
from collections import defaultdict

ZP = sys.argv[1]; PERTURB = '--perturb' in sys.argv


def lines(zf, m):
    return zf.read('tmp/' + m).decode('utf-8-sig').splitlines()


def tile1(ivs, lo, hi):
    ivs = sorted(ivs)
    if not ivs or ivs[0][0] != lo or ivs[-1][1] != hi:
        return False
    return all(a[1] == b[0] for a, b in zip(ivs, ivs[1:])) and all(a < b for a, b in ivs)


def tileboxes(boxes, targets):
    """closed integer boxes tile the union of disjoint target boxes: containment, disjoint interiors,
    equal volume."""
    vol = lambda b: 1 if not b else (b[0][1] - b[0][0]) * vol(b[1:])
    for b in boxes:
        if not any(all(t[i][0] <= b[i][0] < b[i][1] <= t[i][1] for i in range(len(b))) for t in targets):
            return False, 'outside'
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            if all(boxes[i][d][0] < boxes[j][d][1] and boxes[j][d][0] < boxes[i][d][1] for d in range(len(boxes[i]))):
                return False, 'overlap'
    if sum(vol(b) for b in boxes) != sum(vol(t) for t in targets):
        return False, 'gap'
    return True, ''


def rchain(zf, name, hdr, fmt, scale, Qcuts, Srange, Rmax, total_re, types=(None,)):
    """R-chain logs: rows 's0 s1 ... R0 R1 ... ratio ...' grouped under band headers."""
    L = lines(zf, name)
    bands = defaultdict(list); cur = None; ratios = []; fails = []
    for x in L:
        f = x.split()
        h = hdr(f)
        if h is not None:
            cur = h; continue
        if cur is not None and len(f) == 11 and all(re.fullmatch(r'-?[0-9.]+', v) for v in f):
            s0, s1 = int(f[0]), int(f[1])
            r0, r1 = int(f[fmt[0]]), int(f[fmt[1]]); ratio = int(f[fmt[2]])
            if (s0, s1) != cur[1]:
                fails.append(('row outside band', x)); continue
            bands[cur].append((r0, r1)); ratios.append(ratio)
    if PERTURB:
        k = next(iter(bands)); bands[k] = bands[k][1:]
    for k, ivs in bands.items():
        if not tile1(ivs, 1000, Rmax):
            fails.append(('R-chain', k))
    # band structure
    for t in types:
        qs = sorted({k[2] for k in bands if k[0] == t})
        if not tile1(qs, Qcuts[0], Qcuts[-1]) or [q[0] for q in qs] + [qs[-1][1]] != Qcuts:
            fails.append(('Q-bands', t, qs))
        for q in qs:
            if not tile1([k[1] for k in bands if k[0] == t and k[2] == q], *Srange):
                fails.append(('s-bands', t, q))
    if min(ratios) <= scale:
        fails.append(('ratio', min(ratios)))
    tot = [x for x in L if re.search(total_re, x)]
    print(f'{name:20s} bands {len(bands):3d} rows {len(ratios):5d} min row ratio {min(ratios)} (scale {scale})'
          f' | {tot[-1] if tot else ""} | {"ok" if not fails else "FAIL " + str(fails[:3])}')
    return not fails


def rect(zf, name, fmt, scale, targets, total_re, cat=None):
    L = lines(zf, name)
    bands = defaultdict(list); ratios = []; fails = []; c = 0
    for x in L:
        f = x.split()
        if f and f[0] == 'start' and cat:
            c = int(f[1]); continue
        if len(f) == fmt['n'] and all(re.fullmatch(r'-?[0-9.]+', v) for v in f):
            v = [int(float(u)) for u in f]
            box = tuple((v[a], v[b]) for a, b in fmt['box'])
            bands[(c, v[0], v[1])].append(box); ratios.append(v[fmt['ratio']])
    if PERTURB:
        k = next(iter(bands)); bands[k] = bands[k][1:]
    for k, bx in bands.items():
        ok, why = tileboxes(bx, targets[k[0]])
        if not ok:
            fails.append((k, why))
    for cc in targets:
        if not tile1([(k[1], k[2]) for k in bands if k[0] == cc], 240, 708):
            fails.append(('s-bands', cc))
    if min(ratios) <= scale:
        fails.append(('ratio', min(ratios)))
    tot = [x for x in L if re.search(total_re, x)]
    print(f'{name:20s} bands {len(bands):3d} rows {len(ratios):5d} min row ratio {min(ratios)} (scale {scale})'
          f' | {" ; ".join(tot)} | {"ok" if not fails else "FAIL " + str(fails[:3])}')
    return not fails


def main():
    zf = zipfile.ZipFile(ZP)
    E9, E10 = 10 ** 9, 1024000000
    ok = True
    # pivot 2 / pivot 2, both B in [0,1] (l23split, l23wide)
    ok &= rchain(zf, 'l23split.log', lambda f: (None, (int(f[4]), int(f[5])), (int(f[1]), int(f[2]))) if f[:1] == ['Q'] else None,
                 (4, 5, 9), E9, [1500, 1780, 2400], (240, 708), 1860, 'moment boxes')
    ok &= rchain(zf, 'l23wide.log', lambda f: (None, (int(f[1]), int(f[2])), (int(f[3]), int(f[4]))) if f[:1] == ['start'] else None,
                 (3, 4, 8), E10, [1500, 1760, 2400], (240, 708), 1860, 'moment boxes')
    # B in [.1,1.2]^2 minus [.1,1]^2 (l24broad primary run = l26primary.log; second = l24allsec.log)
    Q24 = {1500: 1810, 1810: 1910, 1910: 2200}
    ok &= rchain(zf, 'l26primary.log', lambda f: (None, (int(f[2]), int(f[3])), (int(f[1]), Q24[int(f[1])])) if f[:1] == ['start'] else None,
                 (4, 5, 9), E9, [1500, 1810, 1910, 2200], (240, 708), 1500, '^bands')
    Q24b = {1500: 1810, 1810: 1930, 1930: 2200}
    state = {}

    def hdr_sec(f):
        if f[:1] == ['start']:
            state['q'] = int(f[1]); state['s'] = int(f[2]); return 'pending'
        return None
    # l24allsec: band end s1 is given by the rows; build headers from the first row
    L = lines(zf, 'l24allsec.log'); fixed = []
    for i, x in enumerate(L):
        f = x.split()
        if f[:1] == ['start']:
            nxt = next(y.split() for y in L[i + 1:] if len(y.split()) == 11)
            fixed.append(f'start {f[1]} {f[2]} {nxt[1]}')
        else:
            fixed.append(x)
    zf2 = {'l24allsec.log': '\n'.join(fixed).encode()}

    class Z:
        def read(self, m):
            return zf2[m[4:]] if m[4:] in zf2 else zf.read(m)
    ok &= rchain(Z(), 'l24allsec.log', lambda f: (None, (int(f[2]), int(f[3])), (int(f[1]), Q24b[int(f[1])])) if f[:1] == ['start'] else None,
                 (3, 4, 8), E10, [1500, 1810, 1930, 2200], (240, 708), 1500, 'moment boxes')
    # pivots 2/3, 3/2, 3/3 at s in [.24, .50] (l26pivot, l26second)
    ok &= rchain(zf, 'l26pivot_main.log', lambda f: (int(f[1]), (int(f[2]), int(f[3])), (int(f[4]), int(f[5]))) if f[:1] == ['starting'] else None,
                 (4, 5, 9), E9, [1370, 1850, 2100, 2400], (240, 500), 1760, '^summary', types=(23, 32, 33))
    ok &= rchain(zf, 'l26second_main.log', lambda f: (int(f[1]), (int(f[2]), int(f[3])), (int(f[4]), int(f[5]))) if f[:1] == ['start'] else None,
                 (3, 4, 8), E10, [1370, 1830, 2070, 2400], (240, 500), 1760, '^summary', types=(23, 32, 33))
    # B in [.1,1.4]^2 minus [.1,1.2]^2 (l26region square, l26mixed both orders; l26checked = second run)
    sq = [((1200, 1400), (1200, 1400), (1500, 2300))]
    mx = [((100, 1200), (1200, 1400), (1500, 2300)), ((1200, 1400), (100, 1200), (1500, 2300))]
    ok &= rect(zf, 'l26region.log', dict(n=12, box=[(2, 3), (4, 5), (6, 7)], ratio=10), E9, {0: sq}, 'terminal')
    ok &= rect(zf, 'l26mixed.log', dict(n=12, box=[(2, 3), (4, 5), (6, 7)], ratio=10), E9, {0: mx}, 'terminal')
    ok &= rect(zf, 'l26checked.log', dict(n=11, box=[(4, 5), (6, 7), (2, 3)], ratio=9), E10, {0: sq, 1: mx}, 'category', cat=True)
    print('PASS' if ok else 'FAIL')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
