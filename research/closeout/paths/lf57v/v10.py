"""V10: relief (sign-assignment) rules, replayed exactly from the archive tables with our own code.

Rule (s40domain.md:106, h41mdomain.md:68-74, re-derived in README section V10).  A row entry h (a lower
bound of a facet intercept, millionths) may be given the "unassigned" deduction only if it cannot be the
reference pivot row: h > H + 3 where H is the reference upper bound of the pivot (pole[c][2]) at the same
angular corner c.  Node flags open the rule on the two adjacent slope segments, so both ends of every
segment with an enabled end must clear H + 3 for every predecessor row.  The margin 3 also covers the
rounding when rows are multiplied back by a length k in K (floor for the row, ceil for the reference):
floor(h k/1000) - ceil(H k/1000) > 0 for all k.

Checks:
  L2 a40t (58): every group (X = early/f, Y = late/g, and on long tables T = the 15 terminal body cells,
      all flagged) -- the z40flags rule; plus the a39d/a40t shared-field equality (id, bud, pole, base,
      early, f, fixed, x, y).
  L2 i = 14 relief (lib57.t_for): body[14] entries capped at 3.8e7 stay > H + 3.
  L3 h40m (46): the h41control.signs rule -- flagged early/late nodes with both neighbours, all 15
      body cells (cell 14 capped at 3.8e7), the head rows with slope <= -.7 (exactly -.7, -.8, -.9),
      and the top row; then k * least >= 4000 for all k, and the per-k rounding test.
  L3 h40high (20): flagged early/late nodes with neighbours and the L7 assigned rows (+ rounding).
Negative controls (--neg): (a) the smallest-margin entry of each family is set to H + 3 (a tie) -> must
  fail (strictness); (b) the i = 14 cap is set to min(H) + 3 -> must fail.
usage: python3 -IB v10.py ZIP [--neg]
"""
import sys, os, json
from itertools import pairwise
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ang as A

K = (1000, 1001, 1002, 1004, 1006, 1009, 1013, 1018, 1025, 1035, 1050, 1070, 1095, 1125, 1165, 1215, 1285)
V = (900, 1250, 1560, 1750, 1900, 2050, 2180, 2310, 2450, 2610, 2850, 3300, 4200, 6200, 9800, 14286)
A2 = [100, 175, 250, 325, 400, 450, 500, 550, 600, 650, 700, 750, 800]
B2 = [80, 180, 280, 355, 430, 480, 530, 580, 630, 680, 730, 805, 880, 980, 1080, 1180, 1280, 1334]
A3 = [-140, -80, -20, 40, 90, 130, 170, 200, 230, 260, 290, 320, 350, 380, 410, 440, 480, 520, 560, 600, 650, 700, 750, 800]
T3 = [800, 850, 900, 1000, 1100, 1200, 1300, 1400, 1500, 1600, 1700]
CAP = 38000000


class Fail(Exception):
    pass


class Margin:
    def __init__(self, neg=None):
        self.n = 0
        self.least = None
        self.neg = neg          # (target ctx) -> force a tie there

    def test(self, h, H, ctx):
        if self.neg is not None and ctx == self.neg:
            h = H + 3
        if type(h) is not int or type(H) is not int:
            raise Fail(('non-int', ctx))
        if not h > H + 3:
            raise Fail(('margin', ctx, h, H))
        d = min(h * k // 1000 - (H * k + 999) // 1000 for k in K)
        if not d > 0:
            raise Fail(('rounding', ctx, h, H, d))
        self.n += 1
        if self.least is None or h - H < self.least[0]:
            self.least = (h - H, ctx)


def segments(flags, rows, H, M, tag):
    """both ends of every segment with an enabled end, all predecessor rows, all corners."""
    for row in rows:
        if len(row) != len(flags):
            raise Fail(('row length', tag))
    for i, (a, b) in enumerate(pairwise(flags)):
        if a not in (0, 1) or b not in (0, 1):
            raise Fail(('flag value', tag))
        if a == b == 0:
            continue
        for side in (0, 1):
            for p, row in enumerate(rows):
                for c in range(4):
                    M.test(row[i + side][c], H[c], (tag, i + side, p, c))


def keys_L2():
    out = []
    for z in (0, 40):
        for l, r in pairwise(B2):
            out.append((l, r, z, z + 40, 0))
        for l, r in pairwise(A2):
            out.append((l, r, z, z + 40, 1))
    return out


def L2(ar, M, Mc, cap):
    n = 0
    for key in keys_L2():
        s = '_'.join(map(str, key)) + '.json'
        x = ar.json('a40t_' + s)
        y = ar.json('a39d_' + s)[0]
        if x['id'] != list(key):
            raise Fail(('id', key))
        for name in ('id', 'bud', 'pole', 'base', 'early', 'f', 'fixed', 'x', 'y'):
            if x[name] != y[name]:
                raise Fail(('shared field', key, name))
        H = [p[2] for p in x['pole']]
        segments(x['f'], [x['early']], H, M, ('a40t', s, 'X'))
        segments(x['g'], x['late'], H, M, ('a40t', s, 'Y'))
        if key[-1]:
            body = x['term']['body']
            if len(body) != 15:
                raise Fail('body')
            for (lo, hi), cell in zip(pairwise(V), body, strict=True):
                segments([1, 1], cell, H, M, ('a40t', s, f'T{lo}'))
            for p, pair in enumerate(body[14]):
                for side, r in enumerate(pair):
                    for c in range(4):
                        Mc.test(min(r[c], cap), H[c], ('a40t', s, 'cap14', p, side, c))
        n += 1
    return n


def L3m(ar, M, Mc, cap):
    n = 0
    for z in (0, 40):
        for l, r in pairwise(A3):
            s = f'h40m_{l}_{r}_{z}_{z + 40}_1.json'
            t = ar.json(s)
            if t['id'] != [l, r, z, z + 40, 1] or len(t['x']) != 27 or len(t['y']) != 36:
                raise Fail(('shape', s))
            H = [p[2] for p in t['pole']]
            if not (len(H) == 4 and min(H) > 0):
                raise Fail('ref')
            # flagged nodes with both neighbours (h41control.signs: rows[max(0,i-1):i+2])
            for grid, mask, table in (('x', 'f', [t['early']]), ('y', 'g', t['late'])):
                for i, tag in enumerate(t[mask]):
                    if tag not in (0, 1):
                        raise Fail('tag')
                    if tag:
                        for p, row in enumerate(table):
                            for q in range(max(0, i - 1), min(len(row), i + 2)):
                                for c in range(4):
                                    M.test(row[q][c], H[c], (s, mask, i, p, q, c))
            T = t['term']
            if len(T['body']) != 15 or min(T['slope']) <= 2140000:
                raise Fail('term')
            for i, cell in enumerate(T['body']):
                if len(cell) != 36:
                    raise Fail('cell')
                for p, pair in enumerate(cell):
                    for side, row in enumerate(pair):
                        for c in range(4):
                            if i == 14:
                                Mc.test(min(row[c], cap), H[c], (s, 'cap14', p, side, c))
                            else:
                                M.test(row[c], H[c], (s, 'body', i, p, side, c))
            hv = [v for h, v in T['head'] if v <= -700000]
            if hv != [-700000, -800000, -900000]:
                raise Fail(('head rows', s, hv))
            for h, v in T['head']:
                if v <= -700000:
                    for c in range(4):
                        M.test(h[c], H[c], (s, 'head', v, c))
            for c in range(4):
                M.test(T['top'][c], H[c], (s, 'top', c))
            n += 1
    return n


def L3h(ar, M):
    n = 0
    for z in (0, 40):
        for l, r in pairwise(T3):
            s = f'h40high_{l}_{z}.json'
            t = ar.json(s)
            H = [p[2] for p in t['pole']]
            for grid, mask, table in (('x', 'f', [t['early']]), ('y', 'g', t['late'])):
                for i, tag in enumerate(t[mask]):
                    if tag:
                        for p, row in enumerate(table):
                            for q in range(max(0, i - 1), min(len(row), i + 2)):
                                for c in range(4):
                                    M.test(row[q][c], H[c], (s, mask, i, p, q, c))
            for w in t['term']['rows']:
                for c in range(4):
                    M.test(w[c], H[c], (s, 'L7', c))
            n += 1
    return n


def main():
    ar = A.Arch(sys.argv[1])
    neg = '--neg' in sys.argv
    if not neg:
        out = {}
        for fam, f in (('L2 a40t', L2), ('L3 h40m', L3m)):
            M, Mc = Margin(), Margin()
            n = f(ar, M, Mc, CAP)
            out[fam] = M
            print(f'{fam}: tables {n}, margin tests {M.n}, least margin {M.least}; i=14 capped tests {Mc.n}, least {Mc.least}')
            if fam == 'L3 h40m':
                least = min(M.least[0], Mc.least[0])
                assert all(k * least >= 4000 for k in K)
                print(f'  h41control rule: k * least >= 4000 for all k (least {least})')
        M = Margin()
        n = L3h(ar, M)
        out['L3 h40high'] = M
        print(f'L3 h40high: tables {n}, margin tests {M.n}, least margin {M.least}')
        print('PASS v10')
        return
    rej = 0
    # (a) ties at the least-margin entry of each family
    for fam, f in (('L2 a40t', L2), ('L3 h40m', L3m)):
        M0, Mc0 = Margin(), Margin()
        f(ar, M0, Mc0, CAP)
        for which in ('main', 'cap'):
            target = (M0 if which == 'main' else Mc0).least[1]
            try:
                M, Mc = (Margin(target), Margin()) if which == 'main' else (Margin(), Margin(target))
                f(ar, M, Mc, CAP)
                print('NEG NOT rejected', fam, which, target)
            except Fail as e:
                rej += 1
                print('NEG rejected', fam, which, 'tie at', target, '->', e.args[0][:2])
    M0 = Margin()
    L3h(ar, M0)
    try:
        L3h(ar, Margin(M0.least[1]))
        print('NEG NOT rejected h40high')
    except Fail as e:
        rej += 1
        print('NEG rejected L3 h40high tie at', M0.least[1], '->', e.args[0][:2])
    # (b) cap too low
    for fam, f in (('L2 a40t', L2), ('L3 h40m', L3m)):
        try:
            f(ar, Margin(), Margin(), 1700000)
            print('NEG NOT rejected cap', fam)
        except Fail as e:
            rej += 1
            print('NEG rejected', fam, 'cap 1.7e6 ->', e.args[0][:2])
    assert rej == 7, rej
    print('PASS v10 --neg (7/7 controls rejected)')


if __name__ == '__main__':
    main()
