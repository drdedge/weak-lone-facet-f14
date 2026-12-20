"""v7: exact check of the angular row tables used by the 5+7 records (item V7), with our own code.

  a39d_* (58)   L2 second-pivot tables, direct rows (base, early, late, terminal head/top/slope)
  a40t_* (58)   the record tables: same, plus predecessor-dependent late rows and the terminal body
  h40m_* (46)   L3 third-pivot tables, b in [-.14, .80] (signed b), conditional rows
  h40high_* (20) L3 third-pivot tables, b in [.80, 1.70], direct rows

usage: python3 -IB v7.py PROOF_DATA_ZIP FAMILY [--neg K] [--only i,j,..]
  FAMILY in a39d a40t h40m h40high
  --neg K   negative control: raise the K-th checked entry (deterministic order) to its exact
            bound + 1 (in millionths, i.e. just past the bound) and require the check to fail there.
Every comparison is printed in aggregate; the run ends with 'PASS' or raises.
"""
import sys, os, time
from fractions import Fraction as Fr
from itertools import product, pairwise

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ang as A  # noqa: E402

N = A.N
BETA, B2 = A.BETA, A.B2

# grids (thousandths) as stated in arms.tex / h41mdomain.md and the replay texts
BASE3 = (-550, -380, -280, -220, -170, -130, -95, -60, -30, 0, 30, 60, 100, 140, 190, 270, 400, 650)
BASE4 = (-635, -360, -180, -60, 0, 60, 110, 140, 170, 190, 210, 230, 250, 275, 310, 360, 425, 500, 630, 810, 1060, 1190, 1400)
LX = (-635, -345, -100, 50, 180, 285, 360, 410, 425, 430, 435, 440, 445, 450, 455, 460, 465, 470, 480, 490, 525, 565, 600, 630, 660, 690, 720, 750, 785, 825, 875, 945, 1040, 1170, 1340, 1580, 1870, 2200)
LY = (-635, -300, -10, 200, 360, 525, 670, 790, 880, 955, 1025, 1085, 1140, 1190, 1235, 1275, 1310, 1345, 1380, 1415, 1450, 1490, 1535, 1585, 1645, 1715, 1790, 1880, 1990, 2120, 2290, 2510, 2820, 3270, 4100, 5500)
SX = (-550, -240, -90, 0, 80, 140, 185, 225, 255, 280, 305, 330, 355, 380, 405, 430, 460, 500, 550, 615, 710, 850, 1150, 1350, 1650)
SY = (-550, -190, 0, 190, 330, 435, 530, 610, 675, 735, 785, 825, 860, 890, 920, 950, 980, 1010, 1040, 1075, 1115, 1165, 1230, 1310, 1420, 1570, 1800, 2100, 2600)
BOT = (-500, -220, -20, 80, 180, 300, 400, 500, 600, 700, 800, 900)
TOP = 14286
V = (900, 1250, 1560, 1750, 1900, 2050, 2180, 2310, 2450, 2610, 2850, 3300, 4200, 6200, 9800, 14286)
HEAD3 = (-500, -280, -100, 0, 100, 200, 300, 400, 500, 600, 700, 800, 900)
A2 = (100, 175, 250, 325, 400, 450, 500, 550, 600, 650, 700, 750, 800)
B2G = (80, 180, 280, 355, 430, 480, 530, 580, 630, 680, 730, 805, 880, 980, 1080, 1180, 1280, 1334)
A3 = (-140, -80, -20, 40, 90, 130, 170, 200, 230, 260, 290, 320, 350, 380, 410, 440, 480, 520, 560, 600, 650, 700, 750, 800)
T3 = (800, 850, 900, 1000, 1100, 1200, 1300, 1400, 1500, 1600, 1700)

C232 = Fr(232, 100)
C214 = Fr(214, 100)


class Fail(Exception):
    pass


def need(c, msg):
    if not c:
        raise Fail(msg)


class NegHook:
    """negative control: the K-th checked entry is replaced by floor(N*bound)+1 (just past it)."""

    def __init__(self, k):
        self.k = k
        self.i = 0
        self.hit = None

    def entry(self, e, bound, ctx):
        self.i += 1
        if self.i == self.k:
            self.hit = (ctx, e, bound)
            return (N * bound).numerator // (N * bound).denominator + 1
        return e


class Table:
    """one table: box, pivot reference checks, rows by slope interval."""

    def __init__(self, kind, eps, b0, b1, z0, z1, pole, stats, neg=None, l3sign=False, lam_m=None):
        self.kind, self.eps = kind, eps
        self.box = A.Box(kind, Fr(b0, 1000), Fr(b1, 1000), Fr(z0, 1000), Fr(z1, 1000))
        self.b = self.box.b
        self.z = self.box.z
        self.stats = stats
        self.neg = neg
        bm, zm = sum(self.b) / 2, sum(self.z) / 2
        X, gX, p = A.axis_rule(bm, zm)
        if l3sign and self.b[0] + self.b[1] + BETA * (self.z[0] + self.z[1]) < 0:
            X = -X
        self.X, self.gX, self.p = X, gX, p
        self.lam_m = lam_m
        self.pivot(pole)
        # low-tail bound: I/k >= 1/(r |K_i|), r <= the pivot radius scale at b = b1, |K_i|^2 = 1+eps^2 a^2
        x0 = A.radial_jets(kind, A.Iv(self.b[1]), False)
        inv_r = (x0[0] + x0[2]).v.lo if kind == 2 else x0[0].v.lo
        self.lo = inv_r / A.sqrt_iv(1 + eps * eps * (1 + B2 * self.z[1]))[1]
        self.planes = {}

    # -------------------------------------------------- pivot rows (pole: lower intercept, slope, reference)
    def pivot(self, pole):
        need(len(pole) == 4, 'pole shape')
        eps, kind = self.eps, self.kind

        def funcs(B, Zi, bvar, zvar):
            """jets of f1 = H(b)/(c - eps r), f2 = r/(c - eps r), r = b + beta z, in b or in z."""
            bj = A.Jet(B, 1) if bvar else A.Jet(B)
            zj = A.Jet(Zi, 1) if zvar else A.Jet(Zi)
            g = (1 + bj * bj).sqrt()
            if kind == 2:
                H = 2 * (1 + bj * bj) * (g - bj)              # P(b) = 2 g^2/(g+b)
            else:
                u = A.u3_jet(B) if bvar else A.Jet(A.Iv(A.u3_iv(B.lo).lo, A.u3_iv(B.hi).hi))
                H = g / (u * u * u)                           # g / C_3(b/g)
            r = bj + BETA * zj
            den = (1 - zj).sqrt() - eps * r
            assert den.v.pos()
            return [H / den, r / den]

        Bi, Zi = A.Iv(*self.b), A.Iv(*self.z)
        sbb = szz = None
        for Zs in A._split(Zi, 8):
            _, e = A.centred(lambda S: funcs(S, Zs, True, False), Bi, 16)
            sbb = e if sbb is None else [x.hull(y) for x, y in zip(sbb, e)]
        for Bs in A._split(Bi, 8):
            _, e = A.centred(lambda S: funcs(Bs, S, False, True), Zi, 16)
            szz = e if szz is None else [x.hull(y) for x, y in zip(szz, e)]
        sup = {'1bb': sbb[0], '2bb': sbb[1], '1zz': szz[0], '2zz': szz[1]}
        db2 = (self.b[1] - self.b[0]) ** 2
        dz2 = (self.z[1] - self.z[0]) ** 2
        pen_lo1 = (max(0, sup['1bb'].hi) * db2 + max(0, sup['1zz'].hi) * dz2) / 8
        pen_up1 = (max(0, -sup['1bb'].lo) * db2 + max(0, -sup['1zz'].lo) * dz2) / 8
        pen_lo2 = (max(0, sup['2bb'].hi) * db2 + max(0, sup['2zz'].hi) * dz2) / 8
        self.ref = []
        least = None
        for (b, z), (I, x, R) in zip(product(self.b, self.z), pole, strict=True):
            need(all(type(q) is int for q in (I, x, R)) and I > 0 and R > 0, 'pole ints')  # slope x may be negative (b < 0)
            f1, f2 = funcs(A.Iv(b), A.Iv(z), False, False)
            need(Fr(I, N) <= f1.v.lo - pen_lo1, ('pivot intercept', b, z, I))
            need(Fr(R, N) >= f1.v.hi + pen_up1, ('pivot reference', b, z, R))
            need(Fr(x, N) <= f2.v.lo - pen_lo2, ('pivot slope', b, z, x))
            m = min(f1.v.lo - pen_lo1 - Fr(I, N), Fr(R, N) - f1.v.hi - pen_up1, f2.v.lo - pen_lo2 - Fr(x, N))
            least = m if least is None else min(least, m)
            self.ref.append(R)
        self.stats['pivot_min_slack'] = min(self.stats.get('pivot_min_slack', 10), least)
        self.stats['pivots'] = self.stats.get('pivots', 0) + 4

    # -------------------------------------------------- planes and bounds
    def plane(self, j, L, H):
        key = (j, L, H)
        if key not in self.planes:
            if self.kind == 2:
                h = A.turn_rule_L2(self.p, 7 if self.eps > 0 else -7, j, L, H)
            else:
                h = A.turn_rule_L3(self.X, self.eps, j, L, H, self.turn_start)
            self.planes[key] = A.Plane(self.kind, self.eps, j, h, self.X, self.gX)
        return self.planes[key]

    def bound(self, P, v, der=False, lam=None, u=None):
        need(P.Bpos(v, der, self.box), ('B(v) <= 0', P.j, v, der))
        out = self.box.lower(P.coef(v, der, lam, u))
        self.stats['bounds'] = self.stats.get('bounds', 0) + 1
        return out

    def lam(self, P, l, r):
        u = Fr(l + r, 2000)
        a2 = 1 + B2 * sum(self.z) / 2
        return A.lam_rule(P, u, self.eps, a2, A.isqrt_lo(a2, self.lam_m))

    def under(self, entry, bound, ctx):
        """entry (4 ints, millionths) <= N * bound (4 exact lower bounds of I/k), entries > 0."""
        need(len(entry) == 4, ('shape', ctx))
        for c in range(4):
            e = entry[c]
            need(type(e) is int and e > 0, ('entry not a positive int', ctx))
            if self.neg is not None:
                e = self.neg.entry(e, bound[c], (ctx, c))
            slack = N * bound[c] - e
            if slack < 0:
                raise Fail(('entry above its bound', ctx, c, e, float(N * bound[c])))
            s = self.stats
            s['entries'] = s.get('entries', 0) + 1
            if 'min_slack' not in s or slack < s['min_slack'][0]:
                s['min_slack'] = (slack, ctx, c)

    def nonref(self, entry, ctx):
        for c in range(4):
            gap = entry[c] - self.ref[c]
            need(gap > 3, ('flag margin', ctx, c, gap))     # strict, with 3 units margin
            s = self.stats
            s['flag_tests'] = s.get('flag_tests', 0) + 1
            if 'min_flag' not in s or gap < s['min_flag'][0]:
                s['min_flag'] = (gap, ctx, c)

    def passes(self, row_i, row_i1, bnds):
        return all(row_i[c] <= N * bnds[0][c] and row_i1[c] <= N * bnds[1][c] for c in range(4))

    def mesh(self, j, grid, rows, src=None, flags=None, tails=True, tag=''):
        """rows[t][i] (t: predecessor node, or a single row), grid: target slope nodes."""
        need(all(type(x) is int for x in grid) and all(a < b for a, b in pairwise(grid)), 'grid')
        if src is not None:
            need(all(a < b for a, b in pairwise(src)) and len(rows) == len(src), 'src')
        else:
            need(len(rows) == 1, 'rows')
        for row in rows:
            need(len(row) == len(grid), 'row length')
        if flags is not None:
            need(len(flags) == len(grid) and all(f in (0, 1) for f in flags), 'flags')
            for i, f in enumerate(flags):
                if f:
                    for t, row in enumerate(rows):
                        for q in range(max(0, i - 1), min(len(grid), i + 2)):
                            self.nonref(row[q], (tag, 'flag', i, t, q))
        st = self.stats
        last = None
        for i, (L, H) in enumerate(pairwise(grid)):
            P = self.plane(j, L, H)
            d = [self.bound(P, Fr(v, 1000)) for v in (L, H)]
            last = (P, d)
            st['intervals'] = st.get('intervals', 0) + 1
            ext = (0, len(rows) - 1)
            for t in sorted(set(ext)):
                for k in (0, 1):
                    self.under(rows[t][i + k], d[k], (tag, j, L, H, 'direct', t, k))
            if src is None:
                continue
            for t, (l, r) in enumerate(pairwise(src)):
                if self.passes(rows[t][i], rows[t][i + 1], d) and self.passes(rows[t + 1][i], rows[t + 1][i + 1], d):
                    for tt, k in product((t, t + 1), (0, 1)):
                        self.under(rows[tt][i + k], d[k], (tag, j, L, H, 'rect-direct', tt, k))
                    st['rect_direct'] = st.get('rect_direct', 0) + 1
                    continue
                lam = self.lam(P, l, r)
                st['rect_joint'] = st.get('rect_joint', 0) + 1
                for uu, vv in product((0, 1), repeat=2):
                    u = Fr(src[t + uu], 1000)
                    v = Fr(grid[i + vv], 1000)
                    b = self.bound(P, v, False, lam, u)
                    self.under(rows[t + uu][i + vv], b, (tag, j, L, H, 'joint', l, r, uu, vv))
        if tails:
            P, d = last
            need(grid[0] < 0, 'low tail node')
            der = self.bound(P, 0, True)
            need(min(der) > C232, ('tail derivative', j, [float(x) for x in der]))
            st['min_tail_der'] = min(st.get('min_tail_der', 10 ** 9), min(der))
            for t, row in enumerate(rows):
                self.under(row[0], [self.lo] * 4, (tag, j, 'lowtail', t))
                self.under(row[-1], d[1], (tag, j, 'hightail-node', t))
        return last

    def top(self, j, top, slope, tag):
        """v >= 14.286: the direct bound of the plane [12, 18] at 14.286 and its v-derivative."""
        P = self.plane(j, 12000, 18000)
        self.under(top, self.bound(P, Fr(TOP, 1000)), (tag, 'top'))
        der = self.bound(P, 0, True)
        self.under(slope, der, (tag, 'slope'))
        need(min(slope) > 2140000, 'slope > 2.14')
        self.stats['min_top_slope'] = min(self.stats.get('min_top_slope', 10 ** 9), min(slope))
        self.nonref(top, (tag, 'top'))


# ------------------------------------------------------------------ the four families

def keys_L2():
    for z0, z1 in ((0, 40), (40, 80)):
        for tag, grid in ((1, A2), (0, B2G)):
            for l, h in pairwise(grid):
                yield (l, h, z0, z1, tag)


def base_rows(T, t, grids, tag):
    it = iter(t['base'])
    for j, grid in enumerate(grids, 2):
        row = []
        for v in grid:
            h, k = next(it)
            need(k == -1000 * v, 'base slope label')
            row.append(h)
        T.mesh(j, grid, [row], tag=f'{tag}base{j}')
    need(next(it, None) is None, 'base length')


def check_L2(t, stats, mode, neg=None):
    l, h, z0, z1, lng = t['id']
    eps = Fr(7, 100) if lng else Fr(-7, 100)
    T = Table(2, eps, l, h, z0, z1, t['pole'], stats, neg, lam_m=1 << 124)
    X, Y = (LX, LY) if lng else (SX, SY)
    need(tuple(t['x']) == X and tuple(t['y']) == Y, 'grids')
    base_rows(T, t, (BASE3, BASE4) if lng else (BASE3,), 'L2')
    j = 4 if lng else 3
    T.mesh(j, X, [t['early']], flags=t['f'], tag='early')
    if mode == 'a39d':
        need(len(t['late']) == len(X) and all(r == t['late'][0] for r in t['late']), 'direct late rows repeat')
        T.mesh(j + 1, Y, [t['late'][0]], flags=t['g'], tag='late')
    else:
        T.mesh(j + 1, Y, t['late'], src=X, flags=t['g'], tag='late')
    if lng:
        term = t['term']
        if mode == 'a39d':
            low = term['head']
            need(len(low) == len(BOT) + 1 and all(k == -1000 * v for (_, k), v in zip(low[:-1], BOT, strict=True)), 'head')
            T.mesh(6, BOT, [[q for q, _ in low[:-1]]], tails=False, tag='head')
            q, k = low[-1]
            need(k == -1000 * BOT[0], 'head tail label')
            T.under(q, [T.lo] * 4, ('head', 'lowtail'))
            T.top(6, term['top'], term['slope'], 'L7')
        else:
            need(len(term['body']) == len(V) - 1, 'body')
            for (lo, hi), rows in zip(pairwise(V), term['body'], strict=True):
                need(len(rows) == len(Y) and all(len(r) == 2 for r in rows), 'body shape')
                T.mesh(6, [lo, hi], rows, src=Y, flags=[1, 1], tails=False, tag=f'body{lo}')
    return T


def check_h40m(t, stats, neg=None):
    l, h, z0, z1, lng = t['id']
    need(lng == 1 and -140 <= l < h <= 800, 'id')
    T = Table(3, Fr(7, 100), l, h, z0, z1, t['pole'], stats, neg, l3sign=True, lam_m=10 ** 20)
    T.turn_start = 3000
    need(t['fixed'] == [[1650000, 420000]], 'fixed row')
    grid = [-x // 1000 for _, x in t['base']]
    need(all(x % 1000 == 0 for _, x in t['base']), 'base labels')
    T.mesh(2, grid, [[q for q, _ in t['base']]], tag='base')
    T.mesh(3, t['x'], [t['early']], flags=t['f'], tag='early')
    T.mesh(4, t['y'], t['late'], src=t['x'], flags=t['g'], tag='late')
    term = t['term']
    hd = term['head']
    need([-1000 * u for u in [*HEAD3, HEAD3[0]]] == [m for _, m in hd], 'head labels')
    T.under(hd[-1][0], [T.lo] * 4, ('head', 'lowtail'))
    T.mesh(5, HEAD3, [[a for a, _ in hd[:-1]]], tails=False, tag='head')
    need(len(term['body']) == len(V) - 1, 'body')
    for (lo, hi), rows in zip(pairwise(V), term['body'], strict=True):
        T.mesh(5, [lo, hi], rows, src=t['y'], flags=[1, 1], tails=False, tag=f'body{lo}')
    T.top(5, term['top'], term['slope'], 'L7')
    return T


def check_h40high(t, stats, neg=None):
    l, h, z0, z1, lng = t['id']
    need(lng == 1 and 800 <= l < h <= 1700, 'id')
    T = Table(3, Fr(7, 100), l, h, z0, z1, t['pole'], stats, neg, lam_m=10 ** 20)
    T.turn_start = 0
    need(t['fixed'] == [[1650000, 420000]], 'fixed row')
    m = next(i for i, (q, d) in enumerate(t['base'][1:], 1) if d == t['base'][0][1])
    for j, B in ((2, t['base'][:m]), (3, t['base'][m:])):
        need(all(x % 1000 == 0 for _, x in B), 'labels')
        T.mesh(j, [-x // 1000 for _, x in B], [[q for q, _ in B]], tag=f'base{j}')
    need(t['f'] == [0] and t['early'] == [t['base'][0][0]] and t['x'] == [-t['base'][0][1] // 1000], 'early = first base row')
    need(len(t['late']) == 1, 'late')
    T.mesh(4, t['y'], [t['late'][0]], flags=t['g'], tag='late')
    tail = t['term']
    a = tail['head']
    need(all(x % 1000 == 0 for _, x in a), 'head labels')
    need(a[-1][1] == a[0][1] and tail['rows'][0] == a[-2][0] and tail['mesh'][0] * 1000 == -a[-2][1], 'head/rows join')
    need(len(tail['rows']) == len(tail['mesh']) and tail['mesh'][-1] == TOP, 'mesh')
    grid = [-x // 1000 for _, x in a[:-2]] + tail['mesh']
    rows = [q for q, _ in a[:-2]] + tail['rows']
    T.mesh(5, grid, [rows], tails=False, tag='L7')
    T.under(a[-1][0], [T.lo] * 4, ('L7', 'lowtail'))
    for w in tail['rows']:
        T.nonref(w, ('L7', 'assigned'))
    P = T.plane(5, 12000, 18000)
    T.under(tail['rows'][-1], T.bound(P, Fr(TOP, 1000)), ('L7', 'top'))
    der = T.bound(P, 0, True)
    T.under(tail['slope'], der, ('L7', 'slope'))
    need(min(tail['slope']) > 2320000, 'high slope > 2.32')
    stats['min_top_slope'] = min(stats.get('min_top_slope', 10 ** 9), min(tail['slope']))
    return T


def main():
    ar = A.Arch(sys.argv[1])
    fam = sys.argv[2]
    negk = int(sys.argv[sys.argv.index('--neg') + 1]) if '--neg' in sys.argv else None
    only = None
    if '--only' in sys.argv:
        only = set(map(int, sys.argv[sys.argv.index('--only') + 1].split(',')))
    if fam in ('a39d', 'a40t'):
        keys = [(f'{fam}_' + '_'.join(map(str, k)) + '.json', k) for k in keys_L2()]
    elif fam == 'h40m':
        keys = [(f'h40m_{l}_{r}_{z}_{z + 40}_1.json', (l, r, z, z + 40, 1)) for z in (0, 40) for l, r in pairwise(A3)]
    elif fam == 'h40high':
        keys = [(f'h40high_{l}_{z}.json', (l, r, z, z + 40, 1)) for z in (0, 40) for l, r in pairwise(T3)]
    else:
        raise SystemExit('family?')
    tot = {}
    t0 = time.time()
    for n, (name, key) in enumerate(keys):
        if only is not None and n not in only:
            continue
        data = ar.json(name)
        if fam == 'a39d':
            data = data[0]
        need(data['id'] == list(key), 'id')
        st = {}
        neg = NegHook(negk) if negk else None
        try:
            if fam in ('a39d', 'a40t'):
                check_L2(data, st, fam, neg)
            elif fam == 'h40m':
                check_h40m(data, st, neg)
            else:
                check_h40high(data, st, neg)
        except Fail as e:
            if neg is not None and neg.hit is not None:
                print('NEG-CONTROL rejected', name, 'at', neg.hit[0], 'stored', neg.hit[1], 'bound*N', float(N * neg.hit[2]), '->', str(e.args[0])[:200], flush=True)
                continue
            print('FAIL', name, e.args, flush=True)
            raise
        if neg is not None:
            if neg.hit is None:
                print('NEG-CONTROL not reached', name, neg.i)
                continue
            print('NEG-CONTROL NOT REJECTED', name, neg.hit)
            raise SystemExit(3)
        ms = st['min_slack']
        print(name, ar.sha(name)[:16], 'entries', st['entries'], 'intervals', st.get('intervals', 0),
              'rect_direct', st.get('rect_direct', 0), 'rect_joint', st.get('rect_joint', 0),
              'flags', st.get('flag_tests', 0), 'min_flag', st.get('min_flag', (None,))[0],
              'min_slack_e6', float(ms[0]), 'at', ms[1], ms[2],
              'pivot_slack', float(st['pivot_min_slack']), 'tail_der', float(st.get('min_tail_der', 0)),
              'top_slope', st.get('min_top_slope'), f'{time.time() - t0:.0f}s', flush=True)
        for k, v in st.items():
            if k in ('entries', 'intervals', 'rect_direct', 'rect_joint', 'flag_tests', 'bounds', 'pivots'):
                tot[k] = tot.get(k, 0) + v
            elif k in ('min_slack', 'min_flag'):
                if k not in tot or v[0] < tot[k][0]:
                    tot[k] = (v[0], name, v[1], v[2])
            else:
                tot[k] = min(tot.get(k, v), v)
    if negk:
        print('NEG-CONTROL done')
        return
    print('TOTAL', fam, {k: (float(v) if isinstance(v, Fr) else (v if not isinstance(v, tuple) else (float(v[0]),) + v[1:])) for k, v in tot.items()})
    print('PASS', fam, len(keys) if only is None else len(only), 'tables', f'{time.time() - t0:.0f}s')


if __name__ == '__main__':
    main()
