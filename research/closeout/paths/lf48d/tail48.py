"""lf48d/tail48.py -- exact checks of the 4+8 cutoff devices (S48g).

Stdlib only; all arithmetic in Fraction/int.  Run:  python3 -IB tail48.py PROOF_DATA_ZIP [--neg]
Archive members are read with zipfile as JSON data only; nothing from the archive is executed.

Parts (see README §§1-4):
  T1  the two-cutoff lemma (arms.tex 2299-2320) as two polynomial identities plus sign facts,
      and negative controls showing each hypothesis/cutoff is needed;
  T2  reversed L8 envelope (arms.tex 2261-2297): intersections, activity, terminal ray,
      the convex-combination rule, the zone slices used by a49group/a49joint/a51pair;
  T3  cutoff scaling: small = min(2320, floor(end*K/1000))/1000 <= end*K/10^6 and <= large,
      for every length node and every end value used;
  T4  same-side tail data (h43outer_*, h44outer_*): derivative >= 2.03 / 2.026, top - ref > 0;
      the A48 rule cap*K[l] >= 1000 t on every A48 record of lf48;
  T5  reversed tail: I0 > H, i.e. min reversed intercept * kappa > ref * k_S over every short table.
"""
import sys, json, zipfile, gzip, itertools, random
from fractions import Fraction as F

K = [1000, 1001, 1002, 1004, 1006, 1009, 1013, 1018, 1025, 1035, 1050, 1070, 1095, 1125, 1165, 1215, 1285]
NEG = '--neg' in sys.argv
OK = []


def check(name, cond, info=''):
    OK.append((name, bool(cond)))
    print(('PASS ' if cond else 'FAIL ') + name + (' ' + str(info) if info != '' else ''), flush=True)


# ---------------------------------------------------------------- T1 two-cutoff lemma
def t1():
    # Variables: I, I0, A, v, v0, t, l, H, Hs.  Identities (polynomials of degree <= 2 in each
    # variable); a polynomial of degree <= 2 in each of n variables vanishing on {0,1,2}^n is 0.
    def d1(I, I0, A, v, v0, t, l, H, Hs):
        lhs = (I * (1 - l) - v * t) - (I0 * (1 - l) - v0 * t)
        rhs = (1 - l) * (I - I0 - A * (v - v0)) + (v - v0) * (A * (1 - l) - t)
        return lhs - rhs

    def d2(I, I0, A, v, v0, t, l, H, Hs):
        lhs = (I - l * Hs - v * t) - (I0 - l * H - v0 * t)
        rhs = (I - I0 - A * (v - v0)) + l * (H - Hs) + (A - t) * (v - v0)
        return lhs - rhs

    pts = [F(0), F(1), F(2)]
    z1 = all(d1(*p) == 0 for p in itertools.product(pts, repeat=9))
    z2 = all(d2(*p) == 0 for p in itertools.product(pts, repeat=9))
    check('T1.identity assigned (1-l)(I-I0-A(v-v0)) + (v-v0)(A(1-l)-t)', z1)
    check('T1.identity unassigned (I-I0-A(v-v0)) + l(H-H*) + (A-t)(v-v0)', z2)
    # Each summand is a product of factors that are >= 0 exactly under the hypotheses:
    #   I-I0-A(v-v0) >= 0 (growth hypothesis), 1-l >= 0, v-v0 >= 0, A(1-l)-t >= 0 (assigned cutoff),
    #   l >= 0, H-H* >= 0 (H an upper bound of the true reference), A-t >= 0 (unassigned cutoff).
    # Random exact sampling as a sanity check of the conclusion at the boundary of every cutoff.
    rng = random.Random(4808)
    bad = 0
    for _ in range(20000):
        A = F(rng.randint(1500, 2500), 1000); v0 = F(rng.randint(-500, 20000), 1000)
        v = v0 + F(rng.randint(0, 10 ** 5), 1000); I0 = F(rng.randint(1000, 40000), 1000)
        I = I0 + A * (v - v0) + F(rng.randint(0, 3), 7)
        l = F(rng.randint(0, 1000), 1000); Hs = F(rng.randint(0, 3000), 1000); H = Hs + F(rng.randint(0, 50), 100)
        ta = A * (1 - l) * F(rng.randint(0, 1000), 1000)          # assigned domain, includes t = A(1-l)
        tu = A * F(rng.randint(0, 1000), 1000)                    # unassigned domain, includes t = A
        if (I * (1 - l) - v * ta) < (I0 * (1 - l) - v0 * ta): bad += 1
        if (I - l * Hs - v * tu) < (I0 - l * H - v0 * tu): bad += 1
    check('T1.sampled conclusions (20000 exact samples, both rows, closed cutoffs)', bad == 0, bad)
    # Negative controls: each is a concrete exact counterexample.
    A, v0, I0, l, H = F(203, 100), F(8), F(1744, 100), F(1, 2), F(2)
    v = v0 + 10; I = I0 + A * (v - v0)                             # tight growth
    t = A * (1 - l) + F(1, 100)                                    # assigned row beyond A(1-l)
    n1 = (I * (1 - l) - v * t) < (I0 * (1 - l) - v0 * t)
    t = A + F(1, 100)                                              # unassigned row beyond A
    n2 = (I - l * H - v * t) < (I0 - l * H - v0 * t)
    t = A * (1 - l) + F(1, 100)                                    # assigned row used on the sign-one domain t<=A
    n3 = (I * (1 - l) - v * t) < (I0 * (1 - l) - v0 * t)
    Hs = H + F(1, 10)                                              # H below the true reference H*
    n4 = (I0 - l * Hs - v0 * 0) < (I0 - l * H - v0 * 0)           # v = v0, I = I0, t = 0
    check('T1.neg assigned row fails for t slightly above A(1-l)', n1)
    check('T1.neg unassigned row fails for t slightly above A', n2)
    check('T1.neg sign-zero (assigned) bound cannot be used up to t=A', n3)
    check('T1.neg H < H* (H not an upper bound of the reference) fails at v=v0', n4)


# ---------------------------------------------------------------- T2 reversed L8 envelope
R8_L2 = [(F(167, 100), F(-34, 100)), (F(177, 100), F(-14, 100)), (F(201, 100), F(10, 100)), (F(246, 100), F(40, 100)),
         (F(354, 100), F(1)), (F(744, 100), F(3)), (F(1744, 100), F(8))]          # (a, v): row a - v t (arms 2264-2266)
R8_L3 = [(F(155, 100), F(-36, 100)), (F(166, 100), F(-14, 100)), (F(191, 100), F(10, 100)), (F(243, 100), F(40, 100)),
         (F(354, 100), F(1)), (F(744, 100), F(3)), (F(1744, 100), F(8))]
ARCH_R8_L2 = [(1670000, 340000), (1770000, 140000), (2010000, -100000), (2460000, -400000), (3540000, -1000000),
              (7440000, -3000000), (17440000, -8000000)]                         # h43outer.py:9-10 (h, -v) in 1e-6
ARCH_R8_L3 = [(1550000, 360000), (1660000, 140000), (1910000, -100000), (2430000, -400000), (3540000, -1000000),
              (7440000, -3000000), (17440000, -8000000)]                         # h44guard.py:9-10


def t2():
    END = F(203, 100)
    for name, rows, arch in [('L2', R8_L2, ARCH_R8_L2), ('L3', R8_L3, ARCH_R8_L3)]:
        same = [(F(h, 10 ** 6), F(-d, 10 ** 6)) for h, d in arch] == rows
        check(f'T2.{name} paper table = archive R8 rows', same)
        vs = [v for a, v in rows]
        check(f'T2.{name} slopes strictly increasing', all(x < y for x, y in zip(vs, vs[1:])))
        pts = []
        for (a1, v1), (a2, v2) in zip(rows, rows[1:]):
            T = (a2 - a1) / (v2 - v1); h = a1 - v1 * T
            pts.append((T, h))
        Ts = [T for T, h in pts]
        act = 0 < Ts[0] and all(x < y for x, y in zip(Ts, Ts[1:])) and Ts[-1] <= END
        check(f'T2.{name} every row active on [0,2.03]: breakpoints increasing in (0,2.03]',
              act, [str(T) for T in Ts])
        # the envelope min_r(a_r - v_r t) equals row r on [T_{r-1}, T_r]; row 7 is the min on [T_6, 2.03]
        env_ok = True
        knots = [F(0)] + Ts + [END]
        for r, (s, e) in enumerate(zip(knots, knots[1:])):
            for t in (s, (s + e) / 2, e):
                m = min(a - v * t for a, v in rows)
                env_ok &= (rows[r][0] - rows[r][1] * t == m)
        check(f'T2.{name} envelope pieces in slope order', env_ok)
        Tend = END; hend = rows[-1][0] - rows[-1][1] * END
        check(f'T2.{name} terminal point (2.03, 1.20) on the last row', hend == F(12, 10), str(hend))
        # convex combination: for v in [v_r, v_{r+1}], I >= h+vT (T,h = their intersection) equals the
        # linear interpolation of a_r, a_{r+1}; then I - v t >= min(row r, row r+1) for every t.
        cc = True
        for (a1, v1), (a2, v2), (T, h) in zip(rows, rows[1:], pts):
            cc &= (h + v1 * T == a1) and (h + v2 * T == a2)
        check(f'T2.{name} h + v T interpolates the two intercepts at the two slopes', cc)
        # exhaustive exact test of the "all times" claim on a grid (it is linear in v, so endpoints suffice)
        allt = True
        for (a1, v1), (a2, v2), (T, h) in zip(rows, rows[1:], pts):
            for i in range(0, 11):
                v = v1 + (v2 - v1) * F(i, 10)
                for t in [F(j, 4) for j in range(0, 41)]:
                    allt &= (h + v * T) - v * t >= min(a1 - v1 * t, a2 - v2 * t)
        check(f'T2.{name} interpolated row >= min(row r,row r+1) for t in [0,10]', allt)
        # left tail: v <= v_1 uses T=0 and the first row: I >= a_1 (=min over rows at t=0)
        check(f'T2.{name} left tail: a_1 is the envelope value at t=0', rows[0][0] == min(a for a, v in rows))
        # right tail v >= 8: I >= 1.20 + 2.03 v  =>  I - v t >= 17.44 - 8 t exactly for t <= 2.03
        rt = all((hend + v * END) - v * t >= rows[-1][0] - rows[-1][1] * t
                 for v in [F(8), F(9), F(20), F(10 ** 6)] for t in [F(0), F(1), END])
        check(f'T2.{name} right tail ray valid up to t=2.03 inclusive', rt)
        rtneg = (hend + 20 * END) - 20 * (END + F(1, 100)) < rows[-1][0] - rows[-1][1] * (END + F(1, 100))
        check(f'T2.{name} neg: right tail fails beyond 2.03 (v=20)', rtneg)
        # smallest normalized intercept from v=1 is 3.54 (rows 5-7 and the interpolations between them)
        check(f'T2.{name} from v=1 the smallest intercept is 3.54', min(a for a, v in rows if v >= 1) == F(354, 100))
    # zone slices of the archive's guard list (a49group.py:74-76; a51pair.py:101; a49joint walls)
    g = ARCH_R8_L2
    z0, z1, z2, zw = g[:5], g[4:6], g[-2:], g[5:6]
    vv = lambda rows: [F(-d, 10 ** 6) for h, d in rows]
    check('T2.zone0 rows = slopes -.34..1 (v<=1, gap 0, kept on both signs)', vv(z0) == [F(-34, 100), F(-14, 100), F(1, 10), F(4, 10), F(1)])
    check('T2.zone1 rows = slopes {1,3} (1<=v<=3)', vv(z1) == [F(1), F(3)])
    check('T2.zone2 rows = slopes {3,8} (v>=3, cutoff 2.03 for the v>=8 ray)', vv(z2) == [F(3), F(8)])
    check('T2.wall zone row = slope 3 (v>=3, single point (T0, 7.44-3T0))', vv(zw) == [F(3)])
    # single (T0,h) device of a49joint: I >= k(h + v T0) with h = 7.44 - 3 T0 equals 7.44 k + T0 k (v-3)
    for T0 in (F(206, 100), F(2095, 1000), F(2145, 1000), F(22, 10)):
        h = F(744, 100) - 3 * T0
        check(f'T2.wall T0={T0}: h=7.44-3T0={h} > 0 and growth form I0=7.44, A=T0, v0=3', h > 0)


# ---------------------------------------------------------------- T3 cutoff scaling
def t3():
    ok = True; rows = []
    for end in (2030, 2026, 2250, 2060, 2095, 2145, 2200, 2140, 2320):
        for k in K:
            large = F(min(2320, 2250 * k // 1000), 1000)
            small = F(min(2320, end * k // 1000), 1000)
            if end <= 2250:
                ok &= small <= large
            ok &= small <= F(end, 1000) * F(k, 1000) and small <= F(232, 100)
    check('T3.small <= end*k_left and <= 2.32 (and <= large for end<=2.25) for all 17 nodes and 9 ends', ok)
    # L7 rule: 2.25*1.095 > 2.32, so for k_L >= 1.095 the L7 cutoff 2.25 k_L exceeds 2.32 (a43domain.md)
    check('T3.2.25*1.095 > 2.32', F(225, 100) * F(1095, 1000) > F(232, 100))
    first = min(k for k in K if 2250 * k // 1000 >= 2320)
    check('T3.T = min(2.32, floor(2250 k)/1000) equals 2.32 from node', first == 1035, first)
    if NEG:
        k = 1285; small_bad = F(2030 * k + 999, 10 ** 6)  # ceiling instead of floor
        check('T3.neg ceiling rounding would exceed 2.03*k', small_bad > F(2030 * k, 10 ** 6))


# ---------------------------------------------------------------- T4/T5 table data
class Arch:
    def __init__(self, path):
        self.z = zipfile.ZipFile(path)
        self.n = {m.split('/')[-1]: m for m in self.z.namelist()}

    def json(self, base):
        return json.loads(self.z.read(self.n[base]))


LONG43 = [100, 200, 300, 400, 500, 600, 700, 750, 800, 850, 895]
LONG44 = [-51, 0, 100, 200, 300, 400, 500, 550, 600, 700, 800, 850, 900, 1000, 1101]
SHORT = [0, 100, 200, 300, 400, 450, 500, 550, 600, 700, 800, 900, 1000, 1100, 1200, 1334]
GRID50 = [-76, *range(0, 1301, 100), 1334]
ZB = [(0, 40), (40, 80), (80, 100)]


def t4(ar, lf48dir):
    worst = {}
    for pref, src, grid, need in [('h43outer', 'a43', LONG43, 2030000), ('h44outer', 'h44', LONG44, 2026000)]:
        ms, mg = None, None
        for (z, Z) in ZB:
            for a, b in zip(grid, grid[1:]):
                key = f'{a}_{b}_{z}_{Z}_1'
                o = ar.json(f'{pref}_{key}.json'); t = ar.json(f'{src}_{key}.json')
                assert o['key'] == [a, b, z, Z, 1] and o['pole'] == t['pole']
                top, w = o['top']; assert w == -18000000
                s = min(o['slope']); g = min(top[c] - t['pole'][c][2] for c in range(4))
                ms = s if ms is None else min(ms, s); mg = g if mg is None else min(mg, g)
                worst[(pref, key)] = (s, g)
        check(f'T4.{pref}: min derivative bound {ms}e-6 >= {need}e-6 over {3 * (len(grid) - 1)} tables', ms >= need)
        check(f'T4.{pref}: min (top - ref) = {mg}e-6 > 0 (I0 > H, row is never the reference)', mg > 0)
    # A48 rule on every A48 record of lf48: table derivative cap (1e-3, floored, <=2250) * K[l] >= 1000 t
    recs = gzip.open(lf48dir + '/logs/first_records.tsv.gz', 'rt')
    n = 0; okk = True; tmin = None
    for line in recs:
        f = line.rstrip('\n').split('\t')
        if f[0] != 'a48': continue
        test = json.loads(f[2]); lk = eval(f[3])  # tuple literal written by lf48/summ48.py (our own file)
        l, t = test[0], test[5]
        key = '_'.join(map(str, lk))
        s, g = worst[('h43outer', key)]
        cap = min(2250, s // 1000)
        okk &= cap * K[l] >= 1000 * t and t <= 2320
        tmin = t if tmin is None else min(tmin, t)
        n += 1
    check(f'T4.A48: cap*K[l] >= 1000 t on all {n} A48 records (cutoffs 2.03/2.14 scaled by left node)', okk and n == 20880)
    return worst


def t5(ar):
    # reversed L8: I0/kappa >= 3.54 (zones 1,2) or 7.44 (walls); reference upper bound ref*k_S with k_S <= 1.285.
    out = {}
    for lab, pref, grid in [('S2', 'a43', SHORT), ('S3', 'h44s3', GRID50)]:
        mref = 0
        for (z, Z) in ZB:
            for a, b in zip(grid, grid[1:]):
                t = ar.json(f'{pref}_{a}_{b}_{z}_{Z}_0.json')
                mref = max(mref, max(p[2] for p in t['pole']))
        exc = F(354, 100) - F(1285, 1000) * F(mref, 10 ** 6)
        out[lab] = (mref, exc)
        check(f'T5.{lab}: max ref = {mref}e-6; excess 3.54 - 1.285 ref = {float(exc):.6f} > 0', exc > 0)
    check('T5.paper excess .846570 (S2) and 1.342012 (S3) are lower bounds of ours',
          out['S2'][1] >= F(846570, 10 ** 6) and out['S3'][1] >= F(1342012, 10 ** 6),
          (float(out['S2'][1]), float(out['S3'][1])))
    return out


if __name__ == '__main__':
    zp = sys.argv[1]; lf48dir = sys.argv[2]
    t1(); t2(); t3()
    ar = Arch(zp)
    t4(ar, lf48dir); t5(ar)
    nf = sum(1 for n, c in OK if not c)
    print('SUMMARY', len(OK), 'checks', nf, 'failed')
