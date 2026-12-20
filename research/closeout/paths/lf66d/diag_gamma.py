"""lf66d diagnostic (not part of any proof): margins of the cov4 exclusion tests near gamma = -1.
For a point (u_A, r_A, u_B, r_B, gamma) we evaluate every test of cov4.test on a tiny closed box
around it (exact integer kernel, as in the cover) and record a margin per test:
  plane/inclined: certified lower bound of N - 8M (scaled to 1); volume: (lower bound)/81 - 1;
  prefix/radius/axial: certified slack of the strict inequality (relative); None if not applicable.
The point margin is the largest margin over the tests (one success excludes the box).
usage: python3 -IB diag_gamma.py KIND(c26up|c27up) NRAND SEED [--gw W] [--gams g1,g2,...]  (gamma box width, default 1e-14)"""
import sys, random
from fractions import Fraction as F
HERE = __file__.rsplit('/', 1)[0]
args = sys.argv[1:]
kind, NR, seed = args[0], int(args[1]), int(args[2])
GW = F(args[args.index('--gw') + 1]) if '--gw' in args else F(1, 10 ** 14)
ns = {'__file__': HERE + '/cov4.py', '__name__': 'cov4diag'}
sys.argv = ['cov4.py', kind, '--sample', '0', '0', '--depth', '1']
try:
    exec(compile(open(HERE + '/cov4.py').read(), HERE + '/cov4.py', 'exec'), ns)
except SystemExit:
    pass
tpk = ns['tpk']; S = tpk.S; BOX = ns['box']


def margins(b):
    g = ns
    (u0, u1), (p0, p1), (v0, v1), (q0, q1), (g0, g1) = b
    out = {}
    out['prefix_A'] = float(50 * (1 + u0) / (143 * p1) - 1)
    A = tpk.make_pivot_actual(tpk.lo(u0), tpk.hi(u1), tpk.lo(p0), tpk.hi(p1), 4)
    out['radius_A'] = A.rlo / max(1, tpk.rad_bound_up(A.arc.c1, A.arc.shi, 2, g['Wn'], g['Wd'])) - 1
    if not g['second']:
        out['prefix_B'] = float(20 * (1 + v0) / (57 * q1) - 1)
        B = tpk.make_pivot_actual(tpk.lo(v0), tpk.hi(v1), tpk.lo(q0), tpk.hi(q1), 3)
        out['radius_B'] = B.rlo / max(1, tpk.rad_bound_up(B.arc.c1, B.arc.shi, 1, g['Wn'], g['Wd'])) - 1
        fB = tpk.PD(B, *g['BP']); cB = g['CPRED']
    else:
        Q0, Q1 = tpk.lo(q0), min(tpk.hi(q1), S)
        B = tpk.make_pivot(tpk.lo(v0), tpk.hi(v1), Q0, Q1, 2)
        fB = tpk.make_fp(B, Q0, Q1); cB = tpk.second_B(B, Q0, Q1)
    fA = tpk.PD(A, *g['BP']); cA = g['CPRED']
    out['axial'] = 1 - 3 * max(A.sup(A.arc.up(-S, 0), S), B.sup(B.arc.up(-S, 0), S)) / S
    G0, G1 = max(tpk.lo(g0), -S), min(tpk.hi(g1), S)
    # volume: recompute the ratio (same code path as tpk.volume_test, returning the value)
    out['volume'] = 1.0 if tpk.volume_test(A, B, G0, G1, g['KAP'], g['cube']) else -1.0
    gap = tpk.incl_test(A, B, G0, G1, g['KAP'], g['ALPHAS'], g['ifan'], cA=cA, cB=cB)
    out['inclined'] = None if gap is None else gap / S
    for own, oth, fo, ft, lab in ((A, B, fA, fB, 'plane_A'), (B, A, fB, fA, 'plane_B')):
        gap = tpk.plane_test(own, oth, G0, G1, g['KAP'], g['fan'], g['TILTS'], cut=True,
                             fp_own=fo, fp_oth=ft)
        out[lab] = None if gap is None else gap / S
    return out


def best(m):
    """largest margin over the tests that apply; volume counts only as pass/fail (+-1)."""
    vals = [(v, k) for k, v in m.items() if v is not None]
    return max(vals)


EPS = F(1, 10 ** 9)


def pbox(pt, gam, gw):
    b = []
    for (lo, hi), x in zip(BOX[:4], pt):
        a = max(lo, x - EPS); c = min(hi, x + EPS)
        b.append((a, c))
    b.append((max(F(-1), gam), min(F(1), gam + gw)))
    return b


rnd = random.Random(seed)
lo4 = [l for l, h in BOX[:4]]; hi4 = [h for l, h in BOX[:4]]


def rpt():
    return [lo + (hi - lo) * F(rnd.randrange(10 ** 6), 10 ** 6) for lo, hi in zip(lo4, hi4)]


corners = [[(lo4[i] if (c >> i) & 1 == 0 else hi4[i]) for i in range(4)] for c in range(16)]
GAMS = [F(-1)] + [F(-1) + F(1, 10 ** k) for k in (8, 6, 5, 4, 3)] + [F(-1) + F(k, 100) for k in (2, 5, 10)]
if '--gams' in args:
    GAMS = [F(x) for x in args[args.index('--gams') + 1].split(',')]
print('diag_gamma', kind, 'NR', NR, 'seed', seed, 'gamma box width', float(GW), flush=True)
pts = corners + [rpt() for _ in range(NR)]
for gam in GAMS:
    worst = None
    for pt in pts:
        m = best(margins(pbox(pt, gam, GW)))
        if worst is None or m[0] < worst[0][0]:
            worst = (m, pt)
    # local refinement of the worst point: random shrinking perturbations
    (mv, lab), pt = worst
    step = F(1, 10)
    for it in range(60):
        cand = [min(h, max(l, x + (hi - lo) * step * F(rnd.randrange(-1000, 1001), 1000)))
                for x, l, h, lo, hi in zip(pt, lo4, hi4, lo4, hi4)]
        m2 = best(margins(pbox(cand, gam, GW)))
        if m2[0] < mv:
            (mv, lab), pt = m2, cand
        if it % 15 == 14:
            step /= 3
    print('gamma+1 %.1e  min point margin %.6g (best test %s)  at uA %.4f rA %.4f uB %.4f rB %.4f'
          % (float(gam + 1), mv, lab, *[float(x) for x in pt]), flush=True)
    if gam == GAMS[0]:
        pt_m1 = pt
# enclosure effect: the worst gamma=-1 point with growing gamma box width
print('gamma box width effect at the worst point of the first gamma, gamma in [g, g+w]:')
pt = pt_m1
for k in (14, 10, 8, 6, 4, 3, 2):
    m = margins(pbox(pt, GAMS[0], F(1, 10 ** k)))
    print('  w 1e-%d  best %s  plane_A %s plane_B %s inclined %s volume %s' %
          (k, best(m), m['plane_A'], m['plane_B'], m['inclined'], m['volume']), flush=True)
