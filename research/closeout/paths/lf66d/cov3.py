"""lf66d: e25third covers (tmp/e25third.md:93-118) with our kernel (tpk.py of this folder):
meridian tests with opposite cut, the predecessor correction (2) for third pivots (class PD) and
the c22low first-pole correction for second pivots (class FP), on both sides.

Theorem (contrary hypothesis): marked arm with cot theta_2 >= 1.2 (u_2 >= 6/sqrt(61) > .76821),
third pivot u in [-1, 1], rho = r_3/G_3(u) in [.701754, .80].
Box order: [u, rho, v (other pivot cosine), q (other pivot normalised radius), gamma in [-1, 1]].
Kinds:
  e25m2  other arm second pivot: v in [.10, .93], q = 2r/(1+v) in [.80, 1]   (c22low, e23bound)
  e25m3  other arm third pivot:  v in [-1, 1],   q = r/G_3(v) in [.701754, 1] (second cosine >= .93)
Rules: marked turn  r <= .7682 u + .64025 sqrt(1-u^2) for u < .7682 (.64025^2 > 1 - .7682^2);
       other turn (e25m3) r <= .93 v + .3676 sqrt(1-v^2) for v < .93;
       early ball factor 1.151 >= (1 + 1/u_2)/2 for u_2 >= .76821 (also >= 193/186);
       axial: excluded if every pivot has 3 r G_{7-j}(-u) < 1.
Predecessor B: 6/5 for the marked arm (cot >= 1.2); 5/2 for an other third pivot
       (cot theta_2 >= .93/.3676 > 2.5).
usage: python3 -IB cov3.py KIND [--max N] [--nocorr] [--set i lo hi] [--minw X]
       [--sample K SEED --depth D [--only I]]"""
import sys, time, random
from fractions import Fraction as F
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import tpk

args = sys.argv[1:]
kind = args[0]
MAXN = int(args[args.index('--max') + 1]) if '--max' in args else 20000000
CORR = '--nocorr' not in args
MINW = F(args[args.index('--minw') + 1]) if '--minw' in args else F(1, 10 ** 7)
S = tpk.S
fan = tpk.Fan(24, 40)
TILTS = [(18, 100), (24, 100), (12, 100), (32, 100), (7, 100), (42, 100), (55, 100)]
KAP = tpk.hi(F(1151, 1000))
stats = {'gap': None}
cstat = {}
if kind == 'e25m2':
    third = False
    box = [(F(-1), F(1)), (F(701754, 10 ** 6), F(80, 100)), (F(10, 100), F(93, 100)),
           (F(80, 100), F(1)), (F(-1), F(1))]
elif kind == 'e25m3':
    third = True
    box = [(F(-1), F(1)), (F(701754, 10 ** 6), F(80, 100)), (F(-1), F(1)),
           (F(701754, 10 ** 6), F(1)), (F(-1), F(1))]
else:
    raise SystemExit('kind')
k = 0
while '--set' in args[k:]:
    k = args.index('--set', k)
    i = int(args[k + 1]); box[i] = (F(args[k + 2]), F(args[k + 3])); k += 1
PM, SM = F(7682, 10000), F(64025, 100000)
P93, S93 = F(93, 100), F(3676, 10000)
assert SM ** 2 > 1 - PM ** 2 and S93 ** 2 > 1 - P93 ** 2
assert F(36, 61) > PM ** 2                       # 6/sqrt(61) > .7682
assert (1 + 1 / F(76821, 100000)) / 2 < F(1151, 1000) and F(76821, 100000) ** 2 < F(36, 61)
assert F(93, 100) ** 2 / (1 - F(93, 100) ** 2) > F(5, 2) ** 2   # cot >= 2.5 when u_2 >= .93


def test(b):
    (u0, u1), (p0, p1), (v0, v1), (q0, q1), (g0, g1) = b
    A = tpk.make_pivot(tpk.lo(u0), tpk.hi(u1), tpk.lo(p0), tpk.hi(p1), 3)
    if u1 < PM and F(A.rlo, S) > PM * u1 + SM * F(A.arc.shi, S):
        return 'turn_marked'
    fA = tpk.PD(A, 6, 5) if CORR else None
    Q0, Q1 = tpk.lo(q0), min(tpk.hi(q1), S)
    if not third:
        B = tpk.make_pivot(tpk.lo(v0), tpk.hi(v1), Q0, Q1, 2)
        fB = tpk.make_fp(B, Q0, Q1) if CORR else None
    else:
        B = tpk.make_pivot(tpk.lo(v0), tpk.hi(v1), Q0, tpk.hi(q1), 3)
        if v1 < P93 and F(B.rlo, S) > P93 * v1 + S93 * F(B.arc.shi, S):
            return 'turn_other'
        fB = tpk.PD(B, 5, 2) if CORR else None
    if 3 * A.sup(A.arc.up(-S, 0), S) < S and 3 * B.sup(B.arc.up(-S, 0), S) < S:
        return 'axial'
    G0, G1 = max(tpk.lo(g0), -S), min(tpk.hi(g1), S)
    for own, oth, fo, ft, lab in ((A, B, fA, fB, 'plane_marked'), (B, A, fB, fA, 'plane_other')):
        gap = tpk.plane_test(own, oth, G0, G1, KAP, fan, TILTS, cut=True, fp_own=fo, fp_oth=ft,
                             stat=cstat)
        if gap is not None:
            if stats['gap'] is None or gap < stats['gap']:
                stats['gap'] = gap
            return lab
    return None


W = [3, 4, 3, 4, 1]
ABSW = '--relw' not in args    # default: absolute widths x weights (archive convention)
t0 = time.time()
print('cov3', kind, 'corr', CORR, 'absw', ABSW, 'box', [(str(l), str(h)) for l, h in box], 'max', MAXN, flush=True)
if '--sample' in args:
    k = args.index('--sample'); K = int(args[k + 1]); seed = int(args[k + 2])
    depth = int(args[args.index('--depth') + 1])
    ONLY = int(args[args.index('--only') + 1]) if '--only' in args else None
    rnd = random.Random(seed)
    closed = 0; tot = 0; fails = []
    for i in range(K):
        sub = []
        for (l, h) in box:
            w = (h - l) / 2 ** depth
            j = rnd.randrange(2 ** depth)
            sub.append((l + j * w, l + (j + 1) * w))
        if ONLY is not None and i != ONLY:
            continue
        ok, nodes, leaves, bad = tpk.cover(sub, test, W, MAXN, MINW, absolute=ABSW)
        tot += nodes; closed += ok
        if not ok:
            fails.append((i, [(float(l), float(h)) for l, h in sub]))
        print(' sample', i, 'closed' if ok else 'OPEN', 'nodes', nodes, flush=True)
    print('cov3', kind, 'sample', K, 'seed', seed, 'depth', depth, 'closed', closed, 'of', K,
          'nodes', tot, 'corr-uses', cstat, 'time', round(time.time() - t0, 1))
    for f in fails[:10]:
        print(' open sub-box', f)
    sys.exit(0)
ok, nodes, leaves, bad = tpk.cover(box, test, W, MAXN, MINW, absolute=ABSW,
                                   log=lambda n, s: print('  progress', n, s, round(time.time() - t0), 's',
                                                          flush=True) if n % 100000 == 0 else None)
print('cov3', kind, 'corr', CORR, 'PASS' if ok else 'FAIL', 'nodes', nodes, 'leaves', leaves,
      'sum', sum(leaves.values()), 'corr-uses', cstat,
      'min gap', None if stats['gap'] is None else float(F(stats['gap'], S)), 'time', round(time.time() - t0, 1))
if ok:
    assert nodes + 1 == 2 * sum(leaves.values())
else:
    print('unresolved box', [(float(l), float(h)) for l, h in bad])
    print('unresolved box exact', [(str(l), str(h)) for l, h in bad])
sys.exit(0)
