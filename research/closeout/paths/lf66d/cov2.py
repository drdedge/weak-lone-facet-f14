"""lf66d: two-pivot meridian covers WITH the c22low first-pole correction (tpk.py of this folder).
Derived from lf66c/e23b.py (same tests, same box conventions); the only new ingredient is the
correction (README 'Correction'), applied on the own side (own pivot of index 2, g = 1) and the
opposite side (other pivot of index 2, D = -a, g = -gamma) of each meridian.

Box order: [u (marked 2nd cosine), rho (marked 2r/(1+u)), v (other pivot cosine),
            q (other pivot: normalised radius if 2nd pole, actual radius if 3rd pole), gamma].
Kinds:
  e23m2  e23bound mode 2: u [.10,.999], rho [.701754,.80], v [.10,.93], q [.833333,1], g [-1,0]
  c22m0  c22low mode 0:   u [0,.10],    rho [.701754,1],   v [.10,.93], q [.701754,1], g [-1,.7]
  c22m3  c22low mode 3:   u [0,.10],    rho [.701754,1],   v [-1,1] 3rd pivot, q [0,1] actual, g [-1,1]
         (57q >= 20(1+v); q <= .93v + .3676 sqrt(1-v^2) for v < .93; early ball (193/186)e)
Exclusions: axial (every pivot 3 r G(-u) < 1), prefix/turn rules (3rd pivot), meridian test in
either pivot plane with opposite cut and first-pole corrections.
usage: python3 -IB cov2.py KIND [--max NODES] [--nocorr] [--sample K SEED --depth D [--only I]]
       [--set i lo hi]   (replace box side i by [lo, hi], Fractions; for controls)
       [--minw X]        (minimum side width, default 1e-7)
       [--fan N EXT] [--tilts a,b,...]  (fan and tilt numerators over 100; defaults as lf66c/e23b.py)"""
import sys, time, random
from fractions import Fraction as F
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import tpk

args = sys.argv[1:]
kind = args[0]
MAXN = int(args[args.index('--max') + 1]) if '--max' in args else 8000000
CORR = '--nocorr' not in args
MINW = F(args[args.index('--minw') + 1]) if '--minw' in args else F(1, 10 ** 7)
S = tpk.S
if '--fan' in args:
    _k = args.index('--fan'); fan = tpk.Fan(int(args[_k + 1]), int(args[_k + 2]))
else:
    fan = tpk.Fan(24, 40)
if '--tilts' in args:
    TILTS = [(int(x), 100) for x in args[args.index('--tilts') + 1].split(',')]
else:
    TILTS = [(18, 100), (24, 100), (12, 100), (32, 100), (7, 100), (42, 100), (55, 100)]
stats = {'gap': None}
cstat = {}
if kind == 'e23m2':
    KAP = S; third = False
    box = [(F(10, 100), F(999, 1000)), (F(701754, 10 ** 6), F(80, 100)), (F(10, 100), F(93, 100)),
           (F(833333, 10 ** 6), F(1)), (F(-1), F(0))]
elif kind == 'c22m0':
    KAP = S; third = False
    box = [(F(0), F(10, 100)), (F(701754, 10 ** 6), F(1)), (F(10, 100), F(93, 100)),
           (F(701754, 10 ** 6), F(1)), (F(-1), F(7, 10))]
elif kind == 'c22m3':
    KAP = tpk.hi(F(193, 186)); third = True
    box = [(F(0), F(10, 100)), (F(701754, 10 ** 6), F(1)), (F(-1), F(1)),
           (F(0), F(1)), (F(-1), F(1))]
else:
    raise SystemExit('kind')
k = 0
while '--set' in args[k:]:
    k = args.index('--set', k)
    i = int(args[k + 1]); box[i] = (F(args[k + 2]), F(args[k + 3])); k += 1
assert all(l <= h for l, h in box)
C93, S93 = F(93, 100), F(3676, 10000)
assert S93 ** 2 > 1 - C93 ** 2


def test(b):
    (u0, u1), (p0, p1), (v0, v1), (q0, q1), (g0, g1) = b
    P0, P1 = tpk.lo(p0), min(tpk.hi(p1), S)
    A = tpk.make_pivot(tpk.lo(u0), tpk.hi(u1), P0, P1, 2)
    fA = tpk.make_fp(A, P0, P1) if CORR else None
    if not third:
        Q0, Q1 = tpk.lo(q0), min(tpk.hi(q1), S)
        B = tpk.make_pivot(tpk.lo(v0), tpk.hi(v1), Q0, Q1, 2)
        fB = tpk.make_fp(B, Q0, Q1) if CORR else None
    else:
        if 57 * q1 < 20 * (1 + v0):
            return 'prefix'
        B = tpk.make_pivot_actual(tpk.lo(v0), tpk.hi(v1), tpk.lo(q0), tpk.hi(q1), 3)
        if v1 < C93 and q0 > C93 * v1 + S93 * F(B.arc.shi, S):
            return 'turn'
        fB = None                                  # a third pole: no correction for it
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
print('cov2', kind, 'corr', CORR, 'absw', ABSW, 'fan', len(fan.rays), 'tilts', TILTS, 'box', [(str(l), str(h)) for l, h in box], 'max', MAXN, flush=True)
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
    print('cov2', kind, 'sample', K, 'seed', seed, 'depth', depth, 'closed', closed, 'of', K,
          'nodes', tot, 'corr-uses', cstat, 'time', round(time.time() - t0, 1))
    for f in fails[:10]:
        print(' open sub-box', f)
    sys.exit(0)
ok, nodes, leaves, bad = tpk.cover(box, test, W, MAXN, MINW, absolute=ABSW,
                                   log=lambda n, s: print('  progress', n, s, round(time.time() - t0), 's',
                                                          flush=True) if n % 100000 == 0 else None)
print('cov2', kind, 'corr', CORR, 'PASS' if ok else 'FAIL', 'nodes', nodes, 'leaves', leaves,
      'sum', sum(leaves.values()), 'corr-uses', cstat,
      'min gap', None if stats['gap'] is None else float(F(stats['gap'], S)), 'time', round(time.time() - t0, 1))
if ok:
    assert nodes + 1 == 2 * sum(leaves.values())
else:
    print('unresolved box', [(float(l), float(h)) for l, h in bad])
    print('unresolved box exact', [(str(l), str(h)) for l, h in bad])
sys.exit(0)
