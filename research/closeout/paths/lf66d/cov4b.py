"""lf66d cov4b = cov4.py + the c27four fifth-direction support bound in the inclined sections
(tpk5.incl_test5; README C6).  Everything else is identical to cov4.py.
Fifth-direction intervals: --fifth MA MB (default 4 96; 0 0 = off); --tri2 adds the stronger
second-pivot triangle (README C7); --alphas a,b,... inclined-section slopes over 100.
With --fifth 0 0 (no --tri2) and the default alphas the test is exactly cov4.test.
Original cov4 header:
upper ends of c26four / c27four (u_2 >= W = .7926 => u_3 < W) with our kernel.

c26up (tmp/c26four.md:111-182): both arms u_2 >= W, marked arm u_3 >= W.  Marked arm: FOURTH pole as
  pivot A; other arm: THIRD pole as pivot B.  Box [uA, rA (actual), uB, rB (actual), gamma], all
  cosines in [-1, 1], lengths in [0, 1], gamma in [-1, 1].
c27up (tmp/c27four.md:39-60): marked arm u_2, u_3 >= W, other arm u_2 < W (c26up).  Pivot A: fourth
  pole (as c26up); pivot B: other arm's SECOND pole, cosine in [.10, W] (c22low), normalised radius
  2r/(1+u) in [.80, 1] (e23bound).
Rules (proofs in README):
  prefix   index 3: 57 r >= 20(1+u);  index 4: 143 r >= 50(1+u)        (e17prefix, C_j >= C_2)
  radius   r <= max_{W<=v<=1} (d+v)/(d+1) (u v + w sqrt(1-v^2))_+, d = index - 2
  early ball factor 1.175 >= (2+W)/(3W); all earlier poles have nonnegative axial projection
  axial    excluded if every pivot has 3 r G_{7-j}(-u) < 1
  volume   tpk.volume_test (cube |Y|_inf = 3)
  inclined tpk.incl_test, alpha in {.28, .42}, predecessor triangles: index 3/4 pivots B = 1.2998,
           A = .61 (predecessor cosine >= W); index 2 pivot A = 1/2, B = sqrt(P0/(1-P0))
  meridian tpk.plane_test, cut, predecessor correction PD (index 3/4, B = 1.2998) or first-pole
           correction FP (index 2), own and opposite side.
usage: python3 -IB cov4b.py KIND [--max N] [--nocorr] [--set i lo hi] [--minw X] [--W w (control)]
       [--sample K SEED --depth D [--only I]]"""
import sys, time, random
from fractions import Fraction as F
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import tpk
import tpk5

args = sys.argv[1:]
kind = args[0]
MAXN = int(args[args.index('--max') + 1]) if '--max' in args else 20000000
CORR = '--nocorr' not in args
MINW = F(args[args.index('--minw') + 1]) if '--minw' in args else F(1, 10 ** 7)
S = tpk.S
fan = tpk.Fan(24, 40)
ifan = tpk.Fan(24, 0)
cube = tpk.cube_points(3)
TILTS = [(18, 100), (24, 100), (12, 100), (32, 100), (7, 100), (42, 100), (55, 100)]
ALPHAS = [(int(x), 100) for x in args[args.index('--alphas') + 1].split(',')] if '--alphas' in args else [(28, 100), (42, 100)]
WF = F(args[args.index('--W') + 1]) if '--W' in args else F(7926, 10000)   # --W: control only
Wn, Wd = WF.numerator, WF.denominator
if WF == F(7926, 10000):
    KAPF, BP, AQ = F(1175, 1000), (12998, 10000), (61, 100)
else:                                    # derived constants for a control threshold
    KAPF = F(-((-(2 + WF) * 1000) // (3 * WF)), 1000)
    BP = (max(k for k in range(0, 10 ** 6) if F(k, 10000) ** 2 * (1 - WF ** 2) <= WF ** 2), 10000) \
        if WF < 1 else None
    AQ = (min(k for k in range(0, 1001) if F(k, 1000) ** 2 >= 1 - WF ** 2), 1000)
KAP = tpk.hi(KAPF)
assert (2 + WF) / (3 * WF) <= KAPF
assert F(BP[0], BP[1]) ** 2 * (1 - WF ** 2) <= WF ** 2       # B <= W / sqrt(1-W^2)
assert F(AQ[0], AQ[1]) ** 2 >= 1 - WF ** 2                  # |Q| <= sqrt(1-W^2) <= A
CPRED = (BP[0], BP[1], AQ[0], AQ[1])
_f = args.index('--fifth') if '--fifth' in args else None
MA5, MB5 = (int(args[_f + 1]), int(args[_f + 2])) if _f is not None else (4, 96)
TRI2 = '--tri2' in args                            # c27four.md:61-103 triangle (README C7); off by default
F5A = tpk5.Fifth(1, MA5) if MA5 else None          # pivot A: fourth pole, k = 1
F5B = tpk5.Fifth(3, MB5) if MB5 else None          # c27up pivot B: second pole, k = 3
F5B3 = tpk5.Fifth(2, MB5) if MB5 else None         # c26up pivot B: third pole, k = 2
stats = {'gap': None}
cstat = {}
if kind == 'c26up':
    second = False
    box = [(F(-1), F(1)), (F(0), F(1)), (F(-1), F(1)), (F(0), F(1)), (F(-1), F(1))]
elif kind == 'c27up':
    second = True
    box = [(F(-1), F(1)), (F(0), F(1)), (F(10, 100), max(WF, F(10, 100))), (F(80, 100), F(1)), (F(-1), F(1))]
else:
    raise SystemExit('kind')
k = 0
while '--set' in args[k:]:
    k = args.index('--set', k)
    i = int(args[k + 1]); box[i] = (F(args[k + 2]), F(args[k + 3])); k += 1


def test(b):
    (u0, u1), (p0, p1), (v0, v1), (q0, q1), (g0, g1) = b
    # marked arm, fourth pole
    if 143 * p1 < 50 * (1 + u0):
        return 'prefix_A'
    A = tpk.make_pivot_actual(tpk.lo(u0), tpk.hi(u1), tpk.lo(p0), tpk.hi(p1), 4)
    if A.rlo > tpk.rad_bound_up(A.arc.c1, A.arc.shi, 2, Wn, Wd):
        return 'radius_A'
    if not second:
        if 57 * q1 < 20 * (1 + v0):
            return 'prefix_B'
        B = tpk.make_pivot_actual(tpk.lo(v0), tpk.hi(v1), tpk.lo(q0), tpk.hi(q1), 3)
        if B.rlo > tpk.rad_bound_up(B.arc.c1, B.arc.shi, 1, Wn, Wd):
            return 'radius_B'
        fB = tpk.PD(B, *BP) if CORR else None
        cB = CPRED if CORR else None
    else:
        Q0, Q1 = tpk.lo(q0), min(tpk.hi(q1), S)
        B = tpk.make_pivot(tpk.lo(v0), tpk.hi(v1), Q0, Q1, 2)
        fB = tpk.make_fp(B, Q0, Q1) if CORR else None
        cB = tpk.second_B(B, Q0, Q1) if CORR else None
    fA = tpk.PD(A, *BP) if CORR else None
    cA = CPRED if CORR else None
    if 3 * A.sup(A.arc.up(-S, 0), S) < S and 3 * B.sup(B.arc.up(-S, 0), S) < S:
        return 'axial'
    G0, G1 = max(tpk.lo(g0), -S), min(tpk.hi(g1), S)
    if tpk.volume_test(A, B, G0, G1, KAP, cube):
        return 'volume'
    gap = tpk5.incl_test5(A, B, G0, G1, KAP, ALPHAS, ifan, F5A, F5B if second else F5B3,
                          cA=cA, cB=cB, stat=cstat, rhoB=(Q0 if (second and TRI2) else None))
    if gap is not None:
        stats['gap'] = gap if stats['gap'] is None else min(gap, stats['gap'])
        return 'inclined'
    for own, oth, fo, ft, lab in ((A, B, fA, fB, 'plane_A'), (B, A, fB, fA, 'plane_B')):
        gap = tpk.plane_test(own, oth, G0, G1, KAP, fan, TILTS, cut=True, fp_own=fo, fp_oth=ft,
                             stat=cstat)
        if gap is not None:
            stats['gap'] = gap if stats['gap'] is None else min(gap, stats['gap'])
            return lab
    return None


W = [3, 4, 3, 4, 1]
ABSW = '--relw' not in args    # default: absolute widths x weights (archive convention)
t0 = time.time()
print('cov4b', kind, 'fifth', MA5, MB5, 'corr', CORR, 'absw', ABSW, 'box', [(str(l), str(h)) for l, h in box], 'max', MAXN, flush=True)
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
        print(' sample', i, 'closed' if ok else 'OPEN', 'nodes', nodes, leaves, flush=True)
    print('cov4b', kind, 'fifth', MA5, MB5, 'sample', K, 'seed', seed, 'depth', depth, 'closed', closed, 'of', K,
          'nodes', tot, 'corr-uses', cstat, 'time', round(time.time() - t0, 1))
    for f in fails[:10]:
        print(' open sub-box', f)
    sys.exit(0)
ok, nodes, leaves, bad = tpk.cover(box, test, W, MAXN, MINW, absolute=ABSW,
                                   log=lambda n, s: print('  progress', n, s, round(time.time() - t0), 's',
                                                          flush=True) if n % 100000 == 0 else None)
print('cov4b', kind, 'fifth', MA5, MB5, 'corr', CORR, 'PASS' if ok else 'FAIL', 'nodes', nodes, 'leaves', leaves,
      'sum', sum(leaves.values()), 'corr-uses', cstat,
      'min gap', None if stats['gap'] is None else float(F(stats['gap'], S)), 'time', round(time.time() - t0, 1))
if ok:
    assert nodes + 1 == 2 * sum(leaves.values())
else:
    print('unresolved box', [(float(l), float(h)) for l, h in bad])
    print('unresolved box exact', [(str(l), str(h)) for l, h in bad])
sys.exit(0)
