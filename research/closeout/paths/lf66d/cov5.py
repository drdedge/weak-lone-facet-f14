"""lf66d: l22right covers (tmp/l22right.md: v_2^A . v_2^B < 0) with our kernel.
Contrary hypothesis: v_2^A . v_2^B >= 0.  W = 9/10; pivot on each arm: second pole if d_2 <= W,
third pole if d_2 >= W.  Box [d, (rho or r), f, (rho or r), gamma = a.b'].
  l22_22  both second pivots: d, f in [0, .9], rho = 2r/(1+d) in [.701754, 1], gamma in [0, 1], kappa 1
  l22_32  A third (d in [-1,1], actual r in [0,1]), B second (f in [0,.9], rho in [.701754,1]),
          gamma in [-1, 1], kappa 19/18
  l22_33  both third, d <= f (arms labelled by pivot cosine), gamma in [-1, 1], kappa 19/18
Rules: prefix 57 r >= 20(1+d) at a third pivot; azimuth limiter (2) of l22right.md:39-63 (radius
  bound from the second pole of cosine t in [W, 1], with C bounding the pivot's transverse dot
  product with its own second direction; splits 1:1, 1:3, 3:1 for two third pivots);
  axial (every pivot 3 r G(-d) < 1); volume test; inclined sections alpha .28, .42 (with the
  predecessor triangles: third pivot B = 2, A = .436; second pivot A = 1/2, B = sqrt(P0/(1-P0)));
  pivot meridians with corrections (FP for second pivots, PD with B = 2 for third pivots);
  rotated planes C = .95, .85 for both orders (no corrections).
usage: python3 -IB cov5.py KIND [--max N] [--nocorr] [--set i lo hi] [--minw X] [--b B (control, B < 0)]
       [--sample K SEED --depth D [--only I]]"""
import sys, time, random
from fractions import Fraction as F
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import tpk
second_B = tpk.second_B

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
ALPHAS = [(28, 100), (42, 100)]
ROTS = [(95, 100), (85, 100)]
Wn, Wd = 9, 10
WF = F(Wn, Wd)
assert WF ** 2 / (1 - WF ** 2) >= 4                    # cot theta_2 >= 2 when d_2 >= W
assert F(436, 1000) ** 2 >= 1 - WF ** 2                # |Q| <= sqrt(1-W^2) <= .436
CP3 = (2, 1, 436, 1000)
stats = {'gap': None}
cstat = {}
if kind == 'l22_22':
    tA = tB = False; KAP = S
    box = [(F(0), WF), (F(701754, 10 ** 6), F(1)), (F(0), WF), (F(701754, 10 ** 6), F(1)), (F(0), F(1))]
elif kind == 'l22_32':
    tA, tB = True, False; KAP = tpk.hi(F(19, 18))
    box = [(F(-1), F(1)), (F(0), F(1)), (F(0), WF), (F(701754, 10 ** 6), F(1)), (F(-1), F(1))]
elif kind == 'l22_33':
    tA = tB = True; KAP = tpk.hi(F(19, 18))
    box = [(F(-1), F(1)), (F(0), F(1)), (F(-1), F(1)), (F(0), F(1)), (F(-1), F(1))]
else:
    raise SystemExit('kind')
assert (1 + WF) / (2 * WF) <= F(19, 18)
k = 0
while '--set' in args[k:]:
    k = args.index('--set', k)
    i = int(args[k + 1]); box[i] = (F(args[k + 2]), F(args[k + 3])); k += 1


BCTL = F(args[args.index('--b') + 1]) if '--b' in args else F(0)      # --b: control only
assert -1 < BCTL <= 0
BS = tpk.lo(BCTL); BW = tpk.squ(tpk.hi(1 - BCTL ** 2))               # b (lower), sqrt(1-b^2) (upper)
if kind == 'l22_22':
    box[4] = (BCTL, F(1))


def cos_parts(g1):
    """upper bounds of cos(delta), cos(delta/2), cos(delta/4), cos(3 delta/4) for
    delta = arccos(g1) - arccos(b) >= 0 (g1 < b <= 0):
    cos(delta) = g1 b + sqrt(1-g1^2) sqrt(1-b^2)   (b = 0: sqrt(1 - g1^2))."""
    c1 = min(tpk.mulu(g1, BS) + tpk.mulu(tpk.squ(S - tpk.muld(g1, g1)), BW), S)
    c2 = min(tpk.squ(-((-(S + c1)) // 2)), S)
    c4 = min(tpk.squ(-((-(S + c2)) // 2)), S)
    c34 = 4 * tpk.mulu(tpk.mulu(c4, c4), c4) - 3 * c4
    return c1, c2, c4, min(c34, S)


def radok(P, C):
    """True if the azimuth limiter (2) with dot-product bound C (scaled, 0 <= C <= S) excludes P."""
    return P.rlo > tpk.rad_bound_up(P.arc.c1, tpk.mulu(P.arc.shi, C), 1, Wn, Wd)


def mk(third, c0, c1, l0, l1):
    if third:
        P = tpk.make_pivot_actual(tpk.lo(c0), tpk.hi(c1), tpk.lo(l0), tpk.hi(l1), 3)
        return P, (tpk.PD(P, 2, 1) if CORR else None), (CP3 if CORR else None)
    L0, L1 = tpk.lo(l0), min(tpk.hi(l1), S)
    P = tpk.make_pivot(tpk.lo(c0), tpk.hi(c1), L0, L1, 2)
    return P, (tpk.make_fp(P, L0, L1) if CORR else None), (second_B(P, L0, L1) if CORR else None)


def kappa_range(G0, G1, Cn, Cd):
    """enclosure of gam C + sqrt(1-gam^2) sqrt(1-C^2) for gam in [G0, G1]."""
    C = Cn * S // Cd; Cu = -((-Cn * S) // Cd)
    sC_lo = tpk.sqd(S - tpk.mulu(Cu, Cu)); sC_hi = tpk.squ(S - tpk.muld(C, C))
    ga = tpk.Arc(G0, G1)
    lo_ = min(tpk.muld(G0, C), tpk.muld(G0, Cu)) + tpk.muld(sC_lo, ga.slo)
    hi_ = max(tpk.mulu(G1, C), tpk.mulu(G1, Cu)) + tpk.mulu(sC_hi, ga.shi)
    return max(lo_, -S), min(hi_, S)


def test(b):
    (d0, d1), (p0, p1), (f0, f1), (q0, q1), (g0, g1) = b
    if tA and tB and d0 > f1:
        return 'order'
    if tA and 57 * p1 < 20 * (1 + d0):
        return 'prefix_A'
    if tB and 57 * q1 < 20 * (1 + f0):
        return 'prefix_B'
    A, fA, cA = mk(tA, d0, d1, p0, p1)
    B, fB, cB = mk(tB, f0, f1, q0, q1)
    G0, G1 = max(tpk.lo(g0), -S), min(tpk.hi(g1), S)
    if tA or tB:
        if G1 < BS:
            c1, c2, c4, c34 = cos_parts(G1)
        else:
            c1 = c2 = c4 = c34 = S
        if tA and tB:
            if radok(A, S) or radok(B, S):
                return 'azimuth'
            if G1 < BS:
                for ca, cb in ((c2, c2), (c4, c34), (c34, c4)):
                    if radok(A, ca) and radok(B, cb):
                        return 'azimuth'
        elif tA and radok(A, c1):
            return 'azimuth'
    if 3 * A.sup(A.arc.up(-S, 0), S) < S and 3 * B.sup(B.arc.up(-S, 0), S) < S:
        return 'axial'
    if tpk.volume_test(A, B, G0, G1, KAP, cube):
        return 'volume'
    gap = tpk.incl_test(A, B, G0, G1, KAP, ALPHAS, ifan, cA=cA, cB=cB, stat=cstat)
    if gap is not None:
        stats['gap'] = gap if stats['gap'] is None else min(gap, stats['gap'])
        return 'inclined'
    for own, oth, fo, ft, lab in ((A, B, fA, fB, 'plane_A'), (B, A, fB, fA, 'plane_B')):
        gap = tpk.plane_test(own, oth, G0, G1, KAP, fan, TILTS, cut=True, fp_own=fo, fp_oth=ft,
                             stat=cstat)
        if gap is not None:
            stats['gap'] = gap if stats['gap'] is None else min(gap, stats['gap'])
            return lab
    for (Cn, Cd) in ROTS:
        K0, K1 = kappa_range(G0, G1, Cn, Cd)
        for own, oth, lab in ((A, B, 'rot_A'), (B, A, 'rot_B')):
            gap = tpk.plane_test(own, oth, K0, K1, KAP, fan, TILTS, cut=True, rot=(Cn, Cd))
            if gap is not None:
                stats['gap'] = gap if stats['gap'] is None else min(gap, stats['gap'])
                return lab
    return None


W = [3, 4, 3, 4, 1]
ABSW = '--relw' not in args    # default: absolute widths x weights (archive convention)
t0 = time.time()
print('cov5', kind, 'corr', CORR, 'absw', ABSW, 'box', [(str(l), str(h)) for l, h in box], 'max', MAXN, flush=True)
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
    print('cov5', kind, 'sample', K, 'seed', seed, 'depth', depth, 'closed', closed, 'of', K,
          'nodes', tot, 'corr-uses', cstat, 'time', round(time.time() - t0, 1))
    for f in fails[:10]:
        print(' open sub-box', f)
    sys.exit(0)
ok, nodes, leaves, bad = tpk.cover(box, test, W, MAXN, MINW, absolute=ABSW,
                                   log=lambda n, s: print('  progress', n, s, round(time.time() - t0), 's',
                                                          flush=True) if n % 100000 == 0 else None)
print('cov5', kind, 'corr', CORR, 'PASS' if ok else 'FAIL', 'nodes', nodes, 'leaves', leaves,
      'sum', sum(leaves.values()), 'corr-uses', cstat,
      'min gap', None if stats['gap'] is None else float(F(stats['gap'], S)), 'time', round(time.time() - t0, 1))
if ok:
    assert nodes + 1 == 2 * sum(leaves.values())
else:
    print('unresolved box', [(float(l), float(h)) for l, h in bad])
    print('unresolved box exact', [(str(l), str(h)) for l, h in bad])
sys.exit(0)
