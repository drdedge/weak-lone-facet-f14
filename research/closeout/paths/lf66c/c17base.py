"""R10 (c17baseline.md): independent re-run of the two-second-pole baseline cover with our own
kernel (tpk.py).  Theorem: max over the two arms of |b_2| / G_2(e.b_2/|b_2|) > 833334/10^6.

Contrary hypothesis: both normalised second radii rho = r_2/G_2(u_2) <= d = .833334.
Arm p is an arm with a pole of axial component <= -1/3 (Minkowski-Radon), arm q the other.
  mode 0: p's pivot is p_2 (u = e.n(p_2) in [-1, .95], G_5); q's pivot q_2 (G_5).
  mode 1: u_2(p) >= .95; p's pivot is p_3 (cosine u in [-1,1], actual radius r in [0, d], G_4),
          with |p_3| <= d(.95u + .313 sqrt(1-u^2)) for u < .95.
Box: (u, v, rho_p (or r_p), rho_q, gamma) as in c17baseline.md:119-124.  Box exclusions:
  axial: 3 r G_j(-u) < 1 for p's pivot (no earlier pole has negative axial component);
  mode 1 radius rule;  meridian test in either pivot plane with the opposite cut (gamma < 0),
  tilts t in T below, our fan (N, ext), N > 8M strictly.
usage: python3 -IB c17base.py MODE [--cap 833334] [--N 24] [--ext 40] [--max NODES]
       --cap 1000000 is the negative control (the cover must fail).
"""
import sys, time
from fractions import Fraction as F
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import tpk

args = sys.argv[1:]
mode = int(args[0])
cap = F(int(args[args.index('--cap') + 1]) if '--cap' in args else 833334, 10 ** 6)
NF = int(args[args.index('--N') + 1]) if '--N' in args else 24
EXT = int(args[args.index('--ext') + 1]) if '--ext' in args else 40
MAXN = int(args[args.index('--max') + 1]) if '--max' in args else 3000000
control = cap > F(833334, 10 ** 6)
S = tpk.S
fan = tpk.Fan(NF, EXT)
TILTS = [(18, 100), (24, 100), (12, 100), (32, 100), (7, 100), (42, 100), (55, 100)]
KAP = S
C95, S95 = F(95, 100), F(313, 1000)
assert S95 ** 2 > 1 - C95 ** 2
stats = {'gap': None}

if mode == 0:
    box = [(F(-1), F(95, 100)), (F(-1), F(1)), (F(0), cap), (F(0), cap), (F(-1), F(1))]
else:
    box = [(F(-1), F(1)), (F(-1), F(1)), (F(0), cap), (F(0), cap), (F(-1), F(1))]


def test(b):
    (u0, u1), (v0, v1), (p0, p1), (q0, q1), (g0, g1) = b
    if mode == 0:
        P = tpk.make_pivot(tpk.lo(u0), tpk.hi(u1), tpk.lo(p0), tpk.hi(p1), 2)
    else:
        P = tpk.make_pivot_actual(tpk.lo(u0), tpk.hi(u1), tpk.lo(p0), tpk.hi(p1), 3)
        if u1 < C95:
            # |p_3| <= d (.95 u + .313 sqrt(1-u^2)): exclude if r_lo exceeds the upper bound
            bound = cap * (C95 * u1) + cap * S95 * F(P.arc.shi, S)
            if p0 > bound:
                return 'radius'
    Q = tpk.make_pivot(tpk.lo(v0), tpk.hi(v1), tpk.lo(q0), tpk.hi(q1), 2)
    # axial: some pole of arm p has q.(-e) >= 1/3; only the pivot and later poles can
    if 3 * P.sup(P.arc.up(-S, 0), S) < S:
        return 'axial'
    G0, G1 = max(tpk.lo(g0), -S), min(tpk.hi(g1), S)
    for own, oth, lab in ((P, Q, 'plane_p'), (Q, P, 'plane_q')):
        gap = tpk.plane_test(own, oth, G0, G1, KAP, fan, TILTS, cut=True)
        if gap is not None:
            if stats['gap'] is None or gap < stats['gap']:
                stats['gap'] = gap
            return lab
    return None


t0 = time.time()
ok, nodes, leaves, bad = tpk.cover(box, test, [3, 3, 4, 4, 1], MAXN, F(1, 10 ** 7),
                                   log=lambda n, s: print('  progress', n, s, round(time.time() - t0), 's', flush=True) if n % 50000 == 0 else None)
print('c17base mode', mode, 'cap', cap, 'N', NF, 'ext', EXT, 'control' if control else 'main',
      'PASS' if ok else 'FAIL', 'nodes', nodes, 'leaves', leaves, 'sum', sum(leaves.values()),
      'min gap', None if stats['gap'] is None else float(F(stats['gap'], S)), 'time', round(time.time() - t0, 1))
if ok:
    assert nodes + 1 == 2 * sum(leaves.values())
else:
    print('unresolved box', [(float(l), float(h)) for l, h in bad])
sys.exit(0 if ok != control else 1)
