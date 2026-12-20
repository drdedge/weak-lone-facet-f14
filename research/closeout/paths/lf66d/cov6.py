"""lf66d: covers for two item-6 dependencies with our kernel.
Arm p contains a pole with axial component <= -1/3 (Minkowski-Radon); the axial test is applied to
p's pivot only (no earlier pole has negative axial component).  Box [u (p pivot cosine),
v (q pivot cosine), p length, q length, gamma in [-1, 1]]; lengths are normalised 2r/(1+u) at a
second pivot, actual r at a third pivot.

c17angles (tmp/c17angles.md:3-8, 101-121): one arm has u_2 > 1/10 and rho_2 > .833334.  Contrary:
each arm is L (u_2 <= .1, rho <= 1) or H (u_2 >= .1, rho <= .833334); both H is c17baseline (lf66c, P+E).
  ang2  p L, q L     u [-1,.1]  v [-1,.1]  rho_p [0,1]       rho_q [0,1]
  ang3  p L, q H     u [-1,.1]  v [.1,1]   rho_p [0,1]       rho_q [0,.833334]
  ang4  p H, q L     u [.1,.95] v [-1,.1]  rho_p [0,.833334] rho_q [0,1]
  ang5  p H (u_2 >= .95, third pivot u [-1,1], r [0,.833334], r <= .833334(.95u + .313 sqrt(1-u^2))
        for u < .95), q L
c17both (tmp/c17both.md:12-44): both second poles have u_2 > 0.  Contrary: one arm L' (u_2 <= 0);
by ang2 the other has u_2 > .1: M (u_2 in [.1,.93]) or H' (u_2 >= .93, third pivot, r <= .93u +
.3676 sqrt(1-u^2) for u < .93, early ball 193/186).
  both6 p L', q M    u [-1,0]   v [.1,.93] rho [0,1] rho [0,1]
  both7 p M, q L'    u [.1,.93] v [-1,0]
  both8 p H', q L'   u [-1,1] (third, r [0,1])  v [-1,0]
  both9 p L', q H'   u [-1,0]   v [-1,1] (third, r [0,1])
Corrections: FP2 (c17angles first pole, own meridian, any u) on every second pivot; FP (c22low,
both sides) on second pivots where its hypotheses hold; PD (B = 5/2) on H' third pivots
(cot theta_2 >= .93/.3676 > 2.5) and PD (B = 3) on the ang5 third pivot (cot >= .95/.3123 > 3).
usage: python3 -IB cov6.py KIND [--max N] [--nocorr] [--set i lo hi] [--minw X] [--sample ...]
       [--Ja a]  (control only: c17high threshold a in place of .999)"""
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
D6 = F(833334, 10 ** 6)
one, z0 = F(1), F(0)
# (box, third_p, third_q, kappa, turn rule (c, s, cap) for a third pivot)
KINDS = {
    'ang2': ([(-one, F(1, 10)), (-one, F(1, 10)), (z0, one), (z0, one)], False, False, F(1), None),
    'ang3': ([(-one, F(1, 10)), (F(1, 10), one), (z0, one), (z0, D6)], False, False, F(1), None),
    'ang4': ([(F(1, 10), F(95, 100)), (-one, F(1, 10)), (z0, D6), (z0, one)], False, False, F(1), None),
    'ang5': ([(-one, one), (-one, F(1, 10)), (z0, D6), (z0, one)], True, False, F(1),
             (F(95, 100), F(313, 1000), D6)),
    'both6': ([(-one, z0), (F(1, 10), F(93, 100)), (z0, one), (z0, one)], False, False, F(1), None),
    'both7': ([(F(1, 10), F(93, 100)), (-one, z0), (z0, one), (z0, one)], False, False, F(1), None),
    'both8': ([(-one, one), (-one, z0), (z0, one), (z0, one)], True, False, F(193, 186),
              (F(93, 100), F(3676, 10000), one)),
    'both9': ([(-one, z0), (-one, one), (z0, one), (z0, one)], False, True, F(193, 186),
              (F(93, 100), F(3676, 10000), one)),
    # c17high (tmp/c17high.md:12-37): both u_2 < .999.  Contrary: arm J with u_2 >= .999 (third pivot,
    # r <= .999u + .04472 sqrt(1-u^2) for u < .999); other arm M (u_2 in [0,.93], second pivot,
    # rho [0,1]) or H' (u_2 >= .93, third pivot).  Early ball 1.001 (J only) or 193/186 (with H').
    'high10': ([(-one, one), (z0, F(93, 100)), (z0, one), (z0, one)], True, False, F(1001, 1000),
               (F(999, 1000), F(4472, 100000), one)),
    'high11': ([(z0, F(93, 100)), (-one, one), (z0, one), (z0, one)], False, True, F(1001, 1000),
               (F(999, 1000), F(4472, 100000), one)),
    'high12': ([(-one, one), (-one, one), (z0, one), (z0, one)], True, True, F(193, 186),
               (F(999, 1000), F(4472, 100000), one), (F(93, 100), F(3676, 10000), one)),
    'high13': ([(-one, one), (-one, one), (z0, one), (z0, one)], True, True, F(193, 186),
               (F(93, 100), F(3676, 10000), one), (F(999, 1000), F(4472, 100000), one)),
}
PDB = {F(95, 100): (3, 1), F(93, 100): (5, 2), F(999, 1000): (22, 1)}
for _c, (_n, _d) in PDB.items():
    assert _c ** 2 > F(_n, _d) ** 2 * (1 - _c ** 2)
for _t in [v for kk, v in KINDS.items()]:
    for _tr in _t[4:]:
        if _tr:
            assert _tr[1] ** 2 > 1 - _tr[0] ** 2
assert (1 + F(999, 1000)) / (2 * F(999, 1000)) <= F(1001, 1000)
if '--Ja' in args:                       # control only: J threshold a instead of .999
    _a = F(args[args.index('--Ja') + 1])
    _s = F(min(k for k in range(1, 10 ** 5 + 1) if F(k, 10 ** 5) ** 2 > 1 - _a ** 2), 10 ** 5)
    _B = max(k for k in range(0, 10 ** 5) if F(k, 100) ** 2 * (1 - _a ** 2) < _a ** 2)
    _k = F(-((-(1 + _a) * 10 ** 5) // (2 * _a)), 10 ** 5)
    PDB[_a] = (_B, 100)
    for _n in ('high10', 'high11', 'high12', 'high13'):
        t = list(KINDS[_n])
        t[3] = max(_k, t[3])
        t[4:] = [(_a, _s, one) if tr[0] == F(999, 1000) else tr for tr in t[4:]]
        KINDS[_n] = tuple(t)
spec = KINDS[kind]
box4, TP, TQ, kap, TURN = spec[:5]
TURNQ = spec[5] if len(spec) > 5 else TURN
box = box4 + [(-one, one)]
KAP = tpk.hi(kap)
# ang5: d(1+u) <= 2u for u >= .714 gives kappa = 1 (lf66c c17base mode 1); both8/9: (1+u)/(2u) <= 193/186
assert (1 + F(95, 100)) * D6 <= 2 * F(95, 100) and (1 + F(93, 100)) / (2 * F(93, 100)) <= F(193, 186)
k = 0
while '--set' in args[k:]:
    k = args.index('--set', k)
    i = int(args[k + 1]); box[i] = (F(args[k + 2]), F(args[k + 3])); k += 1
stats = {'gap': None}
cstat = {}


def mk(third, c0, c1, l0, l1, turn=None):
    if third:
        P = tpk.make_pivot_actual(tpk.lo(c0), tpk.hi(c1), tpk.lo(l0), tpk.hi(l1), 3)
        c, s_, cap = turn
        if c1 < c and l0 > cap * (c * c1) + cap * s_ * F(P.arc.shi, S):
            return P, None, True
        corr = None
        if CORR:                       # predecessor cotangent >= c/s_ (c^2 > B^2 (1 - c^2) asserted)
            corr = tpk.PD(P, *PDB[c])
        return P, corr, False
    L0, L1 = tpk.lo(l0), min(tpk.hi(l1), S)
    P = tpk.make_pivot(tpk.lo(c0), tpk.hi(c1), L0, L1, 2)
    if not CORR:
        return P, None, False
    return P, Both(tpk.FP2(P, L0, L1), tpk.make_fp(P, L0, L1)), False


class Both:
    """own side: the better of FP2 and FP (both valid); opposite side: FP."""
    def __init__(self, a, b):
        self.a, self.b = a, b

    def prep(self, glo, ghi, opp_t=None):
        if opp_t is not None:
            return self.b.prep(glo, ghi, opp_t)
        pa, pb = self.a.prep(glo, ghi, None), self.b.prep(glo, ghi, None)
        if pa is None or pb is None:
            return pa or pb
        # keep the one with the larger area factor (1 - x0)(H2(1) - Y) (a heuristic choice)
        fa = (S - pa[0]) * (pa[4] - pa[1]); fb = (S - pb[0]) * (pb[4] - pb[1])
        return pa if fa >= fb else pb


def test(b):
    (u0, u1), (v0, v1), (p0, p1), (q0, q1), (g0, g1) = b
    A, fA, rej = mk(TP, u0, u1, p0, p1, TURN)
    if rej:
        return 'turn_p'
    B, fB, rej = mk(TQ, v0, v1, q0, q1, TURNQ)
    if rej:
        return 'turn_q'
    if 3 * A.sup(A.arc.up(-S, 0), S) < S:
        return 'axial'
    G0, G1 = max(tpk.lo(g0), -S), min(tpk.hi(g1), S)
    for own, oth, fo, ft, lab in ((A, B, fA, fB, 'plane_p'), (B, A, fB, fA, 'plane_q')):
        gap = tpk.plane_test(own, oth, G0, G1, KAP, fan, TILTS, cut=True, fp_own=fo, fp_oth=ft,
                             stat=cstat)
        if gap is not None:
            stats['gap'] = gap if stats['gap'] is None else min(gap, stats['gap'])
            return lab
    return None


W = [3, 3, 4, 4, 1]
ABSW = '--relw' not in args    # default: absolute widths x weights (archive convention)
t0 = time.time()
print('cov6', kind, 'corr', CORR, 'absw', ABSW, 'box', [(str(l), str(h)) for l, h in box], 'max', MAXN, flush=True)
if '--sample' in args:
    k = args.index('--sample'); K = int(args[k + 1]); seed = int(args[k + 2])
    depth = int(args[args.index('--depth') + 1])
    rnd = random.Random(seed)
    closed = 0; tot = 0
    for i in range(K):
        sub = []
        for (l, h) in box:
            w = (h - l) / 2 ** depth
            j = rnd.randrange(2 ** depth)
            sub.append((l + j * w, l + (j + 1) * w))
        ok, nodes, leaves, bad = tpk.cover(sub, test, W, MAXN, MINW, absolute=ABSW)
        tot += nodes; closed += ok
        print(' sample', i, 'closed' if ok else 'OPEN', 'nodes', nodes, flush=True)
    print('cov6', kind, 'sample', K, 'closed', closed, 'nodes', tot, 'corr-uses', cstat,
          'time', round(time.time() - t0, 1))
    sys.exit(0)
ok, nodes, leaves, bad = tpk.cover(box, test, W, MAXN, MINW, absolute=ABSW,
                                   log=lambda n, s: print('  progress', n, s, round(time.time() - t0), 's',
                                                          flush=True) if n % 100000 == 0 else None)
print('cov6', kind, 'corr', CORR, 'PASS' if ok else 'FAIL', 'nodes', nodes, 'leaves', leaves,
      'sum', sum(leaves.values()), 'corr-uses', cstat,
      'min gap', None if stats['gap'] is None else float(F(stats['gap'], S)), 'time', round(time.time() - t0, 1))
if ok:
    assert nodes + 1 == 2 * sum(leaves.values())
else:
    print('unresolved box', [(float(l), float(h)) for l, h in bad])
    print('unresolved box exact', [(str(l), str(h)) for l, h in bad])
sys.exit(0)
