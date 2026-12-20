"""lf66d exact check of the per-owner linearised fifth-direction gain (tpk5.incl_test5, README C6):
on random closed sub-boxes of the c27up box, N + gain_A + gain_B must not exceed the exact fan sum
recomputed for every pair of a-intervals (owner refinement, no linearisation).
usage: python3 -IB fifthgain.py N SEED [--fifth MA MB] [--bad x3]  (x3: gains times 3, must fail)"""
import sys, random
from fractions import Fraction as F
HERE = __file__.rsplit('/', 1)[0]
sys.path.insert(0, HERE)
a = sys.argv[1:]
N, seed = int(a[0]), int(a[1])
MA, MB = (int(a[a.index('--fifth') + 1]), int(a[a.index('--fifth') + 2])) if '--fifth' in a else (4, 12)
bad = a[a.index('--bad') + 1] if '--bad' in a else None
import tpk, tpk5
S = tpk.S
fA, fB = tpk5.Fifth(1, MA), tpk5.Fifth(3, MB)
fan = tpk.Fan(24, 0)
rnd = random.Random(seed)
tpk5.CHECK = []
tpk5.SKIP_FRAC = 0
used = 0; viol = 0; maxratio = 0
for it in range(N):
    def iv(lo, hi, w):
        x = lo + (hi - lo) * rnd.random(); return F(x).limit_denominator(10 ** 6), min(F(hi), F(x).limit_denominator(10 ** 6) + F(w).limit_denominator(10 ** 6))
    u0, u1 = iv(0, .6, rnd.choice([0, .01]))
    r0, r1 = iv(.6, .95, rnd.choice([0, .01]))
    v0, v1 = iv(.4, .79, rnd.choice([0, .01]))
    q0, q1 = iv(.9, 1, rnd.choice([0, .01]))
    g0, g1 = iv(-1, -.8, rnd.choice([0, .01]))
    A = tpk.make_pivot_actual(tpk.lo(u0), tpk.hi(u1), tpk.lo(r0), tpk.hi(r1), 4)
    B = tpk.make_pivot(tpk.lo(v0), tpk.hi(v1), tpk.lo(q0), min(tpk.hi(q1), S), 2)
    tpk5.CHECK.clear()
    tpk5.incl_test5(A, B, max(tpk.lo(g0), -S), min(tpk.hi(g1), S), tpk.hi(F(1175, 1000)),
                    [(28, 100)], fan, fA, fB)
    for (n0, gn, nd) in tpk5.CHECK:
        used += 1
        g = 3 * gn if bad == 'x3' else gn
        if n0 + g > nd:
            viol += 1
        if nd > n0:
            maxratio = max(maxratio, gn / (nd - n0))
print('fifthgain N', N, 'seed', seed, 'fifth', MA, MB, 'bad', bad, 'checked', used, 'violations', viol, 'max gain/(direct - base)', round(maxratio, 4))
