"""Float soundness sampler for the inclined-section predecessor triangle (tpk.incl_prep), lf66d.
Random closed sub-boxes of a pivot q = r n, n = u e + w(cD + sE) (u >= 0, actual r), gamma with
s = sqrt((1+gamma)/2), c = sqrt((1-gamma)/2), alpha in {.28, .42}; random predecessors p = P e + Q
with P >= B|Q|, |Q| <= A, p.n >= r (near the boundary).  Checks that the three triangle vertices
Z = x(e + alpha E) + h D, (x0, H(x0)), (1, H(1)), (1, Y), satisfy p.Z >= 1.  Numerical (N).
usage: python3 -IB inclcheck.py N SEED [--B 1.2998 --A .61] [--bad ynum|x0]
  --bad ynum : Y := 0.9 Y (must be caught);  --bad x0 : x0 := u/r (drops Delta*, must be caught)"""
import sys, random, math
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import tpk
from fractions import Fraction as F
S = tpk.S
args = sys.argv[1:]
N, seed = int(args[0]), int(args[1])
Bf = F(args[args.index('--B') + 1]) if '--B' in args else F(12998, 10000)
Af = F(args[args.index('--A') + 1]) if '--A' in args else F(61, 100)
bad = args[args.index('--bad') + 1] if '--bad' in args else None
rnd = random.Random(seed)
viol = 0; used = 0; first = None
for it in range(N):
    u0 = rnd.uniform(0.0, 0.8); u1 = min(1.0, u0 + rnd.choice([0, 1e-4, 1e-2]))
    r0 = rnd.uniform(0.3, 1.0); r1 = min(1.0, r0 + rnd.choice([0, 1e-4, 1e-2]))
    g0 = rnd.uniform(-1.0, 0.9); g1 = min(1.0, g0 + rnd.choice([0, 1e-3, 3e-2]))
    an, ad = rnd.choice([(28, 100), (42, 100), (0, 100)])
    piv = tpk.make_pivot_actual(tpk.lo(F(u0)), tpk.hi(F(u1)), tpk.lo(F(r0)), tpk.hi(F(r1)), 3)
    slo, shi, clo, chi = tpk._sc(tpk.lo(F(g0)), min(tpk.hi(F(g1)), S))
    pr = tpk.incl_prep(piv, Bf.numerator, Bf.denominator, Af.numerator, Af.denominator,
                       slo, shi, clo, chi, an, ad, 0)
    if pr is None:
        continue
    used += 1
    x0, Y = pr[0] / S, pr[1] / S
    if bad == 'ynum':
        Y *= 0.9
    al = an / ad
    for k in range(20):
        u = rnd.uniform(u0, u1); r = rnd.uniform(r0, r1); g = rnd.uniform(g0, g1)
        w = math.sqrt(1 - u * u); s = math.sqrt((1 + g) / 2); c = math.sqrt((1 - g) / 2)
        xx0 = u / r if bad == 'x0' else x0
        n = (u, w * c, w * s)                        # frame (e, D, E)
        H = lambda x: (1 / r - u * x) / (c * w) - al * s * x / c
        verts = [(xx0, H(xx0)), (1.0, H(1.0)), (1.0, Y)]
        Bfl, Afl = float(Bf), float(Af)
        for j in range(40):
            qn = min(Afl, rnd.uniform(0, 1) ** 0.3 * Afl)
            P = min(1.0, qn * Bfl / (1 - rnd.random() ** 4 * 0.3))
            ph = rnd.uniform(0, 2 * math.pi)
            p = (P, qn * math.cos(ph), qn * math.sin(ph))
            if p[0] * n[0] + p[1] * n[1] + p[2] * n[2] < r:
                continue
            for (x, h) in verts:
                Z = (x, h, al * x)
                if p[0] * Z[0] + p[1] * Z[1] + p[2] * Z[2] < 1 - 1e-9:
                    viol += 1
                    first = first or (u, r, g, al, (x, h), p)
                    break
print('inclcheck N', N, 'seed', seed, 'B', Bf, 'A', Af, 'bad', bad, 'with triangle', used,
      'violations', viol)
if first:
    print('first violation', first)
sys.exit(0 if (viol == 0) == (bad is None) else 1)
