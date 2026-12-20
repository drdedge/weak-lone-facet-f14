"""Float soundness sampler for the predecessor correction (tpk.PD / pd_prep), lf66d.
Random closed sub-boxes of a third pivot q3 = r(u e + w v) (u in [-1, 1], actual r), random g,
transverse D with v.D = g, and random predecessors q2 = a e + sigma D + z with
0 < a <= 1, a >= B sqrt(sigma^2 + |z|^2), q2.q3 >= |q3|^2 (sampled near the boundary).
Checks that every vertex of the removed triangle lies in {X : q2.X >= 1} and, on the opposite
side, that the vertex values of x - t y are >= 0.  Numerical (N).
usage: python3 -IB pdcheck.py N SEED [--B 1.2] [--bad nodB|ynum]
  --bad nodB : wrong correction (drops d/B from the start point (u + d/B)/r): must be caught
  --bad ynum : wrong correction (Y := 0.9 Y): must be caught"""
import sys, random, math
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import tpk
from fractions import Fraction as F
S = tpk.S
args = sys.argv[1:]
N, seed = int(args[0]), int(args[1])
Bf = F(args[args.index('--B') + 1]) if '--B' in args else F(6, 5)
bad = args[args.index('--bad') + 1] if '--bad' in args else None
rnd = random.Random(seed)
orig = tpk.pd_prep
if bad == 'ynum':
    def wrong(p, glo, ghi, opp_t=None):
        r = orig(p, glo, ghi, opp_t)
        return None if r is None else (r[0], r[1] * 9 // 10) + r[2:]
    tpk.pd_prep = wrong
elif bad == 'nodB':
    def wrong(p, glo, ghi, opp_t=None):
        # same as pd_prep but with d := 0 in the start point and L-term (a plausible slip)
        q = tpk.PD.__new__(tpk.PD)
        for k in tpk.PD.__slots__:
            setattr(q, k, getattr(p, k))
        r = orig(p, glo, ghi, opp_t)
        r1 = orig(q, S, S, None)            # g := 1 (d = 0) for x0 only
        if r is None or r1 is None:
            return None
        x0 = r1[0]
        hlo = tpk.muld(glo, p.wlo); hhi = tpk.mulu(min(ghi, S), p.whi)
        if opp_t is not None:               # keep the correct vertex-A bound
            tn, td = opp_t
            x0 = max(x0, tpk.divu(tn * S, tpk.muld(p.rlo, td * hlo + tn * p.c0)))
        v3lo = lambda x: max(tpk.divd(S, p.rhi) - tpk.mulu(p.c1, x), 0) * S // hhi
        v3hi = lambda x: -((-max(tpk.divu(S, p.rlo) - tpk.muld(p.c0, x), 0) * S) // hlo)
        return (x0, r[1], v3lo(x0), v3hi(x0), r[4], r[5])
    tpk.pd_prep = wrong
Bfl = float(Bf)
viol = 0; used = 0; first = None
for it in range(N):
    u0 = rnd.uniform(-0.6, 0.9); u1 = min(1.0, u0 + rnd.choice([0, 1e-4, 1e-2, 5e-2]))
    r0 = rnd.uniform(0.3, 1.0); r1 = min(1.0, r0 + rnd.choice([0, 1e-4, 1e-2]))
    opp = rnd.random() < 0.6
    if opp:
        g0 = rnd.uniform(0.0, 1.0); g1 = min(1.0, g0 + rnd.choice([0, 1e-3, 5e-2]))
    else:
        g0 = g1 = 1.0
    piv = tpk.make_pivot_actual(tpk.lo(F(u0)), tpk.hi(F(u1)), tpk.lo(F(r0)), tpk.hi(F(r1)), 3)
    pd = tpk.PD(piv, Bf.numerator, Bf.denominator)
    tn, td = rnd.choice([(18, 100), (7, 100), (42, 100), (55, 100)])
    pr = tpk.pd_prep(pd, tpk.lo(F(g0)), min(tpk.hi(F(g1)), S), (tn, td) if opp else None)
    if pr is None:
        continue
    used += 1
    x0, Y = pr[0] / S, pr[1] / S
    for k in range(20):
        u = rnd.uniform(u0, u1); r = rnd.uniform(r0, r1); g = rnd.uniform(g0, g1)
        w = math.sqrt(max(0.0, 1 - u * u))
        if w * g <= 0:
            continue
        n = (u, w, 0.0)                     # frame: e = x, v = y
        D = (0.0, g, math.sqrt(max(0.0, 1 - g * g)))
        V3 = lambda x: (1 / r - u * x) / (g * w)
        verts = [(x0, V3(x0)), (1.0, V3(1.0)), (1.0, Y)]
        if opp:
            t = tn / td
            if min(x - t * y for x, y in verts) < -1e-12:
                viol += 1; first = first or ('vertex value', u, r, g); continue
        for j in range(40):
            a = rnd.uniform(0, 1) ** 0.3
            tr = a / Bfl * (1 - rnd.random() ** 4 * 0.3)
            ph = rnd.uniform(0, 2 * math.pi)
            q2 = (a, tr * math.cos(ph), tr * math.sin(ph))
            if q2[0] * n[0] + q2[1] * n[1] < r:
                continue
            for (x, y) in verts:
                X = (x, y * D[1], y * D[2])
                if q2[0] * X[0] + q2[1] * X[1] + q2[2] * X[2] < 1 - 1e-9:
                    viol += 1
                    first = first or ('inside predecessor', u, r, g, opp, (x, y), q2)
                    break
print('pdcheck N', N, 'seed', seed, 'B', Bf, 'bad', bad, 'with correction', used, 'violations', viol)
if first:
    print('first violation', first)
sys.exit(0 if (viol == 0) == (bad is None) else 1)
