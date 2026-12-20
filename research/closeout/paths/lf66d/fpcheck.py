"""Float soundness sampler for the first-pole correction (tpk.fp_prep / fp_gain), lf66d.
For random second poles q2 = r(u e + w v) (closed sub-boxes in (u, rho = 2r/(1+u)) and g),
random transverse D with v.D = g, and random first poles q1 with q1.e >= |q1|^2, q1.q2 >= |q2|^2
(sampled near the boundary of that set), check that every vertex of the removed triangle
(x0, H2(x0)), (1, H2(1)), (1, Y) lies in {X : q1.X >= 1} (outside the body), and that the
opposite-side vertex values of x - t y are >= 0.  This is a numerical (N) check of the proof in
README 'Correction'; the deciding arithmetic of the covers is exact.
usage: python3 -IB fpcheck.py N SEED [--fp2] [--bad eta0|ynum]
  --bad x00  : (with --fp2) start the triangle at x = 0 also when u > 0: must be caught
  --fp2      : check tpk.FP2 (c17angles own-side correction, u may be negative) instead of tpk.FP
  --bad eta0 : wrong correction (eta := 0, i.e. x* = u/r also when g < 1): must be caught
  --bad ynum : wrong correction (Y := 0.97 Y*): must be caught"""
import sys, random, math
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import tpk
from fractions import Fraction as F
S = tpk.S
args = sys.argv[1:]
N, seed = int(args[0]), int(args[1])
bad = args[args.index('--bad') + 1] if '--bad' in args else None
FP2 = '--fp2' in args
rnd = random.Random(seed)

orig_prep = tpk.fp_prep
if bad == 'eta0':
    def prep_bad(fp, glo, ghi, opp_t=None):
        good = orig_prep(fp, glo, ghi, opp_t)
        g1 = orig_prep(fp, S, S, None)           # same box with g = 1: eta = 0, x0 = u/r
        if good is None or g1 is None:
            return None
        x0 = g1[0]
        if opp_t is not None:                    # keep the (correct) vertex-A bound
            tn, td = opp_t
            x0 = max(x0, tpk.divu(tn * S, tpk.muld(fp.rlo, td * tpk.muld(glo, fp.wlo) + tn * fp.c0)))
        gwl = tpk.muld(glo, fp.wlo); gwh = tpk.mulu(min(ghi, S), fp.whi)
        h2lo = lambda x: max(tpk.divd(S, fp.rhi) - tpk.mulu(fp.c1, x), 0) * S // gwh
        h2hi = lambda x: -((-max(tpk.divu(S, fp.rlo) - tpk.muld(fp.c0, x), 0) * S) // gwl)
        return (x0, good[1], h2lo(x0), h2hi(x0), good[4], good[5])
    tpk.fp_prep = prep_bad
elif bad == 'ynum':
    def prep_bad(fp, glo, ghi, opp_t=None):
        p = orig_prep(fp, glo, ghi, opp_t)
        if p is None:
            return None
        return (p[0], p[1] * 97 // 100) + p[2:]
    tpk.fp_prep = prep_bad

viol = 0; used = 0; tried = 0; first = None
for it in range(N):
    # sub-box
    u0 = rnd.uniform(-0.8, 0.5) if FP2 else rnd.uniform(0.0, 0.7)
    u1 = u0 + rnd.choice([0, 1e-4, 1e-2, 5e-2])
    p0 = rnd.uniform(0.05 if FP2 else 0.70, 1.0); p1 = min(1.0, p0 + rnd.choice([0, 1e-4, 1e-2]))
    opp = rnd.random() < 0.6 and not FP2
    if opp:
        g0 = rnd.uniform(0.0, 1.0); g1 = min(1.0, g0 + rnd.choice([0, 1e-3, 5e-2]))
    else:
        g0 = g1 = 1.0
    U0, U1, P0, P1 = (tpk.lo(F(u0)), tpk.hi(F(u1)), tpk.lo(F(p0)), tpk.hi(F(p1)))
    piv = tpk.make_pivot(U0, U1, P0, P1, 2)
    fp = tpk.FP2(piv, P0, P1) if FP2 else tpk.make_fp(piv, P0, P1)
    tn, td = rnd.choice([(18, 100), (7, 100), (42, 100), (55, 100)])
    G0, G1 = tpk.lo(F(g0)), min(tpk.hi(F(g1)), S)
    pr = fp.prep(G0, G1, (tn, td) if opp else None) if (FP2 or bad is None) else tpk.fp_prep(fp, G0, G1, (tn, td) if opp else None)
    tried += 1
    if pr is None:
        continue
    if FP2 and bad == 'ynum':
        pr = (pr[0], pr[1] * 97 // 100) + pr[2:]
    if FP2 and bad == 'x00':                   # wrong: start at x = 0 also when u > 0
        pr = (0,) + pr[1:]
    used += 1
    x0, Y, *_ = [v / S for v in pr]
    # actual body in the box
    for k in range(20):
        u = rnd.uniform(u0, u1); rho = rnd.uniform(p0, p1); g = rnd.uniform(g0, g1)
        r = rho * (1 + u) / 2; w = math.sqrt(1 - u * u)
        n = (u, w, 0.0)
        D = (0.0, g, math.sqrt(max(0.0, 1 - g * g)))
        H2 = lambda x: (1 / r - u * x) / (g * w)
        verts = [(x0, H2(x0)), (1.0, H2(1.0)), (1.0, Y)]
        if opp:
            t = tn / td
            if min(x - t * y for x, y in verts) < -1e-12:
                viol += 1; first = first or ('vertex value', u, rho, g, verts); continue
        # first poles: q1 = P e + Q; sample on/near the boundary of the feasible set
        for j in range(30):
            P = rnd.uniform(0, 1)
            rad = math.sqrt(max(0.0, P - P * P)) * (1 - rnd.random() ** 4 * 0.2)
            a = rnd.uniform(0, 2 * math.pi)
            q1 = (P, rad * math.cos(a), rad * math.sin(a))
            if q1[0] * n[0] + q1[1] * n[1] < r:
                continue
            for (x, y) in verts:
                X = (x, y * D[1], y * D[2])
                if q1[0] * X[0] + q1[1] * X[1] + q1[2] * X[2] < 1 - 1e-9:
                    viol += 1
                    if first is None:
                        first = ('inside first pole', u, rho, g, opp, (x, y), q1)
                    break
print('fpcheck N', N, 'seed', seed, 'fp2' if FP2 else 'fp', 'bad', bad, 'boxes', tried, 'with correction', used,
      'violations', viol)
if first:
    print('first violation', first)
sys.exit(0 if (viol == 0) == (bad is None) else 1)
