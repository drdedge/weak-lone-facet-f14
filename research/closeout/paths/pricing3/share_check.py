"""Independent exact branch and bound for the SHARE coefficients at R >= 6.80.

Usage: python3 -IBS share_check.py [selftest|main|control|witness|all]

Written from the proofs in README.md section 2 (pricing3).  Nothing from the
pinned readers (turns/share.py, share.rs, balance.py, blend.py) is imported or
copied.  The BALANCE constants (e <= .076 - .032 r - .19 d at R >= 6.80) are
re-checked exactly in pricing1/balanced_check.py Part A and are used as stated
there (pricing1 README s.3.4, P).

Theorem checked.  Tilts t = (.04,.07,.15,.40), coefficients
lam = (.068,.083,.125,.136) on each sign.  With b = R^(-1/3) in [1/2, B],
B^3 * 6.8 >= 1, S = (2b-1)(1+b)^2, nu = sigma e, p = (1-nu)/2,
W_i = (1+nu) t_i / b, X_i = 1 + W_i - h q_i (X_0 = 1, q_0 = 0),
g(x,y) = (x+y)/(x^2 y^2), H(z) = sum_{k=1..3} (1-z)^-k:
   P = p (2 b^3 + sum_i (q_i - q_{i-1}) g(X_{i-1}, X_i)),
   L = (1+b)^2/(4b^2+2b+1) * sum_i lam_i q_i H(h q_i),
and the budgets h P_+ <= r S, h P_- <= (1-r) S, the plus-sign imbalance
   e <= min(E(b), .076 - .032 r - .19 b h),  E(b) = (4b^2+4b-3)/3,
for every r in [0,1] there are gamma_+, gamma_- >= 0 with
r gamma_+ + (1-r) gamma_- <= 1, L <= gamma_+ P on the plus sign and
L <= gamma_- P on the minus sign (whenever the budget is met).
Then gain/(8-R) <= r gamma_+ + (1-r) gamma_- <= 1 (README 2.2).

Arithmetic: integers only.  b, h, e and all values at scale SC = 2^64 with
explicit outward rounding; simplex coordinates exact at QS = lcm(t)*2^56.
P is bounded below on a cell by the tangent plane of the convex function
q -> P(b0, h0, e_up, W'', q) at the vertex average (README 2.3), and L above
by its (convex) vertex values.
"""
from fractions import Fraction as Fr
from math import gcd
import sys, time

SC = 1 << 64
TS = [40, 70, 150, 400]          # thousandths
n = 4
QS = 1
for t in TS:
    QS = QS*t//gcd(QS, t)
QS <<= 56

def cdiv(a, b):  # ceil(a/b), b > 0
    return -((-a)//b)

def E_up(b):
    return cdiv(4*b*b + 4*b*SC - 3*SC*SC, 3*SC)

def S_up(b):     # (2b-1)(1+b)^2, b >= 1/2
    return cdiv((2*b - SC)*(SC + b)*(SC + b), SC*SC)

def S_dn(b):
    return ((2*b - SC)*(SC + b)*(SC + b))//(SC*SC)

def c_up(b):     # (1+b)^2/(4b^2+2b+1), decreasing in b
    return cdiv((SC + b)**2*SC, 4*b*b + 2*b*SC + SC*SC)

def Bup_of(num, den):   # least B (scale SC) with B^3 num/den >= 1
    lo, hi = SC//2, SC
    while hi - lo > 1:
        mid = (lo + hi)//2
        if mid**3*num >= den*SC**3: hi = mid
        else: lo = mid
    return hi

def gs(x, y):    # g(x,y)*SC as (floor, ceil); x, y scale SC
    num, den = (x + y)*SC**4, x*x*y*y
    return num//den, cdiv(num, den)

def ay(x, y):    # -d g/dy * SC
    num, den = (2*x + y)*SC**5, x*x*y*y*y
    return num//den, cdiv(num, den)

def bx(x, y):    # -d g/dx * SC
    num, den = (x + 2*y)*SC**5, x*x*x*y*y
    return num//den, cdiv(num, den)

class Check:
    def __init__(self, lam, Bup):
        self.lam = lam
        self.Bup = Bup
        self.verts0 = tuple(tuple(min(QS, QS*TS[i]//TS[j]) for i in range(n)) for j in range(n))
        for v in self.verts0:
            assert v[-1] == QS and all(v[i] <= v[i+1] for i in range(n-1))
        EB = E_up(Bup)
        self.EB = EB
        # h_max: P >= p (2 b^3 + g(1, 1+W_4)) (README 2.3, Abel summation), b >= 1/2,
        # p >= (1-E(B))/2, W_4 <= (1+E(B)) .4/.5 ; h P <= S(B).
        W4 = cdiv((SC + EB)*TS[3]*SC, 1000*(SC//2))
        glo = gs(SC, SC + W4)[0]
        Pmin = ((SC - EB)//2)*(SC//4 + glo)//SC
        self.hmax = cdiv(S_up(Bup)*SC, Pmin)
        assert self.hmax < SC//3
        assert self.hmax*Bup < SC*SC//2       # d = b h < 1/2 (BALANCE hypothesis)

    def tangent(self, sign, b0, h0, e, V):
        """Lower bounds T_lo(v) for P on every vertex v of V at (b0, h0, e)."""
        nu = e if sign > 0 else 0
        p = (SC - nu)//2
        W = [0] + [cdiv((SC + nu)*TS[i]*SC, 1000*b0) for i in range(n)]
        m = [0] + [sum(v[i] for v in V)//len(V) for i in range(n)]
        X = [SC] + [SC + W[i+1] - (h0*m[i+1])//QS for i in range(n)]
        assert min(X) > 0
        G = [None] + [gs(X[i-1], X[i]) for i in range(1, n+1)]
        A = [None] + [ay(X[i-1], X[i]) for i in range(1, n+1)]
        Bx = [None] + [bx(X[i-1], X[i]) for i in range(1, n+1)]
        dm = [None] + [m[i] - m[i-1] for i in range(1, n+1)]
        base = 2*((b0*b0//SC)*b0//SC) + sum(dm[i]*G[i][0] for i in range(1, n+1))//QS
        grad = []
        for i in range(1, n+1):
            glo, ghi = G[i]
            nlo, nhi = (G[i+1] if i < n else (0, 0))
            lo = glo - nhi + (h0*(dm[i]*A[i][0] + (dm[i+1]*Bx[i+1][0] if i < n else 0)))//(QS*SC)
            hi = ghi - nlo + cdiv(h0*(dm[i]*A[i][1] + (dm[i+1]*Bx[i+1][1] if i < n else 0)), QS*SC)
            grad.append((lo, hi))
        out = []
        for v in V:
            tot = base
            for i in range(1, n+1):
                dv = v[i-1] - m[i]
                lo, hi = grad[i-1]
                tot += (lo*dv)//QS if dv >= 0 else (hi*dv)//QS
            out.append((p*tot)//SC)
        return out

    def Lup(self, b0, h1, v):
        tot = 0
        for i in range(n):
            z = cdiv(h1*v[i], QS)
            assert z < SC
            u = cdiv(SC*SC, SC - z)
            Hz = u + cdiv(u*u, SC) + cdiv(u*u*u, SC*SC)
            tot += self.lam[i]*cdiv(v[i]*Hz, QS)
        return cdiv(c_up(b0)*tot, 1000*SC)

    def evaluate(self, sign, rlo, rhi, b0, b1, h0, h1, V):
        """(status, slack). status 'cut' = budget violated, 'ok' = priced."""
        if sign > 0:
            budget = rhi
            e = max(0, min(self.EB, E_up(b1)))
            rr = rlo
            for rep in range(4):
                bound = cdiv(76*SC - 32*rr - 190*((b0*h0)//SC), 1000)
                e = max(0, min(e, bound))
                Ts = self.tangent(sign, b0, h0, e, V)
                Pmin = min(Ts)
                Sb = S_up(b1)
                if Sb <= 0: break
                rr = max(rr, (h0*Pmin)//Sb) if Pmin > 0 else rr
        else:
            budget = SC - rlo
            Ts = self.tangent(sign, b0, h0, 0, V)
            Pmin = min(Ts)
        if Pmin > 0 and h0*Pmin > budget*S_up(b1):
            return 'cut', 1 << 200
        # Lagrangian test (README 2.3): for any integer mu >= 0,
        #   10000 L(v) <= G T(v) + mu (h0 T(v) - budget S(b1)) / SC   at every vertex
        # implies L <= gamma P on the budget set {h P <= r S} of the cell.
        G = self.gamma
        Sb = S_up(b1)
        A = [G*Tv - 10000*self.Lup(b0, h1, v) for v, Tv in zip(V, Ts)]
        Bv = [h0*Tv - budget*Sb for Tv in Ts]
        best_mu, best = 0, min(A)
        if best < 0:
            cands = set()
            for i in range(len(A)):
                for j in range(len(A)):
                    if Bv[i] > Bv[j] and A[j] > A[i]:
                        cands.add((A[j] - A[i])*SC//(Bv[i] - Bv[j]))
            if all(b > 0 for b in Bv):
                cands.add(max(-a*SC//b + 1 for a, b in zip(A, Bv)))
            for mu in cands:
                if mu <= 0: continue
                sl = min(a + (mu*b)//SC for a, b in zip(A, Bv))
                if sl > best: best_mu, best = mu, sl
        return ('ok' if best >= 0 else 'no'), best

    def run(self, sign, rlo, rhi, gamma, limit=10**8, verbose=True):
        self.gamma = gamma
        stack = [(SC//2, self.Bup, 0, self.hmax, self.verts0, 0)]
        nodes = cut = done = maxdepth = 0
        while stack:
            b0, b1, h0, h1, V, depth = stack.pop()
            nodes += 1
            assert nodes <= limit, 'node limit'
            maxdepth = max(maxdepth, depth)
            st, sl = self.evaluate(sign, rlo, rhi, b0, b1, h0, h1, V)
            if st == 'cut':
                cut += 1; continue
            if st == 'ok':
                done += 1; continue
            # split the coordinate with the largest normalised width (README 2.3):
            # budget sensitivity ~ 40 db (through S(b)), ~ 7 dh, ~ 1 per unit of simplex edge
            edge = max((max(abs(x - y) for x, y in zip(V[a], V[c])), a, c)
                       for a in range(n) for c in range(a))
            cands = [(40*(b1 - b0)*QS, 0), (7*(h1 - h0)*QS, 1), (edge[0]*SC, 2)]
            w, kind = max(cands)
            assert (b1 - b0 > 64) or (h1 - h0 > 64) or (edge[0] > 64), ('stuck', sign, rlo, rhi, b0, b1, h0, h1, V)
            if kind == 2:
                _, a, c = edge
                assert all((x + y) % 2 == 0 for x, y in zip(V[a], V[c])), 'stuck: exact simplex resolution exhausted'
                mid = tuple((x + y)//2 for x, y in zip(V[a], V[c]))
                Va = V[:a] + (mid,) + V[a+1:]
                Vc = V[:c] + (mid,) + V[c+1:]
            if kind == 0:
                m = (b0 + b1)//2
                stack += [(b0, m, h0, h1, V, depth+1), (m, b1, h0, h1, V, depth+1)]
            elif kind == 1:
                m = (h0 + h1)//2
                stack += [(b0, b1, h0, m, V, depth+1), (b0, b1, m, h1, V, depth+1)]
            else:
                stack += [(b0, b1, h0, h1, Va, depth+1), (b0, b1, h0, h1, Vc, depth+1)]
        if verbose:
            print('  sign %+d r in [%.3f,%.3f] gamma %.4f: nodes %d budget-cut %d priced %d maxdepth %d PASS'
                  % (sign, rlo/SC, rhi/SC, gamma/10000, nodes, cut, done, maxdepth), flush=True)
        return nodes

LAM = [68, 83, 125, 136]
# r partition (thousandths) and multipliers (1/10000); README 2.4
PLAN = [((0, 500), 10200, 9750),
        ((500, 800), 10150, 9300),
        ((800, 900), 10080, 9250),
        ((900, 950), 10035, 9250),
        ((950, 980), 10015, 9250),
        ((980, 1000), 10000, 9250)]

def plan_ok(plan):
    pos = 0
    for (lo, hi), gp, gm in plan:
        assert lo == pos and hi > lo
        pos = hi
        for r in (Fr(lo, 1000), Fr(hi, 1000)):
            assert r*Fr(gp, 10000) + (1 - r)*Fr(gm, 10000) <= 1, (lo, hi, gp, gm)
    assert pos == 1000

def main():
    Bup = Bup_of(68, 10)
    assert Bup < SC*52784//100000 + 1
    ck = Check(LAM, Bup)
    print('B=%.9f E(B)=%.6f hmax=%.6f' % (Bup/SC, ck.EB/SC, ck.hmax/SC), flush=True)
    plan_ok(PLAN)
    print('multiplier plan: r gamma+ + (1-r) gamma- <= 1 at every interval end (exact)', flush=True)
    t0 = time.time()
    total = 0
    for (lo, hi), gp, gm in PLAN:
        rlo, rhi = lo*SC//1000, cdiv(hi*SC, 1000)
        total += ck.run(+1, rlo, rhi, gp)
        total += ck.run(-1, rlo, rhi, gm)
    print('SHARE (.068,.083,.125,.136) at (.04,.07,.15,.40): PASS, %d nodes, %.0f s'
          % (total, time.time() - t0), flush=True)

def control():
    # (i) a coefficient vector that is false: lam_4 = .150 on the plus sign at r in [.9,1],
    #     gamma_+ <= 1 is forced at r = 1.  The search must get stuck.
    Bup = Bup_of(68, 10)
    ck = Check([68, 83, 125, 150], Bup)
    try:
        ck.run(+1, 900*SC//1000, SC, 10000, limit=200000, verbose=False)
    except AssertionError as ex:
        print('negative control (lam_4 = .150, r in [.9,1], gamma+ = 1) fails as required:',
              str(ex)[:40], flush=True)
    else:
        raise SystemExit('negative control unexpectedly passed')

def witness_scan(lamk):
    # exact rational point showing the control coefficients are genuinely false:
    # r = 1 (all budget on the plus sign), e = E(b) or the BALANCE bound, b = 6.8^(-1/3)-ish
    lam = [Fr(x, 1000) for x in lamk]
    t = [Fr(x, 1000) for x in TS]
    b = Fr(52783, 100000)
    assert b**3*Fr(68, 10) <= 1           # R = b^-3 >= 6.8
    best = None
    for hn in range(60, 140, 2):
        h = Fr(hn, 1000)
        for mu in [(Fr(a, 10), Fr(c, 10), Fr(10 - a - c, 10)) for a in range(11) for c in range(11 - a)]:
            q = [sum(m*min(Fr(1), t[i]/t[j]) for m, j in zip(mu, (0, 1, 2))) for i in range(4)]
            r = Fr(1)
            e = min((4*b*b + 4*b - 3)/3, Fr(76, 1000) - Fr(32, 1000)*r - Fr(19, 100)*b*h)
            assert e >= 0
            p = (1 - e)/2
            X = [Fr(1)] + [1 + (1 + e)*t[i]/b - h*q[i] for i in range(4)]
            qq = [Fr(0)] + q
            P = p*(2*b**3 + sum((qq[i+1] - qq[i])*(X[i] + X[i+1])/(X[i]**2*X[i+1]**2) for i in range(4)))
            S = (2*b - 1)*(1 + b)**2
            if h*P > r*S: continue
            L = (1 + b)**2/(4*b*b + 2*b + 1)*sum(lam[i]*q[i]*sum((1 - h*q[i])**-k for k in (1, 2, 3)) for i in range(4))
            if best is None or L/P > best[0]:
                best = (L/P, h, mu)
    return best

def witness():
    ratio, h, mu = witness_scan([68, 83, 125, 150])
    assert ratio > 1
    print('witness for the control (lam_4 = .150): b=.52783 h=%s mu=%s r=1: hP<=rS and L/P = %.6f > 1 (exact)'
          % (h, tuple(str(x) for x in mu), float(ratio)), flush=True)
    ratio, h, mu = witness_scan(LAM)
    assert ratio < 1
    print('same scan at the SHARE coefficients: best L/P = %.6f at h=%s mu=%s (margin %.4f%%)'
          % (float(ratio), h, tuple(str(x) for x in mu), 100*(1 - float(ratio))), flush=True)

def selftest(trials=300, seed=5):
    """Exact Fraction re-evaluation of the integer cell bounds at random cells (README 2.3)."""
    import random
    rnd = random.Random(seed)
    Bup = Bup_of(68, 10)
    ck = Check(LAM, Bup)
    t = [Fr(x, 1000) for x in TS]
    lam = [Fr(x, 1000) for x in LAM]
    worstT = worstL = Fr(0)
    for trial in range(trials):
        sign = rnd.choice([1, -1])
        b0 = rnd.randint(SC//2, Bup - 2)
        h0 = rnd.randint(0, ck.hmax - 2)
        h1 = rnd.randint(h0 + 1, ck.hmax)
        e = rnd.randint(0, ck.EB) if sign > 0 else 0
        # random sub-simplex: random convex combinations of the four vertices, kept exact
        V = []
        for _ in range(4):
            w = [rnd.randint(0, 8) for _ in range(4)]
            if sum(w) == 0: w[0] = 1
            s = sum(w)
            V.append(tuple(sum(wj*ck.verts0[j][i] for j, wj in enumerate(w))//s for i in range(n)))
        Ts = ck.tangent(sign, b0, h0, e, V)
        bb, hh, ee = Fr(b0, SC), Fr(h0, SC), Fr(e, SC)
        nu = ee if sign > 0 else Fr(0)
        for v, Tv in zip(V, Ts):
            q = [Fr(x, QS) for x in v]
            if any(q[i] > q[i+1] for i in range(n-1)): continue
            X = [Fr(1)] + [1 + (1 + nu)*t[i]/bb - hh*q[i] for i in range(n)]
            qq = [Fr(0)] + q
            P = (1 - nu)/2*(2*bb**3 + sum((qq[i+1] - qq[i])*(X[i] + X[i+1])/(X[i]**2*X[i+1]**2) for i in range(n)))
            assert Fr(Tv, SC) <= P, ('tangent above P', trial)
            worstT = max(worstT, 1 - Fr(Tv, SC)/P)
            h1f = Fr(h1, SC)
            L = (1 + bb)**2/(4*bb*bb + 2*bb + 1)*sum(lam[i]*q[i]*sum((1 - h1f*q[i])**-k for k in (1, 2, 3)) for i in range(n))
            Lu = Fr(ck.Lup(b0, h1, v), SC)
            assert Lu >= L, ('L bound below L', trial)
            if L > 0: worstL = max(worstL, Lu/L - 1)
    print('selftest: %d random cells; T_lo(v) <= P(v) and L_up(v) >= L(v) exactly at every vertex '
          '(max relative gaps %.2e, %.2e)' % (trials, float(worstT), float(worstL)), flush=True)

if __name__ == '__main__':
    what = sys.argv[1] if len(sys.argv) > 1 else 'all'
    if what in ('selftest', 'all'): selftest()
    if what in ('main', 'all'): main()
    if what in ('witness', 'all'): witness()
    if what in ('control', 'all'): control()
