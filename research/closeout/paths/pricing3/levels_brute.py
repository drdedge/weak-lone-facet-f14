"""Brute-force check of the "levels" fallback in turns/pen39.rs and turns/third39.rs.

Usage: python3 -IBS levels_brute.py PEN39_BINARY THIRD39_BINARY [trials] [seed] [focus]
       python3 -IBS levels_brute.py control PEN39_BINARY THIRD39_BINARY
       python3 -IBS levels_brute.py k1 PEN39_BINARY THIRD39_BINARY

The binaries are the pinned kernels, compiled with
    rustc --edition 2021 -O -C overflow-checks=yes.
Nothing from the readers is imported.  For random small instances we
enumerate every strictly increasing grid walk 0 = i_0 < ... < i_l (l <= k)
with acute exact grid gaps and exact saturated radii
rho_j = rho_{j-1} cos(gap), rho_0 = (r/T)(u/H), and evaluate in exact
rational arithmetic the upper objective that README section 3 proves the DP
must dominate (no domination shortcut: every row is scored explicitly):

  l < k (fewer distinct inclinations, uncharged stop):
      sum_rays w (max_rows aligned - floor)_+
  l = k, pen39 (B = i_{k-1}, C = i_k), third39 (A = i_{k-2} as well):
      rays before A (third39) or before B (pen39): (max_rows - floor)_+ ;
      third39 rays in [A, B):
          .176 (M - f)_+ + sum_c lam_c (max(2O, O + A, 2A - F_A) - 2f),
          O = max(other rows, f), F_A on probes with x > 0 only,
          xi_A maximised per probe over {-1, xi0_A, 1};
      rays from B on:
          .176 (M - f)_+ + sum_c lam_c (max(2D, 2B - F_B, 2C - F_C,
                                            B + C, B + D, C + D) - 2f),
          D = max(rows other than B, C, floor), F_B on x > 0 probes only,
          xi_B maximised per probe over {-1, xi0_B, 1}, xi_C common.
  Fees F_X = 2 (tilt/1000) ht (gain_X/1000) (xi - xi0_X)_+/(1 - xi0_X), copies
  (lam, tilt) = (.068,.04), (.083,.07), (.125,.15), (.136,.40), ordinary .176.
  xi_C is sampled at -1, xi0_C, 1 and 11 interior points.

Gains: pen39 uses loss[] for B and C; third39 uses loss[] for C, midloss[] for
B and priorloss[] for A (as the kernels read them).  The DP output must be
>= T*H*brute at every radius index.  We also report max brute/DP, and how
often the DP lies strictly below the same objective with the B fee (and A
fee) removed, i.e. how often the fallback actually lowered the price.

Negative control: the binaries are fed gain tables tripled; against the true
gains the brute force must then find DP < T*H*brute somewhere.
"""
from fractions import Fraction as Fr
import random, subprocess, sys, itertools

T = 64_000_000_000
COPIES = [(68, 40), (83, 70), (125, 150), (136, 400)]
ORD = Fr(176, 1000)

def grid(m):
    out = []
    for i in range(2*m + 1):
        t = min(i, 2*m - i)
        sg = 1 if i <= m else -1
        d = m*m + t*t
        out.append((Fr(sg*(m*m - t*t), d), Fr(2*m*t, d)))
    return out

def feefrac(gain, mid, xi):
    if gain <= 0 or mid >= 1000: return Fr(0)
    x0 = Fr(mid, 1000)
    return Fr(gain, 1000)*max(Fr(0), xi - x0)/(1 - x0)

def xi_pts(mid):
    pts = {Fr(-1), Fr(1)}
    if -1000 < mid < 1000: pts.add(Fr(mid, 1000))
    return sorted(pts)

def walks_of(m, k, g):
    walks = []
    for l in range(0, k + 1):
        for seq in itertools.combinations(range(1, 2*m + 1), l):
            path = (0,) + seq
            fac = [Fr(1)]
            ok = True
            for a, b in zip(path, path[1:]):
                c = g[a][0]*g[b][0] + g[a][1]*g[b][1]
                if c <= 0: ok = False; break
                fac.append(fac[-1]*c)
            if ok: walks.append((path, fac))
    return walks

def brute(kind, m, H, k, r, rays, tabs, drop_extra=False):
    """kind 'pen' or 'third'; tabs = (loss, midloss, priorloss).
    drop_extra: remove the B fee (and A fee) -> objective of the plain terminal step."""
    loss, midloss, priorloss = tabs
    g = grid(m)
    inner = [Fr(j, 12)*2 - 1 for j in range(1, 12)]
    walks = walks_of(m, k, g)
    res = []
    for u in range(H + 1):
        rho0 = Fr(r, T)*Fr(u, H)
        best = Fr(0)
        for path, fac in walks:
            rhos = [rho0*f for f in fac]
            def al(idx, z, x):
                c, s = g[path[idx]]
                return rhos[idx]*(z*c + abs(x)*s)
            def sg(idx, z, x, xi):
                c, s = g[path[idx]]
                return rhos[idx]*(z*c + xi*x*s)
            def after(idx, z, x):     # probe at or beyond the label's inclination
                c, s = g[path[idx]]
                return abs(x)*c - z*s >= 0
            l = len(path) - 1
            if l < k:
                v = sum(w*max(Fr(0), max(al(a, z, x) for a in range(l + 1)) - fl)
                        for z, x, ht, fl, w in rays)
                best = max(best, v)
                continue
            iC, iB = l, l - 1
            iA = l - 2 if kind == 'third' else None
            gC, mC = loss[path[iC]]
            gB, mB = (loss if kind == 'pen' else midloss)[path[iB]]
            if kind == 'third': gA, mA = priorloss[path[iA]]
            if drop_extra: gB = 0; gA = 0
            xs = sorted(set(xi_pts(mC) + inner))
            for xiC in xs:
                v = Fr(0)
                for z, x, ht, fl, w in rays:
                    others = [al(a, z, x) for a in range(l + 1) if a not in (iB, iC)]
                    Cs = sg(iC, z, x, xiC)
                    if iB > 0 and not after(iB, z, x) and not (kind == 'third' and iA > 0 and after(iA, z, x)):
                        # before the payer region: plain maximum (B aligned, C signed)
                        M = max(others + [al(iB, z, x), Cs])
                        v += w*max(Fr(0), M - fl)
                        continue
                    if kind == 'third' and iA > 0 and after(iA, z, x) and not after(iB, z, x):
                        # [A, B): payer A
                        Ox = max([al(a, z, x) for a in range(l + 1) if a not in (iA, iB, iC)]
                                 + [al(iB, z, x), Cs, fl])
                        bestray = None
                        for xiA in xi_pts(mA):
                            As = sg(iA, z, x, xiA)
                            M = max(Ox, As)
                            val = ORD*(M - fl)
                            for lam, tilt in COPIES:
                                FA = 2*Fr(tilt, 1000)*ht*feefrac(gA, mA, xiA) if x > 0 else Fr(0)
                                phi = max(2*Ox, Ox + As, 2*As - FA)
                                val += Fr(lam, 1000)*(phi - 2*fl)
                            bestray = val if bestray is None else max(bestray, val)
                        v += w*bestray
                        continue
                    # from B on (or B is the anchor): payers B and C
                    Dx = max(others + [fl])
                    bestray = None
                    for xiB in (xi_pts(mB) if iB > 0 else [Fr(1)]):
                        Bs = sg(iB, z, x, xiB) if iB > 0 else al(0, z, x)
                        M = max(Dx, Bs, Cs)
                        val = ORD*(M - fl)
                        for lam, tilt in COPIES:
                            FB = 2*Fr(tilt, 1000)*ht*feefrac(gB, mB, xiB) if (x > 0 and iB > 0) else Fr(0)
                            FC = 2*Fr(tilt, 1000)*ht*feefrac(gC, mC, xiC)
                            phi = max(2*Dx, 2*Bs - FB, 2*Cs - FC, Bs + Cs, Bs + Dx, Cs + Dx)
                            val += Fr(lam, 1000)*(phi - 2*fl)
                        bestray = val if bestray is None else max(bestray, val)
                    v += w*bestray
                best = max(best, v)
        res.append(best)
    return res

def table(rnd, m):
    out = []
    for _ in range(2*m + 1):
        if rnd.random() < .25: out.append((0, rnd.choice([-1000, rnd.randint(-999, 1000)])))
        else: out.append((rnd.randint(1, 900), rnd.choice([-1000, rnd.randint(-999, 999)])))
    return out

def instance(rnd, kind, focus=False):
    if focus: return instance_focus(rnd, kind)
    m = rnd.choice([2, 3, 4])
    H = rnd.choice([3, 4, 6])
    k = rnd.choice([2, 3]) if kind == 'pen' else rnd.choice([3, 4] if m >= 3 else [3])
    r = rnd.randint(T//3, T)
    rays = []
    for _ in range(rnd.randint(3, 8)):
        while True:
            z = rnd.randint(-3*T//2, 3*T//2)
            x = rnd.randint(-T//2, 3*T//2)
            if x != 0: break
        fl = rnd.randint(1, T//4)
        w = rnd.randint(0, 50)
        ht = rnd.randint(1, T)
        rays.append((z, x, ht, fl, w))
    tabs = (table(rnd, m), table(rnd, m), table(rnd, m))
    return m, H, k, r, rays, tabs

def instance_focus(rnd, kind):
    """Instances aimed at the fallback: coarse grids (large gaps, so the .21/.29 levels apply),
    probes with x > 0 mostly beyond the penultimate inclination, small floors, large heights and
    large gains with low tent breakpoints."""
    m = rnd.choice([2, 3])
    H = rnd.choice([3, 4])
    k = 2 if kind == 'pen' else 3
    r = rnd.randint(T//2, T)
    rays = []
    for _ in range(rnd.randint(4, 8)):
        ang = rnd.uniform(.3, 2.9)
        import math
        rad = rnd.uniform(.5, 1.5)
        z, x = int(T*rad*math.cos(ang)), int(T*rad*math.sin(ang))
        if rnd.random() < .2: x = -x
        if x == 0: x = 1
        rays.append((z, x, rnd.randint(T//2, T), rnd.randint(1, T//8), rnd.randint(1, 50)))
    def tab():
        return [(rnd.randint(300, 1000), rnd.choice([-1000, rnd.randint(-999, 0)])) if rnd.random() < .85
                else (0, -1000) for _ in range(2*m + 1)]
    return m, H, k, r, rays, (tab(), tab(), tab())

def run_binary(binary, kind, m, H, k, r, rays, tabs, scale=1):
    data = [m, H, k, r, len(rays)]
    for tab in (tabs if kind == 'third' else tabs[:1]):
        for gn, md in tab: data.extend([gn*scale, md])
    for z, x, ht, fl, w in rays: data.extend([z, x, ht, fl, w])
    out = subprocess.check_output([binary], input=' '.join(map(str, data)).encode())
    return list(map(int, out.split()))

def main():
    args = sys.argv[1:]
    mut = None
    if '--mutants' in args:
        q = args.index('--mutants'); mut = (args[q+1], args[q+2]); del args[q:q+3]
    focus = 'focus' in args
    args = [a for a in args if a != 'focus']
    penb, thirdb = args[0], args[1]
    trials = int(args[2]) if len(args) > 2 else 200
    seed = int(args[3]) if len(args) > 3 else 1
    rnd = random.Random(seed)
    for idx, (kind, binary) in enumerate([('pen', penb), ('third', thirdb)]):
        worst = Fr(0); nonzero = 0; active = 0; inst_active = 0
        for trial in range(trials):
            m, H, k, r, rays, tabs = instance(rnd, kind, focus)
            dp = run_binary(binary, kind, m, H, k, r, rays, tabs)
            assert len(dp) == H + 1
            bf = brute(kind, m, H, k, r, rays, tabs)
            for u in range(H + 1):
                need = T*H*bf[u]
                assert dp[u] >= need, ('DP below brute force', kind, seed, trial, u, dp[u], float(need))
                if need > 0:
                    nonzero += 1
                    worst = max(worst, need/dp[u])
            if mut:
                d0 = run_binary(mut[idx], kind, m, H, k, r, rays, tabs)
                lower = sum(1 for a, b in zip(dp, d0) if a < b)
                active += lower; inst_active += lower > 0
        extra = ('; levels active (pinned DP < DP with levels [0,0,0]) at %d points in %d instances'
                 % (active, inst_active)) if mut else ''
        print('%s39.rs%s: %d instances, %d positive radius points, DP >= brute everywhere, '
              'max brute/DP = %.6f%s' % (kind, ' (focus)' if focus else '', trials, nonzero, float(worst), extra),
              flush=True)

def control():
    penb, thirdb = sys.argv[2], sys.argv[3]
    rnd = random.Random(99)
    for kind, binary in [('pen', penb), ('third', thirdb)]:
        found = None
        for trial in range(400):
            m, H, k, r, rays, tabs = instance(rnd, kind)
            dp = run_binary(binary, kind, m, H, k, r, rays, tabs, scale=3)
            bf = brute(kind, m, H, k, r, rays, tabs)
            for u in range(H + 1):
                if dp[u] < T*H*bf[u]:
                    found = (trial, u); break
            if found: break
        assert found, ('control not detected', kind)
        print('negative control (%s39 fed gains x3): DP < T*H*brute at trial %d, u %d, as required'
              % (kind, found[0], found[1]), flush=True)

def k1_remark():
    # pen39 with k = 1 and third39 with k = 2 omit the terminal edges from their output
    # (README 3.6, remark).  Callers always pass k = 6.
    penb, thirdb = sys.argv[2], sys.argv[3]
    for kind, binary, kk in (('pen', penb, 1), ('third', thirdb, 2)):
        rnd = random.Random(7)
        msg = 'not separated in 200 trials'
        for trial in range(200):
            m, H, k, r, rays, tabs = instance(rnd, kind)
            dp = run_binary(binary, kind, m, H, kk, r, rays, tabs)
            bf = brute(kind, m, H, kk, r, rays, tabs)
            hit = [u for u in range(H + 1) if dp[u] < T*H*bf[u]]
            if hit:
                msg = 'below the brute force (trial %d, u %d)' % (trial, hit[0]); break
        print('remark: %s39 with k = %d is %s; the callers always pass k = 6' % (kind, kk, msg), flush=True)

if __name__ == '__main__':
    if sys.argv[1] == 'control': control()
    elif sys.argv[1] == 'k1': k1_remark()
    else: main()
