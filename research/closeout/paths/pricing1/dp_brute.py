"""Brute-force check of the signed-walk DP binaries against direct enumeration.

Usage: python3 -IBS dp_brute.py WALK_BINARY TILTED_BINARY [trials] [seed]

The binaries are the pinned paths/walk.rs and tilted.rs, compiled with
overflow checks.  Nothing from the readers is imported.  For random small
instances (grid m, radius grid H, k labels, a few rays with floors, weights,
heights and, for tilted, a per-grid table of (gain, mid)) we enumerate every
strictly increasing grid walk 0 = i_0 < i_1 < ... < i_l (l <= k) whose exact
grid gaps are acute, with exact saturated radii rho_l = rho_{l-1} cos(gap),
rho_0 = (r/T)(u/H), and evaluate in exact rational arithmetic the objective
that README section 1 proves is an upper bound for the true excess:

  l < k : sum_rays w * (max_labels aligned score - floor)_+
  l = k : for a common signed fraction xi of the last label,
          sum_rays w * sum_copies c_w * (max(O, D(xi) - fee_c(xi)) - floor)_+
          (walk.rs: one copy of weight 1, no fee)

where the aligned score of a label at grid angle theta on ray (z, x) is
rho (z cos theta + |x| sin theta), O is the max over all earlier labels
(no domination shortcut is used), D(xi) = rho_k (z cos + xi x sin) and
fee_c(xi) = 2 t_c h (gain/1000) (xi - xi0)_+/(1 - xi0) (tilted only).
xi is sampled at -1, xi0, 1 and 23 interior points.  The DP output must be
>= T*H*brute at every radius index u.  We also record the worst ratio
brute/DP to show the DP is not vacuous.
"""
from fractions import Fraction as Fr
import random, subprocess, sys, itertools

T = 64_000_000_000

def grid(m):
    out = []
    for i in range(2*m + 1):
        t = min(i, 2*m - i)
        sg = 1 if i <= m else -1
        d = m*m + t*t
        out.append((Fr(sg*(m*m - t*t), d), Fr(2*m*t, d)))
    return out

COPIES = [(596, 0), (67, 40), (81, 70), (122, 150), (134, 400)]

def brute(m, H, k, r, rays, loss, tilted):
    g = grid(m)
    xis_inner = [Fr(j, 24)*2 - 1 for j in range(1, 24)]
    res = []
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
    for u in range(H + 1):
        rho0 = Fr(r, T)*Fr(u, H)
        best = Fr(0)
        for path, fac in walks:
            rhos = [rho0*f for f in fac]
            def aligned(idx, z, x):
                c, s = g[path[idx]]
                return rhos[idx]*(z*c + abs(x)*s)
            if len(path) - 1 < k:
                v = sum(w*max(Fr(0), max(aligned(a, z, x) for a in range(len(path))) - fl)
                        for z, x, ht, fl, w in rays)
                best = max(best, v)
                continue
            j = path[-1]
            gain, mid = loss[j] if tilted else (0, -1000)
            xi0 = Fr(mid, 1000)
            xs = set([Fr(-1), Fr(1)] + xis_inner + ([xi0] if -1 < xi0 < 1 else []))
            c, s = g[j]
            for xi in xs:
                v = Fr(0)
                for z, x, ht, fl, w in rays:
                    O = max(aligned(a, z, x) for a in range(len(path) - 1))
                    D = rhos[-1]*(z*c + xi*x*s)
                    if not tilted:
                        v += w*max(Fr(0), max(O, D) - fl)
                        continue
                    pay = Fr(0)
                    if gain > 0 and mid < 1000 and xi > xi0:
                        pay = Fr(gain, 1000)*(xi - xi0)/(1 - xi0)
                    for cw, tilt in COPIES:
                        fee = 2*Fr(tilt, 1000)*ht*pay
                        v += Fr(cw, 1000)*w*max(Fr(0), max(O, D - fee) - fl)
                best = max(best, v)
        res.append(best)
    return res

def instance(rnd, tilted):
    m = rnd.choice([2, 3, 4])
    H = rnd.choice([3, 4, 6, 8])
    k = rnd.choice([1, 2, 3])
    r = rnd.randint(T//3, T)
    rays = []
    for _ in range(rnd.randint(2, 7)):
        while True:
            z = rnd.randint(-3*T//2, 3*T//2)
            x = rnd.randint(-3*T//2, 3*T//2)
            if x != 0: break
        fl = rnd.randint(1, T)
        w = rnd.randint(0, 50)
        ht = rnd.randint(1, T)
        rays.append((z, x, ht, fl, w))
    loss = []
    for _ in range(2*m + 1):
        if rnd.random() < .3: loss.append((0, rnd.choice([-1000, rnd.randint(-999, 1000)])))
        else: loss.append((rnd.randint(1, 800), rnd.choice([-1000, rnd.randint(-999, 999)])))
    return m, H, k, r, rays, loss

def run_binary(binary, m, H, k, r, rays, loss, tilted):
    data = [m, H, k, r, len(rays)]
    if tilted:
        for gm in loss: data.extend(gm)
        for z, x, ht, fl, w in rays: data.extend([z, x, ht, fl, w])
    else:
        for z, x, ht, fl, w in rays: data.extend([z, x, fl, w])
    out = subprocess.check_output([binary], input=' '.join(map(str, data)).encode())
    return list(map(int, out.split()))

def main():
    walkb, tiltb = sys.argv[1], sys.argv[2]
    trials = int(sys.argv[3]) if len(sys.argv) > 3 else 200
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    rnd = random.Random(seed)
    for tilted, binary in [(False, walkb), (True, tiltb)]:
        worst = Fr(0)
        nonzero = 0
        for trial in range(trials):
            m, H, k, r, rays, loss = instance(rnd, tilted)
            dp = run_binary(binary, m, H, k, r, rays, loss, tilted)
            assert len(dp) == H + 1
            bf = brute(m, H, k, r, rays, loss, tilted)
            for u in range(H + 1):
                need = T*H*bf[u]
                assert dp[u] >= need, ('DP below brute force', tilted, trial, u, dp[u], float(need))
                if need > 0:
                    nonzero += 1
                    worst = max(worst, need/dp[u])
        print('%s: %d instances, %d positive radius points, DP >= brute everywhere, max brute/DP = %.6f'
              % ('tilted.rs' if tilted else 'walk.rs', trials, nonzero, float(worst)), flush=True)

if __name__ == '__main__':
    main()
