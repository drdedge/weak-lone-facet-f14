"""Floating-point stress test of the angular-rounding and sorting steps (README s.1).

This is a sanity test of the proved statements, not a proof.  Tolerance 1e-9.

Random tree of k labels below an anchor u (radius n = 1, inclination 0).
Label j has true inclination d_j in [0, pi] from u and a fixed transverse unit
vector w_j = cos(phi_j) v + sin(phi_j) y (v in the section plane, y normal).
Clipped edge products: rho_j = rho_parent * max(0, dir_parent . dir_j).
Rays W in the (u, v) plane with floors f > 0, weights w >= 0.  Copies c with
weights summing to 1 and per-label constant payments kappa_{j,c} >= 0:
  F(d) = sum_t w_t sum_c a_c (max(n W.u, max_j rho_j W.dir_j - kappa_{j,c}) - f_t)_+ .
Claim 1 (rounding): independent mean-preserving rounding of every d_j to its
two neighbouring grid angles (grid 2atan(i/m), pi - 2atan(i/m)) loses in
expectation at most k n sum_t w_t |W_t| / m^2.  Checked exactly over all 2^k
outcomes.
Claim 2 (sorting): at every rounded outcome, F with kappa = 0 is at most the
sorted saturated-gap bound with aligned scores; and if the last sorted angle
is strictly largest, also at most the bound in which that label keeps its
true signed in-plane fraction xi = cos(phi).
"""
import math, random, itertools, sys

def gridangles(m):
    a = [2*math.atan(i/m) for i in range(m + 1)]
    out = a + [math.pi - 2*math.atan(t/m) for t in range(m - 1, -1, -1)]
    assert all(x < y for x, y in zip(out, out[1:])) and len(out) == 2*m + 1
    return out

def dirn(d, phi):
    return (math.cos(d), math.sin(d)*math.cos(phi), math.sin(d)*math.sin(phi))

def dot(a, b): return sum(x*y for x, y in zip(a, b))

def F(ds, phis, parent, rays, copies, kappa):
    k = len(ds)
    dirs = [dirn(d, p) for d, p in zip(ds, phis)]
    rho = [0.0]*k
    for j in range(k):
        pd = (1.0, 0.0, 0.0) if parent[j] < 0 else dirs[parent[j]]
        pr = 1.0 if parent[j] < 0 else rho[parent[j]]
        rho[j] = pr*max(0.0, dot(pd, dirs[j]))
    tot = 0.0
    for (Wu, Wv), f, w in rays:
        W = (Wu, Wv, 0.0)
        for a, c in copies:
            best = Wu
            for j in range(k):
                best = max(best, rho[j]*dot(W, dirs[j]) - kappa[j][c])
            tot += w*a*max(0.0, best - f)
    return tot

def sorted_bound(ds, phis, rays, signed):
    order = sorted(range(len(ds)), key=lambda j: ds[j])
    angs = [0.0] + [ds[j] for j in order]
    rad = [1.0]
    for a, b in zip(angs, angs[1:]):
        rad.append(rad[-1]*max(0.0, math.cos(b - a)))
    tot = 0.0
    for (Wu, Wv), f, w in rays:
        best = Wu
        for idx in range(1, len(angs)):
            last = idx == len(angs) - 1
            if signed and last:
                xi = math.cos(phis[order[-1]])
                sc = rad[idx]*(Wu*math.cos(angs[idx]) + xi*Wv*math.sin(angs[idx]))
            else:
                sc = rad[idx]*(Wu*math.cos(angs[idx]) + abs(Wv)*math.sin(angs[idx]))
            best = max(best, sc)
        tot += w*max(0.0, best - f)
    return tot

def main(trials=3000, seed=7):
    rnd = random.Random(seed)
    worst_ratio = 0.0
    tight = 0
    for tr in range(trials):
        k = rnd.choice([2, 3, 4, 5, 6, 7])
        m = rnd.choice([3, 4, 6, 10])
        g = gridangles(m)
        chain = rnd.random() < .5
        parent = [j - 1 for j in range(k)] if chain else [rnd.randint(-1, j - 1) for j in range(k)]
        ds = [rnd.uniform(0, math.pi) if rnd.random() < .8 else rnd.uniform(0, .6) for _ in range(k)]
        phis = [rnd.uniform(-math.pi, math.pi) for _ in range(k)]
        rays = []
        for _ in range(rnd.randint(3, 12)):
            ang = rnd.uniform(-math.pi, math.pi)
            L = rnd.uniform(.3, 1.6)
            rays.append(((L*math.cos(ang), L*math.sin(ang)), rnd.uniform(.001, .8), rnd.uniform(0, 1)))
        copies = [(.6, 0), (.4, 1)]
        kappa = [[0.0, rnd.uniform(0, .3)] for _ in range(k)]
        F0 = F(ds, phis, parent, rays, copies, kappa)
        brackets = []
        for d in ds:
            i = max(i for i in range(len(g)) if g[i] <= d)
            if i == len(g) - 1: i -= 1
            a, b = g[i], g[i + 1]
            assert b - a <= 2/m + 1e-12
            brackets.append((a, b, (d - a)/(b - a)))
        E = 0.0
        for choice in itertools.product([0, 1], repeat=k):
            pr = 1.0
            rd = []
            for (a, b, pb), c in zip(brackets, choice):
                pr *= pb if c else 1 - pb
                rd.append(b if c else a)
            if pr == 0: continue
            val = F(rd, phis, parent, rays, copies, kappa)
            E += pr*val
            plain = F(rd, phis, parent, rays, [(1.0, 0)], [[0.0] for _ in range(k)])
            sb = sorted_bound(rd, phis, rays, False)
            assert plain <= sb + 1e-9, ('sorting (aligned)', tr, plain, sb)
            mx = max(rd)
            if sum(1 for x in rd if x == mx) == 1:
                sbs = sorted_bound(rd, phis, rays, True)
                assert plain <= sbs + 1e-9, ('sorting (signed)', tr, plain, sbs)
        loss = k*sum(w*math.hypot(*W) for W, f, w in rays)/m**2
        assert E >= F0 - loss - 1e-9, ('rounding', tr, F0, E, loss)
        if F0 - E > 0:
            worst_ratio = max(worst_ratio, (F0 - E)/loss)
            tight += 1
    print('rounding_mc: %d trials pass; %d with positive expected loss; max loss/bound = %.4f'
          % (trials, tight, worst_ratio))

if __name__ == '__main__':
    main(*map(int, sys.argv[1:]))
