"""Exact sampled check of the last-label width fee (tilted.py terminal(), README s.3.4).

Usage: python3 -IBS terminal_check.py terminal.json [samples_per_grid] [seed]

terminal.json holds, for some physical-mode bands of tilted.txt, the band data
(i, j in millionths of Q, L, U, tau at scale T, grid m, gm = 1000 K) and the
list f = [gain_0, mid_0, gain_1, mid_1, ...] that tilted.py's terminal()
returns (it was produced by running the pinned reader; this script imports
nothing from it).  For every grid index k with gain > 0 we draw exact
rational configurations:
  anchor direction u = ((1-Q^2), 2Q)/(1+Q^2) with Q in [i, j]/10^6,
  anchor radius n in [L, U]/T,
  true inclination d of the label with tan(d/2) between those of the grid
    neighbours k-1 and k+1,
  radius r in [0, n cos^7(d/7)) (the C2 cap for depth <= 7 below the anchor),
  signed in-plane transverse fraction xi in [-1, 1],
and check, with Y = r[(s - tau c) cos d + xi (c + tau s) sin d],
  pay(xi) := (gain/1000) (xi - xi0)_+/(1 - xi0)  <=  K max(0, min(1 - Y/B, 1 + Y/tau)),
where B = n (s - tau c) (the smallest admissible right extreme) and
xi0 = mid/1000; also that the unclipped tent is >= 0 at xi = xi0.
The draws include the corners of every interval.
"""
from fractions import Fraction as Fr
import json, math, random, sys

T = 64_000_000_000

def tan_half(i, m):
    # tan(theta_i / 2) for the grid 2atan(i/m) (i <= m), pi - 2atan((2m-i)/m) (i > m)
    if i <= m: return Fr(i, m)
    if i == 2*m: return None   # theta = pi
    return Fr(m, 2*m - i)

def pick(rnd, lo, hi, corners=True):
    if corners and rnd.random() < .25:
        return lo if rnd.random() < .5 else hi
    return lo + (hi - lo)*Fr(rnd.randint(0, 10**6), 10**6)

def main():
    data = json.load(open(sys.argv[1]))
    per = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    rnd = random.Random(int(sys.argv[3]) if len(sys.argv) > 3 else 5)
    checks = 0
    tightest = None
    for band in data:
        m, gm, tau = band['m'], band['gm'], Fr(band['tau'], T)
        f = band['f']
        K = Fr(gm, 1000)
        for k in range(2*m + 1):
            gain, mid = f[2*k], f[2*k + 1]
            if gain == 0: continue
            xi0 = Fr(mid, 1000)
            assert -1 <= xi0 < 1
            lo_t = tan_half(max(0, k - 1), m)
            hi_t = tan_half(min(2*m, k + 1), m)
            for _ in range(per):
                Q = pick(rnd, Fr(band['i'], 10**6), Fr(band['j'], 10**6))
                c, s = (1 - Q*Q)/(1 + Q*Q), 2*Q/(1 + Q*Q)
                n = pick(rnd, Fr(band['L'], T), Fr(band['U'], T))
                if hi_t is None:
                    # upper neighbour is pi: tan(d/2) in [lo_t, inf); sample through cot
                    w = pick(rnd, Fr(0), 1/lo_t if lo_t else Fr(10**6))
                    if w == 0: cd, sd = Fr(-1), Fr(0)
                    else:
                        tt = 1/w
                        cd, sd = (1 - tt*tt)/(1 + tt*tt), 2*tt/(1 + tt*tt)
                else:
                    tt = pick(rnd, lo_t, hi_t)
                    cd, sd = (1 - tt*tt)/(1 + tt*tt), 2*tt/(1 + tt*tt)
                d = math.atan2(float(sd), float(cd))
                rmax = float(n)*math.cos(d/7)**7*(1 - 1e-9)
                r = Fr(rmax)*Fr(rnd.randint(0, 10**6), 10**6) if rnd.random() < .7 else Fr(rmax)
                B = n*(s - tau*c)
                assert B > 0
                xis = [Fr(-1), Fr(1), xi0] + [pick(rnd, Fr(-1), Fr(1), False) for _ in range(4)]
                for xi in xis:
                    Y = r*((s - tau*c)*cd + xi*(c + tau*s)*sd)
                    tent = min(1 - Y/B, 1 + Y/tau)
                    if xi == xi0:
                        assert tent >= 0, ('xi0 enclosure', band['row'], k)
                    true = K*max(Fr(0), tent)
                    pay = Fr(gain, 1000)*max(Fr(0), (xi - xi0)/(1 - xi0))
                    assert pay <= true, ('fee exceeds K Phi', band['row'], k, float(pay), float(true))
                    checks += 1
                    if pay > 0:
                        sl = true - pay
                        tightest = sl if tightest is None else min(tightest, sl)
    print('terminal_check: %d bands, %d exact comparisons, all pay <= K*Phi; least slack where pay>0 = %.6f'
          % (len(data), checks, float(tightest)))

if __name__ == '__main__':
    main()
