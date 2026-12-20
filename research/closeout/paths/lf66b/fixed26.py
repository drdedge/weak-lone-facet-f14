"""fixed26: exact checks, with our own code, of the a26 range's (b in [1, 1.4]) scale, common rows,
third-pole chords, fifth-pole licence and the new pole-6 reference height (README, items R1-R5, Rcap).

  R1  .001876 <= H - P <= .001878 at the 9 nodes, P >= 1.654, 1.25(P + .001878) < 1.255 P.
  R2  first-pole row 1.99 + .70t: h^2 + (beta s t)^2 < 4 + 4t at t = 0, 2.32 (s = .24).
  R4  third-pole chords on the a26 grid (geo26.third): Bernstein test of ../lf66/fixed66.py.
  R5  fifth pole at y >= .645 is never the reference: on each b-interval [l,u] (no convexity
      used; bisected up to 8 times until it passes) g(u) C_3(arg(l)) < .97 sqrt(1+y^2) with arg = (1-by)/(g sqrt(1+y^2)) decreasing in b
      (1 - 1.4 y > 0) and C_3 <= z^3 for T_3(z) >= arg.
  Rcap pole-6 reference height: if Q6.D > 0 and Q6.D >= Q5.D then k q6.(-1.2 J + 1.08 D) < 1.
      Test: A g + mu E + N < 2 sqrt(2 mu P(b)) at both ends of each b-interval (derivation in README).
usage: python3 -IB fixed26.py LF66B_DIR [--perturb]
  --perturb: R2 row, third() heights and the reference height 1.08 raised by 1% / to 1.25.
"""
import sys
from fractions import Fraction as F

HERE = sys.argv[1]
sys.path.insert(0, HERE); sys.path.insert(0, HERE + '/../lf66')
import geo26 as P
from fixed66 import sq_lo, sq_hi, bern, pmul, padd

BETA = F(9, 25); SMAX = F(24, 100); TC = F(232, 100)


def T3(z):
    return 4 * z ** 3 - 3 * z


def main():
    perturb = '--perturb' in sys.argv
    bump = F(101, 100) if perturb else 1
    fails = []
    # R1
    worst = None
    for b in P.B:
        bb = F(b, 1000); p = F(P.scale(b), 10 ** 6)
        H_lo = 2 * (1 + bb * bb) / (sq_hi(1 + bb * bb) + bb); H_hi = 2 * (1 + bb * bb) / (sq_lo(1 + bb * bb) + bb)
        ok = F(1876, 10 ** 6) <= H_lo - p and H_hi - p <= F(1878, 10 ** 6) and p >= F(1654, 1000) \
            and F(125, 100) * (p + F(1878, 10 ** 6)) < F(1255, 1000) * p
        if not ok:
            fails.append(('R1', b))
        sl = min(H_lo - p - F(1876, 10 ** 6), F(1878, 10 ** 6) - (H_hi - p))
        worst = sl if worst is None else min(worst, sl)
    # chord error of the convex H on a .05 interval: H'' = 6(g-b)^2/g <= 6 (g - b <= 1 <= g)
    assert 6 * F(5, 100) ** 2 / 8 < F(1876, 10 ** 6)
    print('R1 scale nodes', len(P.B), 'min slack', float(worst))
    # R2
    for r in (F(0), TC):
        h = (F('1.99') + F('.70') * r) * bump
        if not h * h + (SMAX * BETA * r) ** 2 < 4 + 4 * r:
            fails.append(('R2', r))
    print('R2 first-pole row: endpoints t = 0, 2.32 checked')
    # R4
    n4 = 0; m4 = None
    for s0, s1 in zip(P.S, P.S[1:]):
        H = P.third(s0, s1)
        a = F(s0, 1000); C = P.up(1 - a * a)
        E = 1 + BETA ** 2 * F(s1, 1000) ** 2
        for zj in P.ZK:
            r = F(zj, 100)
            for bl, bu in zip(P.B, P.B[1:]):
                x0, x1 = F(bl, 1000), F(bu, 1000)
                h0, h1 = F(H[bl, zj], 10 ** 6) * bump, F(H[bu, zj], 10 ** 6) * bump
                p0, p1 = F(P.scale(bl), 10 ** 6), F(P.scale(bu), 10 ** 6)
                bpol = [x0, x1 - x0]; hpol = [h0, h1 - h0]
                Apol = padd(padd([2 * p0, 2 * (p1 - p0)], pmul(bpol, [r])), pmul([C], hpol), -1)
                Apol[0] += BETA * a * a * r
                rhs = pmul(padd([F(1)], pmul(bpol, bpol)), padd(pmul(hpol, hpol), [E * r * r]))
                bc = bern(padd(pmul(Apol, Apol), rhs, -1)); ba = bern(Apol)
                n4 += 1
                if min(bc) > 0 and min(ba) > 0 and h0 > 0 and h1 > 0:
                    m4 = min(bc) if m4 is None else min(m4, min(bc))
                else:
                    fails.append(('R4', s0, zj, bl))
    print('R4 third-pole chords: intervals', n4, 'min Bernstein coeff', float(m4) if m4 is not None else None)
    # R5
    y = F('.645')
    assert 1 - F('1.4') * y > 0
    n5 = 0

    def r5(l, u, depth=0):
        nonlocal n5
        arg_hi = (1 - l * y) / (sq_lo(1 + l * l) * sq_lo(1 + y * y))   # >= arg(b) on [l,u]
        lo_, hi_ = F(1, 2), F(1)                                         # z in (1/2,1) with T3(z) >= arg_hi
        for _ in range(40):
            mid = (lo_ + hi_) / 2
            if T3(mid) >= arg_hi:
                hi_ = mid
            else:
                lo_ = mid
        z = F(int(hi_ * 10 ** 6) + 1, 10 ** 6)
        if T3(z) >= arg_hi and z ** 6 * (1 + u * u) < F('.97') ** 2 * (1 + y * y):
            n5 += 1
            return True
        if depth >= 8:
            return False
        m = (l + u) / 2
        return r5(l, m, depth + 1) and r5(m, u, depth + 1)
    for bl, bu in zip(P.B, P.B[1:]):
        if not r5(F(bl, 1000), F(bu, 1000)):
            fails.append(('R5', bl))
    print('R5 fifth-pole non-reference at y >= .645: leaf intervals', n5)
    # Rcap
    z = F('.92'); d = z * z / (4 * z * z - 1); A = 2 * z * d
    assert z > F(1, 2) and d > 0
    h = F('1.25') if perturb else F('1.08'); r = F('1.2'); nu = F('1.28')
    assert 0 <= h < nu and F('.97') ** 2 + SMAX ** 2 < 1
    w = BETA * r
    E = sq_hi((h + nu) ** 2 + r * r * (1 + (BETA * SMAX) ** 2))
    nc = 0; mc = None
    for i, (bl, bu) in enumerate(zip(P.B, P.B[1:])):
        mu = F(385 + 10 * i, 1000)
        for bi in (bl, bu):
            b = F(bi, 1000)
            last = max(F(0), SMAX ** 2 * mu * w * (mu * w - 2 * d))       # s^2 mu w (mu w - 2d), s in [0,S]
            N = sq_hi((d * b - mu * r) ** 2 + d * d + mu * mu * (nu - h) ** 2 - 2 * d * mu * (nu - h) * F('.97') + last)
            lhs = A * sq_hi(1 + b * b) + mu * E + N
            rhs = 2 * sq_lo(2 * mu * F(P.scale(bi), 10 ** 6))
            nc += 1
            mc = rhs - lhs if mc is None else min(mc, rhs - lhs)
            if not lhs < rhs:
                fails.append(('cap', bi))
    print('Rcap reference height 1.08 at t = 1.20: endpoint tests', nc, 'min gap', float(mc))
    print('FAILS', len(fails), fails[:8])
    print('PASS' if not fails else 'FAIL')
    sys.exit(0 if not fails else 1)


if __name__ == '__main__':
    main()
