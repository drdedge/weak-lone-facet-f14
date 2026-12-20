"""fixed66: exact checks, with our own code, of the 6+6 scale P(b), the common rows and the
third-pole chords used by every record (derivations in README.md, items R1-R5).

  R1 scale:    .001876 <= H - P <= .001878 at the 19 nodes, P >= 1.535, 1.25(P+.001878) < 1.255 P,
               with H = 2 g^2/(g+b), g = sqrt(1+b^2) (H'' = 6(g-b)^2/g <= 6 is proved in README).
  R2 first pole row 1.99 + .70 t (diameter ball of [0,e]): endpoint test at t = 0, 2.32.
  R3 opposite-arm row 2.04 - .10 t for poles 2..6 (C_5 tangent at z): endpoint test on every
               b-interval, t = 0, 2.32; the tangent is recomputed from z and checked to be on
               the concave branch.
  R4 third-pole chords: for every band, knot and b-interval, the Bernstein coefficients (degree 4,
               exact) of A(b)^2 - (1+b^2)(h(b)^2 + E t^2) are positive and A > 0, where
               A = 2P(b) + (b + beta s0^2) t - C h(b), C >= sqrt(1-s0^2), E = 1 + beta^2 s1^2,
               h(b) the affine interpolation of the stored-by-construction third() heights.
               (Independent of the archive's own 'gap' rule, which we do not use.)
  R5 fifth pole with y >= .52 is never the reference: C_3 tangent tests at b = .10, 1.
usage: python3 -IB fixed66.py PROTO66_DIR [--perturb]
  --perturb: negative control (raises the R2/R3 intercepts and the third() heights by 1%).
"""
import sys
from fractions import Fraction as F
from math import isqrt

BETA = F(9, 25)
SMAX = F(24, 100)
TC = F(232, 100)


def sq_lo(u):
    return F(isqrt((u.numerator << 128) // u.denominator), 1 << 64)


def sq_hi(u):
    return sq_lo(u) + F(1, 1 << 64)


def bern(coeffs_poly):
    """Bernstein coefficients on [0,1] of a polynomial given by power coefficients c_0..c_n."""
    n = len(coeffs_poly) - 1
    from math import comb
    return [sum(F(comb(i, j), comb(n, j)) * coeffs_poly[j] for j in range(i + 1)) for i in range(n + 1)]


def pmul(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def padd(a, b, sb=1):
    n = max(len(a), len(b))
    a = a + [F(0)] * (n - len(a)); b = b + [F(0)] * (n - len(b))
    return [x + sb * y for x, y in zip(a, b)]


def main():
    sys.path.insert(0, sys.argv[1])
    import proto66 as P
    perturb = '--perturb' in sys.argv
    fails = []
    # R1
    worst = None
    for b in P.B:
        bb = F(b, 1000); p = F(P.scale(b), 10 ** 6)
        g_lo, g_hi = sq_lo(1 + bb * bb), sq_hi(1 + bb * bb)
        H_lo = 2 * (1 + bb * bb) / (g_hi + bb); H_hi = 2 * (1 + bb * bb) / (g_lo + bb)
        ok = F(1876, 10 ** 6) <= H_lo - p and H_hi - p <= F(1878, 10 ** 6) and p >= F(1535, 1000) \
            and F(125, 100) * (p + F(1878, 10 ** 6)) < F(1255, 1000) * p
        if not ok:
            fails.append(('R1', b))
        worst = min(worst or 1, float(H_lo - p - F(1876, 10 ** 6)), float(F(1878, 10 ** 6) - (H_hi - p)))
    # H'' = 6 (g-b)^2/g <= 6 on [.1,1]: (g-b)^2 <= g  since g-b <= 1 <= g
    print('R1 scale nodes', len(P.B), 'min slack', worst)
    # R2
    bump = F(101, 100) if perturb else 1
    for r in (F(0), TC):
        h = (F('1.99') + F('.70') * r) * bump
        if not h * h + (SMAX * BETA * r) ** 2 < 4 + 4 * r:
            fails.append(('R2', r))
    print('R2 first-pole row 1.99+.70t: endpoints checked')
    # R3
    choices = {F(0): [841, 844, 847, 851, 855, 858, 862, 866, 869, 872, 875, 879, 881, 884, 887, 889, 891, 894],
               TC: [889, 885, 880, 876, 871, 867, 863, 859, 856, 854, 851, 847, 844, 840, 837, 834, 831, 829]}
    n3 = 0; m3 = None
    for r, zs in choices.items():
        h = (F('2.04') - r / 10) * bump
        for i, j, z0 in zip(P.B[:-1], P.B[1:], zs):
            z = F(z0, 1000)
            t5 = 16 * z ** 5 - 20 * z ** 3 + 5 * z               # T_5(z); C_5(T_5(z)) = z^5
            d = 5 * z ** 4 / (80 * z ** 4 - 60 * z ** 2 + 5)      # dC_5/dv at v = T_5(z)
            A = z ** 5 - d * t5                                   # tangent intercept
            assert 16 * z ** 4 - 12 * z * z + 1 > 0 and 6 * z * z > 1 and z > F('.81')  # concave branch
            assert d > 0 and A > 0
            for l in (i, j):
                bb = F(l, 1000)
                # max over s in [0,.24] of -h sqrt(1-s^2) - beta s^2 t  <=  -h + s^2 max(0, h/1.97 - beta t)
                assert sq_lo(1 - SMAX ** 2) >= 1 - SMAX ** 2 / F('1.97')
                lhs = A * sq_hi((1 + bb * bb) * (r * r + h * h + (BETA * SMAX * r) ** 2)) \
                    + d * (-bb * r - h + SMAX ** 2 * max(F(0), h / F('1.97') - BETA * r))
                n3 += 1
                sl = F(P.scale(l), 10 ** 6) - lhs
                m3 = sl if m3 is None else min(m3, sl)
                if not sl > 0:
                    fails.append(('R3', r, l))
    print('R3 opposite row 2.04-.10t: tests', n3, 'min slack', float(m3))
    # R4
    n4 = 0; m4 = None; nsub = 0
    for s0, s1 in zip(P.S, P.S[1:]):
        if s1 > 240:
            break
        H = P.third(s0, s1)
        a = F(s0, 1000); C = P.up(1 - a * a)   # proto66.up: sqrt upper bound (2^-48)
        E = 1 + BETA ** 2 * F(s1, 1000) ** 2
        for zj in P.ZK:
            r = F(zj, 100)
            for bl, bu in zip(P.B, P.B[1:]):
                stack = [(F(bl, 1000), F(bu, 1000), F(H[bl, zj], 10 ** 6) * bump, F(H[bu, zj], 10 ** 6) * bump,
                          F(P.scale(bl), 10 ** 6), F(P.scale(bu), 10 ** 6))]
                while stack:
                    x0, x1, h0, h1, p0, p1 = stack.pop()
                    dx = x1 - x0
                    bpol = [x0, dx]; hpol = [h0, h1 - h0]; ppol = [p0, p1 - p0]
                    Apol = padd(padd([2 * p0, 2 * (p1 - p0)], pmul(bpol, [r])), pmul([C], hpol), -1)
                    Apol[0] += BETA * a * a * r
                    rhs = pmul(padd([F(1)], pmul(bpol, bpol)), padd(pmul(hpol, hpol), [E * r * r]))
                    poly = padd(pmul(Apol, Apol), rhs, -1)
                    bc = bern(poly); ba = bern(Apol)
                    if min(bc) > 0 and min(ba) > 0 and h0 > 0 and h1 > 0:
                        n4 += 1
                        sl = min(bc); m4 = sl if m4 is None else min(m4, sl)
                        continue
                    if dx < F(1, 1600):           # at most 5 halvings of a 1/20 interval
                        fails.append(('R4', s0, zj, bl)); continue
                    nsub += 1
                    xm = (x0 + x1) / 2; hm = (h0 + h1) / 2; pm = (p0 + p1) / 2
                    stack += [(x0, xm, h0, hm, p0, pm), (xm, x1, hm, h1, pm, p1)]
    print('R4 third-pole chords: leaves', n4, 'subdivisions', nsub, 'min Bernstein coeff', float(m4) if m4 else None)
    # R5
    y = F('.52')
    for b, z in ((F('.10'), F('.984')), (F(1), F('.914'))):
        ok = (4 * z ** 3 - 3 * z) * sq_lo((1 + b * b) * (1 + y * y)) > 1 - b * y and \
            F('.97') ** 2 * (1 + y * y) > z ** 6 * (1 + b * b) and 2 * z > 1
        if not ok:
            fails.append(('R5', b))
    assert 1 - SMAX ** 2 > F('.97') ** 2
    print('R5 fifth-pole non-reference at y>=.52: b=.10,1 tested')
    print('FAILS', len(fails), fails[:8])
    print('PASS' if not fails else 'FAIL')
    sys.exit(0 if not fails else 1)


if __name__ == '__main__':
    main()
