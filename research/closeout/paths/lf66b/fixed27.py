"""fixed27: exact checks, with our own code, of the a27 range (pivot 3, b = b3 in [-.02, 1.30],
s in [0,.24], b2 >= 1.4): scale, fixed rows, fourth-pole chords and the pole-5 licence.
Derivations in README (items R1-27 .. R5-27).

  R1  P(b) <= H_*(b) - .001 and H_* < P + .001001 at the 41 knots (H_* enclosed by geo27.target),
      P >= 1.39, P >= g at knots, 1.255 P > 1.25 (P + .001001); chord error M h^2/8 < .001 on every
      interval with M = max(2 C (1+L^2)/(1+L l)^3, 4/(3 .85^5)) (H_*'' bounds, README); z > .85 for
      b >= -.02; the switch b_* = cot(3 alpha/2) lies in (.745, .746) (so knots <= .74 use the cap form).
  R2  rows 1.99 + .70t (first pole) and 1.89 + 1.31t (second pole, b2 >= 1.4): H(1.4) > 1.89,
      1.4 - .36 (.24) > 1.31; first-pole endpoint test.
  R4  fourth-pole chords (geo27.fourth): Bernstein test of ../lf66/fixed66.py (s0 = 0, s1 = .24).
  R5  pole 5 with fifth cotangent y >= .40 is never the reference:
      1 - b y + g sqrt(1+y^2) < 1.94 (1 + y^2) for all y >= .40, b = -.02, 1.30 (convex in b).
usage: python3 -IB fixed27.py LF66B_DIR [--perturb]   (--perturb: rows and heights + 1%, .97 -> .80)
"""
import sys
from fractions import Fraction as F

HERE = sys.argv[1]
sys.path.insert(0, HERE); sys.path.insert(0, HERE + '/../lf66')
import geo27 as P
from fixed66 import sq_lo, sq_hi, bern, pmul, padd

BETA = F(9, 25); SMAX = F(24, 100); TC = F(232, 100); L = F(7, 5)


def main():
    perturb = '--perturb' in sys.argv
    bump = F(101, 100) if perturb else 1
    fails = []
    # R1
    U = 10 ** 6
    C, E = P.cap_interval()
    z0 = F(85, 100)
    assert 4 * z0 ** 3 - 3 * z0 < F(-2, 100) / sq_hi(1 + F(2, 100) ** 2)     # z = cos(theta/3) > .85 for b >= -.02
    gL_lo, gL_hi = sq_lo(1 + L * L), sq_hi(1 + L * L)
    c3a_lo, c3a_hi = (L ** 3 - 3 * L) / gL_lo ** 3, (L ** 3 - 3 * L) / gL_hi ** 3   # cos(3 alpha) (negative)
    c3a_lo, c3a_hi = min(c3a_lo, c3a_hi), max(c3a_lo, c3a_hi)
    turn = lambda b: (b * b - 1) / (b * b + 1)                                # cos(2 theta_b), increasing in b
    if not (turn(F(745, 1000)) < c3a_lo and c3a_hi < turn(F(746, 1000))):
        fails.append(('R1-switch',))
    worst = None
    for i in P.B:
        p = P.scale(i); lo, hi = P.target(i); x = F(i, 1000)
        ok = p >= 1390000 and p + 1000 <= lo * U and hi * U < p + 1001 and 1255 * p > 1250 * (p + 1001) \
            and p * p > (1 + x * x) * U ** 2
        if not ok:
            fails.append(('R1', i))
        worst = min(worst, lo * U - p - 1000) if worst is not None else lo * U - p - 1000
    for i, j in zip(P.B, P.B[1:]):
        l, h = F(i, 1000), F(j, 1000)
        M = max(2 * E * (1 + L * L) / (1 + L * l) ** 3, F(4, 3) / z0 ** 5)
        if not M * (h - l) ** 2 / 8 < F(1000, U):
            fails.append(('R1-chord', i))
    print('R1 scale knots', len(P.B), 'min (H*_lo - P - .001) in 1e-6 units', float(worst))
    # R2
    for r in (F(0), TC):
        hh = (F('1.99') + F('.70') * r) * bump
        if not hh * hh + (SMAX * BETA * r) ** 2 < 4 + 4 * r:
            fails.append(('R2-first', r))
    H14 = 2 * (1 + L * L) / (sq_hi(1 + L * L) + L)
    if not (H14 > F('1.89') * bump and L - BETA * SMAX > F('1.31') * bump):
        fails.append(('R2-second',))
    print('R2 rows 1.99+.70t, 1.89+1.31t checked; H(1.4) =', float(H14))
    # R4
    n4 = 0; m4 = None
    s0, s1 = 0, 240
    Hh = P.fourth(s0, s1)
    a = F(s0, 1000); Cc = P.up(1 - a * a); Ee = 1 + BETA ** 2 * F(s1, 1000) ** 2
    for zj in P.ZK:
        r = F(zj, 100)
        for bl, bu in zip(P.B, P.B[1:]):
            x0, x1 = F(bl, 1000), F(bu, 1000)
            h0, h1 = F(Hh[bl, zj], 10 ** 6) * bump, F(Hh[bu, zj], 10 ** 6) * bump
            p0, p1 = F(P.scale(bl), 10 ** 6), F(P.scale(bu), 10 ** 6)
            bpol = [x0, x1 - x0]; hpol = [h0, h1 - h0]
            Apol = padd(padd([2 * p0, 2 * (p1 - p0)], pmul(bpol, [r])), pmul([Cc], hpol), -1)
            Apol[0] += BETA * a * a * r
            rhs = pmul(padd([F(1)], pmul(bpol, bpol)), padd(pmul(hpol, hpol), [Ee * r * r]))
            bc = bern(padd(pmul(Apol, Apol), rhs, -1)); ba = bern(Apol)
            n4 += 1
            if min(bc) > 0 and min(ba) > 0 and h0 > 0 and h1 > 0:
                m4 = min(bc) if m4 is None else min(m4, min(bc))
            else:
                fails.append(('R4', zj, bl))
    print('R4 fourth-pole chords: intervals', n4, 'min Bernstein coeff', float(m4) if m4 is not None else None)
    # R5: f(y,b) = 1 - b y + g sqrt(1+y^2) - 2 c0 (1+y^2) < 0 on y >= .4 (c0 = .97), on y-cells
    c0 = F('.80') if perturb else F('.97')
    n5 = 0
    for b in (F(-2, 100), F(13, 10)):
        g = sq_hi(1 + b * b)
        ys = [F(400 + i, 1000) for i in range(0, 600)] + [F(i, 100) for i in range(100, 1001)]   # .40 .. 10.00
        for y0, y1 in zip(ys, ys[1:]):
            num = 1 - b * (y0 if b >= 0 else y1) + g * sq_hi(1 + y1 * y1)
            n5 += 1
            if not num < 2 * c0 * (1 + y0 * y0):
                fails.append(('R5', b, y0)); break
        # y >= 10: (1 - b y)/(1+y^2) <= (1 + .02 y)/(1+y^2) <= .0012 and g/sqrt(1+y^2) <= g/10
        if not (F(12, 10000) + g / 10) / 2 < c0:
            fails.append(('R5-tail', b))
    assert 1 - SMAX ** 2 > F('.97') ** 2
    print('R5 pole-5 licence for y >= .40: y-cells', n5, '(b = -.02, 1.30) plus the tail y >= 10')
    print('FAILS', len(fails), fails[:8])
    print('PASS' if not fails else 'FAIL')
    sys.exit(0 if not fails else 1)


if __name__ == '__main__':
    main()
