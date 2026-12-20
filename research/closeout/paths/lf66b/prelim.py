"""prelim: exact checks, with our own code, of the analytic preliminary ranges used by the 6+6
large-alignment computations (s >= .24) and of the pivot-3 lower bound (a26turn table).
Inputs taken on trust (A): the radius bounds H_i(B) <= kQ <= c H_i(B) (e23bound, e25third; c = 5/4,
or 1.4251 in l23split), the joint bound min_i kQ/H(B_i) <= 6/5 (c17baseline), r3 > .8 G3 (e25third).

 (1) Q, R ranges.  Q = min_i A_i/r_i >= min H, Q <= 6/5 max H (or c max H), R <= c max H / min H.
     H_2(B) = 2(1+B^2)/(sqrt(1+B^2)+B): H_2' has the sign of 2B - g, min 8/(3 sqrt3) at 1/sqrt3.
     H_3(B) = g/G_3(B/g): log-derivative (B - tan(theta/3))/(1+B^2), min 24 - 16 sqrt2 at sqrt2 - 1.
     The max on an interval is at an endpoint.
 (2) a26turn: if b2 >= B (alpha = arccot B), tau = arccot b > 3 alpha/2 and theta3 >= tau, then
     r3/G3(cos theta3) <= cos^2(alpha/2) cos(tau - alpha)/cos^3(tau/3) < .8 (contradiction).
 (3) 1.4/sqrt(2.96) > 1.3/sqrt(2.69) > .7926 (the W of c26four/c27four).
usage: python3 -IB prelim.py [--perturb]   (--perturb: claimed upper bounds lowered by 2%)
"""
import sys
from fractions import Fraction as F
from math import isqrt

SC = 1 << 80


def lo(x):
    return F(isqrt((x.numerator * SC * SC) // x.denominator), SC)


def hi(x):
    return lo(x) + F(1, SC)


def cubinv(x, upper):
    """z in [1/2,1] with 4z^3 - 3z = x (z = cos(arccos(x)/3)), enclosed at 1e-12."""
    i, j = 5 * 10 ** 11, 10 ** 12
    while i + 1 < j:
        m = (i + j) // 2; z = F(m, 10 ** 12)
        if 4 * z ** 3 - 3 * z < x:
            i = m
        else:
            j = m
    return F(j if upper else i, 10 ** 12)


def H2(B, upper):
    return 2 * (1 + B * B) / ((lo(1 + B * B) if upper else hi(1 + B * B)) + B)


def H3(B, upper):
    g_lo, g_hi = lo(1 + B * B), hi(1 + B * B)
    x_lo, x_hi = min(B / g_lo, B / g_hi), max(B / g_lo, B / g_hi)
    return g_hi / cubinv(x_lo, False) ** 3 if upper else g_lo / cubinv(x_hi, True) ** 3


def main():
    perturb = '--perturb' in sys.argv
    k = F(98, 100) if perturb else 1
    fails = []
    # exact minima
    m2 = F('1.5396'); assert 27 * m2 ** 2 < 64                        # 8/(3 sqrt3) > 1.5396
    m3 = F('1.37'); assert (24 - m3) ** 2 > 512                       # 24 - 16 sqrt2 > 1.37
    cases = [  # name, arms (depth, B-lo, B-hi), c, use 6/5, claimed Qlo, Qhi, Rhi
        ('l23split [0,1]^2', [(2, F(0), F(1))], F('1.4251'), True, F('1.50'), F('2.40'), F('1.86')),
        ('l24broad [.1,1.2]^2', [(2, F('.1'), F('1.2'))], F(5, 4), True, F('1.50'), F('2.20'), F('1.50')),
        ('l26region mixed [.1,1.4]', [(2, F('.1'), F('1.4'))], F(5, 4), True, F('1.50'), F('2.30'), F('1.55')),
        ('l26region square [1.2,1.4]^2', [(2, F('1.2'), F('1.4'))], F(5, 4), True, F('1.50'), F('2.30'), F('1.40')),
        ('l26pivot types 2/3', [(2, F('.1'), F('1.4')), (3, F('-.02'), F('1.3'))], F(5, 4), False, F('1.37'), F('2.40'), F('1.76')),
    ]
    for name, arms, c, joint, qlo, qhi, rhi in cases:
        mins = []; maxs = []
        for d, a, b in arms:
            H = H2 if d == 2 else H3
            crit = F(1, 1) / lo(F(3)) if d == 2 else lo(F(2)) - 1          # 1/sqrt3, sqrt2 - 1 (approx. location)
            inside = a <= crit <= b
            mn = min(H(a, False), H(b, False))
            if inside:
                mn = min(mn, m2 if d == 2 else m3)
            mins.append(mn); maxs.append(max(H(a, True), H(b, True)))
        Hmin, Hmax = min(mins), max(maxs)
        Qlo, Qhi = Hmin, (F(6, 5) if joint else c) * Hmax
        Rhi = c * Hmax / Hmin
        ok = Qlo >= qlo and Qhi <= qhi * k and Rhi <= rhi * k
        print(f'{name:32s} H in [{float(Hmin):.5f}, {float(Hmax):.5f}]  Q in [{float(Qlo):.4f}, {float(Qhi):.4f}] '
              f'(claimed [{float(qlo)}, {float(qhi)}])  R <= {float(Rhi):.4f} (claimed {float(rhi)})  {"ok" if ok else "FAIL"}')
        if not ok:
            fails.append(name)
    # (2) a26turn table
    for Bi, bi, claimed in [(1200, -115, 799592), (1300, -64, 799470), (1400, -17, 799968), (1450, 4, 799589), (2000, 190, 799456)]:
        B, b = F(Bi, 1000), F(bi, 1000)
        gB_lo, gB_hi = lo(1 + B * B), hi(1 + B * B); gb_lo, gb_hi = lo(1 + b * b), hi(1 + b * b)
        # tau > 3 alpha / 2  <=>  cos(2 tau) < cos(3 alpha) (2 tau, 3 alpha in (0, 2 pi), cos decreasing on (0, pi) ...)
        cos2tau = (b * b - 1) / (b * b + 1)
        cos3a_lo = min((B ** 3 - 3 * B) / g ** 3 for g in (gB_lo, gB_hi))
        if not (b <= 0 or cos2tau < cos3a_lo):
            fails.append(('turn-angle', Bi))
        v = cubinv(min(b / gb_lo, b / gb_hi), False)                        # v <= cos(tau/3)
        cos_half2 = (1 + B / gB_lo) / 2                                       # >= cos^2(alpha/2)
        num = 1 + B * b
        cos_ta = num / ((gB_lo if num >= 0 else gB_hi) * (gb_lo if num >= 0 else gb_hi))   # >= cos(tau - alpha)
        ratio = cos_half2 * cos_ta / v ** 3
        ok = ratio < F(4, 5) * k
        print(f'a26turn B = {float(B)} b = {float(b)}: ratio < {float(ratio):.6f} (table .{claimed}) {"ok" if ok else "FAIL"}')
        if not ok:
            fails.append(('turn', Bi))
    # (3)
    if not (F('1.4') / hi(F('2.96')) > F('1.3') / lo(F('2.69')) > F('.7926')):
        fails.append('W')
    print('(3) 1.4/sqrt2.96 > 1.3/sqrt2.69 > .7926:', 'W' not in fails)
    print('FAILS', fails)
    print('PASS' if not fails else 'FAIL')
    sys.exit(0 if not fails else 1)


if __name__ == '__main__':
    main()
