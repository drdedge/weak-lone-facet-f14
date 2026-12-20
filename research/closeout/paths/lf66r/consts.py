"""consts: exact checks (Fractions + outward integer square roots) of the finite numerical claims in
  (I)  the opposite-arm row / flip contradiction (tmp/c25flip.md, tmp/a26domain.md:24-31), README S66i;
  (II) the translations of the radius theorems into the record parameters (README S66m, S66g).
Each claim is a strict inequality between explicit numbers (or on a b-range, checked on cells with
monotone bounds).  usage: python3 -IB consts.py [--control]
  --control: the same checks with deliberately wrong constants; every one of them must FAIL.
"""
import sys
from fractions import Fraction as F
from math import isqrt

SC = 1 << 64


def sq_lo(x):
    x = F(x); return F(isqrt(x.numerator * SC * SC // x.denominator), SC)


def sq_hi(x):
    return sq_lo(x) + F(1, SC)


def H_lo(b):     # H(b) = 2 g^2/(g + b), g = sqrt(1 + b^2); lower bound
    return 2 * (1 + b * b) / (sq_hi(1 + b * b) + b)


def H_hi(b):
    return 2 * (1 + b * b) / (sq_lo(1 + b * b) + b)


def Hmin(l, u):
    """lower bound of H on [l, u]; H' = (g - b)(4b - 2g) has the sign of 2b - g, zero at 1/sqrt3."""
    if 3 * l * l >= 1:
        return H_lo(l)
    if 3 * u * u <= 1:
        return H_lo(u)
    return F('1.5396')          # < 8/(3 sqrt 3), asserted below


CTL = '--control' in sys.argv
res = []


def check(name, cond):
    res.append((name, bool(cond)))
    print(('PASS ' if cond else 'FAIL ') + name)


beta = F('.36'); S = F('.24')
# ---------- (I) flip ----------
check('8/(3 sqrt3) > 1.5396 (min of H)', 27 * F('1.5396') ** 2 < 64)
check('c = sqrt(1 - s^2) >= .97 for s <= .24', 1 - S * S >= F('.97') ** 2)
th = F('.49') if not CTL else F('.45')
# pole 1, t = 0: |q1 - e/2| <= 1/2 and q1.D <= -th  =>  (P - 1/2)^2 + (q1.E)^2 <= 1/4 - th^2 < .01
check(f'1/4 - {th}^2 < .1^2  (so P = q1.e < .60 and |q1.E| < .10)', F(1, 4) - th * th < F('.01'))
check('1/2.04 > .49 (a failure q1.D < -1/2.04 implies q1.D < -.49)', F(1) / F('2.04') > F('.49'))
bmax = F('1.4') if not CTL else F('1.6')
val = F('.60') * bmax - F('.97') * F('.49') + S * F('.10')
check(f'.60*{bmax} - .97*.49 + .24*.10 = {float(val):.4f} < .4', val < F('.4'))
check('rg > .4(g+b) >= .4(sqrt(1.01) + .1) > .4 (b >= .10, radius theorem)', F('.4') * (sq_lo(F('1.01')) + F('.1')) > F('.4'))
# pole 6 failure at t = 0, b in (1, 1.4]: q5.D <= 2 q6.D + r5 < -2/2.04 + (1 + 1.4/sqrt(2.96))/2 < 0
d2max = F('1.4') / sq_lo(F('2.96'))
check('-2/2.04 + (1 + 1.4/sqrt2.96)/2 < 0', -F(2) / F('2.04') + (1 + d2max) / 2 < 0)
# kH >= 8/(3 sqrt3) > b + beta S^2 for b <= 1.4: the second-pole upper line is positive on [0, 1]
check('8/(3 sqrt3) > 1.4 + beta S^2', F('1.5396') > F('1.4') + beta * S * S)
# 4H > 3b + 6 beta on [.10, 1.4] (monotonicity of the M bound in s^2), cells of width .01
cells = [(F(10 + i, 100), F(11 + i, 100)) for i in range(130)]
fac = 4 if not CTL else 3
bad = [c for c in cells if not fac * Hmin(*c) > 3 * c[1] + 6 * beta]
check(f'{fac}H > 3b + 6beta on [.10, 1.40] ({len(cells)} cells, failures {len(bad)})', not bad)
# ordinates of magnitude <= 1.75 are allowed by the first-pole ball: h^2 + (beta S t)^2 <= 4(1 + t)
hmax = F('1.75') if not CTL else F('2.1')
f = lambda t: 4 + 4 * t - hmax ** 2 - (beta * S * t) ** 2      # concave in t
check(f'{hmax}^2 + (beta S t)^2 < 4(1+t) at t = 0, 2.32 (concave in t)', f(F(0)) > 0 and f(F('2.32')) > 0)
# (1) at T for the first pole: h = 2.04 - .232 = 1.808
check('1.808^2 + (beta S 2.32)^2 < 4(1 + 2.32)', F('1.808') ** 2 + (beta * S * F('2.32')) ** 2 < 4 * (1 + F('2.32')))
# chord integral: 12 int_v^t tau^2 l(tau) d tau = (t - v)[(3v^2+2vt+t^2) f + (v^2+2vt+3t^2) h]
import random
Rr = random.Random(5); ok = True
for _ in range(200):
    v, t, a, b = (F(Rr.randint(-300, 300), 97) for _ in range(4))
    if v == t:
        continue
    # l(tau) = a + b tau; f = l(v), h = l(t); exact antiderivative of 12 tau^2 (a + b tau) = 4 a tau^3 + 3 b tau^4
    lhs = (4 * a * t ** 3 + 3 * b * t ** 4) - (4 * a * v ** 3 + 3 * b * v ** 4)
    fv, ht = a + b * v, a + b * t
    rhs = (t - v) * ((3 * v * v + 2 * v * t + t * t) * fv + (v * v + 2 * v * t + 3 * t * t) * ht)
    if CTL:
        rhs = (t - v) * ((3 * v * v + 2 * v * t + t * t) * ht + (v * v + 2 * v * t + 3 * t * t) * fv)
    ok &= lhs == rhs
check('chord integral formula (200 random exact cases)', ok)
# M bound: 12 int_0^1 x^2 (K - B x) dx = 4K - 3B
check('12 int_0^1 x^2 (K - Bx) dx = 4K - 3B', all(4 * K - 3 * B == 12 * (K / 3 - B / 4) for K in (F(3), F('1.7')) for B in (F('.2'), F(1))))

# ---------- (II) radius theorem translations ----------
# c22low: u2 > 1/10  <=>  b = u/sqrt(1-u^2) > 1/sqrt(99) > .10
check('1/sqrt(99) > .10 (c22low gives b2 > .1005 > .10)', 99 < 100)
# e23bound: 2r/(1+u) > 4/5  <=>  g/r < (5/4) H(b): identity (1+u)/2 = (g+b)/(2g) with u = b/g, exact at rationals
# (the identity (1+u)/2 * H(b) = g with u = b/g is algebra: (g+b)/(2g) * 2g^2/(g+b) = g; README S66m)
eps24 = F('.001878'); Pmin24 = F('1.535')
check('a24: 1.25 (P + .001878) < 1.255 P for P >= 1.535', F('1.25') * (Pmin24 + eps24) < F('1.255') * Pmin24)
check('a27: 1.25 (P + .001001) < 1.255 P for P >= 1 (lf66b/lf66c: P > 1.3 there)', F('1.25') * (1 + F('.001001')) < F('1.255'))
# e23bound reduction constants (lf66c already P + E; repeated here)
check('40/57 > .701754 (e17prefix)', F(40, 57) > F('.701754'))
check('57/40 < 1.4251 (the l23split radius constant is the prefix bound)', F(57, 40) < F('1.4251'))
check('sqrt(1 - .93^2) <= .3676', 1 - F('.93') ** 2 <= F('.3676') ** 2)
check('(1 + .93)/(2 * .93) = 193/186', (1 + F('.93')) / (2 * F('.93')) == F(193, 186))
check('5/6 < .833334 (c17baseline)', F(5, 6) < F('.833334'))
# k >= 1 lower bound: r <= G2(u) = (1+u)/2 (q1 in the ball on [0, e]) gives g/r >= H > P
print()
n_fail = sum(1 for _, c in res if not c)
print(f'{len(res)} checks, {n_fail} failed', 'control' if CTL else '')
if CTL:
    print('CONTROL OK (failures expected)' if n_fail >= 5 else 'CONTROL DID NOT FAIL ENOUGH')
    sys.exit(0 if n_fail >= 5 else 1)
print('PASS' if n_fail == 0 else 'FAIL')
sys.exit(0 if n_fail == 0 else 1)
