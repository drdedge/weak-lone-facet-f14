"""R10: exact checks of the elementary inequalities behind c26four.md, c27four.md, e23bound.md
and the box ranges used by a27ang.py.  Exact rational arithmetic; square roots are bracketed by
rational lower/upper bounds from isqrt at scale 10^30.
usage: python3 -IB r10exact.py [--control]
  --control: replaces the c27four endpoint -.017 by -.010 (claimed bound too strong), which must FAIL.
"""
import sys
from fractions import Fraction as F
from math import isqrt

SC = 10 ** 30
control = '--control' in sys.argv[1:]


def sqlo(x):
    x = F(x)
    return F(isqrt(x.numerator * SC * SC // x.denominator), SC)


def sqhi(x):
    x = F(x)
    return F(isqrt(x.numerator * SC * SC // x.denominator) + 1, SC)


ok = True


def check(label, cond):
    global ok
    print(('PASS ' if cond else 'FAIL ') + label)
    ok = ok and cond


# --- c26four.md:18-36: b2 >= 1.3, b3 <= -.2 gives r3/C3(theta3) < 40/57 (prefix e17prefix.md:3-10)
num_hi = (1 + 13 / sqlo(269)) * 37 / (2 * sqlo(269 * 26))
check('c26four numerator (1+13/sqrt269)37/(2 sqrt(269*26)) < .397  [value <= %.6f]' % float(num_hi),
      num_hi < F(397, 1000))
check('c26four 4(.83)^3-3(.83) < -1/sqrt26  (so C3(tau) > .83^3)',
      4 * F(83, 100) ** 3 - 3 * F(83, 100) < -1 / sqhi(26))
check('c26four ratio .397/.83^3 < 40/57', F(397, 1000) / F(83, 100) ** 3 < F(40, 57))
check('c26four paper constants sqrt269 > 16.4, sqrt26 > 5.099',
      F(164, 10) ** 2 < 269 and F(5099, 1000) ** 2 < 26)


# --- c27four.md:20-37: (x, y, z) = (1.3, -.064, .8551), (1.4, -.017, .86317), bound .8 (e25third)
def c27(x, y, z):
    x, y, z = F(x), F(y), F(z)
    g_lo, g_hi = sqlo(1 + x * x), sqhi(1 + x * x)
    h_lo, h_hi = sqlo(1 + y * y), sqhi(1 + y * y)
    assert y < 0
    c1 = 4 * z ** 3 - 3 * z < y / h_lo  # y < 0, so y/h_lo <= y/h (conservative)
    c2 = (1 + x / g_lo) * (1 + x * y) < F(16, 10) * g_lo * h_lo * z ** 3
    c3 = z >= F(1, 2)
    return c1, c2, c3


for (x, y, z) in [('1.3', '-.064', '.8551'), ('1.4', '-.010' if control else '-.017', '.86317')]:
    c1, c2, c3 = c27(x, y, z)
    check('c27four (x,y,z)=(%s,%s,%s): T3(z) < y/h' % (x, y, z), c1)
    check('c27four (x,y,z)=(%s,%s,%s): (1+x/g)(1+xy) < 1.6 g h z^3' % (x, y, z), c2)
    check('c27four z >= 1/2 (T3 increasing on [1/2,1])', c3)

# --- e23bound.md:17-40 constants
check('e23bound 40/57 > .701754', F(40, 57) > F(701754, 10 ** 6))
check('e23bound early ball: (1+u)/(2u) at u=.93 equals 193/186', (1 + F(93, 100)) / (2 * F(93, 100)) == F(193, 186))
check('e23bound turn rule sqrt(1-.93^2) <= .3676', 1 - F(93, 100) ** 2 <= F(3676, 10000) ** 2)
check('c17baseline 833334/10^6 > 5/6', F(833334, 10 ** 6) > F(5, 6))

# --- a27angle ranges (a27angle.md) contained in our a27ang.py boxes
d_lo = F(10, 100) / sqhi(F(101, 100))
d_hi = F(14, 10) / sqlo(F(296, 100))
check('a27 second cosine for b2 in [.10,1.4]: [%.6f, %.6f] inside our [.09,.82]' % (d_lo, d_hi),
      d_lo >= F(9, 100) and d_hi <= F(82, 100))
d3_lo = F(-2, 100) / sqlo(F(10004, 10000))
d3_hi = F(13, 10) / sqlo(F(269, 100))
check('a27 third cosine for b3 in [-.02,1.30]: [%.6f, %.6f] inside our [-.021,.80]' % (d3_lo, d3_hi),
      d3_lo >= F(-21, 1000) and d3_hi <= F(80, 100))
# ball factor for b2 >= 1.4: r/d <= (1+u)/(2u) = (1 + sqrt74/7)/2 <= 1.12
check('a27 ball factor (1+sqrt74/7)/2 <= 1.12', (1 + sqhi(74) / 7) / 2 <= F(112, 100))

print('r10exact', 'control' if control else 'main', 'ALL PASS' if ok else 'SOME FAIL')
sys.exit(0 if ok != control else 1)
