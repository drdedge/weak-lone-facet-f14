"""Exact checks of the library and of the small closed-form facts used in the README.
    cd /tmp && python3 -IBS <dir>/check_lflib.py          (about 2 s; exit 0 iff all pass)

1. Angular envelope (Lemma 2.3, (2.5)): the bound on -e.q at depth d is C_{d+1}(-1):
   depth 2: 1/8, depth 3: 1/4, depth 4: (11+5 sqrt5)/64 < 1733/5000, depth 5: 27/64.
   lflib.C_hi encloses each from above within 1e-6.
2. Step 4 of the task: (11+5 sqrt5)/64 > 1/3 and 27/64 > 1/3 exactly, so the envelope with
   H >= 1/3 does NOT force the mark onto the long path when the short path has length 4 or 5.
3. Interval primitives: sqrt and cube-root enclosures bracket the truth.
4. Two integration rules for 12 int x^2 dA (Green and triangle fan) agree exactly on random
   rational convex polygons and on the clipped inner polygon of a 6+6 box.
5. C_hi is monotone in c and dominates C_k computed from the closed forms at c = 0, 1/2.
6. The fixed-point interval core encloses exact rational arithmetic.
7. The integer Chebyshev comparison behind C_hi equals the exact rational recurrence.
"""
import os, sys, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import lflib as L

fails = []


def check(cond, msg):
    print(('ok   ' if cond else 'FAIL ') + msg)
    if not cond:
        fails.append(msg)


# 1, 2 -------------------------------------------------------------------------------
check(L.C_hi(3, -1) >= Fr(1, 8) and L.C_hi(3, -1) - Fr(1, 8) < Fr(1, 10 ** 6), 'C_3(-1) = 1/8 enclosed')
check(L.C_hi(4, -1) >= Fr(1, 4) and L.C_hi(4, -1) - Fr(1, 4) < Fr(1, 10 ** 6), 'C_4(-1) = 1/4 enclosed')
s5lo, s5hi = L.sqrt_lo(5), L.sqrt_hi(5)
c5lo, c5hi = (11 + 5 * s5lo) / 64, (11 + 5 * s5hi) / 64
check(L.C_hi(5, -1) >= c5lo and L.C_hi(5, -1) - c5hi < Fr(1, 10 ** 6), 'C_5(-1) = (11+5 sqrt5)/64 enclosed')
# (11 + 5 sqrt5)/64 < 1733/5000  <=>  25000 sqrt5 < 55912  <=>  25000^2 * 5 < 55912^2
check(25000 ** 2 * 5 < 55912 ** 2, '(11+5 sqrt5)/64 < 1733/5000 (paper (2.5)), exact integers')
check(L.C_hi(6, -1) >= Fr(27, 64) and L.C_hi(6, -1) - Fr(27, 64) < Fr(1, 10 ** 6), 'C_6(-1) = (sqrt3/2)^6 = 27/64 enclosed')
# (11+5 sqrt5)/64 > 1/3 <=> 15 sqrt5 > 31 <=> 1125 > 961
check(15 ** 2 * 5 > 31 ** 2, 'depth-4 envelope (11+5 sqrt5)/64 > 1/3: H >= 1/3 alone allows the mark at depth 4')
check(Fr(27, 64) > Fr(1, 3), 'depth-5 envelope 27/64 > 1/3: H >= 1/3 alone allows the mark at depth 5')
check(L.C_hi(4, -1) < Fr(1, 3), 'depth <= 3 envelope < 1/3 (Corollary-3.2 style: mark has depth >= 4)')

# 3 ----------------------------------------------------------------------------------
rnd = random.Random(20261218)
ok = True
for _ in range(200):
    q = Fr(rnd.randint(1, 10 ** 9), rnd.randint(1, 10 ** 6))
    a, b = L.sqrt_lo(q), L.sqrt_hi(q)
    c, d = L.root_lo(q, 3), L.root_hi(q, 3)
    ok &= a * a <= q <= b * b and b - a <= Fr(2, 2 ** 64) * (1 + q) and c ** 3 <= q <= d ** 3
check(ok, 'sqrt and cube-root enclosures bracket 200 random rationals')

# 4 ----------------------------------------------------------------------------------
ok = True
for _ in range(50):
    pts = [(Fr(rnd.randint(-999, 999), rnd.randint(1, 97)), Fr(rnd.randint(-999, 999), rnd.randint(1, 97))) for _ in range(12)]
    P = L.hull(pts)
    if len(P) >= 3:
        for sg in (1, -1):
            C = L.clip_x(P, sg)
            if len(C) >= 3:
                ok &= L.mom_x2(C) == L.mom_x2_fan(C)
check(ok, 'Green and fan rules agree exactly on 50 random rational polygons (both halves)')
box = L.box_of_word('1010101010')
poly = L.inner_polygon_66(box, L.unit_dirs(96))
C = L.clip_x(poly, -1)
check(L.mom_x2(C) == L.mom_x2_fan(C), 'Green and fan rules agree on a 6+6 inner polygon (N_lo)')

# 5 ----------------------------------------------------------------------------------
import math
ok = True
prev = Fr(0)
for i in range(-64, 65):
    c = Fr(i, 64)
    v = L.C_hi(5, c)
    ok &= v >= prev
    prev = v
check(ok, 'C_hi(5, .) nondecreasing on a grid of [-1, 1]')
# closed forms: C_k(0) = cos^k(pi/(2k)), C_k(1/2) = cos^k(pi/(3k)); compare with floats (+1e-9 slack)
ok = True
for k in (5, 7):
    for c, th in ((0, math.pi / 2), (Fr(1, 2), math.pi / 3), (-1, math.pi)):
        ok &= float(L.C_hi(k, c)) >= math.cos(th / k) ** k - 1e-12
        ok &= float(L.C_hi(k, c)) <= math.cos(th / k) ** k + 1e-6
check(ok, 'C_hi(k, c) within [C_k, C_k + 1e-6] at c = -1, 0, 1/2 for k = 5, 7')

# 6 ----------------------------------------------------------------------------------
# the fixed-point interval core encloses the exact rational results
ok = True
for _ in range(300):
    def rq():
        return Fr(rnd.randint(-10 ** 6, 10 ** 6), rnd.randint(1, 10 ** 4))
    a0, a1 = sorted((rq(), rq())); b0, b1 = sorted((rq(), rq()))
    A, B = L.I(a0, a1), L.I(b0, b1)
    ok &= A.lo <= a0 and a1 <= A.hi and A.hi - A.lo - (a1 - a0) <= Fr(2, 2 ** 64)
    for x in (a0, a1):
        for y in (b0, b1):
            ok &= (A + B).lo <= x + y <= (A + B).hi and (A - B).lo <= x - y <= (A - B).hi
            ok &= (A * B).lo <= x * y <= (A * B).hi
            if not b0 <= 0 <= b1:
                ok &= (A / B).lo <= x / y <= (A / B).hi
    if a0 >= 0:
        S = L.isqrt_iv(A)
        ok &= S.lo ** 2 <= A.lo and A.hi <= S.hi ** 2
check(ok, 'fixed-point interval +, -, *, /, sqrt enclose the exact results on 300 random pairs')

# 7 ----------------------------------------------------------------------------------
# the integer Chebyshev test agrees with the exact rational recurrence lflib.cheb
ok = True
for _ in range(300):
    k = rnd.choice((3, 5, 7))
    m = rnd.randint(0, 2 ** 64)
    cd = rnd.randint(-2 ** 16, 2 ** 16 - 1)
    ok &= L._cheb_ge(k, m, cd) == (L.cheb(k, Fr(m, 2 ** 64)) >= Fr(cd, 2 ** 16))
check(ok, 'integer Chebyshev comparison equals the exact rational T_k on 300 random dyadics')

# 8 ----------------------------------------------------------------------------------
# G carries the paper's outer square: G(1) = 3/16 * 1 * 6^2 = 27/4, G(a) = 0 for a >= 2
check(L.G_hi(1) == Fr(27, 4) and L.G_hi(2) == 0 and L.G_hi(Fr(1, 2)) == Fr(3, 16) * Fr(9, 4) * 29 ** 2,
      'G_hi(1) = 27/4 and G_hi(1/2) = (3/16)(9/4)29^2: the outer square of Theorem 6.1 is present')

print('ALL OK' if not fails else f'{len(fails)} FAILED')
sys.exit(0 if not fails else 1)
