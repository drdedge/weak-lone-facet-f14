"""V11: the L3 low-length floor (h41mdomain.md:20-28, derivation h40lower.md:9-20).

Claim.  Let theta = arccot b be the total turn of the third pivot L3 (cot theta = b = B_3^L),
alpha = arctan(5/4) (B_2^L >= .8 means the second pivot's polar angle t satisfies 0 <= t <= alpha).
By the angular envelope (setup.tex, each step multiplies the radius by at most cos(step)),
    |L3| <= cos^2(t/2) cos(theta - t) <= cos^2(alpha/2) cos(theta - alpha)      (*)
when theta > 3 alpha/2 (log-derivative in t: tan(theta-t) - tan(t/2) > 0 for t < 2 theta/3).
With k = u^3/|L3|, u = cos(theta/3):
    k >= cos^3(theta/3) / (cos^2(alpha/2) cos(theta-alpha)) = 82 V(b)/((sqrt41 + 4)(5 + 4b)) =: f(b),
V = g u^3, g = sqrt(1+b^2)  [cos theta = b/g, sin theta = 1/g, cos alpha = 4/sqrt41, sin alpha = 5/sqrt41].
f increases with theta (log-derivative tan(theta-alpha) - tan(theta/3) > 0 iff theta > 3 alpha/2), so it
decreases in b, and on a b-interval with right end b1 the floor is f(b1).  theta > 3 alpha/2 holds when
b1 < cot(3 alpha/2).

Checks (exact, Fractions):
  1. cot(3 alpha/2) > .215 and 0 < 3 alpha/2 < pi/2, via tau = tan(alpha/2) = (sqrt41 - 4)/5.
  2. theta - alpha < pi/2 on the whole domain b >= -.14 (so cos(theta - alpha) > 0): cos(theta-alpha) =
     (4b+5)/(g sqrt41) > 0 iff b > -5/4.
  3. For each of the six intervals with right end b1 in {-80,-20,40,90,130,170}/1000 (and limit 200/215):
     K[idx] <= lower bound of f(b1) for the archive's idx in (9,8,6,4,3,1); also report the last such idx.
  4. Float evidence for (*) and the monotonicity: dense sweep of t in [0, alpha], theta in [3alpha/2, arccot(-.14)].
  Negative control (--neg): idx+1 must fail check 3 for each interval (pointwise), and b1 = .25 fails check 1's
  hypothesis (cot(3alpha/2) < .25).
usage: python3 -IB v11.py ZIP [--neg]
"""
import sys, math, re, os
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ang as A

IDX = (9, 8, 6, 4, 3, 1)
RIGHT = (-80, -20, 40, 90, 130, 170)


def main():
    zp = sys.argv[1]
    neg = '--neg' in sys.argv
    ar = A.Arch(zp)
    txt = ar.raw('h41mdomain.md').decode('utf8')
    lines = txt.splitlines()
    kl = [l for l in lines if l.strip().startswith('k ')][0]
    bl = [l for l in lines if l.strip().startswith('b ')][0]
    K = [int(x) for x in kl.split()[1:]]
    Bn = [int(x) for x in bl.split()[1:]]
    print('h41mdomain.md sha', ar.sha('h41mdomain.md')[:16], 'K', K, 'b nodes', Bn)
    assert K == [1000, 1001, 1002, 1004, 1006, 1009, 1013, 1018, 1025, 1035, 1050, 1070, 1095, 1125, 1165, 1215, 1285]
    assert tuple(Bn[1:7]) == RIGHT
    s41 = A.sqrt_iv(41, 120)
    # 1. tau = tan(alpha/2) = (sqrt41-4)/5 ;  tan(3x) = (3tau - tau^3)/(1 - 3tau^2)
    tl, th = (s41[0] - 4) / 5, (s41[1] - 4) / 5
    den_hi = 1 - 3 * tl * tl          # 1-3tau^2 decreasing in tau
    den_lo = 1 - 3 * th * th
    assert den_lo > 0, '3alpha/2 >= pi/2'
    num_hi = 3 * th - tl ** 3          # upper bound of 3tau - tau^3 (increasing for tau<1)
    num_lo = 3 * tl - th ** 3
    assert num_lo > 0
    tan_hi = num_hi / den_lo
    cot_lo = 1 / tan_hi
    print('check1 cot(3alpha/2) >=', float(cot_lo), '> .215:', cot_lo > Fr(215, 1000))
    assert cot_lo > Fr(215, 1000)
    # archive identity cot^2 = (41sqrt41-236)/(41sqrt41+236), float cross-check
    a = math.atan(1.25)
    print('  float cot(3a/2)', 1 / math.tan(1.5 * a), 'archive form', math.sqrt((41 * 41 ** .5 - 236) / (41 * 41 ** .5 + 236)))
    # 2.
    assert 4 * Fr(-14, 100) + 5 > 0
    print('check2 4b+5 > 0 at b=-.14: pass')
    # 3.
    ok = True
    for i, (b1m, idx) in enumerate(zip(RIGHT, IDX)):
        b1 = Fr(b1m, 1000)
        assert b1 <= Fr(215, 1000)
        u = A.u3_iv(b1).lo
        g = A.sqrt_iv(1 + b1 * b1, 120)[0]
        f_lo = 82 * g * u ** 3 / ((s41[1] + 4) * (5 + 4 * b1))
        last = max(o for o, v in enumerate(K) if Fr(v, 1000) <= f_lo)
        use = idx + 1 if neg else idx
        good = Fr(K[use], 1000) <= f_lo
        ok &= good
        print(f'check3 interval {i} [{Bn[i]},{b1m}]  f(b1) >= {float(f_lo):.9f}  idx {use} K={K[use]}  '
              f'{"ok" if good else "FAIL"}  last admissible idx {last}  (archive {idx}, equal: {last == idx})')
        if not neg:
            assert last == idx
    # 4. float evidence
    worst = 1e9
    th_hi = math.atan2(1, -0.14)
    for ti in range(201):
        t = a * ti / 200
        for si in range(201):
            th = 1.5 * a + (th_hi - 1.5 * a) * si / 200
            r = math.cos(t / 2) ** 2 * math.cos(th - t)
            rb = math.cos(a / 2) ** 2 * math.cos(th - a)
            worst = min(worst, rb - r)
    mono = all((math.cos(x / 3) ** 3 / math.cos(x - a)) <= (math.cos(y / 3) ** 3 / math.cos(y - a)) + 1e-15
               for x, y in zip([1.5 * a + j * 1e-3 for j in range(400)], [1.5 * a + (j + 1) * 1e-3 for j in range(400)]))
    print('check4 float: min over grid of bound - envelope', worst, '(>= 0 expected); ratio increasing in theta:', mono)
    assert worst >= -1e-15 and mono
    if neg:
        print('NEG check3 rejected' if not ok else 'NEG NOT rejected')
        assert not ok
        assert Fr(25, 100) > Fr(1) / (num_lo / den_hi), 'b1=.25 should violate the hypothesis'
        print('NEG b1=.25 > cot(3alpha/2): hypothesis fails as expected')
        print('PASS v11 --neg (control rejected)')
    else:
        assert ok
        print('PASS v11')


if __name__ == '__main__':
    main()
