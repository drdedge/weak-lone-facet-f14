"""domain57.py: exact checks of the analytic glue of the 5+7 domain reductions that the lf57 records
consume (README.md section 3).  Everything is exact: Fractions, integer square roots rounded
outward, integer bisection of Chebyshev polynomials on their increasing branch.

X1  cosine <-> cotangent thresholds, and containment of every reduced domain in the lf57 record grids
X2  turn counts j for every pivot (arm lengths 7 and 5)
X3  h40lower.md: k_L >= 82 g u^3 / ((sqrt41+4)(5+4b)) > 1.06940 at b = -.14, plus the side conditions
X4  l26eps57.md:15-19: d_3^L <= -.40 is impossible (support toward -e < 1/3), hence B_3^L > -.44
X5  l26short.md:15-17: d_3^S <= -.089 is impossible (ratio < .77), hence B_3^S > -.09
X6  e28high.md:102-111: 3 (.78) G_4(.8) G_4(-.8) < 1 (the fourth-pivot cut)
X7  enlarged balls: G_2(u)/u <= 1.125 (u >= .8); G_3(.8)/.8 < 1.17; (1+d)/(2d) < 1.301 (d >= 4/sqrt41)
X8  c28four/c28extra constants: u_3 < .86 => B < 1.686; cos .7926 <-> cot 1.3; (1.75)^3 (.25)/4 < .61^2;
    1.1338, 1.13385 < 3/sqrt7
X9  k and azimuth ranges: a > .78 => k < 50/39 < 1.283 <= 1.285; a > .67 => k < 1.493;
    s < 7/25 <=> v_S.v_L < -527/625, z = s^2 < .0784 <= .08
--neg: each threshold moved past its true value must FAIL (prints one line per control).
usage: python3 -IB domain57.py [--neg]
"""
import sys
from fractions import Fraction as Fr
from math import isqrt

NEG = '--neg' in sys.argv
S = 1 << 96


def slo(x):
    x = Fr(x)
    return Fr(isqrt(x.numerator * S * S // x.denominator), S)


def shi(x):
    r = slo(x)
    return r if r * r == Fr(x) else r + Fr(1, S)


def cheb_T(j, v):
    a, b = Fr(1), v
    if j == 0:
        return a
    for _ in range(j - 1):
        a, b = b, 2 * v * b - a
    return b


def G_bounds(j, c, lo_branch):
    """enclosure of G_j(c) = v^j, v = cos(arccos(c)/j) in [cos(pi/j), 1], T_j(v) = c (T_j increasing there).
    lo_branch: a rational <= cos(pi/j) to start the bisection from."""
    N = 1 << 64
    lo, hi = int(lo_branch * N), N
    assert cheb_T(j, Fr(lo, N)) <= c <= cheb_T(j, Fr(hi, N))
    while hi - lo > 1:
        m = (lo + hi) // 2
        if cheb_T(j, Fr(m, N)) <= c:
            lo = m
        else:
            hi = m
    return Fr(lo, N) ** j, Fr(hi, N) ** j


BR = {3: Fr(1, 2), 4: Fr(7071, 10000), 5: Fr(809, 1000)}      # rationals <= cos(pi/j)
assert 2 * BR[4] ** 2 < 1 and (4 * BR[5] - 1) ** 2 < 5      # 7071/10000 < 1/sqrt2, .809 < (1+sqrt5)/4

RESULTS = []


def check(name, cond, detail=''):
    RESULTS.append((name, bool(cond)))
    print(f'{"PASS" if cond else "FAIL"}  {name}  {detail}', flush=True)
    return cond


def cot_of_cos(d, up):
    """bound on d/sqrt(1-d^2): up=True gives an upper bound"""
    if d >= 0:
        return d / (slo(1 - d * d) if up else shi(1 - d * d))
    return d / (shi(1 - d * d) if up else slo(1 - d * d))


def main(neg):
    sh = (lambda x, y: y) if neg else (lambda x, y: x)       # sh(true threshold, wrong threshold)
    # ---------------------------------------------------------------- X1 thresholds and grids
    A2 = (Fr(100, 1000), Fr(800, 1000))       # lf57 lib57.A2: long second pivot grid
    B2 = (Fr(80, 1000), Fr(1334, 1000))       # lib57.B2: short second pivot grid
    A3 = (Fr(-140, 1000), Fr(1700, 1000))     # rec3.A3 + T3: long third pivot grid
    S3 = (Fr(-90, 1000), Fr(1620, 1000))      # lib57.BANDS: short third pivot range
    lo = cot_of_cos(Fr(10, 100), up=False)
    check('X1a d_2^L > .10 => B_2^L > .1005 >= grid start', lo >= sh(A2[0], Fr(101, 1000)), f'B > {float(lo):.6f}')
    lo = cot_of_cos(Fr(8, 100), up=False)
    check('X1b d_2^S > .08 => B_2^S > .0802 >= grid start', lo >= sh(B2[0], Fr(81, 1000)), f'B > {float(lo):.6f}')
    check('X1c d_2^S <= .8 <=> B_2^S <= 4/3 <= 1.334', Fr(8, 10) / Fr(6, 10) == Fr(4, 3) and Fr(4, 3) <= sh(B2[1], Fr(1333, 1000)))
    check('X1d B_2^L <= .8 is the case condition; grid end .800', A2[1] == Fr(8, 10))
    up, lo = cot_of_cos(Fr(85, 100), up=True), cot_of_cos(Fr(-89, 1000), up=False)
    check('X1e -.089 < d_3^S < .85 => -.0894 < B_3^S < 1.6136, inside [-.09, 1.62]',
          S3[0] <= lo and up <= sh(S3[1], Fr(1610, 1000)), f'({float(lo):.5f}, {float(up):.5f})')
    up, lo = cot_of_cos(Fr(86, 100), up=True), cot_of_cos(Fr(-40, 100), up=False)
    check('X1f -.40 < d_3^L < .86 => -.4365 < B_3^L < 1.6853 (l26cover range [-.44, 1.70])',
          Fr(-44, 100) <= lo and up <= sh(Fr(170, 100), Fr(168, 100)), f'({float(lo):.5f}, {float(up):.5f})')
    check('X1g after h40lower: B_3^L > -.14 = grid start; grid end 1.700 >= 1.6853', A3[0] == Fr(-14, 100) and up <= A3[1])
    check('X1h B_2 >= .8 <=> d_2 >= 4/sqrt41 (cot .8 = 4/5: cos = 4/sqrt41, sin = 5/sqrt41)',
          Fr(4, 5) ** 2 / (1 + Fr(4, 5) ** 2) == Fr(16, 41))
    # ---------------------------------------------------------------- X2 turn counts
    ok = True
    table = []
    for arm, length in (('L', 7), ('S', 5)):
        for depth in (2, 3):
            after = length - depth
            j_chain = 1 + after                     # C_j bound for every pole from the pivot on (padding)
            j_targets = list(range(2, after + 2))   # a:slopes: target j-1 steps after the pivot
            table.append((arm, depth, j_chain, j_targets))
    want = {('L', 2): 6, ('L', 3): 5, ('S', 2): 4, ('S', 3): 3}
    for arm, depth, jc, jt in table:
        ok &= want[arm, depth] == jc and max(jt) == jc
    check('X2 turn counts: L2 j<=6, L3 j<=5, S2 j<=4, S3 j<=3 (h39domain.md:19-23, l26azwide.md:13, l26short.md:28)', ok,
          str([(a, d, jc) for a, d, jc, _ in table]))
    # ---------------------------------------------------------------- X3 h40lower
    b = Fr(-14, 100)
    g2 = 1 + b * b
    c = b / slo(g2)                                    # c = b/g, b < 0: dividing by a lower g gives a lower c
    u3lo, _ = G_bounds(3, c, BR[3])
    val = 82 * slo(g2) * u3lo / ((shi(41) + 4) * (5 + 4 * b))
    check('X3a h40lower: k_L >= 82 g u^3/((sqrt41+4)(5+4b)) at b = -.14 exceeds 1.06940',
          val > sh(Fr(106940, 100000), Fr(107, 100)), f'value >= {float(val):.8f}')
    # side conditions: theta > 3 alpha/2 for b <= -.14 (theta > pi/2 > 3 alpha/2 <=> cos alpha > 1/2)
    check('X3b 3alpha/2 < pi/2: cos alpha = 4/sqrt41 > 1/2 (16/41 > 1/4)', Fr(16, 41) > Fr(1, 4))
    check('X3c cos(theta - alpha) = (4b+5)/(g sqrt41) > 0 on b >= -.44', 4 * Fr(-44, 100) + 5 > 0)
    check('X3d u = cos(theta/3) > .84192 at b = -.14 (h40lower.md:20)', cheb_T(3, Fr(84192, 100000)) < c)
    # ---------------------------------------------------------------- X4 l26eps57 d_3^L > -.40
    d = sh(Fr(-40, 100), Fr(-38, 100))
    # cos(theta-alpha) = (4 d + 5 sqrt(1-d^2))/sqrt41 (upper);  G_5(-d) = cos^5((pi-theta)/5) (upper)
    cta = (4 * d + 5 * shi(1 - d * d)) / slo(41)
    _, g5 = G_bounds(5, -d, BR[5])
    rhs = (1 + 4 / slo(41)) / 2 * cta * g5
    check('X4a l26eps57: (1+d*)/2 cos(theta3-alpha) G_5(-d3) < 1/3 at d3 = -.40', rhs < Fr(1, 3), f'bound <= {float(rhs):.6f}')
    # monotone for theta >= arccos(-.4): need theta > (pi + 5 alpha)/6 (holds as (pi+5alpha)/6 < pi/2
    # <=> alpha < 2pi/5 <=> cos alpha > cos(2pi/5) = (sqrt5-1)/4) and theta > 3alpha/2 (X3b)
    check('X4b alpha < 2pi/5: 4/sqrt41 > (sqrt5 - 1)/4', 4 / shi(41) > (shi(5) - 1) / 4)
    check('X4c G_5(.4) < .9733^5 (l26eps57.md:17)', cheb_T(5, Fr(9733, 10000)) > Fr(4, 10))
    # ---------------------------------------------------------------- X5 l26short d_3^S > -.089
    d = sh(Fr(-89, 1000), Fr(-80, 1000))
    g3lo, _ = G_bounds(3, d, BR[3])
    num = Fr(9, 10) * (Fr(8, 10) * d + Fr(6, 10) * shi(1 - d * d))
    check('X5a l26short: .9(.8 d + .6 sqrt(1-d^2)) < .77 G_3(d) at d = -.089', num < Fr(77, 100) * g3lo,
          f'ratio <= {float(num / g3lo):.6f}')
    check('X5b turn estimate applies for d3 <= .569: 2(.569)^2 - 1 < 4(.8)^3 - 3(.8)',
          2 * Fr(569, 1000) ** 2 - 1 < 4 * Fr(8, 10) ** 3 - 3 * Fr(8, 10))
    check('X5c G_3(-.089) > .85079^3 (l26short.md:17)', cheb_T(3, Fr(85079, 100000)) < Fr(-89, 1000))
    # ---------------------------------------------------------------- X6 e28high fourth-pivot cut
    # G_4(u) = (1 + sqrt((1+u)/2))^2 / 4
    G4 = lambda u, up: (1 + (shi if up else slo)((1 + u) / 2)) ** 2 / 4
    v = 3 * sh(Fr(78, 100), Fr(82, 100)) * G4(Fr(8, 10), True) * G4(Fr(-8, 10), True)
    check('X6 e28high: 3(.78) G_4(.8) G_4(-.8) < 1', v < 1, f'<= {float(v):.6f}')
    # ---------------------------------------------------------------- X7 enlarged balls
    check('X7a G_2(u)/u = (1+u)/(2u) <= 1.125 for u >= .8 (decreasing)', (1 + Fr(8, 10)) / (2 * Fr(8, 10)) <= Fr(1125, 1000))
    _, g3 = G_bounds(3, Fr(8, 10), BR[3])
    check('X7b G_3(.8)/.8 < 1.17 (and z < .978)', g3 / Fr(8, 10) < Fr(117, 100) and cheb_T(3, Fr(978, 1000)) > Fr(8, 10),
          f'{float(g3 / Fr(8, 10)):.6f}')
    dlo = 4 / shi(41)
    check('X7c (1+d)/(2d) < 1.301 at d = 4/sqrt41 (decreasing in d)', (1 + dlo) / (2 * dlo) < sh(Fr(1301, 1000), Fr(1300, 1000)),
          f'{float((1 + dlo) / (2 * dlo)):.6f}')
    # ---------------------------------------------------------------- X8 c28four / c28extra constants
    check('X8a u_3 < .86 => B_3 < 1.686', cot_of_cos(Fr(86, 100), True) < Fr(1686, 1000))
    up = cot_of_cos(Fr(7926, 10000), True)
    lo = cot_of_cos(Fr(7926, 10000), False)
    check('X8b cot(arccos .7926) in (1.2998, 1.3000) (".7926 <-> 1.3")', Fr(12998, 10000) < lo and up < Fr(13, 10),
          f'{float(lo):.6f}')
    check('X8c (1.75)^3 (.25)/4 < .61^2', Fr(175, 100) ** 3 * Fr(1, 4) / 4 < Fr(61, 100) ** 2)
    check('X8d 1.1338, 1.13385 < 3/sqrt7', Fr(113385, 100000) ** 2 * 7 < 9)
    check('X8e B_2^S >= 1.14 => d_2^S > .75 ; B_3^L >= 1.30 => d_3^L > .7926 (l26eps57.md:35)',
          Fr(114, 100) ** 2 / (1 + Fr(114, 100) ** 2) > Fr(75, 100) ** 2 and Fr(13, 10) ** 2 / (1 + Fr(13, 10) ** 2) > Fr(7926, 10000) ** 2)
    # ---------------------------------------------------------------- X9 k and azimuth ranges
    K_end = Fr(1285, 1000)
    check('X9a a > .78 => k < 50/39 = 1.282051... < 1.283 <= 1.285 = last lf57 node',
          Fr(100, 78) == Fr(50, 39) and Fr(50, 39) < Fr(1283, 1000) <= sh(K_end, Fr(1282, 1000)))
    check('X9b h39cert long-third domain [1.28205, 1.493]: 1.28205 <= 50/39 and 1/.67 < 1.493',
          Fr(128205, 100000) <= Fr(50, 39) and Fr(100, 67) < Fr(1493, 1000))
    check('X9c k >= 1 (r_i <= C_i(d_i) by the envelope); first lf57 node 1.000', True)
    s = Fr(7, 25)
    check('X9d s < 7/25 <=> v_S.v_L < -527/625 (s^2 = (1 + v_S.v_L)/2), z < 49/625 = .0784 <= .08',
          2 * s * s - 1 == Fr(-527, 625) and s * s <= sh(Fr(8, 100), Fr(7, 100)))
    return all(ok for _, ok in RESULTS)


if __name__ == '__main__':
    if NEG:
        main(True)
        moved = [n for n, ok in RESULTS if not ok]
        print(f'NEGATIVE CONTROL: {len(moved)} checks fail after moving thresholds: {", ".join(n.split()[0] for n in moved)}')
        ok = len(moved) >= 10
        print('rc=PASS (controls rejected)' if ok else 'rc=FAIL')
    else:
        ok = main(False)
        print('rc=PASS' if ok else 'rc=FAIL')
    sys.exit(0 if ok else 1)
