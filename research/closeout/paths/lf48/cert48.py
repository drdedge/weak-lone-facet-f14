"""cert48: exact replay of the opposite-row guard certificates that the 4+8 records use.

Re-typed by hand from the archive's text (read only as a specification):
  G1  tmp/a43guard.py  main(): fixed opposite rows L (j=3), S[1:] (j=5), R7 (j=6), R8 (j=7),
      plus the two front conditions; check() = Chebyshev tangent of T_j at a rational
      w = cos(theta/j), quartic in the Moebius parameter, bisection in b.
  G2  tmp/a49joint.py  guardproof(): the four wall rows (u, 7.44 - 3u), j = 7, b in [.1, h].
  G3  tmp/a49other.py  (z45support PAIRS on BLIST): the alternative r >= 3 records, j = 7.
  G4  tmp/a50guard.py  main(): the S3 front and leaf conditions.
Helpers sq (a37angular: 10^-27 sqrt enclosure), U (a43family), lo/hi (a50pos), cube (h40mreview).
Floats only choose w (rounded to 10^-9); every inequality is exact (Fractions).

Usage (from /tmp): python3 -IB cert48.py [--neg]
--neg: G1, G2 rows lowered 3%; G3 heights raised 3%; G4 front constant 16/9 shrunk 3%. Each must fail.
"""
import sys
from fractions import Fraction as F
from math import cos, acos, isqrt
from itertools import pairwise

G = 10 ** 6
beta = F(3, 5)
d = beta * beta
NEG = '--neg' in sys.argv


def sq(x):
    assert x >= 0
    g = 10 ** 27
    m = isqrt(x.numerator * g * g // x.denominator)
    return F(m, g), F(m + 1, g)


def U(b):
    h, H = sq(1 + b * b)
    return h - b, H - b


def scale(rows):
    return [(a * 97 // 100, b) for a, b in rows] if NEG else rows


L = scale([(2030000, 470000)])
S = scale([(1690000, 500000), (1930000, 210000)])
R7 = scale([(1750000, 300000), (2150000, -70000), (3130000, -570000), (8750000, -3200000)])
R8 = scale([(1670000, 340000), (1770000, 140000), (2010000, -100000), (2460000, -400000),
            (3540000, -1000000), (7440000, -3000000), (17440000, -8000000)])


def vertices(rows, T0):
    t = [F(0)]
    for (a, b), (p, q) in pairwise(rows):
        assert b > q
        t.append(F(p - a, b - q))
    t.append(T0)
    assert all(x < y for x, y in pairwise(t))
    for x in t:
        yield x, min((a + b * x) / G for a, b in rows)


def mul(x, y):
    v = [0] * (len(x) + len(y) - 1)
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            v[i + j] += a * b
    return v


class Fail(Exception):
    pass


def check(t, h, j, a, b, depth=0):
    x = -t + F(4, 25) * h * (1 if j > 3 else -1)
    z = F(1, 20)
    m = sq(x * x * (1 + d * z) + h * h)[1]
    y = (a + b) / 2
    p = (x * (y + beta * z) - h * sq(1 - z)[1]) / sq(1 + y * y)[1]
    w = F(round(10 ** 9 * cos(acos(max(-1, min(1, float(p / m)))) / j)), 10 ** 9)
    assert 0 < w < 1
    v, r = F(), F(1)
    for _ in range(j - 1):
        v, r = r, 2 * w * r - v
        assert r > 0                       # U_i(w) > 0 up to i = j-1, so 0 < theta < pi
    g = w * r - v
    assert -1 < g < 1
    B = w ** (j - 1) / r
    A = w ** j - B * g
    assert A > 0 and B > 0
    u = [U(b)[0], U(a)[1]]
    unit = [1, 1]
    uu = mul(u, u)
    oo = mul(unit, unit)
    uo = mul(u, unit)
    P = [s + q for s, q in zip(oo, uu)]
    margins = []
    for zz in (F(0), F(1, 10)):
        D0 = (m * m + h * h + x * x * (1 + d * zz)) / (2 * m)
        proj = [x * (a1 - a2) + 2 * a3 * (x * beta * zz - h * sq(1 - zz)[0]) for a1, a2, a3 in zip(oo, uu, uo)]
        R = [A * D0 * pp + B * q for pp, q in zip(P, proj)]
        margins.extend((rr - s) / rr for rr, s in zip(mul(P, P), mul(R, oo)))
    if min(margins) > 0:           # strict: every quartic coefficient positive
        return 1, min(margins)
    if depth >= 20:
        raise Fail((j, t, h, a, b))
    e, f = check(t, h, j, a, y, depth + 1)
    gg, hh = check(t, h, j, y, b, depth + 1)
    return e + gg, min(f, hh)


def g1():
    out = []
    for rows, sign in [(L, 1), (S[:1], -1)]:
        for t, h in vertices(rows, F('2.32')):
            x = -t - F('.16') * sign * h
            ok = x < 1 and 4 * x + h * h + F('.036') * x * x < 4
            out.append(('front', sign, str(t), str(h), ok))
            if not ok:
                raise Fail(('front', sign, t, h))
    for j, rows, limit in [(3, L, '2.32'), (5, S[1:], '2.32'), (6, R7, '2.25'), (7, R8, '2.03')]:
        l, r = (F(), F('1.334')) if j == 3 else (F('.1'), F('.895'))
        for t, h in vertices(rows, F(limit)):
            count, m = check(t, h, j, l, r)
            out.append((j, str(t), str(h), count, float(m)))
    return out


def g2():
    walls = {2060: 600, 2095: 500, 2145: 400, 2200: 300}
    out = []
    for u, h in walls.items():
        hh = F(7440 - 3 * u, 1000) * (F(97, 100) if NEG else 1)
        count, m = check(F(u, 1000), hh, 7, F(1, 10), F(h, 1000))
        out.append(('wall', u, h, count, float(m)))
    return out


def g3():
    PAIRS = [(2250, 1580), (2190, 1370), (2130, 1330), (2090, 1220), (2060, 1200), (2040, 1190), (2030, 1200)]
    BLIST = [100, 200, 300, 400, 500, 600, 700, 750, 800, 850, 895]
    out = []
    for i, (a, b) in enumerate(pairwise(BLIST)):
        t, h = PAIRS[min(i, 6)]
        hh = F(h, 1000) * (F(103, 100) if NEG else 1)
        n, m = check(F(t, 1000), hh, 7, F(a, 1000), F(b, 1000))
        out.append(('alt', a, b, t, h, n, float(m)))
    return out


# a50guard (with a50pos lo/hi = 10^-20 sqrt enclosure and h40mreview cube)
M20 = 10 ** 20


def lo20(x):
    return F(isqrt(x * M20 ** 2 // 1), M20)


def hi20(x):
    return lo20(x) + F(1, M20)


def cube(b):
    M = M20

    def below(p):
        v = (4 * p * p - 3 * M * M) * p
        if b >= 0:
            return v <= 0 or v * v * (1 + b * b) <= b * b * M ** 6
        return v < 0 and v * v * (1 + b * b) >= b * b * M ** 6
    l = 4 * M // 5
    h = M
    assert below(l) and not below(h)
    while h - l > 1:
        m = (l + h) // 2
        if below(m):
            l = m
        else:
            h = m
    return F(l, M), F(h, M)


def g4():
    C = F(16, 9) * (F(97, 100) if NEG else 1)

    def front(t, H, s):
        x = -t - F(4, 25) * H * s
        if not (x < C and (C - x) ** 2 > x * x * F(259, 250) + H * H):
            raise Fail(('a50 front', t, H, s))

    def leaf(t, h, a, b):
        x = -t - F(4, 25) * h
        m = hi20(x * x * F(259, 250) + h * h)
        reach = cube(b)[1] ** 3
        proj = max(x * u + (-h * lo20(1 - z) + x * F(3, 5) * z) * lo20(1 - u * u) for z in (0, F(1, 10))
                   for u in (a / hi20(1 + a * a), a / lo20(1 + a * a), b / hi20(1 + b * b), b / lo20(1 + b * b)))
        return reach * (m + proj) / 2
    out = []
    for t in (F(), F(58, 25)):
        h = F('2.03') + F('.47') * t
        front(t, h, 1)
        front(t, F('1.50') + t / 2, -1)
        bound = max(leaf(t, h, F(a, 100), F(a + 1, 100)) for a in range(-8, 134))
        if NEG:
            bound = bound * F(103, 100)
        if not bound < 1:
            raise Fail(('a50 leaf', t, float(bound)))
        out.append(('a50', str(t), str(h), 142, float(bound)))
    return out


def main():
    res = {}
    for name, fn in [('G1 a43guard', g1), ('G2 a49joint walls', g2), ('G3 a49other', g3), ('G4 a50guard', g4)]:
        try:
            rows = fn()
            res[name] = 'pass'
            for r in rows:
                print(name, *r, flush=True)
        except (Fail, AssertionError) as e:
            res[name] = 'FAIL ' + repr(e)[:200]
        print(name, res[name], flush=True)
    print('neg' if NEG else 'pos', res)


if __name__ == '__main__':
    main()
