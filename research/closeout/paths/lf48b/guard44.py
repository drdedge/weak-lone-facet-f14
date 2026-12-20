"""guard44: our exact replay of the L3-S2 opposite-side guards h44guard and h44guard2.

Re-typed by hand from tmp/h44guard.py and tmp/h44guard2.py (read as text only; nothing from the
archive is imported, executed or compiled).  Standard library only, all checks in Fractions.

  P1 (h44guard)  front(); check(4, S[1:], 2.32); check(5, R7, 2.25); check(6, R8, 2.03)
                 support <= size(r) * |X| * G_j(max cos / |X|) with Q = 10^11 roots and a
                 Chebyshev bisection for G_j(x) = cos^j(arccos(x)/j); every vertex (t, h) of the
                 row envelope is split in (b, z) until the bound is < 1 (strict).
  P2 (h44guard2) the same rows in cosine coordinates u in [-.051, .741], 2^-38 roots, amplitude by
                 the cubic (4v - u)^3 = 27 v, admissibility by the Chebyshev recurrence.
  The L3 R8 envelope runs to time 2.03 (T = 203).

Strictness.  P1 accepts a box only if the bound is < 1.  P2's admissible() ends with a weak
k*m >= min(p, m) as in the archive; --strict re-runs P2 with k*m > min(p, m) as well.

usage: guard44.py [--strict] [--neg NAME]
  NAME in rows (all R8 rows raised by .05), T (R8 envelope to 2.10 instead of 2.03),
          front (front constant 8/5 -> 3/2), S (the S[1:] row raised by .05): each must FAIL.
"""
import sys, json, time
from fractions import Fraction as F
from functools import lru_cache
from itertools import pairwise
from math import isqrt

ARGS = sys.argv[1:]
STRICT = '--strict' in ARGS
NEGN = ARGS[ARGS.index('--neg') + 1] if '--neg' in ARGS else None

L = [(1840000, 500000)]
S = [(1690000, 500000), (1900000, 250000)]
R7 = [(1690000, 320000), (2150000, -70000), (3130000, -570000), (8750000, -3200000)]
R8 = [(1550000, 360000), (1660000, 140000), (1910000, -100000), (2430000, -400000), (3540000, -1000000),
      (7440000, -3000000), (17440000, -8000000)]
T8 = 203
FRONT = F(8, 5)
if NEGN == 'rows':
    R8 = [(a + 50000, b) for a, b in R8]          # every R8 row raised by .05 (breakpoints kept)
elif NEGN == 'T':
    T8 = 210
elif NEGN == 'front':
    FRONT = F(3, 2)
elif NEGN == 'S':
    S = [S[0], (S[1][0] + 50000, S[1][1])]
elif NEGN is not None:
    raise SystemExit('unknown control')


class Fail(Exception):
    pass


def need(c, what):
    if not c:
        raise Fail(what)


# ------------------------------------------------------------------ P1: h44guard

Q = 10 ** 11


@lru_cache(4096)
def rt(x):
    """floor and ceiling of sqrt(x) on the grid 1/Q"""
    v = isqrt(x.numerator * Q * Q // x.denominator)
    assert v * v <= x * Q * Q < (v + 1) ** 2
    return F(v, Q), F(v + 1, Q)


def cheb(j, y):           # Q^j * T_j(y / Q), integer y
    if j == 3:
        return y * (4 * y * y - 3 * Q * Q)
    if j == 4:
        return 8 * y ** 4 - 8 * y * y * Q ** 2 + Q ** 4
    if j == 5:
        return y * (16 * y ** 4 - 20 * y * y * Q ** 2 + 5 * Q ** 4)
    if j == 6:
        return 32 * y ** 6 - 48 * y ** 4 * Q ** 2 + 18 * y * y * Q ** 4 - Q ** 6
    raise ValueError(j)


START = {3: Q // 2, 4: 70710700000, 5: 80901700000, 6: 86602600000}


def G(j, x, upper):
    """upper (or, for j = 3, lower) bound of cos^j(arccos(x)/j); x clamped to [-1, 1].
    The start l lies at or beyond cos(pi/j), where T_j is increasing, and cos(arccos(x)/j) >= cos(pi/j)."""
    x = min(F(1), max(F(-1), F(x)))
    lo = START[j]
    if j == 4:
        assert 2 * lo * lo > Q * Q                                  # lo > cos(pi/4)
    if j == 5:
        assert 4 * lo > Q and (4 * lo - Q) ** 2 > 5 * Q * Q         # lo > (1 + sqrt 5)/4 = cos(pi/5)
    if j == 6:
        assert 4 * lo * lo > 3 * Q * Q                              # lo > cos(pi/6)
    if j == 3:
        assert 2 * lo == Q                                          # lo = cos(pi/3)
    assert upper or j == 3
    hi = Q
    while hi - lo > 1:
        m = (lo + hi) // 2
        if cheb(j, m) * x.denominator <= x.numerator * Q ** j:
            lo = m
        else:
            hi = m
    p = hi if upper else lo
    v = cheb(j, p) * x.denominator - x.numerator * Q ** j
    assert v >= 0 if upper else v <= 0
    return F(p, Q) ** j


@lru_cache(8192)
def size(a, upper):
    v = rt(1 + a * a)[1 if (a < 0) == upper else 0]
    return G(3, a / v, upper)


def support(j, x, h, l, r, z, Z):
    norm = rt(h * h + x * x * (1 + F(9, 25) * Z))[1]
    best = None
    for t in (z, Z):
        a = F(3, 5) * x * t - h * rt(1 - t)[0]
        assert a < 0
        for v in (l, r):
            y = x * v + a
            c = y / rt(1 + v * v)[1 if y < 0 else 0]
            best = c if best is None else max(best, c)
    return size(r, True) * norm * G(j, best / norm, True)


def cover(j, x, h, l, r, z, Z, d=0):
    q = support(j, x, h, l, r, z, Z)
    if q < 1:                                   # strict
        return 1, 1 - q
    need(d < 50, ('P1 depth', j, float(x), float(h), float(l), float(r), float(z), float(Z)))
    if r - l > 2 * (Z - z):
        m = (l + r) / 2
        A, B = (l, m, z, Z), (m, r, z, Z)
    else:
        m = (z + Z) / 2
        A, B = (l, r, z, m), (l, r, m, Z)
    u, v = cover(j, x, h, *A, d + 1)
    w, y = cover(j, x, h, *B, d + 1)
    return u + w, min(v, y)


def envelope(rows, T):
    lines = [(F(a, 10 ** 6), F(b, 10 ** 6)) for a, b in rows]
    assert all(b > q for (a, b), (p, q) in pairwise(lines))
    mesh = [F(0)] + [(c - a) / (b - d) for (a, b), (c, d) in pairwise(lines)] + [F(T, 100)]
    assert all(x < y for x, y in pairwise(mesh))
    for k, t in enumerate(mesh):
        h = min(a + b * t for a, b in lines)
        assert h > 0 and all(a + b * t == h for a, b in lines[max(0, k - 1):k + 1])
        yield t, h


def p1_check(j, rows, T):
    total, low = 0, F(1)
    for t, h in envelope(rows, T):
        n, e = cover(j, -t + F(4, 25) * h, h, F(-51, 1000), F(1101, 1000), F(0), F(1, 10))
        total += n
        low = min(low, e)
    return dict(j=j, T=T, boxes=total, margin=float(low), margin_e12=low * 10 ** 12 // 1)


def p1_front():
    for t in (F(0), F(232, 100)):
        h = F(184, 100) + t / 2
        x = -t - F(4, 25) * h
        need(0 < h < F(203, 100) + F(47, 100) * t, 'P1 front h')
        need(x < 0 and (FRONT - x) ** 2 > h * h + x * x * F(259, 250), 'P1 front ball')
    for i in range(-51, 1101):
        a, b = F(i, 1000), F(i + 1, 1000)
        gm = rt(1 + min(a * a, b * b))[0]
        need(F(4, 5) * gm * size(a, False) + rt(F(9, 10))[0] / 10 > rt(max(0, b) ** 2 + F(1, 10))[1], ('P1 front cell', i))
    need(F(4, 25) * F(169, 100) * rt(F(259, 250))[1] + F(285, 1000) < 1, 'P1 front const')
    need(F(2, 3) ** 2 > F(9, 250), 'P1 2/3')


# ------------------------------------------------------------------ P2: h44guard2

V = 2 ** 38
LO, HI = F(-51, 1000), F(741, 1000)


def root(a):
    n = isqrt(a.numerator * V * V // a.denominator)
    assert n * n <= a * V * V < (n + 1) ** 2
    return F(n, V)


def up(a):
    return root(a) + F(1, V)


@lru_cache(2048)
def amplitude(u):
    """bracket of the root v in [1/2, 1] of (4v - u)^3 = 27 v"""
    assert LO <= u <= HI

    def f(v):
        return (4 * v - u) ** 3 - 27 * v
    a, b = V // 2, V
    assert f(F(a, V)) < 0 < f(F(1))
    while a + 1 < b:
        m = (a + b) // 2
        if (4 * m * u.denominator - u.numerator * V) ** 3 > 27 * m * V * V * u.denominator ** 3:
            b = m
        else:
            a = m
    return F(a, V), F(b, V)


def admissible(j, ratio, p, m):
    assert ratio > 0 and -m <= p
    if ratio < 1:
        return True
    a, b = 0, V
    while a + 1 < b:
        w = (a + b) // 2
        if w ** j * ratio.numerator < V ** j * ratio.denominator:
            a = w
        else:
            b = w
    x = F(a, V)
    if j == 4 and 2 * x * x <= 1:
        return False
    if j == 5 and (x <= F(1, 4) or (4 * x - 1) ** 2 <= 5):
        return False
    if j == 6 and 4 * x * x <= 3:
        return False
    h, k = 1, x
    for _ in range(j - 1):
        h, k = k, 2 * x * k - h
    return k * m > min(p, m) if STRICT else k * m >= min(p, m)


def p2_count(j, t, h):
    x = -t + F(4, 25) * h

    def dot(u, z):
        d = F(3, 5) * x * z - h * root(1 - z)
        assert d < 0
        return x * u + d * root(1 - u * u)
    stack = [(LO, HI, F(0), F(1, 10))]
    n = 0
    while stack:
        l, r, z, Z = stack.pop()
        m = up(x * x * (1 + F(9, 25) * Z) + h * h)
        p = max(dot(u, s) for u in (l, r) for s in (z, Z))
        ratio = amplitude(r)[1] * m
        if admissible(j, ratio, p, m):
            n += 1
            continue
        need(r - l + Z - z > F(1, 2 ** 35), ('P2 depth', j, float(t), float(h), float(l), float(r)))
        if r - l > 3 * (Z - z) / 2:
            w = (l + r) / 2
            stack.extend([(l, w, z, Z), (w, r, z, Z)])
        else:
            w = (z + Z) / 2
            stack.extend([(l, r, z, w), (l, r, w, Z)])
    return n


def p2_faces(rows, j, T):
    return sum(p2_count(j, t, h) for t, h in envelope(rows, T))


def p2_run():
    assert L == [(1840000, 500000)] and S[0] == (1690000, 500000)
    for t in (F(0), F(58, 25)):
        y = F(46, 25) + t / 2
        x = -t - F(4, 25) * y
        need(y < F(203, 100) + F(47, 100) * t, 'P2 front h')
        need((FRONT - x) ** 2 > y * y + F(259, 250) * x * x, 'P2 front ball')
    b = F(1101, 1000)
    need(b * b < (1 + b * b) * HI * HI, 'P2 cot range')
    need(F(2, 3) ** 2 > F(9, 250), 'P2 2/3')
    for i in range(-51, 741):
        a, u = F(i, 1000), F(i + 1, 1000)
        w = 1 - max(a * a, u * u)
        loss = up(F(1, 10) + F(9, 10) * max(0, u) ** 2)
        need(F(4, 5) * amplitude(a)[0] + root(F(9, 10) * w) / 10 > loss, ('P2 front cell', i))
    need(F(4, 25) * F(169, 100) * up(F(259, 250)) + F(285, 1000) < 1, 'P2 front const')
    return [p2_faces(S[1:], 4, 232), p2_faces(R7, 5, 225), p2_faces(R8, 6, T8)]


def main():
    t0 = time.time()
    out = dict(neg=NEGN, strict=STRICT)
    try:
        p1_front()
        out['P1'] = [p1_check(4, S[1:], 232), p1_check(5, R7, 225), p1_check(6, R8, T8)]
        for r in out['P1']:
            r['margin_e12'] = int(r['margin_e12'])
        out['P1_result'] = 'pass'
    except (Fail, AssertionError) as e:
        out['P1_result'] = 'FAIL ' + repr(e)[:160]
    out['sec_P1'] = round(time.time() - t0, 1)
    try:
        out['P2'] = p2_run()
        out['P2_result'] = 'pass'
    except (Fail, AssertionError) as e:
        out['P2_result'] = 'FAIL ' + repr(e)[:160]
    out['sec'] = round(time.time() - t0, 1)
    print(json.dumps(out), flush=True)


if __name__ == '__main__':
    main()
