"""Two radii suffice. All trigonometric and moment enclosures use integers."""

from functools import cache
from math import factorial

T = 10**9
PI = 3141592653  # lower bound, in units of 1/T
CUT = 280000000
DELTA = 130000000
RAYS = tuple(range(-12 * DELTA, 13 * DELTA, DELTA))
# (projection factors after anchor, free projection factors)
TESTS = {
    "stem": (7, 2),
    "outer": (6, 3),
    "middle": (5, 4),
    "pivot": (5, 4),
    "last": (4, 4),
}


def up(a, b):
    assert b > 0
    return -(-a // b)


@cache
def coshi(x):
    assert 0 <= x <= 2 * T
    return T + sum(
        up((-1) ** j * x ** (2 * j), factorial(2 * j) * T ** (2 * j - 1))
        for j in range(1, 11)
    )


def coslo(x):
    return coshi(x) - 12


@cache
def sinhi(x):
    if x < 0:
        return 12 - sinhi(-x)
    assert x <= 2 * T
    return sum(
        up((-1) ** j * x ** (2 * j + 1), factorial(2 * j + 1) * T ** (2 * j))
        for j in range(11)
    )


def sinlo(x):
    return sinhi(x) - 12


@cache
def bound(k, angle):
    assert 0 <= angle <= PI and k >= 2
    return up(coshi(angle // k) ** k, T ** (k - 1))


def constants():
    from fractions import Fraction as Q

    def atan(x, n):
        return sum((-1) ** j * x ** (2 * j + 1) / (2 * j + 1) for j in range(n))

    assert PI < T * (16 * atan(Q(1, 5), 10) - 4 * atan(Q(1, 239), 3))
    assert PI + 1 > T * (16 * atan(Q(1, 5), 11) - 4 * atan(Q(1, 239), 4))
    assert 2**22 * T < factorial(22) and 2**23 * T < factorial(23)
    assert 3 * bound(4, PI - CUT) < T
    assert 3 * (T + coshi(2 * T)) < 2 * T
    assert 2 * T - CUT > (PI + 1) // 2 + 1
    assert 3 * coshi(2 * T - T // 2) < T
    # Moving the root by at most two initial edges.
    assert 1415**2 > 2 * 1000**2
    assert 3 * 1415 * bound(7, 3 * PI // 4) < 3000 * T
    assert 9 * bound(7, PI - 930000000) ** 2 < 5 * T * T
    assert 2 * sinhi(930000000) < 3 * coslo(930000000)


def radius(test, a):
    if test == "last":
        return coshi(a - CUT)
    if test == "middle":
        if 2 * a < 3 * (T // 2):
            return up(coshi(a // 3) ** 3, T * T)
        return up(coshi(a - T // 2) * coshi(T // 4) ** 2, T * T)
    return up(T + coshi(a), 2)


def box(test, a, b, wide):
    factors, free = TESTS[test]

    def extra(d):
        if test not in ("pivot", "last"):
            return 0
        left = 2 * sinhi(-d) if wide else up(3 * sinhi(-d), 2)
        return -coslo(abs(d)) + max(2 * sinhi(d), left)

    return compare(
        test, a, b, radius(test, a), 3 * bound(factors, PI - b), extra, 2 if wide else 0
    )


def compare(test, a, b, cap, y1, extra, divisor):
    """Use extra(d) for additional support and 3/divisor for a wedge cut."""
    factors, free = TESTS[test]
    if cap <= 0:
        return True
    y0 = T * T // cap
    if y0 > y1:
        return True
    assert y0 >= T
    # The same slope for both radius endpoints. Its choice is immaterial.
    L = cap * (T + cap) * sinlo((a + b) // 2) // (4 * T * T)
    assert L > 0
    m = T - up(L * coshi(a), sinlo(a) if coshi(a) >= 0 else sinhi(a))
    if m <= 0:
        return False

    def upper(y):
        return T + max(up(L * (y - coslo(g)), sinlo(g)) for g in (a, b))

    if divisor:
        den = upper(y1) ** 4 * (divisor * L + 3 * T)
        num = den - 3 * T**4 * m
        assert 0 < num < den
    else:
        num = den = 1

    for y in (y0, y1):
        neg = 0
        prev = None
        for d in RAYS:
            h = coslo(abs(d)) - up(L * sinhi(d), T)
            if h <= 0:
                prev = None
                continue
            A = bound(free, PI - abs(d) - (CUT if test == "last" else 0))
            A = max(A, extra(d))
            B = bound(factors, max(0, PI - max(abs(a + d), abs(b + d))))
            rad = min(T * T // A, T * y // B)
            height = h * rad // T
            if prev is not None:
                r, z = prev
                neg += r * rad * (z * z + z * height + height * height)
            prev = rad, height
        if neg * sinlo(DELTA) * L * m * den <= 8 * upper(y) ** 4 * T**3 * num:
            return False
    return True


def cover(test, wide, a=CUT, b=2 * T):
    if box(test, a, b, wide):
        return 1
    assert b - a > 1, (test, a, b)
    mid = (a + b) // 2
    return cover(test, wide, a, mid) + cover(test, wide, mid, b)


def check():
    if not __debug__:
        raise RuntimeError("enable assertions")
    constants()
    counts = [
        cover("stem", False, 930000000),
        cover("outer", False, T // 2),
        cover("middle", False),
        *(cover(test, wide) for test in ("pivot", "last") for wide in (False, True)),
    ]
    assert counts == [11, 17, 37, 84, 21, 19, 10]
    print("Closed angle intervals", counts, sum(counts))


if __name__ == "__main__":
    check()
