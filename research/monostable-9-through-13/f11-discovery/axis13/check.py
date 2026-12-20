"""Seventh row test using one tridiagonal ball per prefix row."""

from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import runpy
from functools import cache

helper = runpy.run_path(
    str(Path(__file__).resolve().parents[1] / "outer13/triangle.py")
)
T, PI, C, up, coshi, coslo, sinhi, sinlo = (
    helper[k] for k in ("T", "PI", "bound", "up", "coshi", "coslo", "sinhi", "sinlo")
)
DELTA = 40000000
q = Q(24, 25)
U = [Q(0), Q(1)]
for _ in range(7):
    U.append(2 * q * U[-1] - U[-2])
assert min(U[1:]) > 0


def balls(a, b, m, M):
    # upper E independent of d
    E = (
        U[6]
        + 2 * Q(coshi(a), T) * (M if coshi(a) >= 0 else m) / (T * q**7)
        - U[8] * (Q(m, T) / q**7) ** 2
    ) / U[7]
    if E < 0:
        return None
    out = []
    for j in range(1, 7):
        R2 = q ** (2 * j) * E * U[j] * U[7 - j] / U[7]
        r = isqrt(int(R2 * T**2)) + 1
        alpha = q**j * U[7 - j] / U[7]
        beta = q ** (j - 7) * U[j] / U[7]
        out.append((int(alpha * T), int(beta * T), r + 2))
    return out


@cache
def angles(a, b):
    out = []
    for d in range(-49 * DELTA, 40 * DELTA, DELTA):
        w = max(abs(a + d), abs(b + d))
        co, si = coslo(abs(d)), sinhi(d)
        out.append(
            (
                co,
                si,
                up(coshi(abs(d)), 10) + sinhi(abs(d)) if d >= -1560000000 else T,
                C(6, max(0, PI - w)),
                -coslo(w) if w <= 2 * T else coshi(max(0, PI - w)),
            )
        )
    return out


def test(a, b, m, M, extra):
    if m > M:
        return True
    data = balls(a, b, m, M)
    if data is None:
        return True
    rays = []
    for co, si, ext, tail, ang in angles(a, b):
        z = up(ang * (m if ang < 0 else M), T)
        v = max(r + up(beta * z - alpha * co, T) for alpha, beta, r in data)
        H = max(up(T - co, 2) if extra else -co, min(v, ext), up(M * tail, T))
        rays.append((co, si, T * T // H))
    y = up(T * T, m)
    # positive side
    Y = max(up(T * (y - coslo(g)), sinlo(g)) for g in (a, b))
    for k in (18, 28, 43, 65, 96, 130, 155, 185, 12):
        L = k * T // 100
        A = T - up(L * coshi(a), sinlo(a) if coshi(a) >= 0 else sinhi(a))
        if A <= 0:
            continue
        B = T + up(L * Y, T)
        neg = 0
        prev = None
        for co, si, r in rays:
            z = (co - up(L * si, T)) * r // T
            if z <= 0:
                prev = None
                continue
            if prev:
                t, h = prev
                neg += r * t * (z * z + z * h + h * h)
            prev = r, z
        if neg * sinlo(DELTA) * L * A > 8 * B**4 * T**3:
            return True
    return False


def rec(a, b, m, M, extra=False):
    if extra:
        M = min(M, C(7, a))
    m = max(m, T**3 // (3 * 1024 * (T // 1000) * C(6, PI - b + 216000000)))
    if test(a, b, m, M, extra):
        return 1
    if max(b - a, M - m) < 10000:
        raise ValueError((a, b, m, M))
    if b - a > 3 * (M - m):
        c = (a + b) // 2
        return rec(a, c, m, M, extra) + rec(c, b, m, M, extra)
    z = (m + M) // 2
    return rec(a, b, m, z, extra) + rec(a, b, z, M, extra)


def constants():
    helper["constants"]()
    a = Q(6895764, 10**7)
    b = Q(6895765, 10**7)
    assert 48 * a * a - 36 * a + 2 < 0 < 48 * b * b - 36 * b + 2
    assert b * b * (12 * a * (1 - a) - 1) < Q(746, 1000)
    assert C(5, PI) < 347 * T // 1000
    assert 1 + Q(22, 100) ** 2 < Q(1024, 1000) ** 2
    assert 100 * sinhi(216000000) < 22 * coslo(216000000)
    assert 3 * 1024 * 6 * C(6, PI - 464000000) < 1000 * 10 * T
    assert C(7, PI + 304000000 - 680000000) < 6 * T // 10
    assert 1000 * (T - coslo(680000000)) < 2 * 254 * 6 * T // 10
    assert 10 * coslo(1590000000) > -T // 2
    assert PI // 2 + 254 * 770 * T // 1000000 > 1766000000
    assert C(6, 1766000000) < 770000000
    assert 500 * (coshi(1590000000)) < -9 * T


def census():
    trees = runpy.run_path(
        str(Path(__file__).resolve().parents[2] / "ace-v4/multiratio/replay.py")
    )["trees_N"](13)

    def levels(t):
        yield 0
        for c in t:
            for d in levels(c):
                yield d + 1

    buckets = [[], []]
    for k, t in enumerate(trees):
        height = max(levels(t))
        if height < 9 or len([c for c in t if c]) != 1:
            continue
        c = next(c for c in t if c)
        for _ in range(6):
            if len(c) != 1:
                break
            c = c[0]
        else:
            tail = list(levels(c))
            assert height == 7 + max(tail)
            if (
                max(tail) <= 3
                or (max(tail) == 4 and tail.count(4) <= 2)
                or (max(tail) == 5 and tail.count(4) == tail.count(5) == 1)
            ):
                buckets[int(len(t) > 1)].append((k, height))
    assert [k for k, _ in buckets[0]] == list(range(12467, 12486))
    assert [k for k, _ in buckets[1]] == [718, 1839, 1840, 1841, *range(4758, 4766)]
    for bucket in buckets:
        print(bucket)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    constants()
    count = (
        rec(680000000, 1590000000, 333333333, 770000000),
        rec(680000000, 1300000000, 333333333, T, True),
    )
    assert count == (98, 50)
    print("Closed boxes", count)
    census()
