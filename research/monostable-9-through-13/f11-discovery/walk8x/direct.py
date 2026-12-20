from pathlib import Path
from math import isqrt
import runpy
from functools import cache

tr = runpy.run_path(str(Path(__file__).resolve().parent.parent / "outer13/triangle.py"))
T, PI, C, up, coshi, coslo, sinhi, sinlo = (
    tr[k] for k in ["T", "PI", "bound", "up", "coshi", "coslo", "sinhi", "sinlo"]
)
DELTA = 20000000
G = {7: 750000000, 6: 550000000, 5: 300000000}


@cache
def free(k, d):
    D = PI - abs(d)
    A = C(3, D)
    if k == 6:
        A = max(A, up(C(2, G[7]) * C(2, D - G[7]), T))
    if k <= 5:
        A = max(C(4, D), up(C(3, G[6]) * C(3, D - G[6]), T))
    if k == 4:
        A = max(A, C(4, D - G[5]))
    return A


@cache
def fan(a, b, k, extra=None):
    return [
        (
            coslo(abs(d)),
            sinhi(d),
            T * T // max(free(k, d), extra[0](d) if extra else 0),
            C(k, max(0, PI - max(abs(a + d), abs(b + d)))),
        )
        for d in range(-78 * DELTA, 79 * DELTA, DELTA)
    ]


def rectangle(a, b, k, y, Y, L, extra=None):
    assert 0 < a < b <= 2 * T and T <= y <= Y and L > 0
    m = T - up(L * coshi(a), sinlo(a) if coshi(a) >= 0 else sinhi(a))
    if m <= 0:
        return False

    def u(z):
        return T + max(up(L * (z - coslo(g)), sinlo(g)) for g in (a, b))

    dn = u(Y) ** 4
    cut = 0
    s = min(sinlo(a), sinlo(b))
    S = min(T, sinhi(a) + b - a)
    n = up(T * T, y)
    c = coshi(a)
    lo = coslo(b)
    d = T - up(c * (Y if c >= 0 else y), T)
    N = T * T // Y
    A = N * N // T
    h = 2 * N - c
    if k < 7:
        A = N * coslo(G[k + 1]) // coshi(max(0, a - G[k + 1]))
    elif 0 < h < T and lo >= 0:
        A = max(A, (T * T + lo * h - S * (isqrt(T * T - h * h) + 1)) // (2 * T))
    if d > 0 and A < T and n > up(A * c, T):
        v = min(d * (A * T - n * z) // (n * T - A * z) for z in (lo, c))
        M = T - L * lo // (s if lo < 0 else S)
        p = T + L * (y - c) // S
        if d * M > p * T:
            d = p * T // M
        q = max(0, p - d * M // T - 1)
        r = T + L * (T - A) * s // (n * T - A * lo)
        if v > 0:
            cut = (
                L
                * m
                * d
                * v
                * (p * p + q * q + r * r + p * q + q * r + p * r)
                // (S * T)
            )
    if extra and extra[1]:
        # Additional wedge at x <= 0, with slope delta = extra[1] / T.
        cut += T**3 * m * extra[1] // (extra[1] + L)
    assert 0 <= cut < dn
    for z in [y, Y]:
        neg = 0
        prev = None
        for co, si, R, B in fan(a, b, k, extra):
            h = co - up(L * si, T)
            if h <= 0:
                prev = None
                continue
            rad = min(R, T * z // B)
            height = h * rad // T
            if prev:
                r, e = prev
                neg += r * rad * (e * e + e * height + height * height)
            prev = rad, height
        if neg * sinlo(DELTA) * L * m * dn <= 8 * u(z) ** 4 * T**3 * (dn - cut):
            return False
    return True


def box(a, b, k, extra=None):
    depth = 9 - k
    cap = C(depth, a)
    if k == 4:
        cap = coshi(a - G[5])
    elif k < 7 and (depth - 1) * a > depth * G[k + 1]:
        cap = up(C(depth - 1, G[k + 1]) * coshi(a - G[k + 1]), T)
    Y = 3 * C(k, PI - b)
    if cap <= 0:
        return True
    y = T * T // cap
    if y > Y:
        return True

    def rec(y, Y, depth):
        n = 2 * T * T // (y + Y)
        slope = n * (T + n) * sinlo((a + b) // 2) // (4 * T * T)
        for factor in [108, 100, 116, 125, 135, 145]:
            if rectangle(a, b, k, y, Y, slope * factor // 100, extra):
                return True
        if depth == 0:
            return False
        m = (y + Y) // 2
        left = rec(y, m, depth - 1)
        if not left:
            return 0
        right = rec(m, Y, depth - 1)
        return left + right if right else 0

    return rec(y, Y, 6 if b - a < 10000000 else 2)


def cover(a, b, k, extra=None):
    if count := box(a, b, k, extra):
        return 1, int(count)
    assert b - a > 1000, (a, b, k)
    m = (a + b) // 2
    return tuple(
        i + j for i, j in zip(cover(a, m, k, extra), cover(m, b, k, extra), strict=True)
    )


def check():
    if not __debug__:
        raise RuntimeError("assertions required")
    tr["constants"]()
    assert 2 * max(G[7], G[6]) < PI - 1560000000
    assert 3 * C(2, 2 * T) < T and 3 * coshi(2 * T - G[5]) < T
    for j in (7, 6):
        assert 3 * coshi(2 * T - G[j]) < T
    for k, target in [(7, (51, 163)), (6, (102, 432)), (5, (81, 251)), (4, (13, 16))]:
        assert 3 * free(k, 0) < T
        outcome = cover(G.get(k, G[5]), 2 * T, k)
        assert outcome == target
        print("Depth", 9 - k, "angles, boxes", *outcome)


if __name__ == "__main__":
    check()
