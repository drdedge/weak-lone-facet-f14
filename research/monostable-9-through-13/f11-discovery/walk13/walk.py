from pathlib import Path
from math import isqrt
import runpy
from functools import cache

tr = runpy.run_path(str(Path(__file__).resolve().parent.parent / "outer13/triangle.py"))
T, PI, C, up, coshi, coslo, sinhi, sinlo = (
    tr[k] for k in ["T", "PI", "bound", "up", "coshi", "coslo", "sinhi", "sinlo"]
)
DELTA = 20000000
G = 550000000


@cache
def free(k, d, wide):
    D = PI - abs(d)
    A = C(4, D - (tr["CUT"] if k == 4 else 0))
    if k <= 5:
        A = max(A, up(C(2, G) * C(3, D - G), T))
    if len(wide) == 3:  # Alternative exterior support for deep13/general.py
        return max(A, wide[2](d, wide[0]))
    E = up(
        17 * T
        - 13 * coslo(abs(d))
        + max((10 if not wide[1] else 0) * sinhi(d), wide[0] * sinhi(-d)),
        20,
    )
    return max(A, E)


@cache
def fan(a, b, k, wide):
    return [
        (
            coslo(abs(d)),
            sinhi(d),
            T * T // free(k, d, wide),
            C(k, max(0, PI - max(abs(a + d), abs(b + d)))),
        )
        for d in range(-78 * DELTA, 79 * DELTA, DELTA)
    ]


def rectangle(a, b, k, y, Y, L, wide):
    assert 0 < a < b <= 2 * T and T <= y <= Y and L > 0
    m = T - up(L * coshi(a), sinlo(a) if coshi(a) >= 0 else sinhi(a))
    if m <= 0:
        return False

    def u(z):
        return T + max(up(L * (z - coslo(g)), sinlo(g)) for g in (a, b))

    dn = u(Y) ** 4
    cut = 0
    if k in (5, 6):
        s = min(sinlo(a), sinlo(b))
        S = min(T, sinhi(a) + b - a)
        n = up(T * T, y)
        c = coshi(a)
        lo = coslo(b)
        d = T - up(c * (Y if c >= 0 else y), T)
        N = T * T // Y
        A = N * N // T
        h = 2 * N - c
        if k == 5:
            A = N * coslo(G) // coshi(max(0, a - G))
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
    if wide[1]:
        cut += T**4 * m * wide[1] // (wide[1] * T + 10 * L)
    assert 0 <= cut < dn
    for z in [y, Y]:
        neg = 0
        prev = None
        for co, si, R, B in fan(a, b, k, wide):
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


def box(a, b, k, wide):
    cap = (
        C(2, a)
        if k == 6
        else (C(3, a) if 2 * a <= 3 * G else up(C(2, G) * coshi(a - G), T))
    )
    if k == 4:
        cap = tr["radius"]("last", a)
    Y = 3 * C(k, PI - b)
    if cap <= 0:
        return True
    y = T * T // cap
    if y > Y:
        return True

    def rec(y, Y, depth):
        n = 2 * T * T // (y + Y)
        slope = n * (T + n) * sinlo((a + b) // 2) // (4 * T * T)
        for factor in (
            [108, 100, 116, 125, 135, 145] if not wide[1] else [50, 20, 80, 100]
        ):
            if rectangle(a, b, k, y, Y, slope * factor // 100, wide):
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


def cover(a, b, k, wide):
    if count := box(a, b, k, wide):
        return 1, int(count)
    assert b - a > 1000, (a, b, k, wide)
    m = (a + b) // 2
    return tuple(
        i + j for i, j in zip(cover(a, m, k, wide), cover(m, b, k, wide), strict=True)
    )


def old(a, b):
    cap = min(
        coshi(a),
        max(up(10 * T, 17), up(5 * (T - coslo(b)), 2), sinhi(b) if b < T else 2 * T),
    )
    Y = 3 * C(8, PI - b)
    if b < 900000000:
        Y = min(Y, up(3 * T * C(8, PI), coslo(b)))
    if tr["compare"]("first", a, b, cap, Y, lambda _: 0, 0):
        return 1
    assert b - a > 1
    m = (a + b) // 2
    return old(a, m) + old(m, b)


def check():
    if not __debug__:
        raise RuntimeError("assertions required")
    tr["constants"]()
    tr["TESTS"]["first"] = (8, 2)
    assert 5 * coslo(900000000) > 3 * T
    a = T // 10
    assert 17 * coslo(a) > 30 * C(8, PI)
    assert 17 * max(up(5 * (T - coslo(a)), 2), sinhi(a)) < 10 * T
    assert 5 * G < 2 * (PI - 1560000000)
    assert 3 * coshi(2 * T - G) < T
    assert 3 * free(5, 0, (10, 6)) < T
    assert 3 * free(4, 0, (10, 6)) < T
    count = old(a, 2 * T)
    print("First angle intervals", count)
    assert count == 14
    counts = []
    for wide in [(1, 0), (3, 1), (6, 3), (10, 6)]:
        for k in (6, 5, 4):
            hit = cover(G if k == 6 else tr["CUT"], 2 * T, k, wide)
            counts.append(hit)
            print(wide, k, hit, flush=True)
    total = tuple(map(sum, zip(*counts, strict=True)))
    assert total == (694, 2943)
    print("Total angles and boxes", total)


if __name__ == "__main__":
    check()
