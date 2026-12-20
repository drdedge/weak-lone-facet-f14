"""Two unequal groups beyond depth two."""

from functools import cache, partial
from math import cos, acos, isqrt
from fractions import Fraction
import json
import runpy
from pathlib import Path

HERE = Path(__file__).resolve().parent
pair = runpy.run_path(str(HERE.parent / "focus/pair.py"))
S, P, arm, ceil, test, angle = [
    pair[k] for k in ("S", "P", "arm", "ceil", "test", "angle")
]
D = 2**14


@cache
def rounded(k, j):
    assert 0 < j <= D
    a = j * j
    b = D * D
    if k == 3:
        assert 2 * j > D
        den = 4 * a - b
        return ceil(2 * S * a * j, D * den) + 1, ceil(S * a, den)
    assert k == 5 and 5 * j > 4 * D and (4 * j - D) ** 2 > 5 * b
    den = 16 * a * a - 12 * a * b + b * b
    assert den > 0
    return ceil(4 * S * j**5 * (2 * a - b), D**3 * den) + 1, ceil(S * a * a, den)


@cache
def coeff(k, j):
    # Check the dyadic implementation directly against (T_k, w**k).
    a, b = rounded(k, j)
    w = Fraction(j, D)
    t, dt = (
        (4 * w**3 - 3 * w, 12 * w**2 - 3)
        if k == 3
        else (16 * w**5 - 20 * w**3 + 5 * w, 80 * w**4 - 60 * w**2 + 5)
    )
    slope = k * w ** (k - 1) / dt
    assert b - 1 < S * slope <= b and a - 2 < S * (w**k - t * slope) <= a - 1
    return a, b


def tangent(k, f, g, r):
    j = round(D * cos(acos((f + g) / (2 * r)) / k))
    return coeff(k, max((D // 2 + 1 if k == 3 else 13256), j))


@cache
def free(z, r):
    A, B = tangent(3, z, z, r)
    return ceil(A * r + B * z, S)


long = partial(arm, tangent=partial(tangent, 5))
short = partial(arm, tangent=partial(tangent, 3))


def check(box, code):
    return test(box, code, long, short, free)


def drop(b):
    return any(b[i][0] + b[i + 2][0] >= 2 * P for i in [0, 1])


def children(box):
    j = max(range(5), key=lambda i: [20, 20, 10, 10, 14][i] * (box[i][1] - box[i][0]))
    lo, hi = box[j]
    assert lo + 1 < hi
    mid = (lo + hi) // 2
    for v in ((lo, mid), (mid, hi)):
        yield box[:j] + (v,) + box[j + 1 :]


def terminal(*args):
    return (*long(*args), arm(*args)[2])


def sharpen(envelope, n, total):
    old, rest = zip(*envelope, strict=True)
    active = [i for i in range(2 * n + 1) if rest[i] < old[i]]
    if len(active) < 2:
        return False
    rays = [(n - abs(i), i) for i in range(-n, n + 1)]

    def det(i, j):
        a, b = rays[i]
        c, d = rays[j]
        return a * d - b * c

    def weight(i, H):
        u, v = rays[i][0] * H[i + 1], rays[i + 1][0] * H[i]
        return (u * u + u * v + v * v) * S**6 // (H[i] * H[i + 1]) ** 3

    sectors = sorted({k for i in active for k in (i - 1, i) if 0 <= k < 2 * n})
    floor = sum(weight(i, old) for i in sectors) - total
    for i in range(active[0], active[-1] + 1):
        H = list(old)
        for j in active:
            if i == j:
                continue
            step = 1 if i < j else -1
            k = i + step
            h = ceil(step * (old[i] * det(j, k) + old[k] * det(i, j)), n)
            H[j] = max(rest[j], min(old[j], h))
        if sum(weight(a, H) for a in sectors) <= floor:
            return False
    return True


def unique(box, code):
    return test(box, code, terminal, short, free, sharpen)


high = pair["high"]


@cache
def cap(interval):
    a, b = interval
    c, s, d = angle(768)
    p, q = angle(a), angle(b)
    z = high((p, p), S, 0)
    ans = free(z, S)
    if a > 768:
        factor = ceil(high((p, q), c * S, s * S), d)
        if p[0] * d * d <= p[2] * (c * c - s * s):
            # If true theta >=3 cutoff/2, maximize product cos²(v/2) cos(theta-v)
            # by the boundary v=cutoff
            factor = ceil(factor * (c + d), 2 * d)
        ans = min(ans, factor)
    return ans


def lowdrop(box):
    return box[1][0] + box[3][0] >= 2 * P or cap(box[0]) < S * box[2][0] // (2 * P)


@cache
def extra(z, r):
    return max(
        free(z, r),
        ceil(r + high((angle(0), angle(768)), z, isqrt(r * r - z * z) + 1), 2),
    )


def low(box, code):
    m, M = box[2]
    lower = m * S // (2 * P)
    h = min(M * S // (2 * P), cap(box[0]))

    def third(theta, j, q, z, x, y, r):
        a = -high(q, -x, -y)
        b = high(q, x, y)
        f = max(-r, -high(theta, -z, -a))
        g = min(r, high(theta, z, b))
        A, B = pair["fourth"](f, g, r)
        return 0, max(0, lower * f // S), ceil(h * (A * r + B * g), S * S)

    return test(box, code, third, short, extra)


def replay(name, predicate, skip, start):
    menu, raw = json.loads((HERE / (name + ".json")).read_text())
    for c in menu:
        assert len(c) in (2, 4) and all(type(x) is int for x in c)
        if len(c) == 4:
            ref, h, w, n = c
            assert abs(ref) <= 1 and abs(h) <= 16 and 0 <= w <= 4 and n in (12, 20)
    assert all(0 <= ord(c) - 48 <= len(menu) for c in raw)
    stream = iter(([0] + menu)[ord(c) - 48] for c in raw)
    stats = [0] * 4

    def walk(box):
        if skip(box):
            stats[0] += 1
            return
        code = next(stream)
        if code:
            assert predicate(box, code), (box, code)
            stats[len(code) // 2] += 1
            return
        stats[3] += 1
        for child in children(box):
            walk(child)

    walk(((start, 2 * P),) + ((0, 2 * P),) * 3 + ((0, P),))
    assert next(stream, None) is None
    print(name, stats)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    replay("low", low, lowdrop, 0)
    replay("high", check, drop, 768)
    replay("unique", unique, drop, 0)
