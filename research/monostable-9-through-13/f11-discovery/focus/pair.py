"""Independent two-anchor test, height five. The hints are untrusted."""

from functools import cache, lru_cache
from math import isqrt
from pathlib import Path
import json

P = 4096
S = 2**32


@cache
def angle(i):
    assert 0 <= i <= 2 * P
    a = min(i, 2 * P - i)
    return (P * P - a * a if i <= P else a * a - P * P, 2 * a * P, P * P + a * a)


def twice(v):
    c, s, d = v
    return c * c - s * s, 2 * c * s, d * d


def ceil(a, b):
    return -(-a // b)


def high(theta, z, x):
    (a, b, c), (d, e, f) = theta
    if theta[0] != theta[1] and x * a >= z * b and x * d <= z * e:
        return isqrt(z * z + x * x) + 1
    return max(ceil(a * z + b * x, c), ceil(d * z + e * x, f))


@cache
def free(z, r):
    # Three free edges and the final projection. Exact half-angle formula.
    root = ceil(max(64 * z, 81 * z) + 40 * (isqrt(r * r - z * z) + 1), 64)
    return max(root, ceil(3 * r + z + 4 * (isqrt((r + z) * r // 2) + 1), 8))


def fourth(f, g, r):
    # C4(t) <= A + B t. Multiply by radius and bound both variation and product.
    w = max(1, isqrt((2 * r + f + g) * S * S // (4 * r)))
    A = ceil(3 * S * w + 2 * w * w + S * S, 8 * w) + 1
    B = ceil(S * w + S * S, 8 * w)
    return A, B


@lru_cache(maxsize=120000)
def arm(theta, J, Q, z, x, y, r, tangent=fourth):
    a = -high(Q, -x, -y)
    b = high(Q, x, y)
    f = max(-r, -high(theta, -z, -a))
    g = min(r, high(theta, z, b))
    cone = angle(0), J[1]
    par = (z - high(cone, -f, isqrt(r * r - f * f) + 1)) // 2
    dot = 0
    if f > 0:
        c0, _, d0 = J[1]
        dot = max(
            0,
            min(
                ((c * d0 + c0 * d) * (c * z + s * a)) // (2 * d * d * d0)
                for c, s, d in theta
            ),
        )
    A, B = tangent(f, g, r)
    dm = high(J, S, 0)
    co = high(theta, S, 0) + dm
    assert co > 0
    val = max(0, A * r + B * g)
    beta = max(1, val * S // co)
    joint = max(0, A * r + high(theta, B * z + beta, B * b) + ceil(beta * dm, S))
    up = min(ceil(val * co, 2 * S * S), ceil(joint * joint, 8 * beta * S))
    return par, dot, up


def test(box, code, first=arm, second=arm, free=free, exceptional=None):
    theta, J, D, E, Q = [tuple(map(angle, v)) for v in box]
    if len(code) == 2:
        x, y = code
        x *= S // 8
        y *= S // 8
        r = isqrt(S * S + x * x + y * y) + 1
        a = first(theta, D, Q, -S, x, y, r)
        other = max(second(J, E, Q, -S, -x, y, r)[2], free(-S, r))
        if exceptional:
            rest = max(other, a[3])
            return max(rest, a[2]) + 2 * rest < S
        return 3 * max(other, a[2]) < S
    ref, h, w, n = code
    p = (8 * sum(box[4]) + P // 2) // P
    d = [p, 0, p + p // 2, 2, p + 1][w]
    assert all(16 * (z // 16) == z for z in (S, S // 16))
    U = V = Q
    if ref:
        U, V = (angle(0),) * 2, tuple(map(twice, Q))
        if ref < 0:
            U, V = V, U
    total = 0
    envelope = []
    prev = None
    for i in range(-n, n + 1):
        x = i * S
        H = (n - abs(i)) * S
        z = H - h * i * (S // 16)
        y = z * d // 16
        r = isqrt(x * x + y * y + z * z) + 1
        a = first(theta, D, U, -z, -x, -y, r)
        b = second(J, E, V, -z, x, -y, r)
        upper = max(1, free(-z, r), a[2], b[2])
        if exceptional:
            envelope.append((upper, max(1, free(-z, r), a[3], b[2])))
        lower = (
            z,
            *first(theta, D, U, z, x, y, r)[:2],
            *second(J, E, V, z, -x, y, r)[:2],
            -z // 3,
            a[0] // 3,
            a[1] // 3,
            b[0] // 3,
            b[1] // 3,
        )
        if prev:
            t, u, lows = prev

            def cost(c, e):
                v, w0 = t * e, H * c
                return (v * v + v * w0 + w0 * w0) * S**4 // (c * e) ** 3

            costpos = min(
                (
                    cost(c, e) + 1
                    for c, e in zip(lows, lower, strict=True)
                    if c > 0 and e > 0
                ),
                default=None,
            )
            if costpos is None:
                return False
            total += cost(u, upper) - 8 * costpos
        prev = H, upper, lower
    return total > 0 or (exceptional and exceptional(envelope, n, total))


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    menu, raw = json.loads(Path(__file__).with_suffix(".json").read_text())
    for c in menu:
        assert len(c) in (2, 4) and all(type(x) is int for x in c)
        if len(c) == 4:
            ref, h, w, n = c
            assert abs(ref) <= 1 and abs(h) <= 16 and 0 <= w <= 4 and n in (12, 20)
    assert all(0 <= ord(c) - 48 <= len(menu) for c in raw)
    stream = iter(([0] + menu)[ord(c) - 48] for c in raw)
    stats = [0] * 5

    def walk(box):
        if box[0][0] > box[1][1] or any(
            box[i][0] + box[2 + i][0] >= 2 * P for i in [0, 1]
        ):
            stats[0] += 1
            return
        code = next(stream)
        if code:
            if not test(box, code):
                stats[4] += 1
                if stats[4] <= 3:
                    print("miss", box, code)
            stats[len(code) // 2] += 1
            return
        stats[3] += 1
        j = max(
            range(5), key=lambda i: [20, 20, 10, 10, 14][i] * (box[i][1] - box[i][0])
        )
        lo, hi = box[j]
        assert lo + 1 < hi
        mid = (lo + hi) // 2
        for v in ((lo, mid), (mid, hi)):
            walk(box[:j] + (v,) + box[j + 1 :])

    walk(((0, 2 * P),) * 4 + ((0, P),))
    assert next(stream, None) is None
    print(stats)
    assert stats == [1264, 816, 19415, 21494, 0]


if __name__ == "__main__":
    main()
