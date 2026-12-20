from fractions import Fraction as Q
from pathlib import Path
from functools import cache, lru_cache
from math import isqrt, acos, cos
import runpy

base = Path(__file__).resolve().parent.parent
tr = runpy.run_path(str(base / "outer13/triangle.py"))
T, PI, C, up = (tr[k] for k in ["T", "PI", "bound", "up"])
pair = runpy.run_path(str(base / "focus/pair.py"))
P, angle, high = (pair[k] for k in ["P", "angle", "high"])


@cache
def coeff(i):
    q = Q([718, 816, 927, 953, 967, 976][i - 2], 1000)
    U = [Q(0), Q(1)]
    for j in range(i):
        U.append(2 * q * U[-1] - U[-2])
    assert 0 < q <= 1 and min(U[1 : i + 1]) > 0
    return (U[i - 1] / U[i], 2 / (U[i] * q**i), -U[i + 1] / U[i] / q ** (2 * i)), [
        (
            int(T * q**j * U[i - j] / U[i]),
            int(T * q ** (j - i) * U[j] / U[i]),
            q ** (2 * j) * U[j] * U[i - j] / U[i],
        )
        for j in range(1, i)
    ]


def balls(i, z, m, M):
    (x, y, t), tab = coeff(i)
    E = T * T * x + T * z * y + t * (M if t >= 0 else m) ** 2
    if E < 0:
        return None
    return [(a, b, isqrt(int(E * h)) + 3) for a, b, h in tab]


@lru_cache(maxsize=150000)
def score(k, x, r):
    # r F_k(x/r)
    if x >= r:
        return r
    D = 10**12
    a = int(D * cos(acos(max(-1, x / r)) / k)) + 100000
    if a >= D:
        return r
    b, c = 0, 1
    for _ in range(k - 1):
        b, c = c, 2 * a * c - D * D * b
        assert c > 0
    assert (a * c - D * D * b) * r >= x * D**k
    return up(r * a**k, D**k)


@cache
def rays(N, h):
    return [
        (
            16 * (N - abs(t)) - h * t,
            16 * t + h * (N - abs(t)),
            isqrt((256 + h * h) * (t * t + (N - abs(t)) ** 2) * T * T) + 1,
            N - abs(t),
        )
        for t in range(-N, N + 1)
    ]


def test(i, H, cuts, extra, box, arms=()):
    a, b, m, M = box
    p, q = angle(a), angle(b)
    z = high((p, p), T, 0)
    M = min(M, score(i, z, T))
    neg = -high((q, q), -T, 0)
    if (
        M < m
        or min(neg * m, neg * M) > T * cuts[i]
        or 3 * M * score(H + 1 - i, -neg, T) < T * T
    ):
        return True
    data = balls(i, up(max(z * m, z * M), T), m, M)
    if not data:
        return True
    for j, (A, B, R) in enumerate(data, 1):
        if A + up(B * max(z * m, z * M), T * T) + R < cuts[j]:
            return True
    if z < 0:
        M = min(M, high((p, q), cuts[i - 1], C(i, PI // 2)))
    if z < 0:
        for t in range(1, 9):
            r = isqrt((16 + t * t) * T * T + 8 * t * T * z) + 1
            M = min(M, up(score(i, 4 * z + t * T, r) - t * cuts[i - 1], 4))
    if m > M:
        return True

    def fan(N, h):
        prev = None
        tot = 0
        for z, x, r, t in rays(N, h):
            f = -high((p, q), -T * z, -T * x)
            bmin = min(f * m, f * M) // T
            L = [T * z, bmin]
            U = max(1, -T * z, up(M * score(H + 1 - i, -f, r), T))
            if callable(extra):
                U = max(U, extra(T * z, T * x, r))
            elif extra:
                U = max(U, score(extra + 1, -T * z, r))
            for j, (A, B, R) in enumerate(data, 1):
                floor = max(cuts[j], m * m // T if j == 1 else 0)
                v = min(floor * z, T * z) - T * abs(x)
                if x >= 0:
                    d = (i - j) * m - (i - j - 1) * T
                    # x times transverse coordinate >= x*(d-A*z_j)/B
                    X = max(p[0] * T // p[2] + 1, -T)
                    if p[1] and q[1]:
                        v = max(
                            v,
                            min(
                                ((z * den - x * X) * level + T * d * x) // den
                                for den in [min(p[1] * T // p[2], q[1] * T // q[2]), T]
                                for level in [floor, T]
                            ),
                        )
                        if j <= 2:
                            for_den = [min(p[1] * T // p[2], q[1] * T // q[2]), T]
                            if all(z * den >= x * X for den in for_den):

                                def joint(den):
                                    A = z * den - x * X
                                    B = x * T
                                    if A == 0:
                                        return (B * d) // den
                                    L = (j - 1) * A + (i - j - 1) * B
                                    if L >= 2 * j * A:
                                        return (A * T + B * d) // den
                                    return (
                                        4 * j * A * B * (i - j) * m - L * L * T
                                    ) // (4 * j * A * den)

                                v = max(v, min(map(joint, for_den)))
                v = max(v, A * z + (B * bmin - R * r) // T)
                L.append(v)
                U = max(U, min(-v, score(j + 1, -T * z, r)))
                if j < len(arms) and arms[j]:
                    # Optional side branches at depth j, measured in edges.
                    h2 = arms[j]
                    group = up(r - v, 2) if h2 == 1 else score(h2 + 1, -v, r)
                    U = max(U, min(group, score(h2 + j + 1, -T * z, r)))
            if prev:
                t0, U0, L0 = prev

                def cost(y, w):
                    A, B = t0 * w, t * y
                    return (A * A + A * B + B * B) * T**5 // (y * w) ** 3

                pos = min(
                    (cost(y, w) + 1 for y, w in zip(L0, L) if min(y, w) > 0),
                    default=None,
                )
                if pos is None:
                    return False
                tot += cost(U0, U) - 8 * pos
            prev = t, U, L
        return tot > 0

    return any(
        fan(N, h)
        for N, h in [
            (14, 9),
            (20, 14),
            (22, 5),
            (18, 11),
            (24, 16),
            (36, 12),
            (36, 15),
            (36, 17),
            (28, 20),
            (32, 2),
        ]
    )


def run(H, i, extra, arms=(), cutoffs=None):
    cuts = [
        v * T // 100
        for v in (
            cutoffs
            if cutoffs is not None
            else [100, 10, 23, 15, 19, 33, 52, 100]
            if H == 10
            else [100, 10, 29, 40, 65, 79, 100]
        )
    ]

    def walk(b):
        if test(i, H, cuts, extra, b, arms):
            return 1
        a, c, m, M = b
        assert c - a > 1 and M - m > 100, (b, i)
        if (c - a) * T > (M - m) * P:
            d = (a + c) // 2
            return walk((a, d, m, M)) + walk((d, c, m, M))
        d = (m + M) // 2
        return walk((a, c, m, d)) + walk((a, c, d, M))

    return walk((0, 2 * P, T // 3, T))


def main():
    if not __debug__:
        raise RuntimeError("assertions required")
    tr["constants"]()
    for H, extra, counts in [
        (9, 1, [70, 138, 95, 43, 19]),
        (10, 0, [220, 349, 212, 107, 49, 27]),
    ]:
        found = [run(H, i, extra) for i in range(2, H - 2)]
        print(H, found, sum(found))
        assert found == counts


if __name__ == "__main__":
    main()
