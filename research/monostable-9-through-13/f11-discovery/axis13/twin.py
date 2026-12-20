"""A common penultimate parent, extending arc.py."""

from functools import lru_cache
from pathlib import Path
from math import isqrt, cos, sin, atan2, sqrt, tan
import runpy

base = Path(__file__).resolve().parent.parent
arc = runpy.run_path(str(base / "axis13/arc.py"))
T, PI, C, up, P, angle, high, rays, score, H, cuts, balls = (
    arc[k]
    for k in [
        "T",
        "PI",
        "C",
        "up",
        "P",
        "angle",
        "high",
        "rays",
        "score",
        "H",
        "cuts",
        "balls",
    ]
)
D = 10**6


@lru_cache(maxsize=20000)
def tangent(k, a):
    assert 0 < a < D
    b, c = 0, 1
    for _ in range(k - 1):
        b, c = c, 2 * a * c - D * D * b
        assert c > 0
    # F(s)=a^k / D^k, s=(a*c-D^2*b)/D^k
    # F'(s)=a^(k-1)/c
    return 1 + up(T * a ** (k - 1) * D * D * b, D**k * c), up(T * a ** (k - 1), c)


def paid(length, M, p, q, z, x, r, budget):
    # gamma inclination weighted direction. All floats untrusted hints.
    if budget <= 0:
        return False
    w2 = z * z + x * x
    dot = high((p, q), z, x)
    if w2 == 0:
        return M * r < 2 * T * budget
    s = min(1, max(-1, dot / sqrt(w2)))
    dist = atan2(sqrt(max(0, 1 - s * s)), s)
    ratio = min(1, sqrt(w2) / r)
    # d/dt log C_l(t)(1+ratio*cos(dist-t))=0
    t = dist * length / (length + 2)
    for _ in range(3):
        e = dist - t
        R = ratio * cos(e)
        Q = ratio * sin(e)
        u = tan(t / length)
        der = -R + Q * (-u) - (1 + R) * (1 + u * u) / length
        if der >= -1.0e-7:
            break
        t = max(0, min(dist, t - (Q - (1 + R) * u) / der))
    a = min(D - 1, max(1, round(D * cos(min(t, 3.13) / length))))
    A, B = tangent(length, a)
    L = max(
        1, round(T * cos(t / length) ** length / max(0.01, 1 + ratio * cos(dist - t)))
    )
    root = isqrt((B * r) ** 2 + L**2 * w2 + 2 * B * r * L * dot) + 1
    return M * ((A + L) * r + root) ** 2 < 8 * L * r * T * T * budget


def test(i, box, leaves=()):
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
    for j, tab in enumerate(data, 1):
        if any(A + up(B * max(z * m, z * M), T * T) + R < cuts[j] for A, B, R in tab):
            return True
    if z < 0:
        M = min(M, high((p, q), cuts[i - 1], C(i, PI // 2)))
    if z < 0:
        for t in range(1, 9):
            r = isqrt((16 + t * t) * T * T + 8 * t * T * z) + 1
            M = min(M, up(score(i, 4 * z + t * T, r) - t * cuts[i - 1], 4))
    if m > M:
        return True

    def fan(N, h, arc=False):
        assert 0 <= h <= 36 and N > 1
        lens = []
        gain = []
        rows = []
        base = []
        tang = []
        factors = []
        dual = []
        prev = None
        tot = 0
        for z, x, r, t in rays(N, h):
            f = -high((p, q), -T * z, -T * x)
            bmin = min(f * m, f * M) // T
            L = [T * z, bmin]
            cap = up(M * score(H + 1 - i, -f, r), T)
            if arc:
                baseline = up(M * score(H - 1 - i, -f, r), T)
                lens.append(r)
                if len(base) >= 2:
                    prevA = base[-1]
                    mid = 2 * N - (2 if len(base) == N + 1 else 0)
                    dr = N * (r + lens[-3]) - mid * lens[-2]
                    assert dr >= 0
                    baseline = max(
                        baseline, up(2 * T * mid * prevA + M * dr, 2 * T * N) - base[-2]
                    )
                base.append(baseline)
                gain.append(max(0, cap + 1 - baseline))
                cap = (baseline + 4 * cap) // 5
            U = max(1, -T * z)
            for j, tab in enumerate(data, 1):
                floor = max(cuts[j], m * m // T if j == 1 else 0)
                v = min(floor * z, T * z) - T * abs(x)
                if x >= 0:
                    d = (i - j) * m - (i - j - 1) * T
                    # x times transverse coordinate >= x*(d-A*z_j)/B
                    X = max(p[0] * T // p[2] + 1, -T)
                    g = max(0, X)
                    if d >= g:
                        v = max(v, min(z * floor, z * T) + x * (d - g))
                    if p[1] and q[1]:
                        v = max(
                            v,
                            min(
                                ((z * den - x * X) * level + T * d * x) // den
                                for den in [
                                    min(p[1] * T // p[2], q[1] * T // q[2]),
                                    high((p, q), 0, T),
                                ]
                                for level in [floor, T]
                            ),
                        )
                        if j <= 2 or i == 4 and j == 3:
                            for_den = [
                                min(p[1] * T // p[2], q[1] * T // q[2]),
                                high((p, q), 0, T),
                            ]
                            if all(z * den >= x * X for den in for_den):

                                def joint(den):
                                    A = z * den - x * X
                                    B = x * T
                                    if A == 0:
                                        return (B * d) // den
                                    if i == 4 and j == 3:
                                        r = round(T * (m / T) ** (1 / 3)) + 1
                                        assert r**3 >= m * T * T
                                        lo = max(
                                            floor,
                                            (4 * m * m - 3 * r * m) // T
                                            if 2 * m >= T
                                            else floor,
                                        )
                                        return (A * lo + B * m) // den
                                    if i == 4 and j == 1:
                                        if B**3 * m > A**3 * T:
                                            return (T * A + B * d) // den
                                        return (
                                            4 * B * m
                                            - 2 * B * (isqrt(B * m * T // A) + 1)
                                        ) // den
                                    L = (j - 1) * A + (i - j - 1) * B
                                    if L >= 2 * j * A:
                                        return (A * T + B * d) // den
                                    if L * T <= 2 * j * A * m:
                                        return (
                                            j * A * m * m + (B * (i - j) - L) * m * T
                                        ) // (den * T)
                                    return (
                                        4 * j * A * B * (i - j) * m - L * L * T
                                    ) // (4 * j * A * den)

                                v = max(v, min(map(joint, for_den)))
                for A, B, R in tab:
                    v = max(v, A * z + (B * bmin - R * r) // T)
                if j in leaves:
                    U = max(U, min(up(r - v, 2), score(j + 2, -T * z, r)))
                L.append(v)
                U = max(U, min(-v, score(j + 1, -T * z, r)))
            if arc:
                dual.append(0)
                rows.append((-z, -x))
                tang.append(max(U, cap))
                factors.append(max(U, baseline))
            U = max(U, cap)
            if prev:
                t0, U0, L0 = prev

                def cost(y, w):
                    A, B = t0 * w, t * y
                    return (A * A + A * B + B * B) * T**7 // (y * w) ** 3

                pos = min(
                    (cost(y, w) + 1 for y, w in zip(L0, L) if min(y, w) > 0),
                    default=None,
                )
                if pos is None:
                    return False
                tot += cost(U0, U) - 8 * pos
                if arc:
                    Y, W = U0, U
                    A, B = t0 * W, t * Y
                    V = (Y * W) ** 3
                    dual[-2] += (3 * A * A + 2 * A * B + B * B) * T**8 // (V * Y)
                    dual[-1] += (A * A + 2 * A * B + 3 * B * B) * T**8 // (V * W)
            prev = t, U, L
        if not arc:
            return tot > 0
        budget = tot * T + sum(
            d * (u - b) - 2 * max(u, T * N * 100)
            for d, u, b in zip(dual, tang, factors)
        )
        if budget <= 0:
            return False

        assert T * (base[0] + base[-1]) >= M * lens[0]
        starts = [(0, 0, 0, 0, 0)]
        for (z, x), d, v, g, l0 in zip(rows, dual, base, gain, lens):
            Z, X, V, G, R = starts[-1]
            starts.append((Z + z * d, X + x * d, V + v * d, G + g * d, R + l0 * d))

        def walk(a, b, c, d):
            # arc [l,u) with l in [a,b], u in [c,d]
            if d <= a or starts[d][3] - starts[a][3] < budget:
                return True
            if b < c:
                z, x, v, g, r = (y - x for x, y in zip(starts[b], starts[c]))
                if paid(
                    H - 1 - i,
                    M,
                    p,
                    q,
                    T * z,
                    T * x,
                    r,
                    budget + v + g + starts[a][3] - starts[d][3],
                ):
                    return True
                if a == b and c == d:
                    return False
            if b - a >= d - c:
                j = (a + b) // 2
                return walk(j + 1, b, c, d) and walk(a, j, c, d)
            j = (c + d) // 2
            return walk(a, b, c, j) and walk(a, b, j + 1, d)

        return walk(0, len(rows) - 1, 1, len(rows))

    step = b - a
    h = {2: 6, 3: 11, 4: 15, 5: 17, 6: 12, 7: 4}[i]
    if i == 4 and a > 4400:
        h = 10 if a > 4800 else 19
    if i == 5:
        h = 7 if a < 2600 else 13 if a < 4200 else 21
    if fan(18, h):
        return True
    if i == 5 and step <= 256 and any(fan(20, h1) for h1 in (5, 10, 16, 23)):
        return True
    if step >= 128 and i in (3, 4):
        return False
    if i in (3, 4, 5):
        if fan(20, h, True):
            return True
        if step >= 32 and i in (3, 4):
            return False
        for h1 in (13, 16, 10, 20, 24, 30, 36, 6):
            if fan(32, h1, True):
                return True
        return False
    return any(fan(24, h1) for h1 in (2, 1, 4, 7, 9, 11, 13, 16, 20, 24, 28, 32))


def run(i, leaves=()):
    def walk(b):
        if test(i, b, leaves):
            return 1
        a, c, m, M = b
        assert c - a > 1 and M - m > 100, (b, i)
        if (c - a) * T > (M - m) * P:
            d = (a + c) // 2
            return walk((a, d, m, M)) + walk((d, c, m, M))
        d = (m + M) // 2
        return walk((a, c, m, d)) + walk((a, c, d, M))

    return walk((0, 2 * P, T // 3, T))


def census():
    lib = runpy.run_path(str(base.parent / "ace-v4/multiratio/replay.py"))

    def hits(t):
        d = lib["depths"](lib["parent_array"](t))
        return (
            max(d) == 11
            and d.count(11) <= 2
            and d.count(10) == 1
            and all(d.count(j) == 1 for j in range(1, 8))
        )

    found = [i for i, t in enumerate(lib["trees_N"](13)) if hits(t)]
    assert found == [12474, 12480, 12484]
    print("Thirteen-label tree IDs", found)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    arc["stem"]["tr"]["constants"]()
    assert 4 * C(7, 3 * PI // 4) < 3 * T
    assert 8 * C(5, PI) < 3 * T
    census()
    counts = []
    for i in range(2, 8):
        counts.append(run(i))
        print("Crossing", i, counts[-1], flush=True)
    assert counts == [107, 245, 2913, 240, 90, 61]
    print("Closed boxes", sum(counts))
