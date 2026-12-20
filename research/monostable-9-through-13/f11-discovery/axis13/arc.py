from fractions import Fraction as Q
from pathlib import Path
from functools import cache
from math import isqrt, cos
import runpy

base = Path(__file__).resolve().parent.parent
stem = runpy.run_path(str(base / "stem10/check.py"))
T, PI, C, up, P, angle, high, rays, score = (
    stem[k] for k in ["T", "PI", "C", "up", "P", "angle", "high", "rays", "score"]
)
H = 11
cuts = [v * T // 100 for v in [100, 10, 16, 5, 13, 35, 55, 75]]


@cache
def coeff(i, u):
    q = Q(round(1000 * cos(u / i)), 1000)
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
    out = [[] for j in range(i - 1)]
    for u in [1.32, 1.54, 1.85]:
        (x, y, t), tab = coeff(i, u)
        E = T * T * x + T * z * y + t * (M if t >= 0 else m) ** 2
        if E < 0:
            return None
        for w, (a, b, h) in zip(out, tab, strict=True):
            w.append((a, b, isqrt(int(E * h)) + 3))
    return out


def test(i, box, H=H, cuts=cuts, leaves=(), free=0, leaf_bound=None, paired=None):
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
                baseline = up(M * score(H - i, -f, r), T)
                if len(base) >= 2:
                    prevA = base[-1]
                    baseline = max(
                        baseline,
                        2 * prevA
                        - base[-2]
                        - (2 * prevA // N if len(base) == N + 1 else 0),
                    )
                base.append(baseline)
                gain.append(max(0, cap - baseline))
                cap = (baseline + 2 * cap) // 3
            U = max(1, -T * z)
            if free:
                U = max(U, score(free + 1, -T * z, r))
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
                    upper = min(up(r - v, 2), score(j + 2, -T * z, r))
                    # A refinement cannot change the exterior maximum
                    # when the unrefined estimate is already dominated.
                    if leaf_bound is not None and upper > U:
                        upper = min(upper, leaf_bound(i, j, p, q, m, z, x, r, floor, v))
                    U = max(U, upper)
                L.append(v)
                U = max(U, min(-v, score(j + 1, -T * z, r)))
            if arc:
                if paired is not None:
                    # Guess a price including one external root leaf.
                    cap = max(cap, up(r - T * z, 2))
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
        if paired is not None:
            return paired[0](i, M, p, q, N, h, budget, rows, dual, factors)
        if budget <= 0:
            return False

        starts = [(0, 0, 0, 0)]
        for (z, x), d, v, g in zip(rows, dual, base, gain):
            Z, X, V, G = starts[-1]
            starts.append((Z + z * d, X + x * d, V + v * d, G + g * d))

        def walk(a, b, c, d):
            # arc [l,u) with l in [a,b], u in [c,d]
            if d <= a or starts[d][3] - starts[a][3] < budget:
                return True
            if b < c:
                z, x, v, g = (y - x for x, y in zip(starts[b], starts[c]))
                r = isqrt(T * T * (z * z + x * x)) + 1
                if M * score(H + 1 - i, high((p, q), T * z, T * x), r) < T * (
                    budget + v + g + starts[a][3] - starts[d][3]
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
    if paired is not None:
        assert H == 11 and not leaves and not free
        return any(fan(n, t, True) for n, t in paired[1])
    if H < 11:
        if any(fan(20, h) for h in (7, 13, 4, 17)):
            return True
        return step < 128 and any(fan(32, h, True) for h in (6, 8, 11, 16, 4, 21))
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


def run(i, *settings):
    def walk(b):
        if test(i, b, *settings):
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
            and d.count(11) == 1
            and all(d.count(j) == 1 for j in range(1, 8))
        )

    found = [i for i, t in enumerate(lib["trees_N"](13)) if hits(t)]
    assert found == [12474, 12480, 12483]
    print("Thirteen-label tree IDs", found)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    stem["tr"]["constants"]()
    assert 4 * C(7, 3 * PI // 4) < 3 * T
    assert 2 * C(5, PI) < T
    census()
    counts = []
    for i in range(2, 8):
        counts.append(run(i))
        print("Crossing", i, counts[-1], flush=True)
    assert counts == [107, 319, 2827, 216, 90, 61]
    print("Closed boxes", sum(counts))
