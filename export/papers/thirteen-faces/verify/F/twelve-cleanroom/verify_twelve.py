"""Exact fixed-point bounds. All angular parameters use a rational half-angle chart."""

from functools import cache, lru_cache
from collections import Counter
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import json

old_caps = {
    2: (218, 58, 148, 160, 100, False),
    3: (184, 40, 113, 146, 100, True),
    5: (198, 54, 135, 146, 73, False),
    6: (166, 40, 108, 127, 76, True),
    7: (255, 83, 188, 173, 100, False),
}
shift = {
    2: (7, 1, 6400),
    3: (6, 1, 5600),
    5: (6, 2, 6400),
    6: (5, 3, 6000),
    7: (8, 1, 7200),
}
T = 10**8
P = 16384


def check(ok, *detail):
    if not ok:
        raise ArithmeticError(detail)


def ceil(a, b):
    return -(-a // b)


@cache
def angle(a):
    x = min(a, 2 * P - a)
    return ((1 if a <= P else -1) * (P**2 - x * x), 2 * P * x, P**2 + x * x)


def high(a, b, z, x):
    c, s, d = a
    C, S, D = b
    if x > 0 and x * c >= z * s and x * C <= z * S:
        return isqrt(z * z + x * x) + 1
    return max(ceil(z * c + x * s, d), ceil(z * C + x * S, D))


# Global upper tangents of the cosine-product functions
@cache
def tangent(k, j):
    # choose w with T_k(w) near j/4096, on the last increasing branch
    d = 10**8
    lo, hi = 0, d
    while lo + 1 < hi:
        w = (lo + hi) // 2
        a, b = 0, 1
        for _ in range(k - 1):
            a, b = b, 2 * w * b - d * d * a
            if b <= 0:
                break
        if b > 0 and (w * b - d * d * a) * 4096 >= j * d**k:
            hi = w
        else:
            lo = w
    w = hi
    a, b = 0, 1
    for _ in range(k - 1):
        a, b = b, 2 * w * b - d * d * a
        check(b > 0)
    return ceil(T * w ** (k - 1) * a, d ** (k - 2) * b) + 1, ceil(T * w ** (k - 1), b)


def F(k, z, r):
    if k == 1:
        return max(0, z)
    z = max(z, -r)
    if z >= r:
        return r
    if k == 2:
        return (r + z + 1) // 2
    if k == 4:
        return (3 * r + z + 4 * (isqrt(r * (r + z) // 2) + 1) + 7) // 8
    j = 4096 * z // r
    a, b = tangent(k, j if j > -4096 else -4095)
    return min(r, (a * r + b * z + T - 1) // T)


@cache
def energy(i, q):
    U = [0, 1]
    for _ in range(i):
        U.append(2 * q * U[-1] - U[-2])
    check(min(U[1 : i + 1]) > 0)
    return (U[i - 1] / U[i], 2 / (U[i] * q**i), -U[i + 1] / (U[i] * q ** (2 * i))), [
        (
            int(T * q**j * U[i - j] / U[i]),
            int(T * q ** (j - i) * U[j] / U[i]),
            q ** (2 * j) * U[j] * U[i - j] / U[i],
        )
        for j in range(1, i)
    ]


@cache
def grids(i):
    if i == 1:
        return []
    return [
        energy(i, Q(10000 * i * i - v, 10000 * i * i)) for v in (10800, 6900, 15600)
    ]


@cache
def rays(N, h):
    return [
        (
            16 * (N - abs(l)) - h * l,
            h * (N - abs(l)) + 16 * l,
            isqrt(T * T * (256 + h * h) * ((N - abs(l)) ** 2 + l * l)) + 1,
            N - abs(l),
        )
        for l in range(-N, N + 1)
    ]


def sector(a, b, u, v):
    x, y = a * v, b * u
    return (x * x + x * y + y * y) * T**6 // (u * v) ** 3


@cache
def slopes(j):
    if j == 1:
        return [(0, T)]
    return [tangent(j, k) for k in (4096, 2600, 700, -1500, -3200)]


def refined(A, B, m, j, h):
    # A*(s^2-a*s)/b + B*(m-e*s)/f
    best = -(10**40)
    for a, b in slopes(j):
        for e, f in slopes(h):
            L = A * f * a + B * b * e
            R = A * f
            n = T if L >= 2 * R * T else max(m, L // (2 * R))
            val = (R * n * n - L * n + B * b * m * T - R) // (b * f)
            best = max(best, val)
    return best


def corner(z, x, A, B, m, j, h):
    # minimize A z_j+B u.p, A,B nonnegative, over |p| in [m,1]
    L = (j - 1) * A + (h - 1) * B
    if L >= 2 * j * A:
        return A * T + B * (h * m - (h - 1) * T)
    n = max(m, L * T // (2 * j * A))
    return (j * A * n * n - L * n * T) // T + B * h * m - 1 - j * A // T


def side(j, h, m, c, s, S, floor, z, x, r, w, length):
    # norm slices + directional cap for a side branch
    if not s:
        return r
    best = 0
    for b in range(13, 21):
        n = T * b // 20
        if n < m:
            continue
        a = max(m, n - T // 20 if b > 13 else 0)
        Z = max(floor, a * (j * a - (j - 1) * T) // T)
        if Z > n:
            continue
        v = max(w, min(Z * z, n * z) - abs(x) * (isqrt(n * n - Z * Z) + 1))
        if x >= 0:
            d = h * m - (h - 1) * n
            v = max(
                v,
                min(
                    (min((z * y - x * c) * Z, (z * y - x * c) * n) + T * x * d) // y
                    for y in (s, S)
                ),
            )
        best = max(best, F(length + 1, -v, ceil(n * r, T)))
    return best


def test(i, cuts, D, unique, box, probe, old=0, turn=(), band=0):
    l, u, m, M = box
    a, b = angle(l), angle(u)
    c = ceil(T * a[0], a[2])
    C = T * b[0] // b[2]
    tail = D[i] + 1
    M = min(M, F(i, c, T))
    if C > 0:
        M = min(M, ceil(cuts[i] * T, C))
    if turn:
        cuts = cuts[:]
        for j in range(2, i):
            co, si, den = angle(turn[j - 2])
            cuts[j] = max(0, m * co // den)
            if j == i - 1 and l > turn[j - 2]:
                M = min(M, ceil(T * (a[0] * co + a[1] * si), den * a[2]))
    if c < 0:
        for t in (1, 2, 4, 6, 8, 12):
            r = isqrt((16 + t * t) * T * T + 8 * t * T * c) + 1
            M = min(M, ceil(F(i, 4 * c + t * T, r) - t * cuts[i - 1], 4))
    f = F(tail, -C, T)
    if M < m or 3 * M * f < T * T:
        return 0
    m = max(m, T * T // (3 * f))
    Z = min(T * cuts[i], max(m * c, M * c))
    rows = [[] for _ in range(i)]
    for (x, y, t), tab in grids(i):
        E = x * T * T + y * Z + t * (M if t > 0 else m) ** 2
        if E < 0:
            return 0
        for j, (A, B, k) in enumerate(tab, 1):
            R = isqrt(int(E * k)) + 3
            if (A + R - cuts[j]) * T * T + B * Z < 0:
                return 0
            rows[j].append((A, B, R))
    if probe == 0:
        # Distinct axial slots including individual and total caps
        if unique:
            rest = M * F(tail - 1, -C, T)
            free = max(F(j + 1 + D[j], -T, T) * T if D[j] else 0 for j in range(i))
            a1, a2, a3 = sorted([M * f, rest, rest, free, free, free], reverse=True)[:3]
            if min(a1 + a2 + a3, (10 * a1 + 10 * a2 + 7 * a3) // 9) < T * T:
                return 0
        return None
    s = min(a[1] * T // a[2], b[1] * T // b[2])
    S = high(a, b, 0, T)
    # parent norm lower bound via simultaneous pitch constraints
    lower = cuts[i - 1]
    if i == 3 and c >= 0 and m > T // 2:
        left, right = m, T
        for _ in range(15):
            mid = (left + right) // 2
            # p cos(g - acos(2p-1)) increases up to p=cos(g/3)^2.
            # Beyond that point use a uniform floor on [left, mid].
            rising = mid <= 3 * T // 4 or c * c * T >= mid * (4 * mid - 3 * T) ** 2
            radius = mid if rising else left
            Z = max(lower, radius * (2 * radius - T) // T)
            if (
                Z > mid
                or Z * T > m * c
                and m * T > Z * c
                and (Z * Z + m * m) * T * T - 2 * Z * m * c * T
                > mid * mid * (T * T - c * c)
            ):
                left = mid
            else:
                right = mid
        lower = max(lower, left * (2 * left - T) // T)

    def fan(N, h, arc):
        rr = rays(N, h)
        outside = []
        caps = []
        prior = []
        other = []
        small = []
        last = None
        pos = neg = 0
        for z, x, r, t in rr:
            f = -high(a, b, -z * T, -x * T)
            v = min(m * f, M * f) // T
            L = [
                T * z,
                v,
                -T * z // 3,
                (-max(m * high(a, b, z * T, x * T), M * high(a, b, z * T, x * T)))
                // (3 * T),
            ]
            out = max(1, F(D[0] + 1 - (arc == 2), -T * z, r))
            if old:
                norm, diff, width, z1, zmin, ball = old_caps[old]
                low, highx = [(-width, -60), (-60, -23), (-23, 0), (0, width)][band]
                L.append((min(z * zmin, z * z1) + min(x * low, x * highx)) * T // 100)
                u = -min(x * low, x * highx)
                if ball:
                    out = max(
                        out,
                        ceil(norm * r + (u - min(z * (norm - diff), z * z1)) * T, 200),
                    )
                    if old == 6:
                        out = max(
                            out, ceil((133 * abs(x) - min(z * 100, z * 166)) * T, 100)
                        )
                else:
                    out = max(out, ceil((u - min(z * zmin, z * z1)) * T, 100))
                    if old == 5:
                        out = max(
                            out, ceil((171 * abs(x) - min(100 * z, 198 * z)) * T, 100)
                        )
            if arc == 2:
                outer = F(D[0] + 1, -T * z, r)
            for j in range(1, i):
                floor = max(
                    lower if j == i - 1 else cuts[j], m * m // T if j == 1 else 0
                )
                w = min(floor * z, T * z) - T * abs(x)
                if x >= 0 and s > 0:
                    B = x * T
                    A = z * s - x * c
                    H = z * S - x * c
                    d = (i - j) * m - (i - j - 1) * T
                    low = min(
                        (min(A * floor, A * T) + B * d) // s,
                        (min(H * floor, H * T) + B * d) // S,
                    )
                    if min(A, H) >= 0:
                        low = max(
                            low,
                            min(
                                corner(z, x, A, B, m, j, i - j) // s,
                                corner(z, x, H, B, m, j, i - j) // S,
                            ),
                        )
                    if N >= 24 and i >= 4 and min(A, H) >= 0:
                        low = max(
                            low,
                            min(
                                refined(A, B, m, j, i - j) // s,
                                refined(H, B, m, j, i - j) // S,
                            ),
                        )
                    w = max(w, low)
                for A, B, R in rows[j]:
                    w = max(w, A * z + (B * v - R * r) // T)
                L.append(w)
                bound = F(D[j] + 1, -w, r)
                if turn and j >= 2:
                    q = angle(turn[j - 2])
                    support = high(angle(0), q, -z * T, abs(x) * T)
                    bound = min(bound, F(D[j] + 1, support, r))
                    if D[j] > 0 and -z * q[1] <= abs(x) * q[0]:
                        for start in (turn[j - 2] // 2, turn[j - 2] * 4 // 5):
                            e = angle(start)
                            bound = min(
                                bound,
                                max(
                                    F(
                                        D[j] + 1,
                                        high(angle(0), e, -z * T, abs(x) * T),
                                        r,
                                    ),
                                    ceil(
                                        F(D[j] + 1, support, r)
                                        * F(j, ceil(T * e[0], e[2]), T),
                                        T,
                                    ),
                                ),
                            )
                if N >= 24 and D[j] and bound > out:
                    bound = min(
                        bound, side(j, i - j, m, c, s, S, floor, z, x, r, w, D[j])
                    )
                out = max(out, min(F(j + D[j] + 1, -z * T, r), bound))
            cap = ceil(M * F(tail, -f, r), T)
            if arc == 2:
                small.append(max(out, cap))
                other.append(outer)
                out = max(out, outer)
            y = max(out, cap)
            if arc:
                outside.append(out)
                caps.append(cap)
                prior.append(max(1, ceil(M * F(tail - 1, -f, r), T)))
            if last is not None:
                t0, y0, L0 = last
                p = min(
                    (sector(t0, t, g, k) for g, k in zip(L0, L) if g > 0 and k > 0),
                    default=None,
                )
                if p is None:
                    return False
                pos += p + 1
                neg += sector(t0, t, y0, y)
            last = t, y, L

        if neg > 8 * pos:
            return True
        if arc and neg * 14 > 80 * pos:
            if arc == 2:
                gain = shared(rr, small, other, small, neg, True)
                return shared(rr, outside, caps, prior, 8 * pos - gain + len(rr))
            return shared(rr, outside, caps, prior, 8 * pos)
        return False

    N, h, arc = probe
    check(
        2 <= N <= 256 and abs(h) <= 64 and 0 <= arc <= unique and (arc != 2 or D[0] > 0)
    )
    check(not arc or (unique and tail >= 2))
    return probe if fan(N, h, arc) else None


def shared(rr, outside, caps, prior, target, exact=False):
    # On each closed interval of possible active constraints, the true
    # linear score is bounded by the extrapolated chords at both ends.
    N = len(rr) // 2
    base = list(map(max, outside, prior))
    full = list(map(max, base, caps))
    sums = [0]
    for j in range(2 * N):
        sums.append(sums[-1] + sector(rr[j][3], rr[j + 1][3], full[j], full[j + 1]))
    if not exact and sums[-1] > target:
        return True

    def gain(i, d):
        h = rr[i][3]
        p = i - N
        k = i + d
        g = rr[k][3]
        old = full[i]
        value = 0
        while 0 <= k <= 2 * N:
            t = rr[k][3]
            l = k - N
            v = ceil(
                d * ((t * (p + d) - l * g) * caps[i] + (h * l - p * t) * caps[i + d]), N
            )
            y = max(base[k], min(caps[k], v))
            value += sector(rr[k - d][3], t, old, y)
            k += d
            old = y
        return value - (sums[-1] - sums[i] if d == 1 else sums[i])

    need = target - sums[-1]

    def rec(l, u, left, right):
        if left + right > need:
            return True
        if l == u:
            return False
        mid = (l + u) // 2
        return rec(l, mid, left, gain(mid, 1)) and rec(
            mid + 1, u, gain(mid + 1, -1), right
        )

    if exact:
        best = sums[-1] * 100000

        def search(l, u, left, right):
            nonlocal best
            if left + right >= best:
                return
            if l == u:
                best = left + right
                return
            mid = (l + u) // 2
            search(l, mid, left, gain(mid, 1))
            search(mid + 1, u, gain(mid + 1, -1), right)

        search(1, 2 * N - 1, 0, 0)
        return best
    return rec(1, 2 * N - 1, 0, 0)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def cross(x, y):
    a, b, c = x
    u, v, w = y
    return b * w - c * v, c * u - a * w, a * v - b * u


def controls():
    from itertools import combinations
    from hashlib import sha256

    data = Path(__file__).with_name("controls.json").read_bytes()
    check(
        sha256(data).hexdigest()
        == "c083af31920ed9db88849aeba5b345ad24e5df8a41712f890f4d8d4e1cbd5517"
    )
    for idx, line in enumerate(data.splitlines(), 1):
        R = [tuple(Q(x, d) for x in (a, b, c)) for a, b, c, d in json.loads(line)]
        V = {}
        for a, b, c in combinations(R, 3):
            d = dot(a, cross(b, c))
            if not d:
                continue
            v = tuple(sum(t) / d for t in zip(cross(a, b), cross(b, c), cross(c, a)))
            gaps = [1 - dot(n, v) for n in R]
            if min(gaps) >= 0:
                V[v] = {i for i, g in enumerate(gaps) if not g}
        mesh = []
        for i in range(len(R)):
            face = [v for v in V if i in V[v]]
            check(len(face) >= 3)
            center = tuple(sum(t) / len(face) for t in zip(*face))
            facets = []
            for a, b in combinations(face, 2):
                if len(V[a] & V[b]) == 2:
                    facets.append((abs(dot(center, cross(a, b))), (center, a, b)))
            check(len(facets) == len(face))
            mesh.append(facets)
        total = sum(d for f in mesh for d, _ in f)
        check(total > 0)
        O = tuple(
            sum(d * sum(v[j] for v in tri) for f in mesh for d, tri in f) / (4 * total)
            for j in range(3)
        )
        g = [1 - dot(a, O) for a in R]
        check(min(g) > 0)
        rows = [tuple(x / y for x in a) for a, y in zip(R, g)]
        stable = [
            i
            for i, a in enumerate(rows)
            if all(dot(a, a) > dot(a, b) for b in rows if b != a)
        ]
        check(len(stable) >= 1 and (len(R) > 12 or len(stable) > 1))
        if idx >= 15:
            check((idx == 16 or len(stable) == 1) and len(V) == 24)
            print(("halfturn14", "wafer14")[idx - 15], "stable", stable)
        for a, slack, u in zip(R, g, rows):
            w = []
            z = []
            for f, r in zip(mesh, g):
                first = second = 0
                for d, tri in f:
                    h = [(1 - dot(a, v)) / slack for v in tri]
                    first += d * sum(h)
                    second += d * (sum(h) ** 2 + dot(h, h))
                w.append(r * first / (3 * total))
                z.append(r * second / (8 * total))
            check(min(w) >= 0 and 27 * max(w) <= 10 and sum(w) == 1)
            check(min(z) >= 0 and max(z) <= 1 and sum(z) <= 3)
            check(all(3 * dot(w, v) == dot(z, v) == -x for x, v in zip(u, zip(*rows))))
            # Range cap via comparison second moment with quadratic root r.
            S = max((1 - dot(a, v)) / slack for v in V)
            A, B, C = 3 * S - 4, 2 * S - 4, S - 4
            check(A > 0 and C <= 0)
            U = (2 * sum(z) + 2) / 5
            t = (6 * S * S - 10 * U) / A
            x = S * S - 10 * U - t * C
            y = 3 * S * S - 10 * U - t * B
            D = B * B - 4 * A * C
            v = 2 * A * x - B * y
            check(
                (v >= 0 or y * y * D >= v * v)
                if y >= 0
                else (v >= 0 and v * v >= y * y * D)
            )
    print(idx, "control bodies passed")


@cache
def orientation(q, ref, side):
    def point(d):
        c, s, r = angle(d)
        if ref == 0:
            return c, s, r
        if side == ref:
            return 1, 0, 1
        return r * r - 2 * s * s, 2 * c * s, r * r

    return tuple(map(point, q))


@cache
def mesh(N, h, d, free):
    if N == 0:
        z, x, y = T * 32, h * T, d * T
        r = isqrt(z * z + x * x + y * y) + 1
        return [(z, x, y, r, 1, F(free + 1, -z, r))]
    out = []
    for l in range(-N, N + 1):
        t = N - abs(l)
        z = (16 * t - h * l) * 16 * T
        x = 256 * l * T
        y = (16 * t - h * l) * d * T
        r = isqrt(z * z + x * x + y * y) + 1
        out.append((z, x, y, r, t, F(free + 1, -z, r)))
    return out


@lru_cache(60000)
def arm(k, box, q, side, probe):
    l, u, p, v = box
    a, b = angle(l), angle(u)
    e, f = angle(p), angle(v)
    n = max(0, (a[0] * T // a[2] + e[0] * T // e[2] + 2) // 2 + 1)
    m = max(0, (b[0] * T // b[2] + f[0] * T // f[2]) // 2)
    low = k < 0
    if low:
        k = -k
        n = min(ceil(v * T, 2 * P), F(3, ceil(T * a[0], a[2]), T))
        m = p * T // (2 * P)
        # turn from the depth-two row at index <= 3072
        C, S, D = angle(3072)
        if l > 3072:
            cap = max(0, ceil((a[0] * C + a[1] * S) * T, a[2] * D))
            n = min(n, cap, ceil(cap * (C + D), 2 * D) if l >= 6144 else T)
    N, h, d, ref = probe
    A, B = orientation(q, ref, side)
    out = []
    for z, x, y, r, t, _ in mesh(N, h, d, 3):
        w = -high(A, B, -x * side, -y)
        W = high(A, B, x * side, y)
        g = max(-r, -high(a, b, -z, -w))
        G = min(r, high(a, b, z, W))
        # lower bound on parent on the positive ray
        parent = (z - high((1, 0, 1), f, -g, isqrt(r * r - g * g) + 1)) // 2
        anchor = min(g * n, g * m) // T
        if low:
            out.append((ceil(n * F(k, -g, r), T), anchor, 0))
            continue
        if g > 0 and m:
            anchor = max(
                anchor,
                min(
                    ((z * c + w * s) * (c * f[2] + den * f[0])) // (2 * den**2 * f[2])
                    for c, s, den in (a, b)
                ),
            )
        cap = ceil(n * F(k, -g, r), T)
        if k > 2 and n and g < r:
            j = min(4096, max(-4095, (-g - G) * 2048 // r))
            X, Y = tangent(k, j)
            beta = max(1, (X * r - Y * g) // (2 * n))
            # T^2 times the sum of the two factors
            H = (
                X * r
                + high(a, b, beta * T - Y * z, -Y * w)
                + ceil(beta * T * e[0], e[2])
            )
            cap = min(cap, ceil(H * H, 8 * beta * T * T))
        out.append((cap, anchor, parent))
    return out


def pair(a, b, q, ks, free, probe):
    N, h, d, ref = probe
    m = mesh(N, h, d, free)
    A = arm(ks[0], a, q, 1, probe)
    B = arm(ks[1], b, q, -1, probe)
    prev = None
    total = 0
    for (z, x, y, r, t, f), (u, g, p), (v, k, o) in zip(m, A, B):
        if free in (5, 6):
            l = isqrt(x * x + y * y) + 1
            if free == 5:
                extra = ceil(147 * r - 123 * z + 76 * l + 4 * max(0, -z), 200)
            else:
                extra = ceil(114 * l - 100 * z + 46 * max(0, -z), 100)
            f = max(F(4, -z, r), extra)
        bound = max(f, u, v, 1)
        if not N:
            return 3 * bound < max(z, g, p, k, o)
        lower = [z, g, p, k, o, -z // 3]
        if prev:
            s, w, L = prev
            cost = min(
                (
                    sector(s * 65536, t * 65536, l, j)
                    for l, j in zip(L, lower)
                    if l > 0 and j > 0
                ),
                default=None,
            )
            if cost is None:
                return False
            total += sector(s * 65536, t * 65536, w, bound) - 8 * (cost + 1)
        prev = t, bound, lower
    return total > 0


@cache
def size(t):
    return 1 + sum(map(size, t))


@cache
def trees(n):
    def children(n, lo):
        if n == 0:
            yield ()
        for j in range(lo, n + 1):
            for t in trees(j):
                for f in children(n - j, j):
                    if not f or size(f[0]) != j or t <= f[0]:
                        yield (t,) + f

    return list(children(n - 1, 1))


def paths(t, p=()):
    yield p
    for j, c in enumerate(t):
        yield from paths(c, p + (j,))


def signature(p, q):
    j = next((i for i, (x, y) in enumerate(zip(p, q)) if x != y), min(len(p), len(q)))
    return j, len(q) - j


cuts = {
    4: [100, 10, 100],
    5: [100, 10, 100],
    6: [100, 10, 35, 100],
    7: [100, 10, 40, 70, 100],
    8: [100, 10, 38, 55, 80, 100],
    9: [100, 10, 29, 40, 55, 79, 100],
    10: [100, 10, 23, 15, 36, 52, 70, 100],
    11: [100, 10, 16, 5, 13, 35, 55, 75, 100],
}


def matches(D, U, G):
    i = len(D) - 1
    for (j, k), cnt in G.items():
        if k == 0:
            continue
        if j == i:
            if k > D[-1] or U and k == D[-1] and cnt > 1:
                return False
        elif not any(
            l + D[l] >= j + k
            and (not l == 0 or U != 2 or j + k < D[l] or j == 0 and cnt == 1)
            for l in range(j + 1)
        ):
            return False
    return True


def spine(key, stream, mode="", old=0, band=0):
    h, d, U = key.split("_")
    h, U = int(h), int(U)
    i = len(d) - 1
    D = tuple(map(int, d))
    check(h in cuts and 2 <= i < len(cuts[h]) and 1 <= D[-1] <= h - i and 0 <= U <= 2)
    levels, turn = settings(h, mode)
    if old == 7:
        levels[4] = 70
    params = i, [k * T // 100 for k in levels], D, U
    it = iter(stream)
    leaves = 0

    def walk(l, r, a, b):
        nonlocal leaves
        tag = next(it, None)
        check(tag is not None, key, "incomplete")
        if tag == -1:
            if (r - l) * T > (b - a) * P:
                j = (l + r) // 2
                check(l < j < r)
                walk(l, j, a, b)
                walk(j, r, a, b)
            else:
                j = (a + b) // 2
                check(a < j < b)
                walk(l, r, a, j)
                walk(l, r, j, b)
        else:
            check(
                type(tag) is int
                and tag == 0
                or type(tag) is list
                and len(tag) == 3
                and all(type(z) is int for z in tag)
            )
            check(
                test(*params, (l, r, a, b), tag, turn=turn, old=old, band=band)
                is not None,
                key,
                l,
                r,
                a,
                b,
                tag,
            )
            leaves += 1

    walk(turn[i - 2] if turn else 0, 2 * P, T // 3, T)
    check(next(it, None) is None and len(stream) == 2 * leaves - 1, key)
    return h, i, D, U, leaves


def load(name):
    return json.loads(
        Path(__file__).with_name(name).read_text(), parse_float=bad, parse_constant=bad
    )


def bad(value):
    raise ArithmeticError(value)


def replay_pair(key, data):
    specs = {
        "55": ((4, 4), 5),
        "64a": ((5, 3), 6),
        "64b": ((-4, 3), 6),
        "65l": ((-4, 4), 2),
        "56l": ((-3, 5), 2),
    }
    ks, free = specs[key]
    lo = 3072 if key == "64a" else 0
    menu, stream = data
    it = iter(stream)
    leaves = 0

    def rec(box):
        nonlocal leaves
        idx = ord(next(it, " ")) - 35
        check(-1 <= idx <= len(menu), key)
        a, b, p, v, q = box
        if idx == -1:
            j = max(
                range(5), key=lambda i: (box[i][1] - box[i][0]) * (5, 5, 2, 2, 4)[i]
            )
            l, r = box[j]
            m = (l + r) // 2
            check(l < m < r)
            for half in [(l, m), (m, r)]:
                rec(box[:j] + (half,) + box[j + 1 :])
            return
        leaves += 1
        if idx == 0:
            if (ks[0] == ks[1] and a[1] < b[0]) or b[0] + v[0] >= 2 * P:
                return
            if ks[0] > 0:
                check(a[0] + p[0] >= 2 * P)
            else:
                c, s, r = angle(a[0])
                C, S, D = angle(3072)
                bound = F(3, ceil(T * c, r), T)
                if a[0] > 3072:
                    bound = min(bound, max(0, ceil((c * C + s * S) * T, r * D)))
                if a[0] >= 6144:
                    bound = min(
                        bound, ceil(max(0, c * C + s * S) * T * (C + D), 2 * r * D**2)
                    )
                check(p[0] * T // (2 * P) > bound)
        else:
            probe = tuple(menu[idx - 1])
            N, h, d, ref = probe
            check(
                all(type(x) is int for x in probe)
                and 0 <= N <= 128
                and abs(h) <= 64
                and abs(d) <= 64
                and ref in (-1, 0, 1)
            )
            check(pair(a + p, b + v, q, ks, free, probe), key, box, probe)

    rec(
        ((lo, 2 * P), (3072 if key == "56l" else 0, 2 * P))
        + ((0, 2 * P),) * 2
        + ((0, P),)
    )
    check(next(it, None) is None and len(stream) == 2 * leaves - 1)
    print(key, leaves, "paired leaves", flush=True)


def advances(data):
    for i, H, l in [(1, 5, 3800), (2, 5, 4400), (1, 6, 5600)]:
        caps = [T, T // 10, T] if i == 2 else [T, T]
        it = iter(data[str(i) + str(H)])

        def visit(a, b, m, M):
            code = next(it, None)
            check(code is not None)
            if code != -1:
                check(
                    test(i, caps, (1,) + (0,) * (i - 1) + (H,), 0, (a, b, m, M), code)
                    is not None
                )
            elif (b - a) * T > (M - m) * P:
                k = (a + b) // 2
                check(a < k < b)
                visit(a, k, m, M)
                visit(k, b, m, M)
            else:
                k = (m + M) // 2
                check(m < k < M)
                visit(a, b, m, k)
                visit(a, b, k, M)

        visit(l, 2 * P, T // 3, T)
        check(next(it, None) is None)
        c, s, d = angle(l)
        Z = 81 * T // 64 if H == 5 else 3 * F(7, -T, T)
        check(5 * c > 3 * d)
        if H == 5:
            check(
                100 * Z * d <= 147 * c * T
                and 100 * Z * s <= 76 * c * T
                and 100 * Z * (d - c) <= 24 * c * T
                and 100 * Z <= 127 * T
            )
        else:
            check(100 * Z <= 146 * T and 100 * Z * s <= 114 * c * T)


def fork_route(t, h):
    paths0 = list(paths(t))
    for H in (5, 6):
        k = h - H
        if k not in range(3):
            continue
        if H == 6 and k and (k != 1 or len(t) > 1):
            continue
        root = max(paths0, key=len)[:k]
        if any(len(p) > 1 and p[:k] != root for p in paths0):
            continue
        pp = [p[k:] for p in paths0 if p[:k] == root]
        groups = {p[:2] for p in pp if len(p) >= 4}
        # Copy a child as an additional depth-two anchor. All selected
        # short groups below that child are then within three steps.
        if H == 5:
            five = {p[:2] for p in pp if len(p) == 5}
            if (
                len(groups) <= 2
                or len(five) == 1
                and len({p[:1] for p in groups - five}) == 1
            ):
                return "55"
        elif len(groups) <= 2:
            six = max(pp, key=len)[:2]
            if (
                all(len(p) <= 4 or p[:2] == six for p in pp)
                and len({p[:3] for p in pp if len(p) >= 4 and p[:2] == six}) == 1
            ):
                return "64"


def settings(h, mode):
    levels = cuts[h][:]
    angles = ()
    if "-" in mode:
        angles = tuple(map(int, mode.split("-")))
        check(
            len(angles) == len(levels) - 2
            and angles[-1] == 0
            and all(0 <= a < P for a in angles)
        )
        levels[2:] = [100] * len(angles)
    elif mode:
        levels[2] = int(mode)
        check(0 <= levels[2] <= 100)
    return levels, angles


@cache
def cannot_mark(h, mode, j, d):
    if j + d <= 3:
        return True
    levels, ang = settings(h, mode)
    if ang and j >= 2:
        c, _, r = angle(ang[j - 2])
        return all(
            3
            * F(d + 1, ceil(-angle(b)[0] * T, angle(b)[2]), T)
            * F(j, ceil(angle(a)[0] * T, angle(a)[2]), T)
            < T * T
            for a, b in (
                (a, min(ang[j - 2], a + 400)) for a in range(0, ang[j - 2], 400)
            )
        )
    for k in range(33, 100):
        l = k * T // 100
        r = l + T // 100
        z = max(levels[j] * T // 100, l * (j * l - (j - 1) * T) // T)
        if z <= r and F(d + 1, -z, r) * 3 >= T:
            return False
    return True


def dispatch(t, profiles):
    pp = list(paths(t))
    h = max(map(len, pp))
    if h < 4:
        return "shallow"
    if h not in cuts:
        return None
    for mode, groups in profiles.get(h, {}).items():
        needed = set()
        for p in pp:
            if len(p) < 4:
                continue
            for i in range(2, min(len(p) + 1, len(cuts[h]))):
                if cannot_mark(h, mode, i - 1, len(p) - i + 1):
                    break
                needed.add(p[:i])
        for p in needed:
            G = Counter(signature(p, q) for q in pp)
            if not any(matches(D, U, G) for D, U in groups.get(len(p), ())):
                break
        else:
            return "spine"
    return fork_route(t, h) or moved(t, h)


def inventory():
    profiles = {}
    total = 0
    for file in ("spines.json", "extra.json"):
        for key, data in load(file).items():
            h, *options, d, u = key.split("_")
            h, U, D = int(h), int(u), tuple(map(int, d))
            mode = "".join(options)
            total += spine(f"{h}_{d}_{U}", data, mode)[-1]
            profiles.setdefault(h, {}).setdefault(mode, {}).setdefault(
                len(d) - 1, []
            ).append((D, U))
    print("spine leaves", total, flush=True)
    return profiles


def census(profiles):
    for n in [12, 13]:
        all_trees = trees(n)
        check(len(set(all_trees)) == len(all_trees) == {12: 4766, 13: 12486}[n])
        if n == 12:
            claims = [dispatch(t, profiles) for t in all_trees]
            remain = [i for i, t in enumerate(claims) if not t]
            print(n, len(all_trees) - len(remain), "excluded,", len(remain), "open")
            print("open", remain)
            print(Counter(claims))
            check(remain == [2551, 2743, 2923], "unexpected unresolved inventory")
            check(all(() not in all_trees[i] for i in remain))
            print("Every tree with a root leaf excluded. Padding covers 4 through 11.")
        else:
            for ids in load("bonus.json"):
                result = [i for i in ids if dispatch(all_trees[i], profiles)]
                print("bonus", len(ids), len(result), result)


def moves():
    data = load("advance.json")
    for i, H, l in [(1, 7, 6400), (1, 8, 7200), (2, 6, 6400), (3, 5, 6000)]:
        key = str(i) + str(H)
        it = iter(data[key])
        levels = [T, T // 10, 0, T]
        levels[i] = T

        def rec(a, b, m, M):
            z = next(it, None)
            check(z is not None)
            if z != -1:
                check(
                    test(i, levels, (1,) + (0,) * (i - 1) + (H,), 0, (a, b, m, M), z)
                    is not None,
                    key,
                )
                return
            if (b - a) * T > (M - m) * P:
                mid = (a + b) // 2
                check(a < mid < b)
                rec(a, mid, m, M)
                rec(mid, b, m, M)
            else:
                mid = (m + M) // 2
                check(m < mid < M)
                rec(a, b, m, mid)
                rec(a, b, mid, M)

        rec(l, 2 * P, T // 3, T)
        check(next(it, None) is None)
    required = {
        2: ["305", "3004", "30003"],
        3: ["304", "3003"],
        5: ["304", "3003"],
        6: ["303"],
        7: ["026", "0205", "02004", "020003"],
    }
    for j, (height, labels, limit) in shift.items():
        check(set(data.get(str(j), {})) == set(required[j]))
        z = 81 * T // 64 if height == 5 else 3 * F(height + 1, -T, T)
        a, b, c = angle(limit)
        norm, diff, width, z1, zmin, ball = old_caps[j]
        check(
            5 * a > 3 * c
            and z * 100 <= z1 * T
            and z * c * 100 <= norm * T * a
            and z * b * 100 <= width * T * a
        )
        if ball:
            check(100 * z * (c - a) <= diff * T * a)
        check(zmin * c <= a * 100 if labels > 1 else zmin <= 100)
        if j in (5, 6):
            check(norm**2 <= 100**2 + (171 if j == 5 else 133) ** 2)
        for d, streams in data[str(j)].items():
            check(len(streams) == 4)
            for band, codes in enumerate(streams):
                spine(f"{height}_{d}_0", codes, "", j, band)
    print("advanced roots checked", flush=True)


def moved(t, h):
    pp = list(paths(t))
    main = max(pp, key=len)
    for j, (height, k, _) in shift.items():
        if height + k != h:
            continue
        if any(p[:k] != main[:k] for p in pp if len(p) >= k or p != main[: len(p)]):
            if j != 3 or any(p[0] != main[0] for p in pp if len(p) > 1):
                continue
        pts = [p[k:] for p in pp if p[:k] == main[:k]]
        if j == 7:
            if all(p[:1] == main[k : k + 1] for p in pts if p) and all(
                p[:5] == main[k : k + min(5, len(p))] for p in pts if len(p) >= 4
            ):
                return "shift"
        elif all(
            p[: min(len(p), height - 3)] == main[k : k + min(len(p), height - 3)]
            for p in pts
            if len(p) >= 4
        ):
            return "shift"
    return None


def replay():
    controls()
    profiles = inventory()
    moves()
    data = load("forks.json")
    advances(data)
    for key in ("55", "64a", "64b"):
        replay_pair(key, data[key])
    lower = load("lower.json")
    for key in ("65l", "56l"):
        replay_pair(key, lower[key])
    census(profiles)


if __name__ == "__main__":
    try:
        replay()
    except (
        KeyError,
        IndexError,
        TypeError,
        ValueError,
        OSError,
        RecursionError,
    ) as exc:
        raise ArithmeticError("invalid certificate") from exc
