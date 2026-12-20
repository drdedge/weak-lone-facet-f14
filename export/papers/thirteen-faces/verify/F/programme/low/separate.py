"""The seven-edge low branch, inclinations in half-angle chart units."""

from pathlib import Path
import runpy

lib = runpy.run_path(str(Path(__file__).resolve().parent.parent / "split38/verify.py"))
T, P, ceil, angle, F, high, shared, rays, sector, restricted, isqrt, check, core = (
    lib[k]
    for k in "T P ceil angle F high shared rays sector restricted isqrt check core".split()
)
N = 30


def shrink(z, x, r, U):
    ans = F(3, -T * z, r)
    for i in range(51, 201):
        n = i * T // 200
        m = n - T // 200
        c, d = m * (2 * m - T) // T, n * (2 * n - T) // T
        if n * n - max(0, c, -d) ** 2 < (U * T // 100) ** 2:
            continue
        bound = x * (U * T // 100) - min(z * c, z * d)
        ans = max(ans, F(3, bound, ceil(n * r, T)))
    return ans


def gauge(H, D):
    global A, B, RR, tilt
    tilt = D
    RR = [
        (z, x, isqrt(T * T * (z * z + x * x + D * D * t * t)) + 1, t)
        for z, x, _, t in rays(N, H)
    ]
    B = [
        max(
            F(5 if x < 0 else 3, -T * z, r),
            340 * r // 1000,
            (430 * 16 * t + 60 * 16 * l) * T // 1000,
            (430 * x - 130 * z) * T // 1000,
        )
        for l, (z, x, r, t) in enumerate(RR, -N)
    ]
    A = sum(sector(RR[j][3], RR[j + 1][3], B[j], B[j + 1]) + 1 for j in range(2 * N))
    for j, (z, x, r, t) in enumerate(RR[:-1]):
        if x < 0 and RR[j + 1][1] < 0:
            B[j] = min(B[j], shrink(z, x, r, 47))


gauge(2, 0)
from functools import cache


@cache
def outer(h, U):
    rr = rays(N, h)

    def price(z, x, r, t):
        if x < 0:
            return F(5, -T * z, r)
        result = F(3, -T * z, r)
        for j in range(51, 201):
            n = T * j // 200
            l = n - T // 200
            b = l * (2 * l - T) // T
            d = n * (2 * n - T) // T
            q = min(T * U // 100, isqrt(n * n - max(0, b, -d) ** 2) + 1)
            score = x * q - min(z * b, z * d)
            result = max(result, F(3, score, ceil(n * r, T)))
        return min(result, F(5, -T * z, r))

    return rr, [price(*row) for row in rr]


def prepare(i, box, cutoff, threshold, h=0, U=28):
    rr, exterior = outer(h, U) if h else (RR, B)
    # If the third row is also near north, anchor at the fourth instead.
    CUT = [0, 0, 0, 0, T]
    beta = cutoff if i == 3 else 4200
    A0, B0, D0 = angle(beta)
    l, u, m, M = box
    a, b = angle(l), angle(u)
    c = ceil(T * a[0], a[2])
    C = T * b[0] // b[2]
    tail = 8 - i
    CUT[i] = T
    if l > beta:
        dot = max(0, a[0] * A0 + a[1] * B0)
        M = min(M, ceil(T * dot, a[2] * D0))
        if i == 3 and l >= 2 * beta:
            M = min(M, ceil(T * dot * (D0 + A0), 2 * a[2] * D0**2))
    if M < m:
        return None
    CUT[i - 1] = m * A0 // D0
    if l > beta:
        if dot <= 0:
            return None
        CUT[i - 1] = max(CUT[i - 1], m * A0 * a[2] // dot)
    CUT[1] = m * m // T
    M = min(M, F(i, c, T))
    if C > 0:
        M = min(M, ceil(CUT[i] * T, C))
    if c < 0:
        for q in (1, 2, 4, 6, 8, 12):
            r = isqrt((16 + q * q) * T * T + 8 * q * T * c) + 1
            M = min(M, ceil(F(i, 4 * c + q * T, r) - q * CUT[i - 1], 4))
    down = F(tail, -C, T)
    if 100 * down * M < 32 * T * T:
        return None
    scores = [T * F(j, -T, T) for j in (5, 4, 4)]
    scores += [M * F(j, -C, T) for j in (tail, tail - 1, tail - 2)]
    if sum(sorted(scores)[-3:]) < T * T:
        return None
    m = max(m, 32 * T * T // (100 * down))
    if M < m:
        return None
    Z = min(T * CUT[i], max(m * c, M * c))
    rows = [[] for _ in range(i)]
    for (x, y, d), tab in core["grids"](i):
        E = x * T * T + y * Z + d * (M if d > 0 else m) ** 2
        if E < 0:
            return None
        for j, (A0, B0, k) in enumerate(tab, 1):
            R = isqrt(int(E * k)) + 3
            if (A0 + R - CUT[j]) * T * T + B0 * Z < 0:
                return None
            rows[j].append((A0, B0, R))
    s = min(a[1] * T // a[2], b[1] * T // b[2])
    S = high(a, b, 0, T)
    lower = CUT[i - 1]
    A0, B0, D0 = angle(beta)
    den = c * A0 + S * B0
    if den <= 0:
        return None
    lower = max(lower, m * T * A0 // den)
    if lower > T:
        return None
    transverse_max = ceil(B0 * (A0 + D0) * T, 2 * D0**2) if i == 3 else ceil(T * B0, D0)
    axial = lower if c < 0 else T
    proj = max(0, (m * T - c * axial) // max(S, 1))
    if proj > transverse_max:
        return None
    off = isqrt(transverse_max**2 - proj**2) + 1
    data = []
    pos = 0
    last = None
    for idx, (z, x, r, t) in enumerate(rr):
        f = max(-r, -high(a, b, -z * T, -x * T))
        v = min(m * f, M * f) // T
        L = [T * z, v, -T * z // 3]
        out = exterior[idx]
        for j in range(1, i):
            floor = max(lower if j == i - 1 else CUT[j], m * m // T if j == 1 else 0)
            w = min(floor * z, T * z) - T * abs(x)
            if x >= 0 and s > 0:
                G = x * T
                aa = z * s - x * c
                bb = z * S - x * c
                d = (i - j) * m - (i - j - 1) * T
                w = max(
                    w,
                    min(
                        (min(aa * floor, aa * T) + G * d) // s,
                        (min(bb * floor, bb * T) + G * d) // S,
                    ),
                )
                if min(aa, bb) >= 0:
                    w = max(
                        w,
                        min(
                            core["corner"](z, x, aa, G, m, j, i - j) // s,
                            core["corner"](z, x, bb, G, m, j, i - j) // S,
                        ),
                    )
            if tilt:
                w -= (off if j == i - 1 else T) * tilt * t
            for A0, B0, R in rows[j]:
                w = max(w, A0 * z + (B0 * v - R * r) // T)
            L.append(w)
            if j >= 2:
                length = 1
                out = max(out, min(F(j + length + 1, -z * T, r), F(length + 1, -w, r)))
        if idx > N or h and idx > 0:
            t0, L0 = last
            cost = min(
                (sector(t0, t, h, g) for h, g in zip(L0, L) if h > 0 and g > 0),
                default=None,
            )
            if cost is None:
                return False
            pos += cost + 1
        last = t, L
        g = high(a, b, z * T, x * T)
        lo = max(-T, min((-g * T) // r, (-g * T) // (r - 1)))
        hi = min(T, max(ceil(-f * T, r), ceil(-f * T, r - 1)))
        data.append(
            (r, lo, hi, out, F(tail, -f, r), F(tail - 1, -f, r), F(tail - 2, -f, r))
        )
    return rr, M, tail, (0 if h else A - threshold) + 8 * pos, data


def long_pass(info, L=0, U=0, offset=2):
    rr, M, k, target, data = info
    caps = []
    outside = []
    prior = []
    for r, lo, hi, out, cap, prev, earlier in data:
        if L or U:
            cap = min(cap, restricted(k, k - offset, lo, hi, r, L, U))
            prev = max(
                earlier, min(prev, restricted(k - 1, k - offset, lo, hi, r, L, U))
            )
        outside.append(out)
        caps.append(ceil(M * cap, T))
        prior.append(ceil(M * prev, T))
    return shared(rr, outside, caps, prior, target)


def conditional(info, offset=2):
    stack = [(0, 2800), (2800, 0)]
    while stack:
        a, b = stack.pop()
        if long_pass(info, a, b, offset):
            continue
        if not b:
            if a >= 3500:
                return False
            m = 3500
        elif b - a > 50:
            m = (a + b) // 2
        else:
            return False
        stack.extend([(a, m), (m, b)])
    return True


def verify(i, cutoff, short, projected=0):
    threshold = ceil(A * short, 1000)
    stack = [(4200 if i == 3 else 0, 2 * P, T * 32 // 100, T)]
    amounts = [0, 0, 0]
    while stack:
        box = stack.pop()
        l, r, m, M = box
        result = None
        for h in [6, 4, 8, 10, 12, 14, 3, 16] if projected else [0]:
            info = prepare(i, box, cutoff, threshold, h, projected)
            if info is None:
                result = 0
                break
            if info and long_pass(info):
                result = 1
                break
            if info and r - l <= 128 and conditional(info):
                result = 2
                break
        if result is not None:
            amounts[result] += 1
        elif r - l <= 2:
            print("fail", i, cutoff, short, box, amounts, flush=True)
            return False
        elif (r - l) * T > (M - m) * P:
            x = (l + r) // 2
            stack.extend([(l, x, m, M), (x, r, m, M)])
        else:
            x = (m + M) // 2
            stack.extend([(l, r, m, x), (l, r, x, M)])
    print("pass", i, cutoff, short, amounts, flush=True)
    return True


if __name__ == "__main__":
    for i in (4, 3):
        gauge(2, 0)
        check(verify(i, 4096, 0, 47))
        for H, D, q in [(2, 0, 556), (2, 1, 560), (3, 1, 596)]:
            gauge(H, D)
            check(verify(i, 4096, q))
