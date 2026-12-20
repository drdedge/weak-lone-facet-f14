"""Second implementation. No imports from the generator or first reader."""

import json
from functools import cache, lru_cache
from fractions import Fraction
from itertools import combinations
from math import isqrt
from pathlib import Path

Q = Fraction
S = 100000000
K = 1 << 14


def require(t, *context):
    if not t:
        raise ArithmeticError(context)


def up(x, y):
    return (x + y - 1) // y


def read(name):
    def reject(s):
        raise ArithmeticError(s)

    return json.loads(
        Path(__file__).with_name(name).read_bytes(),
        parse_float=reject,
        parse_constant=reject,
    )


@cache
def circle(t):
    u = min(t, 2 * K - t)
    return (K * K - u * u) * (1 if t <= K else -1), 2 * K * u, K * K + u * u


def sup(ab, z, x):
    a, b = ab
    if x > 0 and a[0] * x >= a[1] * z and b[0] * x <= b[1] * z:
        return isqrt(x * x + z * z) + 1
    return max(up(z * c + x * s, d) for c, s, d in ab)


@cache
def pencil(n, j):
    if n == 1:
        return 0, S

    # Complex multiplication tracks cosine and sine/sin(theta)
    def evaluate(w):
        c, t = S, 0
        for _ in range(n):
            c, t = w * c - (S * S - w * w) * t, c + w * t
            if t <= 0:
                return None
        return c, t

    lo = 0
    hi = S
    while hi - lo > 1:
        trial = (hi + lo) // 2
        val = evaluate(trial)
        if val and val[0] * 4096 >= S ** (n + 1) * j:
            hi = trial
        else:
            lo = trial
    c, t = evaluate(hi)
    B = Q(hi ** (n - 1) * S, t)
    A = Q(hi, S) ** n - B * Q(c, S ** (n + 1))
    require(A >= 0 and B > 0)
    return 1 - int((-A * S) // 1), -int((-B * S) // 1)


def envelope(n, dot, r):
    if n == 1:
        return max(dot, 0)
    if dot >= r:
        return r
    dot = max(-r, dot)
    if n == 2:
        return up(dot + r, 2)
    if n == 4:
        return up(3 * r + dot + 4 * (1 + isqrt((r * r + dot * r) // 2)), 8)
    dot = max(dot, -r)
    a, b = pencil(n, max(-4095, 4096 * dot // r))
    return min(r, up(dot * b + r * a, S))


@cache
def inverse(n):
    # Eliminate the interior path variables with rational row operations.
    if n < 2:
        return []
    ans = []
    for v in (108, 69, 156):
        q = 1 - Q(v, 100 * n * n)
        A = [
            [2 * q if i == j else Q(-int(abs(i - j) == 1)) for j in range(n - 1)]
            + [Q(i == j) for j in range(n - 1)]
            for i in range(n - 1)
        ]
        for i in range(n - 1):
            require(A[i][i] > 0)
            A[i] = [x / A[i][i] for x in A[i]]
            for j in range(n - 1):
                if j != i:
                    A[j] = [x - A[j][i] * y for x, y in zip(A[j], A[i])]
        C = [row[n - 1 :] for row in A]
        tables = []
        for j, row in enumerate(C, 1):
            tables.append(
                (
                    int(S * row[0] * q**j),
                    int(S * row[-1] * q ** (j - n)),
                    q ** (2 * j) * row[j - 1],
                )
            )
        ans.append(
            (C[0][0], 2 * C[0][-1] / q**n, (C[-1][-1] - 2 * q) / q ** (2 * n), tables)
        )
    return ans


def price(t, u, y, z):
    # homogeneous sum of three monomials
    return S**6 * (t * t * z * z + t * u * y * z + u * u * y * y) // (y**3 * z**3)


def shared_gain(time, base, cap):
    # Enumerate both half-lines in slope at each adjacent pair.
    # At a gap between two slope cuts, combine left and right savings.
    n = len(time) // 2
    peak = list(map(max, base, cap))

    def savings(k, step):
        l = k + step
        D = time[k] * (l - n) - time[l] * (k - n)
        require(D == step * n)
        slope = step * (time[k] * cap[l] - time[l] * cap[k])
        intercept = step * (cap[k] * (l - n) - cap[l] * (k - n))
        y = peak[k]
        result = 0
        for j in range(k + step, n * 2 + 1 if step == 1 else -1, step):
            z = max(base[j], min(cap[j], up(intercept * time[j] + slope * (j - n), n)))
            t, u = time[j - step], time[j]
            result += price(t, u, y, z) - price(t, u, peak[j - step], peak[j])
            y = z
        return result

    # A balanced decision tree orders the comparisons even for nonconvex cap data.
    bound = None
    stack = [(1, len(time) - 2, 0, 0)]
    while stack:
        l, r, x, y = stack.pop()
        if bound is not None and x + y >= bound:
            continue
        if l == r:
            bound = x + y
        else:
            p = (l + r) // 2
            stack.append((l, p, x, savings(p, 1)))
            stack.append((p + 1, r, savings(p + 1, -1), y))
    return bound


@cache
def terms(k):
    return (
        [pencil(k, v) for v in [4096, 2600, 700, -1500, -3200]] if k > 1 else [(0, S)]
    )


def minimize(j, d, A, B, m, fine):
    # Quadratic lower bound. Use the exact continuous vertex.
    def solve(a, b, e, f):
        r = A * f
        h = a * r + e * b * B
        c = b * B * m * S
        if h >= 2 * r * S:
            return (c + S * (S * r - h)) // (b * f)
        if h <= 2 * r * m:
            return (c + m * (m * r - h)) // (b * f)
        return (4 * r * c - h * h) // (4 * r * b * f)

    h = (j - 1) * A + (d - 1) * B
    if h >= 2 * j * A:
        v = A * S + B * (d * m - (d - 1) * S)
    elif h * S <= 2 * j * A * m:
        v = (j * A * m * m - h * S * m) // S + B * d * m
    else:
        v = B * d * m - up(h * h * S, 4 * j * A)
    if fine:
        for a, b in terms(j):
            for e, f in terms(d):
                v = max(v, solve(a, b, e, f))
    return v


@cache
def directions(n, h):
    result = []
    for k in range(-n, n + 1):
        t = n - abs(k)
        z = 16 * t - h * k
        x = 16 * k + h * t
        result.append((z, x, t, isqrt(S * S * (x * x + z * z)) + 1))
    return result


def verify_box(box, threshold, branches, count, tag, turn=(), extra=0, band=0):
    i = len(branches) - 1
    l, b, r, R = box
    ab = circle(l), circle(b)
    (u, v, w), (U, V, W) = ab
    c = up(u * S, w)
    C = U * S // W
    s = min(v * S // w, V * S // W)
    top = sup(ab, 0, S)
    R = min(R, envelope(i, c, S))
    if C > 0:
        R = min(R, up(threshold[i] * S, C))
    if turn:
        threshold = threshold[:]
        for j in range(2, i):
            co, si, den = circle(turn[j - 2])
            threshold[j] = r * co // den
            if j + 1 == i and l > turn[j - 2]:
                R = min(R, up((u * co + v * si) * S, w * den))
    if c < 0:
        for t in [12, 8, 6, 4, 2, 1]:
            length = 1 + isqrt(S * (16 * S + t * (t * S + 8 * c)))
            R = min(R, up(envelope(i, t * S + 4 * c, length) - threshold[i - 1] * t, 4))
    depth = branches[i] + 1
    reach = envelope(depth, -C, S)
    if R < r or 3 * reach * R < S * S:
        return
    r = max(r, S * S // (3 * reach))
    zmax = min(S * threshold[i], c * (r if c < 0 else R))
    balls = [[] for _ in range(i)]
    for a0, a1, a2, coeff in inverse(i):
        E = a0 * S * S + a1 * zmax + max(a2 * R * R, a2 * r * r)
        if E < 0:
            return
        for j, (a, g, k) in enumerate(coeff, 1):
            radius = 3 + isqrt((k * E) // 1)
            if a + radius + g * zmax // S**2 < threshold[j]:
                return
            balls[j].append((a, g, radius))
    if tag == 0:
        require(count and depth > 1, box)
        other = max(
            [0]
            + [S * envelope(j + x + 1, -S, S) for j, x in enumerate(branches[:-1]) if x]
        )
        second = max(other, R * envelope(depth - 1, -C, S))
        first = max(other, reach * R)
        require(first + 2 * second < S * S, box, branches)
        return
    n, h, mode = tag
    require(2 <= n <= 256 and abs(h) <= 64 and 0 <= mode <= count)
    require(not mode or depth >= 2)
    require(mode != 2 or branches[0] > 0)
    floor = threshold[:i]
    if i > 1:
        floor[1] = max(floor[1], r * r // S)
    if i == 3 and c >= 0 and 2 * r > S:
        lower, upper = r, S
        for _ in range(15):
            a = (lower + upper) // 2
            z = max(floor[2], a * (2 * a - S) // S)
            # The tangent at the trial radius only helps if the directional
            # maximum has not passed its peak. Otherwise bound the entire slab.
            if 4 * a > 3 * S and (4 * a - 3 * S) ** 2 * a > S * c**2:
                z = max(floor[2], lower * (2 * lower - S) // S)
            if z > a or (
                S * z > c * r
                and S * r > c * z
                and (S * r - c * z) ** 2 > (a * a - z * z) * (S * S - c * c)
            ):
                lower = a
            else:
                upper = a
        floor[2] = max(floor[2], lower * (2 * lower - S) // S)

    times = []
    all_pos = []
    main = []
    others = []
    end = []
    early = []
    for z, x, t, length in directions(n, h):
        times.append(t)
        dot = -sup(ab, -z * S, -x * S)
        lo = dot * (r if dot >= 0 else R) // S
        g = sup(ab, z * S, x * S)
        witnesses = [S * z, lo, -S * z // 3, -g * (R if g >= 0 else r) // (3 * S)]
        exterior = max(1, envelope(1 + branches[0] - (mode == 2), -z * S, length))
        if extra:
            lengthcap, slack, width, ceiling, minimum, ball = exterior_rules[extra]
            a, b = [-width, -60, -23, 0, width][band : band + 2]
            witnesses.append(
                S * (min(a * x, b * x) + min(z * minimum, z * ceiling)) // 100
            )
            tilt = -min(x * a, x * b)
            if ball:
                exterior = max(
                    exterior,
                    up(
                        lengthcap * length
                        + S * (tilt - min(z * (lengthcap - slack), z * ceiling)),
                        200,
                    ),
                )
            else:
                exterior = max(
                    exterior, up(S * (tilt - min(z * minimum, z * ceiling)), 100)
                )
            if extra in (5, 6):
                perp = 171 if extra == 5 else 133
                exterior = max(
                    exterior, up(S * (perp * abs(x) - min(100 * z, lengthcap * z)), 100)
                )
        for j in range(1, i):
            k = i - j
            Z = floor[j]
            v = z * (Z if z >= 0 else S) - abs(x) * S
            if x >= 0 and s:

                def linear(y):
                    A = z * y - x * c
                    B = x * S
                    return (min(A * S, A * Z) + B * (k * r - (k - 1) * S)) // y

                v = max(v, min(linear(s), linear(top)))
                if min(z * s, z * top) >= x * c:
                    v = max(
                        v,
                        min(
                            minimize(j, k, z * y - x * c, x * S, r, n >= 24 and i >= 4)
                            // y
                            for y in [s, top]
                        ),
                    )
            for a, g, rho in balls[j]:
                v = max(v, a * z + (lo * g - rho * length) // S)
            witnesses.append(v)
            d = branches[j]
            cap = min(envelope(d + 1, -v, length), envelope(d + j + 1, -z * S, length))
            if turn and j >= 2:
                stop = turn[j - 2]
                q = circle(stop)
                edge = envelope(d + 1, sup((circle(0), q), -z * S, abs(x) * S), length)
                cap = min(cap, edge)
                if d:
                    for target in [stop // 2, stop * 4 // 5]:
                        endpt = circle(target)
                        part = envelope(
                            d + 1, sup((circle(0), endpt), -z * S, abs(x) * S), length
                        )
                        rest = up(edge * envelope(j, up(S * endpt[0], endpt[2]), S), S)
                        cap = min(cap, max(part, rest))
            if n >= 24 and d and s and cap > exterior:
                sub = 0
                low = r
                for high in range(13 * S // 20, S + 1, S // 20):
                    if high < low:
                        continue
                    Z1 = max(Z, low * (j * low - (j - 1) * S) // S)
                    low = high
                    if Z1 > high:
                        continue
                    v1 = max(
                        v,
                        z * (Z1 if z >= 0 else high)
                        - abs(x) * (1 + isqrt(high**2 - Z1**2)),
                    )
                    if x >= 0:
                        v1 = max(
                            v1,
                            min(
                                (
                                    (y * z - x * c) * ax
                                    + x * S * (k * r - (k - 1) * high)
                                )
                                // y
                                for y in (s, top)
                                for ax in (Z1, high)
                            ),
                        )
                    sub = max(sub, envelope(d + 1, -v1, up(high * length, S)))
                cap = min(cap, sub)
            exterior = max(exterior, cap)
        others.append(exterior)
        all_pos.append(witnesses)
        main.append(envelope(branches[0] + 1, -S * z, length))
        end.append(up(envelope(depth, -dot, length) * R, S))
        if mode:
            early.append(max(1, up(envelope(depth - 1, -dot, length) * R, S)))
    full = list(map(max, others, main, end))
    balance = 0
    for j in range(2 * n):
        a, b = times[j : j + 2]
        costs = [
            price(a, b, x, y) for x, y in zip(*all_pos[j : j + 2]) if x > 0 and y > 0
        ]
        require(costs, box)
        balance += price(a, b, *full[j : j + 2]) - 8 * (1 + min(costs))
    if balance <= 0 and mode:
        balance += shared_gain(times, list(map(max, early, others, main)), end)
        if mode == 2:
            balance += shared_gain(times, list(map(max, others, end)), main) - len(
                times
            )
    require(balance > 0, box, branches, tag, balance)


thresholds = {
    4: (100,),
    5: (100,),
    6: (35, 100),
    7: (40, 70, 100),
    8: (38, 55, 80, 100),
    9: (29, 40, 55, 79, 100),
    10: (23, 15, 36, 52, 70, 100),
    11: (16, 5, 13, 35, 55, 75, 100),
}


def cuts(h):
    return [S, S // 10] + [v * (S // 100) for v in thresholds[h]]


def stream(data, levels, D, U, start=(0, K * 2, S // 3, S), turn=(), extra=0, band=0):
    stack = [start]
    n = 0
    for tag in data:
        require(stack)
        box = stack.pop()
        if tag == -1:
            a, b, l, u = box
            j = 0 if (u - l) * K < (b - a) * S else 2
            mid = sum(box[j : j + 2]) // 2
            require(box[j] < mid < box[j + 1])
            stack.extend(
                (box[:j] + (mid,) + box[j + 1 :], box[: j + 1] + (mid,) + box[j + 2 :])
            )
        else:
            require(
                tag == 0
                or isinstance(tag, list)
                and len(tag) == 3
                and all(type(x) is int for x in tag)
            )
            verify_box(box, levels, D, U, tag, turn, extra, band)
            n += 1
    require(not stack and len(data) == 2 * n - 1)
    return n


def books():
    ans = []
    for name, data in read("spines.json").items():
        h, D, u = name.split("_")
        h = int(h)
        u = int(u)
        D = tuple(int(x) for x in D)
        require(
            h in thresholds
            and 0 <= u <= 2
            and 3 <= len(D) <= len(cuts(h))
            and D[-1] > 0
        )
        print(name, stream(data, cuts(h), D, u), flush=True)
        ans.append((h, D, u))
    return ans


@cache
def fork_grid(N, h, d, old):
    mesh = []
    for i in range(-N, N + 1):
        t = N - abs(i)
        z, x, y = (
            (S * (16 * t - h * i) * 16, S * 256 * i, S * (16 * t - h * i) * d)
            if N
            else (32 * S, h * S, d * S)
        )
        l = isqrt(x * x + y * y) + 1
        r = isqrt(x * x + y * y + z * z) + 1
        f = envelope(3 if old == 2 else 4, -z, r)
        if old == 5:
            f = max(f, up(147 * r + 76 * l - min(123 * z, 127 * z), 200))
        if old == 6:
            f = max(f, up(114 * l - min(100 * z, 146 * z), 100))
        mesh.append((z, x, y, r, t, f))
    return mesh


def limit(i):
    c, s, r = circle(i)
    u, v, d = circle(3072)
    top = envelope(3, up(c * S, r), S)
    if i > 3072:
        top = min(top, max(0, up((c * u + s * v) * S, r * d)))
    if i >= 6144:
        top = min(top, up(max(0, c * u + s * v) * S * (u + d), 2 * r * d * d))
    return top


@lru_cache(50000)
def project(angles, delta, azimuth, probe, side, k, old):
    N, h, d, axis = probe
    interval = tuple(map(circle, angles))
    if axis == 0:
        az = tuple(map(circle, azimuth))
    elif side == axis:
        az = ((1, 0, 1),) * 2
    else:
        az = tuple(
            (c * c - s * s, 2 * c * s, r * r) for c, s, r in map(circle, azimuth)
        )
    (C, _, D), (c, _, b) = interval
    if k > 0:
        u, _, v = circle(delta[0])
        cap = circle(delta[1])
        L = max(0, (c * S // b + cap[0] * S // cap[2]) // 2)
        H = (C * S // D + u * S // v + 2) // 2 + 1
        require(H >= 0)
    else:
        L = delta[0] * S // (2 * K)
        H = min(limit(angles[0]), up(delta[1] * S, 2 * K))
    out = []
    for z, x, y, r, _, _ in fork_grid(N, h, d, old):
        floor = -sup(az, -side * x, -y)
        p = max(-r, -sup(interval, -z, -floor))
        witness = min(L * p, H * p) // S
        if k < 0:
            out.append((up(H * envelope(-k, -p, r), S), witness, 0))
            continue
        h0 = up(H * envelope(k, -p, r), S)
        par = (z - sup(((1, 0, 1), cap), -p, isqrt((r - p) * (r + p)) + 1)) // 2
        if L > 0 and p > 0:
            anchor = min(
                ((z * a + floor * g) * (a * cap[2] + f * cap[0]))
                // (2 * f * f * cap[2])
                for a, g, f in interval
            )
            witness = max(witness, anchor)
        if H and p < r and k > 2:
            w = min(r, sup(interval, z, sup(az, side * x, y)))
            A, B = pencil(k, max(-4095, min(4096, -(p + w) * 2048 // r)))
            lam = max(1, (A * r - B * p) // (2 * H))
            # AM-GM on the positive factors, twice the radius and the support
            m = A * r + up(lam * S * u, v) + sup(interval, lam * S - B * z, -B * floor)
            h0 = min(h0, up(m * m, 8 * S * S * lam))
        out.append((h0, witness, par))
    return out


def evaluate_pair(box, probe, exponents, old):
    a, b, d, e, q = box
    n, h, y, frame = probe
    require(
        all(type(t) is int for t in probe)
        and n in range(129)
        and abs(h) <= 64
        and abs(y) <= 64
        and abs(frame) <= 1
    )
    left = project(a, d, q, probe, 1, exponents[0], old)
    right = project(b, e, q, probe, -1, exponents[1], old)
    values = []
    for (z, _, _, _, t, f), (u, r, p), (v, s, l) in zip(
        fork_grid(n, h, y, old), left, right, strict=True
    ):
        val = max(u, v, f, 1)
        if not n:
            require(max(z, r, p, s, l) > 3 * val)
            return
        values.append((t * 65536, val, [z, r, p, s, l, -z // 3]))
    net = 0
    for (i, x, X), (j, y, Y) in zip(values, values[1:]):
        upper = [price(i, j, c, d) for c, d in zip(X, Y) if min(c, d) > 0]
        require(upper)
        net += price(i, j, x, y) - 8 * (min(upper) + 1)
    require(net > 0, box, probe, net)


def fork(key, data):
    menu, code = data
    exps, old, start = {
        "55": ((4, 4), 5, 0),
        "64a": ((5, 3), 6, 3072),
        "64b": ((-4, 3), 6, 0),
        "65l": ((-4, 4), 2, 0),
        "56l": ((-3, 5), 2, 0),
    }[key]
    pending = [
        (
            (start, 2 * K),
            (3072 if key == "56l" else 0, 2 * K),
            (0, 2 * K),
            (0, 2 * K),
            (0, K),
        )
    ]
    n = 0
    for ch in code:
        require(pending)
        box = pending.pop()
        if ch == '"':
            lengths = [(b - a) * k for (a, b), k in zip(box, [5, 5, 2, 2, 4])]
            i = lengths.index(max(lengths))
            a, b = box[i]
            j = (a + b) // 2
            require(a < j < b)
            for sub in [(j, b), (a, j)]:
                pending.append(box[:i] + (sub,) + box[i + 1 :])
        elif ch == "#":
            a, b, d, e, q = box
            require(
                (key == "55" and a[1] < b[0])
                or b[0] + e[0] >= 2 * K
                or (
                    d[0] * S // (2 * K) > limit(a[0])
                    if exps[0] < 0
                    else a[0] + d[0] >= 2 * K
                )
            )
            n += 1
        else:
            v = ord(ch) - 36
            require(0 <= v < len(menu))
            evaluate_pair(box, tuple(menu[v]), exps, old)
            n += 1
    require(not pending and n * 2 - 1 == len(code))
    print(key, n, "paired leaves", flush=True)


def advance(data):
    for depth, height, l in [(1, 5, 3800), (2, 5, 4400), (1, 6, 5600)]:
        c, s, r = circle(l)
        require(c * 5 > 3 * r)
        z = Q(81, 64) if height == 5 else Q(3 * envelope(7, -S, S), S)
        if height == 5:
            require(
                100 * z <= 127
                and 100 * z * r <= 147 * c
                and 100 * z * (r - c) <= 24 * c
                and 100 * z * s <= 76 * c
            )
        else:
            require(100 * z <= 146 and 100 * z * s <= 114 * c)
        stream(
            data[str(depth) + str(height)],
            ([S, S // 10, S] if depth == 2 else [S, S]),
            (1,) + (0,) * (depth - 1) + (height,),
            0,
            (l, 2 * K, S // 3, S),
        )


exterior_rules = {
    2: (218, 58, 148, 160, 100, False),
    3: (184, 40, 113, 146, 100, True),
    5: (198, 54, 135, 146, 73, False),
    6: (166, 40, 108, 127, 76, True),
    7: (255, 83, 188, 173, 100, False),
}


def shifts():
    data = read("advance.json")
    for k, h, stop in [(1, 7, 6400), (2, 6, 6400), (1, 8, 7200), (3, 5, 6000)]:
        c = [S, S // 10, 0, S]
        c[k] = S
        branch = (1,) + (0,) * (k - 1) + (h,)
        stream(data[str(k) + str(h)], c, branch, 0, (stop, 2 * K, S // 3, S))
    ret = []
    for idx, k, h, t, stencils in [
        (2, 1, 7, 6400, ["305", "3004", "30003"]),
        (3, 1, 6, 5600, ["304", "3003"]),
        (5, 2, 6, 6400, ["304", "3003"]),
        (6, 3, 5, 6000, ["303"]),
        (7, 1, 8, 7200, ["026", "0205", "02004", "020003"]),
    ]:
        a, b, r = circle(t)
        ratio = Q(81, 64) if h == 5 else Q(3 * envelope(1 + h, -S, S), S)
        length, loss, width, high, low, ball = exterior_rules[idx]
        require(
            100 * ratio <= high
            and 100 * ratio * r <= length * a
            and width * a >= 100 * ratio * b
        )
        require(a * 5 > r * 3 and (low * r <= a * 100 if k > 1 else low <= 100))
        if ball:
            require(100 * ratio * (r - a) <= a * loss)
        if k >= 2:
            require(length**2 - 10000 <= (171 if k == 2 else 133) ** 2)
        levels = cuts(h)
        if h == 8:
            levels[4] = 70 * S // 100
        require(set(data.get(str(idx), {})) == set(stencils))
        checked = []
        for d in stencils:
            D = tuple(map(int, d))
            require(len(data[str(idx)][d]) == 4)
            for bnd in range(4):
                stream(data[str(idx)][d][bnd], levels, D, 0, extra=idx, band=bnd)
            checked.append(D)
        ret.append((idx, k, h, checked))
    print("old rows and changes of axis passed", flush=True)
    return ret


def additional():
    count = 0
    answer = []
    for name, code in read("extra.json").items():
        h, f, d, u = name.split("_")
        h = int(h)
        D = tuple(map(int, d))
        turn = ()
        lev = cuts(h)
        if "-" in f:
            turn = tuple(map(int, f.split("-")))
            require(
                len(turn) == len(lev) - 2
                and max(turn) < K
                and min(turn) == turn[-1] == 0
            )
            lev[2:] = [S] * len(turn)
        else:
            lev[2] = int(f) * S // 100
            require(0 <= lev[2] <= S)
        require(int(u) in (0, 1) and D[-1] >= 1 and 3 <= len(D) <= len(lev))
        start = turn[len(D) - 3] if turn else 0
        count += stream(code, lev, D, int(u), (start, 2 * K, S // 3, S), turn)
        answer.append((h, tuple(lev), turn, D, int(u)))
    print("additional leaves", count, flush=True)
    return answer


@cache
def weight(t):
    return sum(weight(v) for v in t) + 1


def ordered(n):
    # All shapes by leaf insertion. Sorting equal-size siblings uses
    # nested tuple order, while enumerating forests uses child ranks.
    def insert(t):
        yield ((),) + t
        for j, child in enumerate(t):
            for new in insert(child):
                yield tuple(
                    sorted(t[:j] + (new,) + t[j + 1 :], key=lambda v: (weight(v), v))
                )

    shapes = [()]
    rank = {(): 0}
    for count in range(2, n + 1):
        found = set(v for t in shapes for v in insert(t))
        shapes = sorted(found, key=lambda t: [(weight(v), rank[v]) for v in t])
        rank.update({t: i for i, t in enumerate(shapes)})
    require(len(shapes) == {12: 4766, 13: 12486}[n])
    return shapes


def chains(t):
    parents = []

    def visit(t, p):
        i = len(parents)
        parents.append(p)
        for child in t:
            visit(child, i)

    visit(t, -1)
    words = [()]
    for x in range(1, len(parents)):
        words.append(words[parents[x]] + (x,))
    return words


def tags(q, words):
    out = []
    for path in words:
        j = min(len(path), len(q))
        while j and path[j - 1] != q[j - 1]:
            j -= 1
        if j < len(path):
            out.append((j, len(path)))
    return out


def admits(D, count, slots):
    # Two scarce occurrences are reserved independently. Root-terminal
    # routing is restricted to a singleton off the root.
    n = len(D) - 1
    if count and sum(j == n and k == n + D[n] for j, k in slots) > 1:
        return False
    taken = 0
    for j, k in slots:
        if j == n:
            if k > n + D[n]:
                return False
        elif max([D[0] - (count == 2)] + [x + D[x] for x in range(1, j + 1)]) < k:
            if count != 2 or j or k != D[0]:
                return False
            taken += 1
    return taken <= 1


@cache
def possible(j, length, level, angle):
    if angle is not None:
        for i in range(0, angle, 400):
            a, _, d = circle(i)
            g, _, v = circle(min(angle, i + 400))
            if (
                3
                * envelope(j, up(a * S, d), S)
                * envelope(length + 1, up(-S * g, v), S)
                >= S * S
            ):
                return True
        return False
    for end in range(34, 101):
        b = end * S // 100
        a = b - S // 100
        z = max(level, a * (j * a - (j - 1) * S) // S)
        if b >= z and 3 * envelope(length + 1, -z, b) >= S:
            return True
    return False


def path_test(w, levels, turn, cover):
    seen = set()
    for mark in w:
        if len(mark) < 4:
            continue
        for j in range(1, min(len(levels) - 1, len(mark))):
            if not possible(
                j, len(mark) - j, levels[j], turn[j - 2] if turn and j >= 2 else None
            ):
                break
            path = mark[: j + 1]
            if path in seen:
                continue
            seen.add(path)
            side = tags(path, w)
            if not any(admits(D, u, side) for D, u in cover.get(j + 1, ())):
                return False
    return True


def paired(w):
    h = max(map(len, w))
    for H in (5, 6):
        k = h - H
        if k not in (0, 1, 2):
            continue
        root = max(w, key=len)[:k]
        if k and any(p[:k] != root for p in w if len(p) >= 2):
            continue
        if k and H == 6 and (k != 1 or sum(len(p) == 1 for p in w) > 1):
            continue
        deep = [p[k:] for p in w if len(p) >= k + 4]
        groups = {p[1] for p in deep}
        tall = {p[1] for p in deep if len(p) >= 5}
        if H == 5:
            if len(groups) <= 2:
                return True
            if len(tall) == 1 and len({p[0] for p in deep if p[1] not in tall}) == 1:
                return True
        elif (
            len(groups) <= 2
            and len(tall) == 1
            and len({p[2] for p in deep if p[1] in tall}) == 1
        ):
            return True
    return False


def classify(t, library, shifts):
    w = chains(t)
    h = max(map(len, w))
    if h <= 3:
        return True
    for (height, level, turn), cover in library.items():
        if height == h and path_test(w, level, turn, cover):
            return True
    if paired(w):
        return True
    for idx, k, H, tables in shifts:
        if h != k + H:
            continue
        stem = max(w, key=len)[:k]
        if any(p[:k] != stem[: len(p)] for p in w if idx != 3 or len(p) > 1):
            continue
        local = [p[k:] for p in w if p[:k] == stem]
        # Inspect every mark after changing roots.
        if all(
            admits(D, 0, tags(p[: len(D) - 1], local))
            for p in local
            if len(p) >= 4
            for D in tables
            if len(D) - 1 <= len(p)
        ):
            return True
    return False


def enumerate_all(stencils, extra, moves):
    library = {}
    all_stencils = extra + [(h, tuple(cuts(h)), (), D, u) for h, D, u in stencils]
    for h, lev, turn, D, u in all_stencils:
        library.setdefault((h, lev, turn), {}).setdefault(len(D) - 1, []).append((D, u))
    for n in (12, 13):
        shapes = ordered(n)
        if n == 12:
            failed = [
                i for i, t in enumerate(shapes) if not classify(t, library, moves)
            ]
            print(n, len(shapes) - len(failed), "excluded")
            print("open", failed)
            require(failed == [2551, 2743, 2923])
            require(all(min(map(weight, shapes[i])) > 1 for i in failed))
            print("Root-leaf padding verified for all smaller sizes.")
        else:
            for ids in read("bonus.json"):
                hits = [i for i in ids if classify(shapes[i], library, moves)]
                print("bonus", len(ids), len(hits), hits)


def determinant(x, y, z):
    return sum(x[i] * (y[i - 2] * z[i - 1] - z[i - 2] * y[i - 1]) for i in range(3))


def fixtures():
    import hashlib

    blob = Path(__file__).with_name("controls.json").read_bytes()
    require(
        hashlib.sha256(blob).hexdigest()
        == "c083af31920ed9db88849aeba5b345ad24e5df8a41712f890f4d8d4e1cbd5517"
    )
    for index, line in enumerate(blob.splitlines(), 1):
        planes = json.loads(line)

        def at(row, p):
            return sum(a * b for a, b in zip(row, p))

        corners = set()
        for triple in combinations(planes, 3):
            cols = list(zip(*triple))
            d = determinant(*cols[:3])
            if d:
                p = tuple(
                    Q(determinant(*(cols[:i] + cols[-1:] + cols[i + 1 : 3])), d)
                    for i in range(3)
                )
                if all(at(row, p) <= row[3] for row in planes):
                    corners.add(p)
        faces = []
        for row in planes:
            pts = [p for p in corners if at(row, p) == row[3]]
            j = next(i for i in range(3) if row[i])
            pts.sort(key=lambda p: (p[j - 2], p[j - 1]))

            def chain(points):
                side = []
                for p in points:
                    while len(side) > 1:
                        a, b = side[-2:]
                        if (b[j - 2] - a[j - 2]) * (p[j - 1] - a[j - 1]) > (
                            b[j - 1] - a[j - 1]
                        ) * (p[j - 2] - a[j - 2]):
                            break
                        side.pop()
                    side.append(p)
                return side[:-1]

            polygon = chain(pts) + chain(reversed(pts))
            require(len(polygon) == len(pts) >= 3)
            faces.append([(polygon[0], x, y) for x, y in zip(polygon[1:], polygon[2:])])
        mass = 0
        moment = [0, 0, 0]
        for face in faces:
            for tri in face:
                volume = abs(determinant(*tri))
                mass += volume
                for j in range(3):
                    moment[j] += volume * sum(p[j] for p in tri)
        O = [x / (4 * mass) for x in moment]
        rows = []
        for n in planes:
            g = n[-1] - at(n, O)
            require(g > 0)
            rows.append([v / g for v in n[:3]])
        stable = [
            i
            for i, x in enumerate(rows)
            if sum(at(x, y) >= at(x, x) for y in rows) == 1
        ]
        require(len(stable) >= (1 if len(rows) > 12 else 2))
        if index in [15]:
            require(len(corners) == 24 and stable == [0])
            print("halfturn14", "stable", stable)

        def relative(x):
            return tuple(a - b for a, b in zip(x, O))

        mesh = [
            [(abs(determinant(*map(relative, tri))), tri) for tri in face]
            for face in faces
        ]
        for x in rows:
            slack = {v: 1 - at(x, relative(v)) for v in corners}
            weights = []
            squared = []
            for face in mesh:
                w = z = 0
                for vol, (a, b, c) in face:
                    i, j, k = slack[a], slack[b], slack[c]
                    w += vol * (i + j + k)
                    z += vol * (i * i + j * j + k * k + i * j + j * k + i * k)
                weights.append(w / (3 * mass))
                squared.append(z / (4 * mass))
            require(sum(weights) == 1 and 27 * max(weights) <= 10 and min(weights) >= 0)
            require(max(squared) <= 1 and min(squared) >= 0 and sum(squared) <= 3)
            for i, col in enumerate(zip(*rows)):
                require(at(squared, col) == -x[i] == 3 * at(weights, col))
            # Check B(r) directly in the quadratic field by Horner's rule.
            L = max(slack.values())
            A, B, C = 3 * L - 4, 2 * L - 4, L - 4
            require(A > 0 and C <= 0)
            gap = 3 - sum(squared)
            u = v = 0
            for coeff in (9 * gap - 12, 12 * gap - 12, 10 * gap, 4 * gap, gap):
                u, v = coeff - C * v / A, u - B * v / A
            a = 2 * A * u - B * v
            require(
                (a >= 0 and (v >= 0 or a * a >= v * v * (B * B - 4 * A * C)))
                or (v >= 0 and a * a <= v * v * (B * B - 4 * A * C))
            )
    print(index, "controls passed")


def audit():
    fixtures()
    a, b, c = books(), additional(), shifts()
    d = read("forks.json")
    advance(d)
    for name in ("55", "64a", "64b"):
        fork(name, d[name])
    aux = read("lower.json")
    for name in ["65l", "56l"]:
        fork(name, aux[name])
    enumerate_all(a, b, c)


if __name__ == "__main__":
    try:
        audit()
    except (
        TypeError,
        KeyError,
        ValueError,
        IndexError,
        RecursionError,
        OSError,
    ) as error:
        raise ArithmeticError("bad input") from error
