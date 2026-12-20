"""h39check.py: our own exact verifier of the two 5+7 domain certificates h39cert.txt (long third
radius, h39domain.md) and h39angle.txt (long third cotangent floor, h40lower.md).

Clean room. The certificate files are read from proof-data.zip with zipfile and parsed as JSON data.
The checks below are written from the mathematics re-derived in README.md section 3.4 (not from
the archive's replay program). Everything is exact: Fractions, integer square roots rounded
outward, and integer bisection of the cubic 4u^3 - 3u = c.

usage: python3 -IB h39check.py proof-data.zip {cert|angle} [--neg KIND]
  --neg val    : raise the certified value of the tightest box by 1e-8 above our own minimum -> must FAIL
  --neg ord    : raise every negative-side ordinate of the tightest box by 1 % (clipped to the
                 cap C(t)) -> the support test must FAIL
  --neg drop   : drop the last box of suffix 5 -> coverage must FAIL
  --neg beta   : use beta = .62 in place of .60 -> must FAIL
"""
import sys, json, zipfile, hashlib
from fractions import Fraction as Fr
from math import isqrt

ZIP, MODE = sys.argv[1], sys.argv[2]
NEG = sys.argv[sys.argv.index('--neg') + 1] if '--neg' in sys.argv else None
U8 = 10 ** 8
BETA = Fr(62, 100) if NEG == 'beta' else Fr(3, 5)
S = 1 << 96                     # square-root scale
TIMES = [0, 30, 60, 80, 100, 120, 140, 155, 170, 185, 198, 210, 220, 228, 236]
if MODE == 'angle':
    TIMES = TIMES[:10] + [195, 203, 210, 215]
TIMES = [Fr(t, 100) for t in TIMES]
DOM = {5: ((-44, 100), (170, 100), (0, 1), (8, 100), (128205, 100000), (1493, 1000)),
       4: ((8, 100), (1334, 1000), (0, 1), (8, 100), (1, 1), (1283, 1000)),
       3: ((-9, 100), (162, 100), (0, 1), (8, 100), (1, 1), (1283, 1000))}
if MODE == 'angle':
    DOM[5] = ((-44, 100), (-14, 100), (0, 1), (8, 100), (106940, 100000), (1283, 1000))
DOM = {j: tuple(Fr(*x) for x in d) for j, d in DOM.items()}
DEPTH = {5: 3, 4: 2, 3: 3}                 # pivot depth i for suffix order j
LPRED = {5: Fr(4, 5), 3: Fr(4, 3)}         # lower bound on the predecessor's cotangent B_2


def slo(x):
    x = Fr(x)
    assert x >= 0
    return Fr(isqrt(x.numerator * S * S // x.denominator), S)


def shi(x):
    r = slo(x)
    return r if r * r == x else r + Fr(1, S)


_g = {}


def genc(b):
    """enclosure of g = sqrt(1+b^2)"""
    if b not in _g:
        _g[b] = (slo(1 + b * b), shi(1 + b * b))
    return _g[b]


_H = {}


def Henc(j, b):
    """enclosure [lo, hi] of H_i(b) = g / G_i(b/g), i = pivot depth; plus a lower bound on u for depth 3."""
    key = (j, b)
    if key in _H:
        return _H[key]
    glo, ghi = genc(b)
    if DEPTH[j] == 2:
        # G_2(c) = (1+c)/2  =>  H_2 = 2 g^2/(g+b) = 2 (1+b^2)(g-b)
        out = (2 * (1 + b * b) * (glo - b), 2 * (1 + b * b) * (ghi - b), None)
    else:
        # G_3(c) = u^3, 4u^3-3u = c, u in [1/2,1] (increasing branch); c = b/g
        clo = b / ghi if b >= 0 else b / glo
        chi = b / glo if b >= 0 else b / ghi
        N = 1 << 64

        def phi(U):          # 4u^3-3u at u = U/N, as a Fraction
            return Fr(4 * U ** 3 - 3 * U * N * N, N ** 3)
        lo, hi = N // 2, N   # phi(lo) = -1 <= clo
        while hi - lo > 1:   # largest U with phi(U) <= clo
            m = (lo + hi) // 2
            if phi(m) <= clo:
                lo = m
            else:
                hi = m
        ulo = Fr(lo, N)
        lo2, hi2 = N // 2, N  # smallest U with phi(U) >= chi
        assert phi(hi2) >= chi
        while hi2 - lo2 > 1:
            m = (lo2 + hi2) // 2
            if phi(m) >= chi:
                hi2 = m
            else:
                lo2 = m
        uhi = Fr(hi2, N)
        assert Fr(1, 2) <= ulo <= uhi <= 1
        out = (glo / uhi ** 3, ghi / ulo ** 3, ulo)
    _H[key] = out
    return out


def above_cos_pi_over(j, v):
    """exact test v > cos(pi/j) for j = 3, 4, 5"""
    if j == 3:
        return 2 * v > 1
    if j == 4:
        return 2 * v * v > 1
    if j == 5:
        return 4 * v - 1 > 0 and (4 * v - 1) ** 2 > 5
    raise ValueError(j)


def cheb(j, v):
    T = [Fr(1), v]
    U = [Fr(1), 2 * v]
    for n in range(1, j):
        T.append(2 * v * T[n] - T[n - 1])
        U.append(2 * v * U[n] - U[n - 1])
    return T[j], U[j - 1]


def tangent(j, v):
    """G_j(X) <= A + D X on [-1,1]: tangent of the concave G_j at x = T_j(v), v in (cos(pi/j), 1]."""
    assert 0 < v <= 1 and above_cos_pi_over(j, v), ('tangent point', j, v)
    x, u = cheb(j, v)
    assert u > 0 and -1 < x <= 1
    D = v ** (j - 1) / u
    A = v ** j - x * D
    assert A >= 0 and D > 0
    return A, D


def cap(t):
    return min(Fr(155, 100) + t / 2, Fr(19, 10))


def prefix_checks(log):
    """first poles (diameter ball) and second poles (d_2 >= 4/sqrt 41, r_2 <= (1+d_2)/2):
    q.Y < 1 for every Y = -tJ + hD_i, 0 <= t <= Tmax, |h| <= cap(t), z <= .08."""
    zmax = Fr(8, 100)
    # d0 = 4/sqrt(41): .624 <= d0 <= .625 and sqrt(1-d0^2) = 5/sqrt(41) <= .781
    assert Fr(624, 1000) ** 2 <= Fr(16, 41) <= Fr(625, 1000) ** 2 and Fr(25, 41) <= Fr(781, 1000) ** 2
    worst1 = worst2 = Fr(-10)
    for t in (Fr(0), Fr(7, 10), TIMES[-1]):     # piece ends of cap (convex on each piece)
        h = cap(t)
        ty = shi(h * h + BETA ** 2 * zmax * t * t)          # >= transverse norm of Y
        first = (shi(ty * ty + t * t) - t) / 2               # (|Y| - t)/2
        second = Fr(1625, 2000) * (Fr(781, 1000) * ty - Fr(624, 1000) * t)
        assert first < 1 and second < 1, (t, first, second)
        worst1, worst2 = max(worst1, first), max(worst2, second)
    log(f'prefix: first-pole support <= {float(worst1):.6f} < 1, second-pole support <= {float(worst2):.6f} < 1')
    if MODE == 'angle':
        # h40lower: k_L >= 82 g u^3 / ((sqrt41 + 4)(5 + 4b)) at b = -.14 exceeds 1.06940
        b = Fr(-14, 100)
        _, _, ulo = Henc(5, b)
        r41lo, r41hi = slo(41), shi(41)
        glo, _ = genc(b)
        val = 82 * glo * ulo ** 3 / ((r41hi + 4) * (5 + 4 * b))
        assert val > DOM[5][4], val
        log(f'h40lower floor at b=-.14: k_L >= {float(val):.8f} > {float(DOM[5][4])}')


def negative_side(j, bs, zs, k, table, rows_log):
    """returns the two piecewise-linear ordinate integrals N(b0), N(b1) at this k end"""
    assert len(table) == 2 + len(TIMES)
    times = [Fr(0), TIMES[-1]] + TIMES
    b0, b1 = bs
    gl = [genc(b) for b in bs]
    dg = max(g[1] for g in gl) - min(g[0] for g in gl)      # >= |g(b1) - g(b0)|
    db2 = Fr(3, 4) * (b1 - b0) ** 2                          # H'' <= 6
    rhs = [k * (Henc(j, b)[0] - db2) for b in bs]
    ords = ([], [])
    for l, (t, (v, h0, h1)) in enumerate(zip(times, table)):
        v, h0, h1 = Fr(v, U8), Fr(h0, U8), Fr(h1, U8)
        A, D = tangent(j, v)
        if l < 2:
            assert h0 == h1 == Fr(-19, 10)
        else:
            assert 0 < min(h0, h1) and max(h0, h1) <= cap(t)
            ords[0].append(h0)
            ords[1].append(h1)
        pen = A * dg * abs(h1 - h0) / 4
        for i, h in enumerate((h0, h1)):
            m02 = t * t + h * h
            for z in zs:
                m = shi(m02) + (BETA ** 2 * z * t * t / (2 * slo(m02)) if t else 0)   # >= |Y|
                cz = (1 - z / 2) * h if h > 0 else slo(1 - zs[1]) * h            # >= c h
                lhs = A * gl[i][1] * m + D * (cz - t * (bs[i] + BETA * z)) + pen
                rows_log.append(rhs[i] - lhs)
                assert lhs <= rhs[i], ('negative side', j, l, i, z, float(lhs), float(rhs[i]))
    out = []
    for ys in ords:
        tot = Fr(0)
        for a, c, ya, yc in zip(TIMES, TIMES[1:], ys, ys[1:]):
            s = (yc - ya) / (c - a)
            tot += 4 * (ya - s * a) * (c ** 3 - a ** 3) + 3 * s * (c ** 4 - a ** 4)   # 12 int t^2 h
        out.append(tot)
    return out


def ball_test(bs, zs, k1, f, h):
    """short second pivot: the first pole's positive line is <= h at x = f (and q1.J <= 1)."""
    b1 = bs[1]
    assert bs[0] >= 0
    glo1, ghi1 = genc(b1)
    dstar = b1 / glo1                         # >= max d = b/g on the box
    tau = (1 + dstar) / k1 - dstar            # <= R.n for every (d, k) in the box
    wst = slo(1 - zs[1]) / ghi1               # <= n.D_i = c/g
    assert 0 < tau <= 1 and 0 < wst < 1
    assert tau * wst - shi((1 - tau * tau) * (1 - wst * wst)) > BETA * shi(zs[1])   # => 2 q1.D_i > beta s
    Qhi = (1 + BETA ** 2 * zs[1]) * f * f + h * h
    for b in bs:
        for z in zs:
            num = (b + BETA * z) * f + h * slo(1 - z)
            assert num > 0
            P = num / genc(b)[1]              # <= n.X at this corner (P >= 0)
            lhs = tau * P - (2 - f)
            assert lhs >= 0 and lhs * lhs >= (1 - tau * tau) * (Qhi - P * P)


def predecessor_test(j, bs, zs, k, f, h, lam):
    """third pivots: the predecessor's positive line is <= h at x = f (and q2.J <= 1)."""
    b0, b1 = bs
    assert lam > 0 and h >= 0
    ming2 = 1 + (0 if b0 <= 0 <= b1 else min(b0 * b0, b1 * b1))
    assert lam * ming2 >= k * max(Henc(j, b)[1] for b in bs)                  # q2.B >= 1/lam
    assert 1 / lam > max(b1, 0) + Fr(2, 3) * BETA * (shi(zs[1]) + zs[1])       # => q2.J <= 1
    F = LPRED[j] * (f - b1 * lam)
    assert F > 0
    for z in zs:
        R = F * F - z * (lam - BETA * f) ** 2
        assert R > 0 and h >= lam * (1 - z / 2) - slo(R)


def verify(row, rows_log):
    j, box, val, n, ys, tables = row
    assert type(j) is int and type(val) is int and type(n) is int and j in DOM
    assert len(box) == 6 and all(type(x) is int for x in box) and 0 <= n <= 20 and len(tables) == 2
    B = [Fr(x, U8) for x in box]
    for a in (0, 2, 4):
        assert DOM[j][a] <= B[a] < B[a + 1] <= DOM[j][a + 1]
    bs, zs, ks = (B[0], B[1]), (B[2], B[3]), (B[4], B[5])
    if DEPTH[j] == 3:
        assert Henc(j, bs[0])[2] > Fr(78, 100)        # u > .78 => H_3'' = 4/(3 g^3 u^5) <= 6
    rho = Fr(n, 20)
    f = None
    if n == 20:
        assert not ys
    else:
        assert len(ys) == 2
        f = Fr(3, 4) * (1 - rho ** 4) / (1 - rho ** 3)
    mins = []
    for e, k in enumerate(ks):
        Ns = negative_side(j, bs, zs, k, tables[e], rows_log)
        h = Fr(0)
        if n < 20:
            h, lam = Fr(ys[e][0], U8), Fr(ys[e][1], U8)
            if DEPTH[j] == 2:
                assert lam == 0 and ys[0] == ys[1]
                ball_test(bs, zs, ks[1], f, h)
            else:
                predecessor_test(j, bs, zs, k, f, h, lam)
        for b, N in zip(bs, Ns):
            p = k * Henc(j, b)[1]
            for z in zs:
                num = 4 * p - 3 * rho * (b + BETA * z)
                assert num > 0
                m = rho ** 3 * num / slo(1 - z) + 4 * (1 - rho ** 3) * h      # >= this side's M
                mins.append(N - 8 * m)
    got = min(mins)
    assert got >= Fr(val, U8), ('value', j, box, float(got), val)
    return j, B, got


def main():
    z = zipfile.ZipFile(ZIP)
    name = 'tmp/h39cert.txt' if MODE == 'cert' else 'tmp/h39angle.txt'
    raw = z.read(name)
    lines = [l for l in raw.decode('ascii').split('\n') if l.strip()]
    rows = [json.loads(l) for l in lines]
    out = []
    log = lambda s: (out.append(s), print(s, flush=True))
    log(f'{name} sha256 {hashlib.sha256(raw).hexdigest()[:16]}  rows {len(rows)}  beta {BETA}  times {len(TIMES)}')
    prefix_checks(log)
    if NEG in ('val', 'ord'):
        # locate the tightest box on our own computation, then perturb it
        best = None
        for idx, r in enumerate(rows):
            _, _, got = verify(r, [])
            sl = got - Fr(r[2], U8)
            if best is None or got < best[1]:
                best = (idx, got)
        idx = best[0]
        if NEG == 'val':
            rows[idx][2] = int(best[1] * U8) + 1
        else:
            # raise every ordinate by 1 %, clipped to the cap (so only the support test can object)
            times = [Fr(0), TIMES[-1]] + TIMES
            for tab in rows[idx][5]:
                for t, rec in list(zip(times, tab))[2:]:
                    c = int(cap(t) * U8)
                    rec[1] = min(rec[1] * 101 // 100, c)
                    rec[2] = min(rec[2] * 101 // 100, c)
        log(f'NEGATIVE CONTROL {NEG}: perturbed row {idx + 1} (j={rows[idx][0]})')
    if NEG == 'drop':
        last = max(i for i, r in enumerate(rows) if r[0] == 5)
        rows.pop(last)
        log('NEGATIVE CONTROL drop: removed one suffix-5 box')
    boxes = {j: [] for j in DOM}
    best = {j: None for j in DOM}
    marg = []
    for l, r in enumerate(rows, 1):
        try:
            j, B, got = verify(r, marg)
        except AssertionError as ex:
            log(f'FAIL row {l}: {ex}')
            log('rc=FAIL')
            return 1
        for a in boxes[j]:
            assert any(a[i + 1] <= B[i] or B[i + 1] <= a[i] for i in (0, 2, 4)), ('overlap', l)
        boxes[j].append(B)
        if best[j] is None or got < best[j]:
            best[j] = got
    ok = True
    for j in (5, 4, 3):
        vol = sum((b[1] - b[0]) * (b[3] - b[2]) * (b[5] - b[4]) for b in boxes[j])
        d = DOM[j]
        dvol = (d[1] - d[0]) * (d[3] - d[2]) * (d[5] - d[4])
        cov = vol == dvol
        ok &= cov
        log(f'suffix {j}: {len(boxes[j])} boxes, disjoint interiors, volume sum == domain volume: {cov}; '
            f'least N-8M (ours) = {float(best[j]):.8f}')
    gap = best[5] + min(best[4], best[3])
    log(f'least negative-side slack over all {len(marg)} row tests: {float(min(marg)):.3e}')
    log(f'combined gap N-8M >= {float(gap):.8f} (> 0: {gap > 0})')
    ok &= gap > 0
    log('rc=PASS' if ok else 'rc=FAIL')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
