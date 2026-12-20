"""cert57: exact checks of the row-validity certificates that the 5+7 L2 records use, re-implemented
by us from the archive's text (read as specification only; nothing imported or run):

  B2   second-pivot positive budgets m (the 'bud' rows of every a39d/a40t table) against the
       stored trilinear certificates (the a39d 'log'); spec tmp/f39check.py, math tmp/f38pos.md.
  B2x  table consistency: a40t (records' tables) and a39d (budget certificates) agree on id, bud,
       x, y, pole, early, base, fixed.
  S3   short third-pivot rows (reverse pieces): tangent certificates tmp/s39negative.json
       (spec s39negative.py inequality/verify) and tmp/s39univ.json (spec s39univ.py gap/audit).
  S3b  short third-pivot positive budget: tmp/s39budget.json (spec s39budget.py vals/check),
       against our own budget formula (lib57.Mbud, used for the reverse pieces' bud rows).
  S3c  the scalar guards of s39negative.guards() and s39bands.checkcap(), s39univ.ref().

usage: python3 -IB cert57.py PROOF_DATA_ZIP [--neg]
--neg runs the negative controls (perturbed certificates must fail).
"""
import sys, os, json, zipfile
from fractions import Fraction as Q
from math import isqrt, ceil
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lib57 as L  # noqa: E402

K = tuple(L.K)
S9 = 10 ** 9
T10 = 10 ** 10


class Fail(Exception):
    pass


def need(c, msg=''):
    if not c:
        raise Fail(msg)


# ------------------------------------------------------------------ B2 (f39check)

def roots(x):
    U = 1 << 112
    e = isqrt(x.numerator * U * U // x.denominator)
    assert e ** 2 * x.denominator <= x.numerator * U * U < (e + 1) ** 2 * x.denominator
    return Q(e, U), Q(e + int(e ** 2 * x.denominator < x.numerator * U * U), U)


def positive_integral(s, x, y, m, n):
    def int_4(l, u, a, b):
        if b <= 0:
            return Q(0) if a <= 0 else (u - l) * a ** 4 / (a - b)
        if a < 0:
            return (u - l) * b ** 4 / (b - a)
        return Q(2, 3) * (u - l) * (a ** 3 + b ** 3 + 4 * ((a + b) / 2) ** 3)
    return (int_4(x, y, x + s * m, y + s * n) - int_4(x, y, x, y)) / s


def checkone(plan, table, limits, u, z, Lk, Uk, i, N, s, stats):
    need(len(limits) == 8 and len(table) == 4 and all(len(r) == 17 for r in table), 'shape')
    beta = Q(3, 5)
    grid = [Q(h, S9) for h, _ in plan] or [Q(1)]
    need(grid[0] > 0 and grid[-1] == 1 and all(l < h for l, h in zip(grid, grid[1:])), 'grid')
    X = [(Q(0), grid[0])] + list(zip(grid, grid[1:]))
    c = roots(1 - z[1])[0]
    G = roots(1 + u[1] ** 2)[0]
    if plan:
        tau = (1 - (Uk - 1) * u[1] / G) / Uk
        need(tau > 0 and tau * tau + (1 - z[1]) / (1 + u[1] ** 2) > 1, 'tau')

    def rational(x):
        return Q(ceil(x * T10), T10)
    data = {}
    keys = list(product(range(2), repeat=3))
    for key in keys:
        a, b, h = key
        t = u[a]
        v = z[b]
        k = (Lk, Uk)[h]
        q, p = roots(1 + t * t)
        y, Y = roots(1 - v)
        H = 2 * k * (1 + t * t) * (p - t) / y
        low = 2 * k * (1 + t * t) / (p + t)
        need(low > t + beta * z[1], 'low')
        x = grid[0]
        penalty = max(0, beta * x * (4 - z[0]) - 3 * (low - x * t)) * (z[1] - z[0]) ** 2 / (32 * c ** 5)
        args = [rational(H), rational(H - grid[0] * (t + beta * v) / Y + penalty)]
        if plan:
            late = []
            for x, (r, m) in zip(grid, plan, strict=True):
                lam = Q(m, S9)
                need(x * S9 == r and lam > 0, 'plan')
                A = lam * (q - (k - 1) * t) + x - 2
                D = (x - lam * k * t) ** 2 + v * (lam * k - beta * x) ** 2
                need(A > 0 and A * A > D, 'cone')
                Amax = lam * (p - (k - 1) * t) + x - 2
                W = lam * k - beta * x
                Rmax = roots(Amax * Amax - D + (v - z[0]) * W ** 2)[1]
                cap = min(beta * x / c ** 3, max(0, (lam * k / c ** 3 - W ** 4 / Rmax ** 3) / 4))
                penalty = cap * (z[1] - z[0]) ** 2 / 8
                height = rational(max(0, lam * k * Y - roots(A * A - D)[0]) + penalty)
                need(height >= penalty and max(0, lam * k * Y - height + penalty) ** 2 + D <= A * A, 'height')
                late.append(height)
            args.extend(x for seg in zip(late, late[1:]) for x in seg)
        need(len(args) == len(X) * 2 and min(args) > 0, 'args')
        tail = Q()
        if s > 0:
            d = (t + beta * v) / y
            need(d * s < 1, 'tail')
            length = s * args[0] / (1 - s * d)
            tail = length * (s * args[0]) ** 3 / s
        data[key] = args, tail
    for index, key in enumerate(keys):
        F, M = data[key]
        for t, (x, y) in enumerate(X):
            l, h = F[t * 2:t * 2 + 2]
            M += positive_integral(s, x, y, l, h)
            if s < 0:
                for j in range(3):
                    nbr = tuple(a ^ int(i2 == j) for i2, a in enumerate(key))
                    A = data[nbr][0]
                    u0 = l - A[t * 2]
                    u1 = h - A[t * 2 + 1]
                    d = (u1 - u0) / (y - x)
                    w = u0 - d * x
                    M -= 3 * s * (d * d * (y ** 4 - x ** 4) / 4 + 2 * d * w * (y ** 3 - x ** 3) / 3 + w * w * (y ** 2 - x ** 2) / 2)
        need(0 < M <= Q(limits[index], T10), 'M<=limit')
        row = table[2 * key[0] + key[1]]
        k0 = next(j for j in range(16) if K[j] <= 1000 * Lk < K[j + 1])
        need(K[k0] <= 1000 * Lk < 1000 * Uk <= K[k0 + 1], 'kband')
        f = (1000 * (Lk if key[2] == 0 else Uk) - K[k0]) / (K[k0 + 1] - K[k0])
        need(f == Q(i + key[2], N), 'f')
        slack = row[k0] * (1 - f) + row[k0 + 1] * f - Q(limits[index], 1000)
        need(slack >= 0, 'table>=limit')
        stats['minslack'] = min(stats.get('minslack', 10 ** 9), slack)
        stats['tests'] = stats.get('tests', 0) + 1


def verify_budget(ident, out, log, stats):
    a, b, c, d, t = ident
    need(len(log) == 16 and t in (0, 1), 'log')
    need(80 <= a < b <= 1334 and 0 <= c < d <= 80 and len(out) == 4, 'id')
    need(all(len(v) == 17 and all(type(x) is int and 0 < x < 10 ** 9 for x in v) for v in out), 'out')
    s = Q(7, 100) if t else Q(-7, 100)
    u = Q(a, 1000), Q(b, 1000)
    z = Q(c, 1000), Q(d, 1000)
    caps = 0
    for j, group in enumerate(log):
        need(len(group) > 0, 'group')
        A = Q(K[j], 1000)
        w = Q(K[j + 1] - K[j], len(group) * 1000)
        for i, (plan, limits) in enumerate(group):
            need(all(type(x) is int for seq in [*plan, limits] for x in seq), 'ints')
            checkone(plan, out, limits, u, z, A + i * w, A + (i + 1) * w, i, len(group), s, stats)
            caps += int(bool(plan))
    return caps


# ------------------------------------------------------------------ S3 (s39negative / s39univ / s39budget)

W8 = Q('.08')
T232 = Q('2.32')
E7 = Q('.07')
B6 = Q('.6')
R8 = 10 ** 8


def sq(x):
    g = 10 ** 20
    r = isqrt(g * g * x.numerator // x.denominator)
    assert r * r * x.denominator <= x.numerator * g * g < (r + 1) ** 2 * x.denominator
    return Q(r, g), Q(r + 1, g)


def tg(z):
    need(Q(1, 2) < z <= 1, 'tg')
    d = z * z / (4 * z * z - 1)
    return 2 * z * d, d


def inequality(t, h, l, u, plan):
    need(len(plan) == 3 and all(type(i) is int for i in plan), 'plan3')
    y, v, c = [Q(i, R8) for i in plan]
    A, d = tg(y)
    if u <= Q(9, 13):
        a, q, j = 0, Q('.72'), Q('.54')
    else:
        need(l >= Q(9, 13), 'split')
        a, q = tg(v)
        j = 0
    p = t - E7 * h
    m = sq(h * h + p * p)[1]
    worst = 100
    for z in (Q(0), W8):
        t1 = (m * m + h * h + p * p * (1 + B6 * B6 * z)) / (2 * m)
        t2 = h * (1 - z / 2 if h >= 0 else 1 + (sq(1 - W8)[0] - 1) * z / W8)
        U = 2 * c - c * c * a - A * t1
        err = max(0, U) * (u - l) ** 2 / 8
        for b in (l, u):
            g = sq(1 + b * b)[int(U < 0)]
            den = U * g - c * c * (q * b + j) - d * (t2 - p * (b + B6 * z)) - err
            worst = min(worst, den)
    return worst


def verify_tree(f, t, h, l, u, p, n):
    need(type(p) is list, 'tree')
    if len(p) == n and all(type(x) is int for x in p):      # a leaf plan (ints); else a split
        g = f(t, h, l, u, p)
        need(g > 0, 'gap>0')
        return [g]
    need(len(p) == 2, 'tree2')
    m = (l + u) / 2
    return verify_tree(f, t, h, l, m, p[0], n) + verify_tree(f, t, h, m, u, p[1], n)


def tests_s39():
    YSq = [Q(v, 1000) for v in L.YS]
    for t, h in [*zip(L.TS, YSq, strict=True), (Q(0), -Q('1.99')), (T232, -Q('1.99') - T232 * Q('.28'))]:
        for l, u in [(Q('-.09'), Q(9, 13)), (Q(9, 13), Q('1.62'))]:
            yield t, h, l, u


def gap(t, h, l, u, p):
    need(len(p) == 2 and all(type(i) is int for i in p), 'p2')
    v, c = [Q(i, R8) for i in p]
    if u <= Q(9, 13):
        a, q, j = 0, Q('.72'), Q('.54')
    else:
        need(l >= Q(9, 13), 'split')
        a, q = tg(v)
        j = 0
    x = t - E7 * h
    m = sq(h * h + x * x)[1]
    g = 100
    for z in (Q(0), W8):
        N = (m * m + h * h + x * x * (1 + B6 * B6 * z)) / (2 * m)
        U = 2 * c - c * c * a - N / 2
        err = max(0, U) * (u - l) ** 2 / 8
        for b in (l, u):
            y = sq(1 + b * b)[int(U < 0)]
            a1 = U * y - c * c * (q * b + j) - (h * (1 - z / 2) - x * (b + B6 * z)) / 2 - err
            g = min(g, a1)
    return g


def intervals_univ():
    for t, h in zip(L.TS, L.G2, strict=True):
        for l, u in [(Q('-.09'), Q(9, 13)), (Q(9, 13), Q('1.62'))]:
            yield t, Q(h, 1000), l, u


def extra_bands():
    for t, h in zip(L.TS, L.OUTER, strict=True):
        for l, u in [(-90, 200), (950, 1620)]:
            yield t, Q(h, 1000), Q(l, 1000), Q(u, 1000)


# s39budget
CB = [3060, 6180, 190, 550]
TB = 10 ** 9
LB = Q(4, 3)
SB = Q('.283')
DOMAIN = ((-90, 1620), (0, 80), (1000, 1285))


def blo(x):
    return Q(isqrt(TB * TB * x.numerator // x.denominator), TB)


def bhi(x):
    return blo(x) + Q(1, TB)


def bounds(p, l, u):
    need(0 <= p <= Q(1, 3), 'p')
    return tuple((1 + b * b) * (1 + p * p) ** 2 / (2 * p + (1 - p * p) * b) for b in (l, u))


def integ(l, u, h, j):
    x = l - E7 * h
    y = u - E7 * j
    if max(x, y) <= 0:
        t = 0
    elif min(x, y) < 0:
        t = (u - l) * max(x, y) ** 4 / abs(y - x)
    else:
        t = (u - l) * (x + y) * (x * x + y * y)
    return (u ** 4 - l ** 4 - t) / E7


def bvals(Dm, Ap):
    need(len(Ap) == 2 and all(type(i) == int for i in Ap), 'A')
    a, r = Ap
    b, Z, Kk = ((Q(x, 1000), Q(y, 1000)) for x, y in Dm)
    l, u = b
    p = Q(a, 3000)
    r = Q(r, 1000)
    need(0 < r <= 1, 'r')
    P = bounds(p, l, u)
    need(p > 0 and 2 * p + (1 - p * p) * l > 0, 'p>0')
    cut = r < 1
    if cut:
        for t in [l, u]:
            Vv = (Q('.54') + Q('.72') * t) / Kk[1]
            if not (Vv > max(0, t) + SB / LB or (l > 0 and 3 * l * (Vv - t) > Z[1])):
                return None
        if l <= 0 and (Q('.54') + Q('.72') * l) / Kk[1] <= SB / LB:
            return None
    cost = (Z[1] - Z[0]) ** 2 / 8
    c0 = blo(1 - Z[1])
    hs = []
    X = [(Q(0), r)]
    if cut:
        X.append((r, Q(1)))
    for z, k in product(Z, Kk):
        h = []
        for x in [0, r]:
            v = max(k * q - x * (t + B6 * z) for q, t in zip(P, b))
            need(v > 0, 'v')
            h.append(v / blo(1 - z) + cost * B6 * x / c0 ** 3)
        if cut:
            q = k / (Q('.54') + Q('.72') * u)
            for x in [r, Q(1)]:
                d = LB * (x - u * q)
                w = q - B6 * x
                if d <= 0 or d * d <= Z[1] * w * w:
                    return None
                h.append(max(0, q * bhi(1 - z) - blo(d * d - z * w * w)) + cost * q / (4 * c0 ** 3))
        hs.append([Q(ceil(t * TB), TB) for t in h])
    out = []
    for i, (z, k) in enumerate(product(Z, Kk)):
        a = L.Mbud(z, k)
        for j, (s, t) in enumerate(X):
            L0 = hs[i][2 * j]
            H0 = hs[i][2 * j + 1]
            a -= integ(s, t, L0, H0)
            for bit in (1, 2):
                v = hs[bit ^ i]
                x = L0 - v[2 * j]
                y = H0 - v[2 * j + 1]
                a -= E7 * (t - s) * (s * x * x + (s + t) * (x + y) ** 2 / 2 + t * y * y) / 2
        out.append(a)
    return min(out)


def bsplit(d, j):
    a, b = d[j]
    m = (a + b) // 2
    need(a < m < b, 'split')
    for x in [(a, m), (m, b)]:
        yield d[:j] + (x,) + d[j + 1:]


def bcheck(d, p, acc):
    need(type(p) == list, 'list')
    if len(p) == 2:
        g = bvals(d, p)
        need(g is not None and g > 0, 'budget leaf')
        acc.append((g, d))
        return
    need(len(p) == 3 and type(p[0]) == int and p[0] in (0, 1, 2), 'node')
    for r, v in zip(bsplit(d, p[0]), p[1:], strict=True):
        bcheck(r, v, acc)


def guards():
    """s39negative.guards(), s39bands.checkcap(), s39univ.ref(), s39bands/main asserts"""
    TS = L.TS
    need(TS[0] == 0 and TS[-1] == T232 and all(x < y for x, y in zip(TS, TS[1:])))
    need(min(L.YS) > 0 and max(L.YS) * Q('1.285') < 1650)
    x = Q('.8')
    r = (1 + x) / 2
    need(1 + E7 * E7 * B6 * B6 * W8 < Q('.601') ** 2 * 25 / 9)
    need((Q('.601') + E7 * x) * r * Q('1.65') < 1)
    need((Q('.601') - E7 * x) * r * Q('1.99') < 1)
    need(E7 * (1 + 2) + Q('.6') - (1 + x) * x / Q('.6') < 0)
    need(x * x > B6 * B6 * W8)
    for t in [0, T232]:
        for h in [Q('1.65'), -Q('1.99') - Q('.28') * t]:
            p = t - E7 * h
            need(2 + p > 0 and 4 + 4 * p > h * h + B6 * B6 * W8 * p * p)
            need(-p < 1)
    need(Q('.283') ** 2 > W8 and SB * SB > Q('.08'))
    for (l, u, cap, _), d in zip(L.BANDS, [Q(1, 3), Q(1, 3), Q(1, 5)], strict=True):
        need(0 < d <= Q(1, 3))
        for t in [Q(l, 1000), Q(u, 1000)]:
            v = 2 * d + (1 - d * d) * t
            need(v > 0)
            need((1 + t * t) * (1 + d * d) ** 2 < v * (sq(1 - W8)[0] + E7 * t) * Q(cap, 10 ** 6))
    for a, b, d in [(-90, 0, Q(1, 3)), (0, 1100, Q(1, 3)), (1100, 1620, Q(1, 5))]:
        l = Q(a, 1000)
        for t in [l, Q(b, 1000)]:
            v = 2 * d + (1 - d * d) * t
            need(v > 0)
            need((1 + t * t) * (1 + d * d) ** 2 < v * (sq(1 - W8)[0] + E7 * l) * Q(L.CAPU, 10 ** 6))
    return True


def main():
    zp = sys.argv[1]
    neg = '--neg' in sys.argv
    L.open_zip(zp)
    rep = []

    def note(*a):
        s = ' '.join(map(str, a))
        rep.append(s)
        print(s, flush=True)

    # B2x + B2
    stats = {}
    files = 0
    caps = 0
    for z in (0, 40):
        for x in (1, 0):
            for k in L.pieces(z, x):
                t, log = L.rd('a39d_' + L.key_name(k))
                u = L.rd('a40t_' + L.key_name(k))
                for f in ['id', 'bud', 'x', 'y', 'pole', 'early', 'base', 'fixed']:
                    need(t[f] == u[f], ('B2x', k, f))
                if neg:
                    bad = [[x - 1 for x in row] for row in t['bud']]    # every budget entry lowered by one unit
                    try:
                        verify_budget(t['id'], bad, log, {})
                        note('NEG B2 all budgets -1: passed', k)
                    except Fail as e:
                        note('NEG B2 all budgets -1: rejected', k, str(e))
                    continue
                caps += verify_budget(t['id'], t['bud'], log, stats)
                files += 1
    if not neg:
        note('B2x: a40t and a39d agree on id, bud, x, y, pole, early, base, fixed for', files, 'tables')
        note('B2: second-pivot budgets of', files, 'tables pass;', stats['tests'], 'interpolated corner tests,',
             caps, 'capped subintervals; min slack (units 1e-7):', float(stats['minslack']))
    # S3c guards
    guards()
    note('S3c: scalar guards (s39negative.guards, s39bands.checkcap, s39univ.ref) pass')
    # S3 tangent rows
    data = L.rd('s39negative.json')
    gaps = []
    for p, q in zip(tests_s39(), data, strict=True):
        if neg:
            try:
                t, h, l, u = p
                verify_tree(inequality, t, h + Q(5, 100), l, u, q, 3)   # raise the row by .05
                note('NEG S3 raised row passed', float(t))
            except Fail:
                note('NEG S3 raised row rejected', float(p[0]))
            continue
        gaps += verify_tree(inequality, *p, q, 3)
    if not neg:
        note('S3a s39negative.json (rows YS and two reverse lines):', len(data), 'rows,', len(gaps), 'leaves, min gap', float(min(gaps)))
    else:
        note('NEG S3a: raising every row by .05 done (rows that still pass are printed above)')
    for name, gen, f, n in [('s39univ.json', intervals_univ, gap, 2), ('s39bands.json', extra_bands, inequality, 3)]:
        data = L.rd(name)
        gs = []
        for p, q in zip(gen(), data, strict=True):
            gs += verify_tree(f, *p, q, n)
        note('S3a', name, len(data), 'rows,', len(gs), 'leaves, min gap', float(min(gs)))
    # S3b budget
    acc = []
    bcheck(DOMAIN, L.rd('s39budget.json'), acc)
    vol = sum((d[0][1] - d[0][0]) * (d[1][1] - d[1][0]) * (d[2][1] - d[2][0]) for g, d in acc)
    full = (DOMAIN[0][1] - DOMAIN[0][0]) * (DOMAIN[1][1] - DOMAIN[1][0]) * (DOMAIN[2][1] - DOMAIN[2][0])
    note('S3b s39budget.json:', len(acc), 'leaves (binary split tree, volume', vol, '=', full, ')', 'min gap', float(min(g for g, d in acc)))
    if neg:
        # the same cover with M lowered by 1%: must fail somewhere
        old = L.Mbud
        L.Mbud = lambda z, k: old(z, k) * Q(99, 100)
        try:
            bcheck(DOMAIN, L.rd('s39budget.json'), [])
            note('NEG S3b lowered M passed (control failed!)')
        except Fail as e:
            note('NEG S3b lowered M by 1% rejected:', str(e))
        L.Mbud = old


if __name__ == '__main__':
    main()
