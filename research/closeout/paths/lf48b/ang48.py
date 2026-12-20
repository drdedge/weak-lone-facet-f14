"""ang48: our exact rational replay of z44angle.validate (the 30 z44_ terminal tables of Z44) and
of h43angular.Review.run on stored a43_ charts (cross-check against tmp/h43angular.log).

Nothing is imported or executed from the archive.  Tables are read as JSON data (zipfile).
Re-typed by hand from the archive's text, read only as a specification:
  sqrtbox, cplx, prod_interval, basis, upper, lower, enough, Review (init, second, height,
  certified, plane, dual_bound, mesh, run)      <- tmp/h43angular.py
  validate                                      <- tmp/z44angle.py
  load, W, Y, BL, ZZ                            <- tmp/z43core.py load, tmp/z44box.py, tmp/z43pack.py
Standard library only; no floats in the checks (the propose branches are not re-typed).

usage: ang48.py ZIP OUT.jsonl [--neg] [--charts]
  default : validate all 30 z44_ tables (z44close --angles)
  --charts: Review.run on the six a43_ charts listed in tmp/h43angular.log, compare the counts
  --neg   : negative controls (must FAIL)
"""
import sys, json, zipfile, hashlib, time
from math import isqrt
from fractions import Fraction as R
from itertools import product, pairwise
from functools import lru_cache

ZIPSHA = '1896f8d1297a7f9015bc83645c7ec4a53804e984c1e7ac671449244955dd063d'
C3 = (-550, -380, -280, -220, -170, -130, -95, -60, -30, 0, 30, 60, 100, 140, 190, 270, 400, 650)
L4 = (-635, -360, -180, -60, 0, 60, 110, 140, 170, 190, 210, 230, 250, 275, 310, 360, 425, 500, 630, 810, 1060)
L5 = [-635, -345, -100, 50, 180, 285, 360, 425, 480, 525, 565, 600, 630, 660, 690, 720, 750, 785, 825, 875, 945, 1040, 1170, 1340, 1580, 1870, 2200]
X = [-670, -310, -130, 80, 190, 290, 375, 455, 525, 590, 645, 695, 740, 780, 815, 850, 885, 920, 955, 990, 1025, 1060, 1100, 1140, 1190, 1245, 1310, 1390, 1490, 1610, 1760, 1960, 2200, 2600, 3250, 4400]
Y = [-650, -240, 60, 350, 550, 720, 860, 970, 1080, 1180, 1270, 1350, 1430, 1510, 1580, 1650, 1720, 1790, 1860, 1930, 2010, 2100, 2200, 2300, 2420, 2560, 2720, 2900, 3100, 3350, 3650, 4050, 4600, 5400, 6600, 8500, 12000]
S3 = [-690, -410, -255, -185, -135, -95, -65, -35, -5, 25, 55, 85, 115, 145, 180, 220, 270, 340, 450, 620, 840]
S4x = [-700, -430, -220, -80, 40, 140, 225, 295, 360, 415, 465, 505, 540, 575, 610, 645, 680, 715, 750, 790, 835, 890, 960, 1040, 1150, 1300, 1500, 1780, 2200]
V = [2250, 2500, 2700, 2900, 3100, 3300, 3500, 3700, 3900, 4100, 4300, 4500, 4750, 5000, 5250, 5500, 5800, 6100, 6500, 7000, 7700, 8700, 10000, 12000, 14500, 18000]
HEAD = [-650, -350, -180, -60, 30, 110, 180, 250, 320, 390, 460, 530, 600, 670, 740, 810, 880, 950, 1000, 1050]
W = HEAD[:-1] + list(range(1050, 2251, 100))
BL = [100, 200, 300, 400, 500, 600, 700, 750, 800, 850, 895]
ZZ = [0, 40, 80, 100]
PITCH = R(3, 5)
B = PITCH ** 2
N = 10 ** 6
T = 10 ** 22

ZIP = None


def rd(name):
    return json.loads(ZIP.read('tmp/' + name))


def coord(i):
    return R(i, 1000)


def plain(q):
    return type(q) is int


def increasing(a):
    assert len(a) >= 2 and all(map(plain, a)) and all(l < r for l, r in pairwise(a))


def integers(a):
    if type(a) is dict:
        return all(type(k) is str and integers(v) for k, v in a.items())
    if type(a) is list:
        return all(map(integers, a))
    return plain(a)


@lru_cache(4096)
def sqrtbox(q):
    m = 1 << 124
    a = isqrt(m * m * q.numerator // q.denominator)
    assert a * a * q.denominator <= q.numerator * m * m < (a + 1) ** 2 * q.denominator
    return R(a, m), R(a + 1, m)


def floor(x):
    return x.numerator // x.denominator


def ceil(x):
    return -floor(-x)


def cplx(j, h):
    x, y = R(1), R(0)
    for _ in range(j):
        x, y = x - y * h, y + x * h
    assert x * x + y * y == (1 + h * h) ** j
    return x, y


def prod_interval(l, r):
    p = [x * y for x in l for y in r]
    return floor(min(p) * T), ceil(max(p) * T)


def basis(b, z, der):
    L, H = b
    l, h = z
    g = sqrtbox(1 + L * L)[0]
    G = sqrtbox(1 + H * H)[1]
    u = sqrtbox(1 + H * H)[0] - H
    U = sqrtbox(1 + L * L)[1] - L
    a = sqrtbox(1 + B * l)[0]
    A = sqrtbox(1 + B * h)[1]
    c = sqrtbox(1 - h)[0]
    C = sqrtbox(1 - l)[1]
    one = (1, 1)
    zero = (0, 0)
    assert min(u, g, a, c) > 0
    if der == 1:
        x = [zero, (1 / G ** 3, 1 / g ** 3), (2 * u * (1 + G * u) / G ** 3, 2 * U * (1 + g * U) / g ** 3)]
    else:
        x = [one, (u, U), (u * u, U * U)]
    if der == 2:
        s = -1 / (4 * c ** 3 * a) + B / (2 * C * A ** 3) + 3 * B ** 2 * c / (4 * A ** 5)
        t = -1 / (4 * C ** 3 * A) + B / (2 * c * a ** 3) + 3 * B ** 2 * C / (4 * a ** 5)
        y = [zero, zero, (-B ** 2 / (4 * a ** 3), -B ** 2 / (4 * A ** 3)), (3 * B ** 2 / (4 * A ** 5), 3 * B ** 2 / (4 * a ** 5)),
             (2 * B ** 2 / A ** 6, 2 * B ** 2 / a ** 6), (-1 / (4 * c ** 3), -1 / (4 * C ** 3)), (s, t)]
    else:
        y = [one, (l, h), (a, A), (1 / A, 1 / a), (1 / A ** 2, 1 / a ** 2), (c, C), (c / A, C / a)]
    assert all(lo <= hi for lo, hi in x + y)
    return [prod_interval(p, q) for p, q in product(x, y)]


def upper(row, terms):
    return sum(max(a * c, a * d, b * c, b * d) for (a, b), (c, d) in zip(row, terms, strict=True))


def lower(row, terms):
    return sum(min(a * c, a * d, b * c, b * d) for (a, b), (c, d) in zip(row, terms, strict=True))


def enough(claim, limit):
    assert len(claim) == len(limit) == 4 and all(plain(x) and x > 0 for x in claim)
    return all(x <= y for x, y in zip(claim, limit, strict=True))


class Review:
    def __init__(self, data, plans):
        left, right, z0, z1, long = data['key']
        assert all(plain(x) for x in data['key']) and long in (0, 1)
        self.data = data
        self.plans = plans
        self.long = long
        self.b = L, H = coord(left), coord(right)
        self.z = l, h = coord(z0), coord(z1)
        self.s = s = R(4 if long else -4, 25)
        assert 0 <= L < H <= R(1334, 1000) and 0 <= l < h <= R(1, 10)
        assert (L >= R(1, 10) and H <= R(895, 1000)) if long else True
        self.da = (right - left) ** 2
        self.dz = (z1 - z0) ** 2
        self.bmat = basis(self.b, self.z, 1)
        self.zmat = basis(self.b, self.z, 2)
        self.ends = [basis((q, q), (v, v), 0) for q, v in product(self.b, self.z)]
        self.scales = sqrtbox(1 + B * l)[0], sqrtbox(1 + B * h)[1]
        assert plain(plans['x'])
        v = R(plans['x'], N)
        self.X = 2 * v / (1 - v * v)
        self.g = (1 + v * v) / (1 - v * v)
        assert self.g > 0 and self.g ** 2 == 1 + self.X ** 2
        self.lo = N * (1 + (sqrtbox(1 + H * H)[0] - H) ** 2) / sqrtbox(1 + s * s * (1 + B * h))[1]
        self.cnt = [0, 0, 0, 0, 0, 0, 0, 0, 10 ** 12]
        self.second()

    def second(self):
        L, H = self.b
        l, h = self.z
        s = self.s
        D = sqrtbox(1 - h)[0]
        den = D - max(s * (L + PITCH * l), s * (H + PITCH * h))
        assert den > 0

        def radial(b, Bi):
            return 2 * (1 + b * b) * (sqrtbox(1 + b * b)[Bi] - b)
        f = max(radial(b, 1) for b in (L, H))
        p = max(abs(6 * b * (r - b) - 2) for b in (L, H) for r in sqrtbox(1 + b * b))
        q = 6 * (1 + 2 * L * L) / sqrtbox(1 + L * L)[0] - 12 * L

        def allowance(y, p, q, w):
            d = 1 / (2 * D) + abs(s) * PITCH
            Xx = (q * den ** 2 + 2 * p * den * abs(s) + 2 * y * s * s) / den ** 3
            Zz = (y * den / (4 * D ** 3) + 2 * w * den * d + 2 * y * d * d) / den ** 3
            return (Xx * (H - L) ** 2 + Zz * (h - l) ** 2) / 8
        err = allowance(f, p, q, 0)
        err2 = allowance(H + PITCH * h, 1, 0, PITCH)
        self.ref = []
        for (b, z), (i, j, k) in zip(product(self.b, self.z), self.data['pole'], strict=True):
            assert plain(j) and all(plain(x) and x > 0 for x in (i, k))
            r = b + PITCH * z
            low, high = sqrtbox(1 - z)
            assert low - s * r > 0
            assert R(i, N) + err <= radial(b, 0) / (high - s * r)
            assert R(k, N) - err >= radial(b, 1) / (low - s * r)
            assert R(j, N) + err2 <= r / (high - s * r)
            self.ref.append(k)

    def height(self, y, w, pars):
        A, M, C, D, Kk, Xx = pars
        y /= self.g
        w /= self.g
        a = D * w + y * (A + Kk)
        b = B * y * Kk
        c = D * y + Kk * w
        d = A * w
        p = M * y
        q = Xx * y + M * w
        r = Xx * w
        even0 = (a + p, b, c, d + q, r, 0, 0)
        even2 = (a - p, b, c, d - q, -r, 0, 0)
        odd = (2 * r / PITCH, 2 * PITCH * p, 2 * q / PITCH, -2 * q / PITCH, -2 * r / PITCH, 2 * C * y, 2 * C * w)
        return self.certified((*even0, *odd, *even2))

    def certified(self, terms):
        coeff = []
        for x in terms:
            x = R(x)
            n = x.numerator * T
            d = x.denominator
            coeff.append((n // d, -((-n) // d)))
        e = max(0, upper(self.bmat, coeff)) * self.da + max(0, upper(self.zmat, coeff)) * self.dz
        return [(8 * N * lower(row, coeff) - e) // (8 * T * T) for row in self.ends]

    def plane(self, j, L, H):
        key = f'{j},{L},{H}'
        D = self.plans[key]
        assert plain(D['turn'])
        h = R(D['turn'], N)
        x, y = cplx(j, h)
        Q = 1 + h * h
        assert 2 <= j <= 7 and 0 < h * j < 6 and y > 0
        Yv = x + self.X * y
        Zv = self.X * x - y
        assert Yv * Yv + Zv * Zv == self.g ** 2 * Q ** j
        A = 1 + h * x / y
        C = -h * Yv / (self.g * y)
        Xx = -h * Zv / (self.g * y)

        def bound(v, pars, der=False):
            a, b = (-self.s * Yv, -Zv) if der else (Yv * (1 - self.s * v), -Zv * v)
            assert min(a + b / k for k in self.scales) > 0
            return self.height(a, b, pars)

        def direct(v, der=False):
            return bound(v, (A, 0, C, 0, 0, Xx), der)

        def condition(l, r):
            m = j - 2
            nm, sm = cplx(m, h)
            assert m >= 1 and sm > 0
            key2 = f'{l},{r}'
            assert plain(D[key2])
            w = R(D[key2], N)
            p = y / (2 * sm)
            c = p * w * w / (2 * Q ** m)
            d = w * h / sm
            f = w / (2 * self.g * Q ** m)

            def at(u, v):
                a = 1 - self.s * u
                return bound(v, (A + u * (f * Yv - c * u), d * a, C + d * u, f * Zv * a, -c * a * a, Xx))
            return at
        return direct, condition

    def dual_bound(self, packet, m, segment):
        assert self.long and m in (4, 5, 6) and integers(packet) and len(packet) == 2 * m + 1
        p, w, *rest = [R(x, N) for x in packet]
        mu = rest[:m]
        eta = rest[m:]
        assert p > 0 and min(mu) > 0 and min(eta) >= 0
        indices = range(m)

        def mat(i, j):
            if i == j:
                return mu[i]
            return -mu[max(i, j)] / 2 if abs(i - j) == 1 else R(0)

        @lru_cache(None)
        def det(a, b):
            if b == a:
                return R(1)
            e = mu[a] * det(a + 1, b)
            if a + 1 < b:
                e -= mat(a + 1, a) ** 2 * det(a + 2, b)
            return e
        assert all(det(0, i + 1) > 0 for i in indices)

        def inv(i, j):
            if i > j:
                i, j = j, i
            val = det(0, i) * det(j + 1, m) / det(0, m)
            for k in range(i + 1, j + 1):
                val *= -mat(k, k - 1)
            return val
        Hm = [[inv(i, j) for j in indices] for i in indices]
        for i, j in product(indices, repeat=2):
            assert sum(mat(i, k) * Hm[k][j] for k in indices) == int(i == j)
        v0 = coord(sum(segment)) / 2
        d = [-x for x in eta] + [p * p + w * v0]
        u = [[mu[0]] + [R(0)] * (m - 1), d, [-self.s * z for z in d]]
        u[2][-1] += w

        def term(a, b):
            return sum(u[a][i] * u[b][j] * Hm[i][j] for i, j in product(indices, repeat=2)) / 4
        r = sum(eta)
        A = 2 * p - term(0, 0) - term(1, 1) - term(2, 2)
        C = -B * term(2, 2)
        H0 = -2 * term(0, 1) - r
        U = -2 * term(0, 2) + self.s * r
        coeff = [R(0)] * 21
        coeff[0] = A + U
        coeff[14] = A - U
        coeff[1] = coeff[15] = C
        coeff[8] = 2 * PITCH * U
        coeff[12] = 2 * H0
        l, h = self.b
        z, Zt = self.z
        rmax = (sqrtbox(1 - z)[1] - self.s * (l + PITCH * z)) / sqrtbox(1 + l * l)[0]
        norm = sqrtbox(1 + self.s ** 2 * (1 + B * Zt))[1]
        assert sqrtbox(1 - Zt)[0] > self.s * (h + PITCH * Zt)

        def both(v):
            factor = 1 + w * (v0 - coord(v)) / (p * p)
            assert factor > 0 and factor * rmax * norm * r <= 1
            return self.certified([factor * x for x in coeff])
        return [both(v) for v in segment]

    def mesh(self, j, grid, rows, src=None, gaps=None, packets=None, cut=2320000):
        increasing(grid)
        if src:
            increasing(src)
        n = len(src) if src else 1
        assert len(rows) == n and all(len(r) == len(grid) for r in rows)
        if gaps is not None:
            assert len(packets) == len(grid) - 1
            assert len(gaps) == n and all(len(r) == len(grid) for r in gaps)
            assert all(len(v) == 4 and min(v) >= 0 for r in gaps for v in r)
            if cut:
                for r in gaps:
                    assert r[0] == r[-1] == [0] * 4
            else:
                assert all(min(v) > 10 for r in gaps for v in r)
        for i, (L, H) in enumerate(pairwise(grid)):
            free, cond = self.plane(j, L, H)
            bounds = [free(coord(p)) for p in (L, H)]

            def ok(t):
                return all(enough(rows[t][i + k], bd) for k, bd in enumerate(bounds))
            assert ok(0) and ok(n - 1)
            self.cnt[0] += 1
            joint = None
            if gaps is not None and packets[i]:
                assert self.long
                joint = self.dual_bound(packets[i], j - 1, (L, H))
                self.cnt[3] += 1
            for t in range(max(1, n - 1)):
                if n > 1:
                    if ok(t) and ok(t + 1):
                        self.cnt[1] += 1
                    else:
                        joint_angle = cond(src[t], src[t + 1])
                        self.cnt[2] += 1
                        for a, b in product(range(2), repeat=2):
                            value = joint_angle(coord(src[t + a]), coord(grid[i + b]))
                            assert enough(rows[t + a][i + b], value), (j, L, H, t, a, b)
                if gaps is None:
                    continue

                def valid(mode, at):
                    for a, b, k in product(at, range(2), range(4)):
                        g = gaps[a][i + b][k]
                        if mode == 0:
                            u = 0
                        elif mode == 1:
                            u = rows[a][i + b][k] - self.ref[k]
                        else:
                            u = joint[b][k] - self.ref[k]
                        if u < g:
                            return False
                    return True

                def gap(at):
                    for mode in range(3 if joint else 2):
                        if valid(mode, at):
                            return mode
                    raise ValueError(('no full gap bound', j, L, H, t, at))
                at = list(range(t, min(t + 2, n)))
                mode = gap(at)
                self.cnt[4 + mode] += 1
                vals = [gaps[a][i + b][k] for a, b, k in product(at, range(2), range(4))]
                if min(vals) == 0 < max(vals):
                    self.cnt[7] += 1
                if n > 1:
                    for a in at:
                        if a in [0, n - 1]:
                            gap([a])
        if cut:
            assert grid[0] < 0
            slope = min(free(R(0), True))
            assert slope >= cut
            if cut == 2250000:
                assert slope * 1095 >= 2320000 * 1000
            self.cnt[8] = min(self.cnt[8], slope)
            assert all(enough(row[0], [self.lo] * 4) and enough(row[-1], bounds[-1]) for row in rows)

    def run(self):
        t = self.data
        extra = iter(t['base'])
        if self.long:
            for j, grid in enumerate([C3, L4, L5], 2):
                row = []
                for x in grid:
                    Hh, s = next(extra)
                    assert s == -1000 * x
                    row.append(Hh)
                self.mesh(j, grid, [row])
        assert next(extra, None) is None
        j = 5 if self.long else 2
        x, y = (X, Y) if self.long else (S3, S4x)
        self.mesh(j, x, [t['early']], None, [t['gx']], t['data']['4'])
        self.mesh(j + 1, y, t['late'], x, t['gy'], t['data']['5'], 2250000 if self.long else 2320000)
        if self.long:
            self.mesh(7, V, t['term'], Y, t['gv'], t['data']['6'], 0)
        else:
            assert t['term'] == t['gv'] == []
        return self.cnt


# ------------------------------------------------------------------ z44angle.validate

def load(key):
    t = rd('a43_' + '_'.join(map(str, key)) + '.json')
    assert t['key'] == t['positive'][0] == list(key)
    return t


def validate(key, record):
    assert key[-1] == 1 and record['grid'] == W and record['key'] == list(key)
    t = load(key)
    h = record['term']
    assert len(h) == len(Y) and all(len(a) == len(W) for a in h)
    plans = record['plans']
    c = Review(t, plans)
    assert all(enough(a[0], [c.lo] * 4) for a in h)
    count = [0] * 6
    for k, (L, H) in enumerate(pairwise(W)):
        free, cond = c.plane(7, L, H)
        raw = [free(coord(q)) for q in [L, H]]

        def direct(i):
            return all(enough(h[i][k + j], v) for j, v in enumerate(raw))
        for i, sgn in [(0, -1), (-1, 1)]:
            if direct(i):
                count[0] += 1
                continue
            l, r = sorted([Y[i], Y[i] + sgn])
            u = cond(l, r)
            lam = plans[f'7,{L},{H}'][f'{l},{r}']
            assert lam * sgn >= 0, (key, L, H, i, lam)
            for j in (0, 1):
                assert enough(h[i][k + j], u(coord(Y[i]), coord(W[k + j])))
            count[1 if i == 0 else 2] += 1
        for i, (l, r) in enumerate(pairwise(Y)):
            if direct(i) and direct(i + 1):
                count[3] += 1
            else:
                u = cond(l, r)
                for m, j in product((0, 1), repeat=2):
                    assert enough(h[i + m][k + j], u(coord(Y[i + m]), coord(W[k + j]))), (key, i, k, m, j)
                count[4] += 1
    g = record['gv']
    assert len(g) == len(Y) and all(len(a) == len(W) for a in g)
    assert all(a[0] == [0] * 4 for a in g)
    for i, j in product(range(len(Y) - 1), range(len(W) - 1)):
        vertices = [(h[a][b], g[a][b]) for a, b in product([i, i + 1], [j, j + 1])]
        assert all(len(u) == 4 and min(u) >= 0 for _, u in vertices)
        if any(max(u) > 0 for _, u in vertices):
            assert all(all(x + y <= z for x, y, z in zip(u, c.ref, v, strict=True)) for v, u in vertices)
            count[5] += 1
    assert integers(record)
    return count


def keys():
    for z, Zt in pairwise(ZZ):
        for a, b in sorted(pairwise(BL), key=lambda p: abs(p[0] - 800)):
            yield (a, b, z, Zt, 1)


CHARTS = {(450, 500, 0, 40, 0): [48, 5, 555, 0, 47, 533, 0, 48, 3145824],
          (450, 500, 40, 80, 0): [48, 9, 551, 0, 49, 531, 0, 48, 3195310],
          (450, 500, 80, 100, 0): [48, 15, 545, 0, 51, 529, 0, 48, 3241954],
          (800, 850, 0, 40, 1): [159, 5, 2155, 87, 185, 359, 1651, 74, 2259963],
          (800, 850, 40, 80, 1): [159, 23, 2137, 87, 221, 352, 1622, 72, 2258497],
          (800, 850, 80, 100, 1): [159, 38, 2122, 88, 221, 327, 1647, 72, 2256570]}   # tmp/h43angular.log


def main():
    global ZIP
    zp, outp, *opts = sys.argv[1:]
    hs = hashlib.sha256()
    with open(zp, 'rb') as fh:
        for blk in iter(lambda: fh.read(1 << 24), b''):
            hs.update(blk)
    assert hs.hexdigest() == ZIPSHA
    ZIP = zipfile.ZipFile(zp)
    out = open(outp, 'a')

    def emit(d):
        out.write(json.dumps(d) + '\n')
        out.flush()
        print(json.dumps(d), flush=True)
    t0 = time.time()
    if '--charts' in opts:
        for key, want in CHARTS.items():
            t = rd('a43_' + '_'.join(map(str, key)) + '.json')
            plans = rd('h43angular_' + '_'.join(map(str, key)) + '.json')
            assert integers(t) and integers(plans)
            got = Review(t, plans).run()
            emit(dict(chart=list(key), counts=got, stored=want, equal=got == want, sec=round(time.time() - t0, 1)))
        return
    if '--neg' in opts:
        key = (800, 850, 0, 40, 1)
        row = rd('z44_' + '_'.join(map(str, key)) + '.json')
        tests = []
        # (a) every terminal claim raised by 3%
        r1 = json.loads(json.dumps(row))
        r1['term'] = [[[x * 103 // 100 for x in v] for v in a] for a in r1['term']]
        tests.append(('term x1.03', r1))
        # (b) one terminal claim raised by 3%: the row of the largest Y, one interior W knot
        r2 = json.loads(json.dumps(row))
        r2['term'][20][10] = [x * 103 // 100 for x in r2['term'][20][10]]
        tests.append(('one term x1.03', r2))
        # (c) one gap raised so that h + gap exceeds the reference
        r3 = json.loads(json.dumps(row))
        a, b = next((a, b) for a in range(len(Y)) for b in range(1, len(W)) if max(r3['gv'][a][b]) > 0)
        r3['gv'][a][b] = [x + 10 ** 6 for x in r3['gv'][a][b]]
        tests.append(('gap +1e6', r3))
        # (d) the dual multiplier x of the plane shifted
        r4 = json.loads(json.dumps(row))
        r4['plans']['x'] += 20000
        tests.append(('plan x +0.02', r4))
        for name, r in tests:
            try:
                validate(key, r)
                res = 'PASS (control did not fail!)'
            except (AssertionError, KeyError, ValueError) as e:
                res = 'FAIL ' + type(e).__name__
            emit(dict(neg=name, key=list(key), result=res))
        return
    tot = [0] * 6
    for key in keys():
        row = rd('z44_' + '_'.join(map(str, key)) + '.json')
        cnt = validate(key, row)
        tot = [a + b for a, b in zip(tot, cnt)]
        emit(dict(key=list(key), counts=cnt, ok=True, sec=round(time.time() - t0, 1)))
    emit(dict(summary='z44angle.validate', tables=30, totals=tot, ok=True, sec=round(time.time() - t0, 1)))


if __name__ == '__main__':
    main()
