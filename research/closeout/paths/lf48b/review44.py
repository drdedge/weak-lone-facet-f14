"""review44: our exact re-typing of h44angular.Review44 (L3 charts, s = 4/25), as far as
h44outer.verify needs it: __init__, pivot, height, plane (direct bound only).

Re-typed by hand from the archive's text (read only as a specification):
  Review44.__init__, pivot, plane      <- tmp/h44angular.py
  height (Replay.height), cube, radial, basis
                                       <- tmp/h40mreview.py
  lo, hi (10^-20 roots), tilt, prod, add, box
                                       <- tmp/h40review.py
  prod_interval, upper, lower, sqrtbox, cplx, enough, mesh (inherited)
                                       <- ang48.py (our h43angular / f38inverse re-typing)
Nothing from the archive is imported, executed or compiled.  Fractions only.
"""
import os, sys
from fractions import Fraction as R
from functools import lru_cache
from itertools import product
from math import isqrt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ang48 as A      # noqa: E402

N = A.N
T = A.T
M = 10 ** 20
beta = R(3, 5)
d = beta * beta
E = R(4, 25)           # h44angular module constant e (shadows h40review's 7/100 there)


def lo(x):
    x = R(x)
    return R(isqrt(x.numerator * M * M // x.denominator), M)


def hi(x):
    return lo(x) + R(1, M)


def box(x, y=None):
    return x, (y if y is not None else x)


def prod(*pairs):
    a, b = 1, 1
    for x, y in pairs:
        assert x <= y
        items = a * x, a * y, b * x, b * y
        a, b = min(items), max(items)
    return a, b


def add(*pairs):
    return tuple(map(sum, zip(*pairs)))


def tilt(l, r, second=False):
    a = lo(1 + d * l)
    A1 = hi(1 + d * r)
    c = lo(1 - r)
    C = hi(1 - l)
    if not second:
        return [box(1), box(l, r), box(a, A1), box(1 / A1, 1 / a), box(1 / A1 ** 2, 1 / a ** 2), box(c, C), box(c / A1, C / a)]
    ac = (-1 / (4 * c ** 3 * a) + d / (2 * C * A1 ** 3) + 3 * d * d * c / (4 * A1 ** 5),
          -1 / (4 * C ** 3 * A1) + d / (2 * c * a ** 3) + 3 * d * d * C / (4 * a ** 5))
    return [box(0), box(0), box(-d * d / (4 * a ** 3), -d * d / (4 * A1 ** 3)), box(3 * d * d / (4 * A1 ** 5), 3 * d * d / (4 * a ** 5)),
            box(2 * d * d / A1 ** 6, 2 * d * d / a ** 6), box(-1 / (4 * c ** 3), -1 / (4 * C ** 3)), ac]


@lru_cache(512)
def cube(b):
    """bracket of u = cos(arccos(b/g)/3) in [.8, 1] by exact squaring (signed b)"""
    def below(p):
        v = (4 * p * p - 3 * M * M) * p
        if b >= 0:
            return v <= 0 or v * v * (1 + b * b) <= b * b * M ** 6
        return v < 0 and v * v * (1 + b * b) >= b * b * M ** 6
    l, h = 4 * M // 5, M
    assert below(l) and not below(h)
    while h - l > 1:
        m = (l + h) // 2
        if below(m):
            l = m
        else:
            h = m
    return R(l, M), R(h, M)


@lru_cache(512)
def radial(l, r, der=False):
    g = lo(1 + (0 if l <= 0 <= r else min(l * l, r * r)))
    G = hi(1 + max(l * l, r * r))
    a = cube(l)[0]
    b = cube(r)[1]
    x = 1 / b ** 3, 1 / a ** 3
    h = 1 / (G * b ** 3), 1 / (g * a ** 3)
    if not der:
        return x, h, prod((l, r), h)
    Lw = a * a * (2 * a * a - 1)
    Uw = b * b * (2 * b * b - 1)
    v = (-Uw * h[1] ** 2, -Lw * h[0] ** 2)
    f = (2 * Lw ** 2 * h[0] ** 3 - 2 * b * h[1] ** 2 / (3 * g ** 3), 2 * Uw ** 2 * h[1] ** 3 - 2 * a * h[0] ** 2 / (3 * G ** 3))
    w = prod((l, r), (1 / G, 1 / g))
    return (add(prod((g, G), f), prod((2, 2), w, v), (h[0] / G ** 3, h[1] / g ** 3)), f,
            add(prod((l, r), f), (2 * v[0], 2 * v[1])))


def basis(b, z, i):
    X = radial(*b, i == 1)
    Y = tilt(*z, i == 2)
    return [A.prod_interval(x, y) for x, y in product(X, Y)]


class Review44(A.Review):
    def __init__(self, data, plans):
        left, right, z0, z1, long = data['key']
        assert all(A.plain(x) for x in data['key']) and long in (0, 1)
        self.data, self.plans, self.long = data, plans, long
        self.b = L, H = A.coord(left), A.coord(right)
        self.z = l, h = A.coord(z0), A.coord(z1)
        self.s = s = R(4 if long else -4, 25)
        assert R(-51, 1000) <= L < H <= R(1101, 1000) and 0 <= l < h <= R(1, 10)
        assert long == 1
        self.da = (right - left) ** 2
        self.dz = (z1 - z0) ** 2
        self.bmat = basis(self.b, self.z, 1)
        self.zmat = basis(self.b, self.z, 2)
        self.ends = [basis((q, q), (v, v), 0) for q, v in product(self.b, self.z)]
        self.scales = A.sqrtbox(1 + A.B * l)[0], A.sqrtbox(1 + A.B * h)[1]
        assert A.plain(plans['x'])
        v = R(plans['x'], N)
        self.X = 2 * v / (1 - v * v)
        self.g = (1 + v * v) / (1 - v * v)
        assert self.g > 0 and self.g ** 2 == 1 + self.X ** 2
        self.lo = N * radial(L, H)[0][0] / A.sqrtbox(1 + s * s * (1 + A.B * h))[1]
        self.cnt = [0, 0, 0, 0, 0, 0, 0, 0, 10 ** 12]
        self.pivot()

    def pivot(self):
        l, r = self.b
        z, Z = self.z
        c = lo(1 - Z)
        m = c - E * (r + beta * Z)
        assert m > 0

        def HB(b):
            p, q = cube(b)
            return lo(1 + b * b) / q ** 3, hi(1 + b * b) / p ** 3
        p = max(HB(b)[1] for b in self.b)
        g = lo(1 + (0 if l <= 0 <= r else min(l * l, r * r)))
        p1 = p * (1 + max(abs(l), abs(r))) / g ** 2
        p2 = 4 / (3 * g ** 3 * cube(l)[0] ** 5)

        def allowance(a, w, d1, d2):
            q = 1 / (2 * c) + E * beta
            db = (d2 * m * m + 2 * d1 * E * m + 2 * a * E * E) / m ** 3
            dz = (a * m / (4 * c ** 3) + 2 * w * m * q + 2 * a * q * q) / m ** 3
            return (db * (r - l) ** 2 + dz * (Z - z) ** 2) / 8
        h = allowance(p, 0, p1, p2)
        f = allowance(max(abs(l + beta * z), abs(r + beta * Z)), beta, 1, 0)
        self.ref = []
        for (b, t), (I, x, Rr) in zip(product(self.b, self.z), self.data['pole'], strict=True):
            v = b + beta * t
            n = lo(1 - t) - E * v
            a = hi(1 - t) - E * v
            assert n > 0 and 0 < I and R(I, N) + h <= HB(b)[0] / a
            assert R(Rr, N) - h >= HB(b)[1] / n
            assert R(x, N) + f <= min(v / a, v / n)
            self.ref.append(Rr)

    def height(self, y, w, pars):
        Aa, U, C, D, K, X = pars
        y /= self.g
        w /= self.g
        a = D * w + y * (Aa + K)
        b = d * y * K
        c = D * y + K * w
        v = Aa * w
        p = U * y
        q = X * y + U * w
        r = X * w
        coeff = []
        for x in (a, b, c, v, 0, 0, 0, r / beta, beta * p, q / beta, -q / beta, -r / beta, C * y, C * w, p, 0, 0, q, r, 0, 0):
            x = R(x)
            n = x.numerator * T
            k = x.denominator
            coeff.append((n // k, -((-n) // k)))
        loss = max(0, A.upper(self.bmat, coeff)) * self.da + max(0, A.upper(self.zmat, coeff)) * self.dz
        return [(8 * N * A.lower(row, coeff) - loss) // (8 * T * T) for row in self.ends]

    def plane(self, j, L, H):
        D = self.plans[f'{j},{L},{H}']
        assert A.plain(D['turn'])
        h = R(D['turn'], N)
        x, y = A.cplx(j, h)
        Q = 1 + h * h
        assert 2 <= j <= 7 and 0 < h * j < 6 and y > 0
        Y = x + self.X * y
        Z = self.X * x - y
        assert Y * Y + Z * Z == self.g ** 2 * Q ** j
        Aa = 1 + h * x / y
        C = -h * Y / (self.g * y)
        X = -h * Z / (self.g * y)

        def bound(v, pars, der=False):
            a, b = (-self.s * Y, -Z) if der else (Y * (1 - self.s * v), -Z * v)
            assert min(a + b / k for k in self.scales) > 0
            return self.height(a, b, pars)

        def direct(v, der=False):
            return bound(v, (Aa, 0, C, 0, 0, X), der)

        def condition(l, r):
            raise NotImplementedError('conditional planes are not needed by h44outer.verify')
        return direct, condition
