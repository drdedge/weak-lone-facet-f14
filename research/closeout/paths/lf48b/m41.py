"""m41: our replay of the two meridian/section exclusion kernels of the 4+8 second calculation.

Nothing is imported, executed or compiled from the archive.  Re-typed by hand from its text,
read only as a specification:
  caps, verify (recurse, define, cubic, value, saving, second_gain, plane, compare, physical,
  proj, cube, contribution)        <- tmp/z41M.py caps, tmp/z41M.c   ("two-meridian exact replay")
  table, test (visit, pivot, G, G3, gain, predecessor, positive, check, solid, build, ray)
                                   <- tmp/z41N.py table, tmp/z41N.c  ("tangent and square-mesh tests")
  bound, check                     <- tmp/z43radius.py  (plans (300,1165,0) Z43; (200,1095,0),
                                      (400,1165,0) Z44/Z45)
  a51                              <- tmp/a51radius.py check (the L2-S3 residual box)
  z41MN                            <- tmp/z41MN.py (cross-check against tmp/z41MN.log)
C semantics are kept: '/' truncates toward zero (cdiv), down/up are floor/ceiling, every
int64 cast is asserted to be in range (the archive compiles with -ftrapv).  Floating point
appears only where the C/Python text uses it to seed an integer search that is then corrected
exactly (sq, rt, G3), and in z41N.table, whose float-rounded nodes we check exactly
(T_j(z) >= x and z <= 1 by Chebyshev polynomials) so that each node is a true upper value.

usage: m41.py OUT.jsonl [--neg]
"""
import sys, json, time
from math import isqrt, cos, acos, sqrt, ceil as fceil
from fractions import Fraction as F

sys.setrecursionlimit(100000)
I64 = (1 << 63) - 1
U = 10 ** 6


def cdiv(a, b):
    """C integer division (truncation toward zero)"""
    assert b != 0
    q = abs(a) // abs(b)
    return q if (a >= 0) == (b > 0) else -q


def i64(x):
    assert -I64 - 1 <= x <= I64, x
    return x


def down(a, b):
    assert b > 0
    return a // b


def up(a, b):
    return -down(-a, b)


def sq(x):
    assert x >= 0
    r = isqrt(x)
    assert r * r <= x < (r + 1) * (r + 1)
    return r


# ====================================================================== z41M

NM = 32
QM = 2 * NM + NM // 2 + 1


def caps(j, K):
    def T(x):
        a, b = 1, x
        for _ in range(1, j):
            a, b = b, 2 * x * b - U * U * a
        return b
    h = [0, 0, 0, 500000, 707107, 809017, 866026, 900969][j]
    if j == 2:
        for m in range(-K, K + 1):
            yield 1 + (K + m) * U // (2 * K)
        return
    if j == 7:
        assert h * 10 > 9 * U and 8 * h ** 3 - 4 * h * h * U - 4 * h * U * U + U ** 3 > 0
    if j == 3:
        assert 2 * h == U
    if j == 4:
        assert 2 * h * h > U * U
    if j == 5:
        assert 4 * h > U and (4 * h - U) ** 2 > 5 * U * U
    if j == 6:
        assert 4 * h * h > 3 * U * U
    for m in range(-K, K + 1):
        while K * T(h) < m * U ** j:
            h += max(1, (U - h) // (10 * K))
        assert h <= U
        yield 1 + h ** j // U ** (j - 1)


class M41:
    def __init__(self, K=8192):
        self.K = K
        self.table = [x for j in range(2, 8) for x in caps(j, K)]
        assert len(self.table) == 6 * (2 * K + 1)

    def value(self, z, e, j):
        K = self.K
        w = max(-K, min(K, up(K * z, U * e)))
        return self.table[((3 if j == 7 else j - 1 if j >= 5 else j - 3) * (2 * K + 1)) + K + w]

    @staticmethod
    def cubic(t, upper):
        l, r = U // 2, U
        while l + 1 < r:
            v = (l + r) // 2
            if i64(v * (4 * v * v - 3 * U * U)) < t * U * U:
                l = v
            else:
                r = v
        return up(t + 3 * r, 4) if upper else down(t + 3 * l, 4)

    def define(self, c, d, j):
        k = max(c[0] * c[0], c[1] * c[1])
        v = max(0, max(c[0], -c[1]))
        s = (sq(U * U - k), sq(U * U - v * v) + 1)
        if j % 2:
            r = [down(self.cubic(c[0], 0) * d[0], U), up(self.cubic(c[1], 1) * d[1], U)]
        else:
            r = [down((U + c[0]) * d[0], 2 * U), up((U + c[1]) * d[1], 2 * U)]
        if j == 7:
            L = U + sq(cdiv((U + c[0]) * U, 2))
            H = U + sq(cdiv((U + c[1]) * U, 2)) + 1
            r[0] = down(cdiv(L * L, U) * d[0], 4 * U)
            r[1] = up((cdiv(H * H, U) + 1) * d[1], 4 * U)
        return dict(c=c, s=s, r=tuple(r), j=j)

    @staticmethod
    def ceilh(a, b):
        assert a >= 0 and b > 0
        return i64((a + b - 1) // b)

    def saving(self, a, t, projection):
        g, w, c, r = projection[0], a['s'][0], a['c'][1], a['r'][0]
        if a['j'] % 2 or g <= 0 or r <= c or not r or w == 0:
            return 0
        d = 2 * r - c
        if d > U:
            return 0
        h = sq(U * U - d * d) + 1
        den = down(w * g, U) - h
        if den <= 0:
            return 0
        Y = up((a['s'][1] + h) * U, 2 * r)
        tot = Y + self.ceilh(Y * (U - g) * a['s'][1], U * den)
        top = up(a['s'][1] * projection[1], U)
        bottom = down(w * g, U)
        lo = down((down(U * U, a['r'][1]) - c) * U, top)
        hi = up((up(U * U, r) - a['c'][0]) * U, bottom)
        if tot >= lo or hi > 12 * U:
            return 0
        m = cdiv(sq(4 * r * (r - c)) * g, U)
        l = up(h * (sq(U * U - g * g) + 1), U)
        if g == U:
            l = 0
        if m <= l:
            return 0
        x = self.ceilh(max(0, c * m + l * U) * U * U, r * (U * m + l * c))
        if t < 0 and 100 * bottom - t * a['c'][0] <= 0:
            return 0
        if t < 0:
            x = max(x, self.ceilh((-t) * U * U * U, r * (100 * bottom - t * a['c'][0])))
        if x >= U:
            return 0
        height = (down((down(U * U, a['r'][1]) - up(c * x, U)) * U, top) if t > 0
                  else up((up(U * U, r) - down(a['c'][0] * x, U)) * U, bottom))
        T0 = max(0, x + down(t * height, 100))
        T1 = U + down(t * (lo if t > 0 else hi), 100)
        T2 = U + down(t * tot, 100)
        if T1 <= 0 or T2 <= 0:
            return 0
        v = T0 * T0 + T0 * T1 + T0 * T2 + T1 * T1 + T1 * T2 + T2 * T2
        return i64(cdiv(v * (U - x) * (lo - tot), U * U * U))

    def second_gain(self, a, t, projection):
        Bc = 894400 if a['j'] >= 5 else 1333333
        g, w, c, r = projection[0], a['s'][0], a['c'][1], a['r'][0]
        if a['j'] % 2 == 0 or not r or g <= 0 or r <= c or w == 0:
            return 0
        bottom, top = down(w * g, U), up(a['s'][1] * projection[1], U)
        if not bottom:
            return 0
        l = max(0, up(c * U, bottom))
        if l >= Bc:
            return 0
        H = 0 if g == U else up(a['s'][1] * (sq(U * U - g * g) + 1), U)
        J = sq(Bc * Bc - l * l)
        if not J or (r - c) * J <= H * U:
            return 0
        x = max(0, up((c + up(H * U, J)) * U, r))
        p = down(Bc * (r - c), U)
        if p <= H:
            return 0
        tot = up((top - sq(p * p - H * H)) * U, r)
        if tot <= 0:
            return 0
        lo = down((down(U * U, a['r'][1]) - c) * U, top)
        hi = up((up(U * U, r) - a['c'][0]) * U, bottom)
        if tot >= lo or hi > 12 * U:
            return 0
        if t < 0:
            if 100 * bottom - t * a['c'][0] <= 0:
                return 0
            x = max(x, self.ceilh((-t) * U * U * U, r * (100 * bottom - t * a['c'][0])))
        if x >= U:
            return 0
        height = (down((down(U * U, a['r'][1]) - up(c * x, U)) * U, top) if t > 0
                  else up((up(U * U, r) - down(a['c'][0] * x, U)) * U, bottom))
        T0 = max(0, x + down(t * height, 100))
        T1 = U + down(t * (lo if t > 0 else hi), 100)
        T2 = U + down(t * tot, 100)
        if T1 <= 0 or T2 <= 0:
            return 0
        v = T0 * T0 + T0 * T1 + T0 * T2 + T1 * T1 + T1 * T2 + T2 * T2
        return i64(cdiv(v * (U - x) * (lo - tot), U * U * U))

    def plane(self, a, b, ga, t):
        gamma = ga[1]
        Xr, Ys = a['r'][0], a['s'][0]
        if not Xr or not Ys or Ys * 100 <= t * a['c'][1]:
            return I64
        H = up(up(U * U, Xr) * U - a['c'][0] * U, Ys)
        if H > 100 * U:
            return I64
        T = 1 + i64(cdiv(t * U * U * U, Xr * (100 * Ys - t * a['c'][1])))
        if T > 100 * U:
            return I64
        f = U + up(t * H, 100)
        cost = i64(cdiv((U + T) * (H + up(100 * U, t)) * f * f, U * U * U)) + 1
        if gamma < 0:
            z = cdiv(cdiv((-gamma) * b['s'][0], U) * b['r'][0], U)
            p = down((b['r'][1] if b['c'][0] < 0 else b['r'][0]) * b['c'][0], U)
            q = t * p + 100 * z
            if z > 0 and q > t * U:
                A = U - up(t * U * U, q)
                Vv = cdiv(100 * U, t) - up((U - p) * U, z)
                if A > 0 and Vv > 0:
                    m = cdiv(t * Vv, 100)
                    cost -= i64(cdiv(A * Vv * m * m, U * U * U))
        cost -= (self.second_gain(a, t, (U, U)) + self.second_gain(b, -t, (-ga[1], -ga[0]))
                 + self.saving(a, t, (U, U)) + self.saving(b, -t, (-ga[1], -ga[0])))
        assert cost >= 0
        return i64(cost)

    def compare(self, a, b, g):
        radii = [0] * QM
        p = up(g[1] * (b['s'][0] if g[1] < 0 else b['s'][1]), U)
        q = down(g[0] * (b['s'][0] if g[0] > 0 else b['s'][1]), U)
        for j in range(QM):
            X, Y, E, det, ball = self.fan[j]
            ua = -X * (a['c'][1] if X < 0 else a['c'][0]) + Y * (a['s'][0] if Y < 0 else a['s'][1])
            ub = -X * (b['c'][1] if X < 0 else b['c'][0]) + Y * (q if Y < 0 else p)
            support = max(ball, max(up(a['r'][1] * self.value(ua, E, a['j']), U), up(b['r'][1] * self.value(ub, E, b['j']), U)))
            radii[j] = cdiv(U * U, max(U // 8, support))
        for m, t in enumerate((25, 19, 31, 12, 37, 6, 44, 53, 65, 3)):
            M = self.plane(a, b, g, t)
            if M > 50000 * U:
                continue
            s = 0
            last = -1
            for j in range(QM):
                X, Y, E, det, ball = self.fan[j]
                d = 100 * X - t * Y
                y = -1 if d < 0 else cdiv(radii[j] * d, 100 * E)
                if y >= 0 and last >= 0:
                    s += det * radii[j - 1] * radii[j] * (last * last + last * y + y * y)
                last = y
            negative = i64(cdiv(s, U ** 4))
            if negative > 8 * M:
                self.report[3] = min(self.report[3], negative - 8 * M)
                self.report[4 + m] += 1
                return 1
        return 0

    def physical(self, product, norm, a):
        z = self.value(product * U, norm, a['j'])
        return up(up(z * a['r'][1], U) * norm, U)

    @staticmethod
    def proj(a, x, y):
        return x * (a['c'][0] if x < 0 else a['c'][1]) + y * (a['s'][0] if y < 0 else a['s'][1])

    @staticmethod
    def bigger(x, a):
        return up(x * (a[0] if x < 0 else a[1]), U)

    @staticmethod
    def smaller(x, a):
        return down(x * (a[0] if x > 0 else a[1]), U)

    @staticmethod
    def contribution(a, b, c):
        return i64(cdiv(3 * a[0] * b[0] * c[0] * max(0, a[1] + b[1] + c[1]), U * U * U))

    def cube(self, a, b, g):
        Z = 3
        h = max(0, max(g[0], -g[1]))
        c = (sq(U * U - max(g[0] * g[0], g[1] * g[1])), sq(U * U - h * h) + 1)
        y = (self.smaller(g[0], b['s']), self.bigger(g[1], b['s']))
        z = (self.smaller(c[0], b['s']), self.bigger(c[1], b['s']))
        det = down(down(a['r'][0] * a['s'][0], U) * down(b['r'][0] * z[0], U), U)
        if det < 20000:
            return 0
        total = 0
        for axis in range(3):
            for sign in (-Z, Z):
                p = [[None] * (2 * Z + 1) for _ in range(2 * Z + 1)]
                for v in range(-Z, Z + 1):
                    for w in range(-Z, Z + 1):
                        x = sign if axis == 0 else v
                        j = sign if axis == 1 else (v if axis == 0 else w)
                        k = sign if axis == 2 else w
                        e = sq(U * U * (x * x + j * j + k * k)) + 1
                        S = self.proj(a, x, j)
                        T = x * (b['c'][0] if x < 0 else b['c'][1]) + j * (y[0] if j < 0 else y[1]) + k * (z[0] if k < 0 else z[1])
                        ball = up(self.factor * (e + x * U), 2 * U)
                        sup = max(ball, max(self.physical(S, e, a), self.physical(T, e, b)))
                        r = cdiv(U * U, max(U // 8, sup))
                        t = down(r * (-x * U - self.bigger(S, a['r']) - self.bigger(T, b['r'])), U)
                        p[v + Z][w + Z] = (r, t)
                for j in range(2 * Z):
                    for k in range(2 * Z):
                        m, n = p[j][k], p[j + 1][k + 1]
                        total += self.contribution(m, n, p[j][k + 1]) + self.contribution(m, n, p[j + 1][k])
        if total * det > 81 * U * U:
            self.report[23] += 1
            return 1
        return 0

    def recurse(self, d):
        rep = self.report
        rep[0] += 1
        v = d
        a = self.define(v[0], v[1], self.da)
        b = self.define(v[2], v[3], self.db)
        da, db, cut, sn, opt = self.da, self.db, self.cut, self.sn, self.opt
        if (3 * a['r'][1] * self.value(-a['c'][0], 1, da) < U * U or
                (da == 5 and a['c'][1] < cut and a['r'][0] * U > a['c'][1] * cut + a['s'][1] * sn) or
                (da == 7 and a['c'][1] < cut and a['r'][0] * U > a['c'][1] * cut + a['s'][1] * sn) or
                (db == 3 and b['c'][1] < 800000 and b['r'][0] * U > b['c'][1] * 800000 + b['s'][1] * 600000) or
                ((opt & 1) and a['r'][1] < a['c'][0]) or ((opt & 2) and b['r'][1] < b['c'][0])):
            rep[1] += 1
            return 1
        if self.compare(a, b, v[4]) or self.compare(b, a, v[4]) or self.cube(a, b, v[4]):
            rep[2] += 1
            return 1
        best = k = 0
        for j, cst in enumerate((4, 5, 4, 5, 2)):
            w = (v[j][1] - v[j][0]) * cst
            if w > best and v[j][1] - v[j][0] > self.step:
                best, k = w, j
        if not best or rep[0] > self.limit:
            for j in range(5):
                rep[14 + 2 * j] = v[j][0]
                rep[15 + 2 * j] = v[j][1]
            return 0
        mid = v[k][0] + (v[k][1] - v[k][0]) // 2
        left = list(d)
        left[k] = (v[k][0], mid)
        dd = list(d)
        dd[k] = (mid, v[k][1])
        if opt & 4:
            return self.recurse(left) and self.recurse(dd)
        return self.recurse(dd) and self.recurse(left)

    def verify(self, bounds, da=6, db=4, cut=930000, step=100, limit=1000000, opt=0):
        self.report = [0] * 24
        self.da, self.db, self.cut = da, db, cut
        self.sn = sq(U * U - cut * cut) + 1
        assert cut == 666666 and 5 <= da <= 7 and 3 <= db <= 4
        self.factor = 1335000 if da == 7 else 1250000 if da != 6 else (1125000 if db == 3 else U)
        self.step, self.limit, self.opt = step, limit, opt
        self.report[3] = I64
        fan = []
        for j in range(QM):
            u = NM - j
            X, Y, E = NM * NM - u * u, 2 * NM * u, NM * NM + u * u
            det = cdiv((X * fan[j - 1][1] - Y * fan[j - 1][0]) * U, E * fan[j - 1][2]) if j else 0
            assert j == 0 or det > 0
            fan.append((X, Y, E, det, up(self.factor * (E - X), 2 * E)))
        self.fan = fan
        root = []
        for j in range(5):
            assert bounds[2 * j] >= -U and bounds[2 * j + 1] <= U and bounds[2 * j] <= bounds[2 * j + 1]
            root.append((bounds[2 * j], bounds[2 * j + 1]))
        ok = self.recurse(root)
        return ok, self.report


# ====================================================================== z41N

LN = 10 ** 6
DN = 24
KN = 154
GRIDN = 5
NR = 4 * GRIDN * GRIDN + 2
NT = 8 * GRIDN * GRIDN


def ntable(j, exact_check=True):
    """z41N.table(j).  With exact_check, every node z is verified to satisfy z <= 1 and
    T_j(z) >= x/1000 (Chebyshev), i.e. z >= cos(acos(x/1000)/j) on the branch z >= cos(pi/j),
    so the float rounding of the archive's construction is harmless."""
    assert j in (2, 3, 5, 6, 7)
    for x in range(-1000, 1001):
        if j == 2:
            yield U // 2
            yield U // 2
            continue
        z = F(round(U * cos(acos(x / 1000) / j)) + 1, U)
        z = min(F(1), z)
        if j == 3:
            assert 2 * z > 1
        if j == 5:
            assert 4 * z > 1 and (4 * z - 1) ** 2 > 5
        if j == 6:
            assert 4 * z * z > 3
        if j == 7:
            assert z > F(9, 10) and 8 * z ** 3 - 4 * z * z - 4 * z + 1 > 0
        if exact_check:
            a_, b_ = F(1), z
            for _ in range(1, j):
                a_, b_ = b_, 2 * z * b_ - a_
            assert b_ >= F(x, 1000) and z <= 1
        r, t = 0, F(1)
        for _ in range(j - 1):
            r, t = t, 2 * z * t - r
        d = z ** (j - 1) / t
        a = d * r
        assert d > 0 and a > 0
        yield fceil(U * a)
        yield int(U * d)


def rtn(x):
    y = isqrt(x)
    assert y >= 0 and y * y <= x < (y + 1) * (y + 1)
    return y


def divup(a, b):
    assert a >= 0 and b > 0
    return i64((a + b - 1) // b)


def lowerN(a, b, c):
    return cdiv(a * c, LN) - 1 if a < 0 else cdiv(a * b, LN)


def upperN(a, b, c):
    return cdiv(a * b, LN) + 1 if a < 0 else cdiv(a * c, LN) + 1


class N41:
    TILTS = (22, 15, 28, 10, 5, 34, 42, 19, 25, 31, 12, 8, 3, 50, 58, 67)

    def __init__(self):
        self.AC = [*ntable(6), *ntable(7), *ntable(2), *ntable(3), *ntable(5)]
        assert len(self.AC) == 20010
        self.build()

    def G(self, E, z, off):
        z = min(E, max(-E, z))
        j = off + 2 * (1000 + cdiv(1000 * z, E))
        return cdiv((self.AC[j] + 1) * E + self.AC[j + 1] * z, LN) + 1

    @staticmethod
    def pivot(a, b, l, h):
        u = rtn(LN * LN - max(a * a, b * b))
        m = max(0, max(a, -b))
        v = rtn(LN * LN - m * m) + 1
        return dict(a=a, b=b, u=u, v=v, r=cdiv((LN + a) * l, 2 * LN), R=cdiv((LN + b) * h, 2 * LN) + 1, off=0)

    def gain(self, p, g, gg, t, opposite):
        L = LN
        if g <= 0 or p['r'] <= p['b'] or p['u'] <= 0 or p['off'] % 8004 == 0:
            return 0
        z = 2 * p['r'] - p['b']
        if z <= 0 or z > L:
            return 0
        delta = rtn(L * L - z * z) + 1
        G = cdiv(g * p['u'], L)
        if G <= delta:
            return 0
        Y = divup(2 * (p['R'] - p['a']) * L, G - delta)
        z0 = 2 * p['r'] - divup((L * L - g * g) * p['v'] * p['v'], 2 * (p['r'] - p['b']) * L * L)
        if z0 > 0:
            Y = min(Y, divup(g * p['v'] + delta * L, z0))
        Hlo = cdiv((cdiv(L * L, p['R']) - p['b']) * L, divup(p['v'] * gg, L))
        Hhi = divup((cdiv(L * L, p['r']) + 1 - p['a']) * L, G)
        if Hlo <= Y or Hhi > 15 * L:
            return 0
        eta = 0
        if g < L:
            den = rtn(p['u'] * p['u'] - delta * delta)
            if not den:
                return 0
            eta = divup(delta * (rtn(L * L - g * g) + 1) * L, den * g)
        if eta >= L:
            return 0
        x = divup(max(0, p['b'] + eta) * L * L * L, p['r'] * (L * L + eta * p['b']))
        if opposite:
            d = 100 * G + t * p['a']
            if d <= 0:
                return 0
            x = max(x, divup(t * L * L * L, p['r'] * d))
        if x >= L:
            return 0
        yh = divup((cdiv(L * L, p['r']) + 1 - cdiv(p['a'] * x, L) + (1 if p['a'] < 0 else 0)) * L, G)
        yl = cdiv((cdiv(L * L, p['R']) - cdiv(p['b'] * x, L) - 1) * L, p['v'])
        A = max(0, x - divup(t * yh, 100)) if opposite else x + cdiv(t * yl, 100)
        B = L - divup(t * Hhi, 100) if opposite else L + cdiv(t * Hlo, 100)
        C = L - divup(t * Y, 100) if opposite else L + cdiv(t * Y, 100)
        if B <= 0 or C <= 0:
            return 0
        s = i64(A * A + B * B + C * C + A * B + A * C + B * C)
        return i64(cdiv((L - x) * (Hlo - Y) * s, L * L * L))

    def predecessor(self, p, g, gh, t, opposite):
        L = LN
        if p['off'] % 8004 != 0 or g <= 0 or not p['r'] or not p['u']:
            return 0
        Bc = 894400 if p['off'] in (0, 16008) else 1333000
        eff = cdiv(p['u'] * g, L)
        if not eff:
            return 0
        effhi = divup(p['v'] * gh, L)
        d = 0 if g == L else rtn(L * L - g * g) + 1
        z = p['b'] + divup(d * p['v'], Bc)
        if z >= p['r']:
            return 0
        x = divup(max(0, z) * L, p['r'])
        w = effhi + upperN(Bc, z, z)
        if w <= 0:
            return 0
        Y = divup(w * L, p['r']) - Bc
        if Y <= 0:
            return 0
        low = cdiv((cdiv(L * L, p['R']) - p['b']) * L, effhi)
        high = divup((cdiv(L * L, p['r']) + 1 - p['a']) * L, eff)
        if low <= Y or high > 15 * L:
            return 0
        if g < L:
            spread = Bc - cdiv(p['a'] * L, effhi if p['a'] >= 0 else eff) + 1
            if spread > 0:
                x = max(x, L - cdiv((low - Y) * L, spread))
        if opposite:
            den = 100 * eff + t * p['a']
            if den <= 0:
                return 0
            x = max(x, divup(t * L * L * L, p['r'] * den))
        if x >= L:
            return 0
        hh = divup((cdiv(L * L, p['r']) + 1 - cdiv(p['a'] * x, L) + 1) * L, eff)
        h0 = cdiv((cdiv(L * L, p['R']) - cdiv(p['b'] * x, L) - 1) * L, effhi)
        A = max(0, x - divup(t * hh, 100)) if opposite else x + cdiv(t * h0, 100)
        C = L - divup(t * high, 100) if opposite else L + cdiv(t * low, 100)
        E = L - divup(t * Y, 100) if opposite else L + cdiv(t * Y, 100)
        if C <= 0 or E <= 0 or A < 0:
            return 0
        s = i64(A * A + C * C + E * E + A * C + A * E + C * E)
        return i64(cdiv((L - x) * (low - Y) * s, L * L * L))

    def positive(self, p, q, gam, glo, t):
        L = LN
        if p['u'] == 0 or p['r'] <= 0:
            return I64
        Hmax = cdiv(L * L, p['r']) + 1 - p['a']
        w = p['u'] if p['b'] >= 0 else p['v']
        z = 100 * L - t * (cdiv(p['b'] * L, w) + 1)
        if z <= 0:
            return I64
        v = i64(L + cdiv(Hmax * t * L, 100 * p['u']) + 1)
        if v > 10 * L:
            return I64
        cost = cdiv(10000 * v * v * v * v, t * z * L * L) + 1
        if cost > 100000 * L:
            return I64
        if gam < 0:
            b = 100 * cdiv(cdiv((-gam) * q['u'], L) * q['r'], L)
            a = t * lowerN(q['a'], q['r'], q['R'])
            x = b + a
            if x > t * L and b > 0:
                c = x - t * L
                z0 = i64(cdiv(c * L, x))
                y0 = i64(cdiv(c * L, b))
                assert z0 <= L and y0 <= L
                cost -= cdiv(100 * z0 * y0 * y0 * y0, L * L * L * t)
        cost -= (self.predecessor(p, L, L, t, 0) + self.predecessor(q, -gam, -glo, t, 1)
                 + self.gain(p, L, L, t, 0) + self.gain(q, -gam, -glo, t, 1))
        assert cost > 0
        return i64(cost)

    def check(self, p, q, g, h):
        L = LN
        m = [0] * self.n
        qp = upperN(h, q['u'], q['v'])
        qn = upperN(-g, q['u'], q['v'])
        for j in range(self.n):
            x, y, e, _ = self.rays[j]
            z1 = -x * (p['b'] if x < 0 else p['a']) + y * (p['u'] if y < 0 else p['v'])
            z2 = -x * (q['b'] if x < 0 else q['a']) + (-y * qn if y < 0 else y * qp)
            H1 = cdiv(self.G(e, z1, p['off']) * p['R'], L) + 1
            H2 = cdiv(self.G(e, z2, q['off']) * q['R'], L) + 1
            val = max(max(H1, H2), max(cdiv((e - x * L) * self.factor, 2000) + 1, cdiv(DN * L, 8)))
            m[j] = cdiv(L * L, val)
        best = None
        for k, t in enumerate(self.TILTS):
            cost = self.positive(p, q, h, g, t)
            if cost >= 100000 * L:
                continue
            total = 0
            a, b = 0, -1
            for j in range(self.n):
                c = m[j]
                d = i64((100 * self.rays[j][0] - t * self.rays[j][1]) * c)
                if d >= 0 and b >= 0:
                    total += self.rays[j][3] * a * c * (d * d + d * b + b * b)
                a, b = c, d
            gn = i64(cdiv(total, 10000 * L * L * L))
            score = gn - 8 * cost
            if score > 0:
                self.OUT[20 + k] += 1
                self.OUT[3] = min(self.OUT[3], score)
                return 1
            best = score if best is None else max(best, score)
        return -I64 - 1 if best is None else best

    def build(self):
        self.xyz = []
        self.tris = []

        def idx(x, y, z):
            for j, v in enumerate(self.xyz):
                if v[0] == x and v[1] == y and v[2] == z:
                    return j
            assert len(self.xyz) < NR and abs(x) + abs(y) + abs(z) == GRIDN
            self.xyz.append((x, y, z, rtn(LN * LN * (x * x + y * y + z * z)) + 1))
            return len(self.xyz) - 1
        for i in (-1, 1):
            for j in (-1, 1):
                for k in (-1, 1):
                    for x in range(GRIDN):
                        for y in range(GRIDN - x):
                            z = GRIDN - x - y
                            a = idx(x * i, y * j, z * k)
                            b = idx((x + 1) * i, y * j, (z - 1) * k)
                            c = idx(x * i, (y + 1) * j, (z - 1) * k)
                            self.tris.append((a, b, c))
                            if z >= 2:
                                self.tris.append((b, c, idx((x + 1) * i, (y + 1) * j, (z - 2) * k)))
        assert len(self.xyz) == NR and len(self.tris) == NT

    def solid(self, p, q, g, h):
        L = LN
        a = max(0, max(g, -h))
        ylo = lowerN(g, q['u'], q['v'])
        yhi = upperN(h, q['u'], q['v'])
        zlo = cdiv(rtn(L * L - max(g * g, h * h)) * q['u'], L)
        zhi = cdiv((rtn(L * L - a * a) + 1) * q['v'], L) + 1
        det = cdiv(cdiv(cdiv(cdiv(p['r'] * p['u'], L) * q['r'], L) * zlo, L), 1)
        if det < 20000:
            return 0
        Rr = []
        Tt = []
        for (x, y, z, E) in self.xyz:
            u = x * (p['a'] if x < 0 else p['b']) + y * (p['u'] if y < 0 else p['v'])
            b = x * (q['a'] if x < 0 else q['b']) + y * (ylo if y < 0 else yhi) + z * (zlo if z < 0 else zhi)
            s = cdiv(self.G(E, u, p['off']) * p['R'], L) + 1
            t = cdiv(self.G(E, b, q['off']) * q['R'], L) + 1
            mx = max(max(s, t), max(cdiv((E + x * L) * self.factor, 2000) + 1, cdiv(GRIDN * L, 8)))
            R = cdiv(L * L, mx)
            Rr.append(R)
            Tt.append(i64(R * (-x * L - upperN(u, p['r'], p['R']) - upperN(b, q['r'], q['R']))))
        total = 0
        for a_, b_, c_ in self.tris:
            total += Rr[a_] * Rr[b_] * Rr[c_] * max(0, Tt[a_] + Tt[b_] + Tt[c_])
        gn = i64(cdiv(GRIDN * total, L * L * L * L))
        if gn * det > 81 * L * L:
            self.OUT[19] += 1
            return 1
        return 0

    @staticmethod
    def G3(u):
        L = LN
        z = int(L * cos(acos(u / L) / 3))
        z = max(L // 2, min(L, z))
        while 4 * z * z * z - 3 * L * L * z > u * L * L:
            z -= 1
        while z < L and 4 * (z + 1) ** 3 - 3 * L * L * (z + 1) <= u * L * L:
            z += 1
        assert L // 2 <= z <= L and 4 * z * z * z - 3 * L * L * z <= u * L * L
        return cdiv(z * z * z, L * L)

    def visit(self, b):
        L = LN
        OUT = self.OUT
        OUT[0] += 1
        A, Bb = b
        p = self.pivot(A[0], Bb[0], A[2], Bb[2])
        q = self.pivot(A[1], Bb[1], A[3], Bb[3])
        da, db = self.da, self.db
        p['off'] = 4002 if da == 2 else (0 if da == 3 else 16008)
        q['off'] = 12006 if db == 2 else 8004
        if da == 3:
            p['r'] = cdiv(self.G3(p['a']) * A[2], L)
            p['R'] = cdiv((self.G3(p['b']) + 4) * Bb[2], L) + 1
            if p['b'] < 666666 and 3 * p['r'] * L > p['b'] * 2000000 + p['v'] * 2236068:
                OUT[1] += 1
                return 1
        if da == 4:
            r = L + rtn(cdiv((L + p['a']) * L, 2))
            R = L + rtn(cdiv((L + p['b']) * L, 2)) + 1
            p['r'] = i64(cdiv(r * r * A[2], 4 * L * L))
            p['R'] = divup(R * R * Bb[2], 4 * L * L)
            if p['b'] < 666666 and 3 * p['r'] * L > p['b'] * 2000000 + p['v'] * 2236068:
                OUT[1] += 1
                return 1
        if db == 3:
            q['r'] = cdiv(self.G3(q['a']) * A[3], L)
            q['R'] = cdiv((self.G3(q['b']) + 4) * Bb[3], L) + 1
            if q['b'] < 800000 and q['r'] * L > q['b'] * 800000 + q['v'] * 600000:
                OUT[1] += 1
                return 1
        g, h = A[4], Bb[4]
        if 3 * self.G(L, -p['a'], p['off']) * p['R'] < L * L:
            OUT[1] += 1
            return 1
        if self.solid(p, q, g, h):
            OUT[2] += 1
            return 1
        score = self.check(p, q, g, h)
        if score <= 0:
            score = max(score, self.check(q, p, g, h))
        if score > 0:
            OUT[2] += 1
            return 1
        best = k = 0
        for i in range(5):
            w = Bb[i] - A[i]
            weight = (4 if i < 2 else (2 if i == 4 else 5)) * w
            if w > self.step and weight > best:
                best, k = weight, i
        if not best or OUT[0] > self.limit:
            OUT[4] = score
            for i in range(5):
                OUT[5 + 2 * i] = A[i]
                OUT[6 + 2 * i] = Bb[i]
            return 0
        z = cdiv(A[k] + Bb[k], 2)
        cA = list(A)
        cA[k] = z
        nB = list(Bb)
        nB[k] = z
        return self.visit((cA, list(Bb))) and self.visit((list(A), nB))

    def test(self, domain, limit=5000000):
        self.OUT = [0] * 64
        self.limit = limit
        self.step = 50
        self.da, self.db = domain[10], domain[11]
        assert self.da in (2, 3, 4) and self.db in (2, 3)
        self.factor = 1335 if self.da == 4 else 1250 if self.da > 2 else (1125 if self.db == 3 else 1000)
        self.OUT[3] = I64
        self.rays = []

        def ray(x, y):
            n = len(self.rays)
            d = x * self.rays[-1][1] - y * self.rays[-1][0] if n else 0
            E = rtn((x * x + y * y) * LN * LN) + 1
            assert 0 <= d <= DN and n < KN
            self.rays.append((x, y, E, d))
        for x in range(0, DN):
            ray(x, DN)
        for y in range(DN, -DN, -1):
            ray(DN, y)
        for x in range(DN, cdiv(-DN * 3, 4) - 1, -1):
            ray(x, -DN)
        self.n = len(self.rays)
        A, Bb = [], []
        for i in range(5):
            index = 0 if i == 0 else (2 if i == 1 else (1 if i == 2 else i))
            A.append(domain[2 * index])
            Bb.append(domain[2 * index + 1])
            assert -LN <= A[i] <= Bb[i] <= LN
        ok = self.visit((A, Bb))
        good = bool(ok) and self.OUT[0] + 1 == 2 * (self.OUT[1] + self.OUT[2]) and self.OUT[3] > 0
        return ok, good, self.OUT


# ====================================================================== z43radius / a51radius

def zbound(h, k, z):
    c = isqrt((h * U) ** 2 // (10 ** 6 + h * h)) + 1
    a = (U * 1000 + k - 1) // k
    assert c * c * (10 ** 6 + h * h) >= (h * U) ** 2 and a * k >= 1000 * U
    return [100000, c, 780000, a, 0, 800000, 780000, U, 2 * z * 1000 - U, -800000]


def main():
    outp = sys.argv[1]
    neg = '--neg' in sys.argv
    out = open(outp, 'a')

    def emit(d):
        out.write(json.dumps(d) + '\n')
        out.flush()
        print(json.dumps(d), flush=True)
    t0 = time.time()
    Mk = M41()
    Nk = N41()
    emit(dict(tables='built (z41N nodes checked exactly: T_j(z) >= x, z <= 1)', sec=round(time.time() - t0, 1)))

    def runM(name, bounds, *args):
        t = time.time()
        ok, r = Mk.verify(bounds, *args)
        good = bool(ok) and r[0] + 1 == 2 * (r[1] + r[2]) and r[2] == sum(r[4:14]) + r[23]
        emit(dict(kernel='z41M', name=name, bounds=bounds, args=list(args), ok=ok, identity=good,
                  r0_3=r[:4], r23=r[23], open_box=r[14:] if not ok else [], sec=round(time.time() - t, 1)))
        return good

    def runN(name, box, limit=5000000):
        t = time.time()
        ok, good, o = Nk.test(box, limit)
        emit(dict(kernel='z41N', name=name, box=box, ok=ok, identity=good, out0_3=o[:4], out19=o[19],
                  open_box=o[4:15] if not ok else [], sec=round(time.time() - t, 1)))
        return good
    if neg:
        # negative controls: (a) the z43radius box widened to b_L <= .40 at k_L >= 1.000 (instead of
        # k_L >= 1.165); (b) the a51radius box widened the same way (b_L <= .40, k_L >= 1.000), with a
        # node budget of 300 000 (the real a51 box closes in 37 / 43 nodes); (c) a z41N.table node
        # lowered below its Chebyshev root (must be caught by the exact check).
        # (Widening the last coordinate pair to [-1, 1] is NOT a control: both kernels still close;
        # see logs/m41_explore.log.)
        b = zbound(400, 1000, 0)
        emit(dict(neg='z41M wider (h=400, k=1.000)', passed=runM('neg', b, 6, 4, 666666, 100, 350000)))
        emit(dict(neg='z41N wider (h=400, k=1.000)', passed=runN('neg', b + [2, 2])))
        b = zbound(400, 1000, 0)
        b[4] = -76000
        emit(dict(neg='a51 z41M wider (h=400, k=1.000), budget 300000', passed=runM('neg', b, 6, 3, 666666, 100, 300000)))
        emit(dict(neg='a51 z41N wider (h=400, k=1.000), budget 300000', passed=runN('neg', b + [2, 3], 300000)))
        try:
            x = 300
            z = F(round(U * cos(acos(x / 1000) / 6)) - 50, U)
            a_, b_ = F(1), z
            for _ in range(1, 6):
                a_, b_ = b_, 2 * z * b_ - a_
            assert b_ >= F(x, 1000)
            res = 'PASS (control did not fail!)'
        except AssertionError:
            res = 'FAIL AssertionError'
        emit(dict(neg='table node lowered by 5e-5', result=res))
        return
    # cross-check of our port against the archive's log of z41MN (tmp/z41MN.log)
    a = [-U, 666667, 800000, U]
    for db, want in ((4, ([11991, 580, 5416, 7035], 2029)), (3, ([12761, 1397, 4984, 3922], 1605))):
        bb = [0 if db == 4 else -U, 800000, 780000, U]
        ok, r = Mk.verify(a + bb + [-500000, U], 7, db, 666666, 100, 1100000)
        emit(dict(crosscheck='z41MN cap', db=db, ok=ok, r0_3=r[:4], r23=r[23], log=want, equal=(r[:4], r[23]) == want))
    for db, want in ((3, ([17787, 1866, 7028, 3625], 3454)), (2, ([17469, 886, 7849, 366], 4365))):
        bb = [0 if db == 2 else -U, 800000, 780000, U]
        ok, good, o = Nk.test(a + bb + [-500000, U, 4, db])
        emit(dict(crosscheck='z41MN square', db=db, ok=ok, identity=good, out0_3=o[:4], out19=o[19], log=want,
                  equal=(o[:4], o[19]) == want))
    # z43radius.check for the three plans used by z43close / z44close / z45close
    allok = True
    for plan in [(300, 1165, 0), (200, 1095, 0), (400, 1165, 0)]:
        h, k, z = plan
        assert 100 <= h <= 895 and 1000 <= k <= 1285 and 0 <= z <= 100
        bd = zbound(*plan)
        allok &= runM(str(plan), bd, 6, 4, 666666, 100, 350000)
        allok &= runN(str(plan), bd + [2, 2])
    # a51radius.check
    x = zbound(200, 1165, 0)
    x[4] = -76000
    assert len(x) == 10 and x[-2:] == [-U, -800000] and x[0] == 100000 and x[1] ** 2 * 26 > U ** 2 and x[3] * 1165 >= 1000 * U
    allok &= runM('a51 r23', x, 6, 3, 666666, 100, 1000000)
    allok &= runN('a51', x + [2, 3])
    emit(dict(summary='meridian kernels', all_pass=bool(allok), sec=round(time.time() - t0, 1)))


if __name__ == '__main__':
    main()
