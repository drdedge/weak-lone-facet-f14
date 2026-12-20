"""ang: our own exact checker for the angular row tables of the 5+7 (T7509) records (item V7).

Nothing from the archive is imported or executed.  The stored tables are read as JSON data
straight out of proof-data.zip.  The archive's replays (f38inverse.py, z39angle.py, z40angle.py,
h40mreview.py, h40review.py) were read as text only, for the conventions (grids, which family
uses which predecessor, the rules that *propose* a turn h, an axis X and a multiplier lambda).
The inequality itself is re-derived in README.md section 2 from Lemma 4.6 of principles.tex
(eq. (4.19), (4.20)) and arms.tex (a:slopeformula); the encoding in the 21 product functions,
the b,z curvature allowances and the pivot reference bounds are our own (a small symbolic algebra
below, and interval second-order jets); they do not copy the archive's hand-coded formulas.

What one table entry claims (lower bound of a normalised intercept I/k, in millionths):
  for a pole q located j-1 steps after the pivot, with q.K_i > 0, I = 1/(q.K_i), slope v = -I q.J,
  and every pivot parameter (b, z) in the table's box, every pole slope v in the slope interval
  [v_i, v_{i+1}] (and, for a predecessor-dependent row, every predecessor slope u in [u_t, u_t+1]),
      I/k >= sum over corners c of w_c(b, z) * (chord in v (and u) of the stored node entries)_c / 10^6
  with w_c the bilinear weights of the box corners (b0 z0, b0 z1, b1 z0, b1 z1).

Exactness: every number is an integer or a Fraction; square roots and the cube-angle cosine are
enclosed by integer bisection; every interval operation rounds outward to 2^-RB.
"""
from fractions import Fraction as Fr
from math import isqrt
from itertools import product
from functools import lru_cache
import json, zipfile, hashlib

N = 10 ** 6
BETA = Fr(3, 5)
B2 = BETA * BETA
RB = 110                       # outward rounding grid 2^-RB for intervals
ONE = 1 << RB


# ------------------------------------------------------------------ archive access (data only)

class Arch:
    def __init__(self, path):
        self.z = zipfile.ZipFile(path)

    def raw(self, name):
        return self.z.read('tmp/' + name)

    def json(self, name):
        return json.loads(self.raw(name))

    def sha(self, name):
        return hashlib.sha256(self.raw(name)).hexdigest()


# ------------------------------------------------------------------ exact enclosures

def fl(x, s=RB):           # floor to grid 2^-s
    return Fr((x.numerator << s) // x.denominator, 1 << s)


def ce(x, s=RB):
    return -fl(-x, s)


def sqrt_iv(x, s=RB):
    """[lo, hi] with lo <= sqrt(x) <= hi, x >= 0 Fraction."""
    x = Fr(x)
    assert x >= 0
    n = (x.numerator << (2 * s)) // x.denominator
    r = isqrt(n)
    lo = Fr(r, 1 << s)
    hi = Fr(r + 1, 1 << s)
    assert lo * lo <= x <= hi * hi
    return lo, hi


class Iv:
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi=None):
        lo = Fr(lo)
        hi = lo if hi is None else Fr(hi)
        assert lo <= hi, (lo, hi)
        self.lo, self.hi = lo, hi

    @staticmethod
    def r(lo, hi):
        return Iv(fl(lo), ce(hi))

    def __add__(self, o):
        o = cv(o)
        return Iv.r(self.lo + o.lo, self.hi + o.hi)
    __radd__ = __add__

    def __neg__(self):
        return Iv(-self.hi, -self.lo)

    def __sub__(self, o):
        return self + (-cv(o))

    def __rsub__(self, o):
        return cv(o) - self

    def __mul__(self, o):
        o = cv(o)
        p = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return Iv.r(min(p), max(p))
    __rmul__ = __mul__

    def inv(self):
        assert self.lo > 0 or self.hi < 0, 'division by an interval containing 0'
        return Iv.r(1 / self.hi, 1 / self.lo)

    def __truediv__(self, o):
        return self * cv(o).inv()

    def __rtruediv__(self, o):
        return cv(o) * self.inv()

    def sqrt(self):
        assert self.lo >= 0
        return Iv(sqrt_iv(self.lo)[0], sqrt_iv(self.hi)[1])

    def hull(self, o):
        return Iv(min(self.lo, o.lo), max(self.hi, o.hi))

    def pos(self):
        return self.lo > 0

    def __repr__(self):
        return f'[{float(self.lo):.12g},{float(self.hi):.12g}]'


def cv(x):
    return x if isinstance(x, Iv) else Iv(x)


class Jet:
    """third-order Taylor jet in one variable: f, f', f'', f''' (each an Iv)."""
    __slots__ = ('c',)

    def __init__(self, v, d=0, e=0, f=0):
        self.c = (cv(v), cv(d), cv(e), cv(f))

    @property
    def v(self):
        return self.c[0]

    @property
    def d(self):
        return self.c[1]

    @property
    def e(self):
        return self.c[2]

    @property
    def f(self):
        return self.c[3]

    def __add__(self, o):
        o = cj(o)
        return Jet(*(x + y for x, y in zip(self.c, o.c)))
    __radd__ = __add__

    def __neg__(self):
        return Jet(*(-x for x in self.c))

    def __sub__(self, o):
        return self + (-cj(o))

    def __rsub__(self, o):
        return cj(o) - self

    def __mul__(self, o):
        o = cj(o)
        f0, f1, f2, f3 = self.c
        g0, g1, g2, g3 = o.c
        return Jet(f0 * g0, f1 * g0 + f0 * g1, f2 * g0 + 2 * (f1 * g1) + f0 * g2,
                   f3 * g0 + 3 * (f2 * g1) + 3 * (f1 * g2) + f0 * g3)
    __rmul__ = __mul__

    def inv(self):
        # r = 1/f:  r1 = -f1/f^2,  r2 = 2 f1^2/f^3 - f2/f^2,  r3 = -6 f1^3/f^4 + 6 f1 f2/f^3 - f3/f^2
        f0, f1, f2, f3 = self.c
        r = f0.inv()
        r2 = r * r
        r3 = r2 * r
        return Jet(r, -(f1 * r2), 2 * (f1 * f1) * r3 - f2 * r2,
                   -6 * (f1 * f1 * f1) * r3 * r + 6 * (f1 * f2) * r3 - f3 * r2)

    def __truediv__(self, o):
        return self * cj(o).inv()

    def __rtruediv__(self, o):
        return cj(o) * self.inv()

    def sqrt(self):
        # s^2 = f:  s1 = f1/(2s),  s2 = (f2 - 2 s1^2)/(2s),  s3 = (f3 - 6 s1 s2)/(2s)
        f0, f1, f2, f3 = self.c
        s = f0.sqrt()
        i2 = (2 * s).inv()
        s1 = f1 * i2
        s2 = (f2 - 2 * (s1 * s1)) * i2
        s3 = (f3 - 6 * (s1 * s2)) * i2
        return Jet(s, s1, s2, s3)


def cj(x):
    return x if isinstance(x, Jet) else Jet(x)


# ------------------------------------------------------------------ the third-angle cosine u(b)

def _cmp_T3(w, b):
    """sign of w - b/sqrt(1+b^2), exactly (w rational)."""
    t = b / 1  # Fraction
    if t >= 0:
        if w < 0:
            return -1
        d = w * w * (1 + t * t) - t * t
        return (d > 0) - (d < 0)
    if w >= 0:
        return 1
    d = t * t - w * w * (1 + t * t)
    return (d > 0) - (d < 0)


@lru_cache(4096)
def u3_iv(b, s=96):
    """enclosure of u = cos(arccos(b/g)/3) in [.8, 1]: the root of 4u^3 - 3u = b/g on that branch
    (increasing there since 12u^2 - 3 > 0)."""
    b = Fr(b)
    lo, hi = Fr(4, 5), Fr(1)
    f = lambda u: _cmp_T3(4 * u ** 3 - 3 * u, b)
    assert f(lo) < 0 < f(hi) or f(hi) == 0
    L, H = 4 << s, 5 << s       # in units 2^-s / 5
    while H - L > 1:
        m = (L + H) // 2
        if f(Fr(m, 5 << s)) <= 0:
            L = m
        else:
            H = m
    return Iv(Fr(L, 5 << s), Fr(H, 5 << s))


def u3_jet(B):
    """jet in b of u(b) over the interval B (value enclosure by monotonicity, derivatives by
    implicit differentiation of 4u^3 - 3u = s, s = b/g:
        (12u^2-3) u1 = s1,   24 u u1^2 + (12u^2-3) u2 = s2,
        24 u1^3 + 72 u u1 u2 + (12u^2-3) u3 = s3,
    with s1 = g^-3, s2 = -3 b g^-5, s3 = -3 g^-5 + 15 b^2 g^-7)."""
    u = Iv(u3_iv(B.lo).lo, u3_iv(B.hi).hi)
    g = (1 + B * B).sqrt()
    ig = g.inv()
    ig2 = ig * ig
    ig3 = ig2 * ig
    ig5 = ig3 * ig2
    s1 = ig3
    s2 = -3 * B * ig5
    s3 = -3 * ig5 + 15 * (B * B) * ig5 * ig2
    den = 12 * u * u - 3
    assert den.pos()
    u1 = s1 / den
    u2 = (s2 - 24 * u * u1 * u1) / den
    u3 = (s3 - 24 * u1 * u1 * u1 - 72 * u * u1 * u2) / den
    return Jet(u, u1, u2, u3)


# ------------------------------------------------------------------ the 21 product functions

# radial (b) list: L2 second pivot: (1, U, U^2), U = g - b  (1/r = 1+U^2, 1/(rg) = 2U, b/(rg) = 1-U^2)
#                  L3 third pivot:  (1/u^3, 1/(g u^3), b/(g u^3))  (r = u^3 = C_3(b/g))
# tilt (z) list:  (1, z, a, 1/a, 1/a^2, c, c/a),  a = sqrt(1 + beta^2 z), c = sqrt(1 - z)

def radial_jets(kind, B, var=True):
    b = Jet(B, 1) if var else Jet(B)
    g = (1 + b * b).sqrt()
    if kind == 2:
        U = g - b
        return [Jet(1), U, U * U]
    u = u3_jet(B) if var else Jet(Iv(u3_iv(B.lo).lo, u3_iv(B.hi).hi))
    u3 = u * u * u
    x0 = u3.inv()
    x1 = x0 / g
    return [x0, x1, b * x1]


def tilt_jets(Zi, var=True):
    z = Jet(Zi, 1) if var else Jet(Zi)
    a = (1 + B2 * z).sqrt()
    c = (1 - z).sqrt()
    ia = a.inv()
    return [Jet(1), z, a, ia, ia * ia, c, c * ia]


def _split(I, n):
    w = (I.hi - I.lo) / n
    return [Iv(I.lo + i * w, I.lo + (i + 1) * w) for i in range(n)]


def centred(fun, I, n):
    """enclosures over the interval I of the values and second derivatives of the list of functions
    fun(S) -> list of jets.  On each of n pieces S with midpoint m: the centred forms
        f(S) in f(m) + f1(S) [-w/2, w/2],   f2(S) in f2(m) + f3(S) [-w/2, w/2]
    (intersected with the plain enclosures); hull over the pieces.  Where the enclosure of f1 (of f3)
    over all of I excludes 0, f (f2) is monotone on I and the exact range is the hull of the two
    endpoint evaluations, which is used instead."""
    vals = sec = d1 = d3 = None
    for S in _split(I, n):
        m = (S.lo + S.hi) / 2
        rad = Iv(-(S.hi - S.lo) / 2, (S.hi - S.lo) / 2)
        JS = fun(S)
        JM = fun(Iv(m))
        v = [Iv(max(p.lo, q.lo), min(p.hi, q.hi)) for p, q in ((jm.v + js.d * rad, js.v) for jm, js in zip(JM, JS))]
        e = [Iv(max(p.lo, q.lo), min(p.hi, q.hi)) for p, q in ((jm.e + js.f * rad, js.e) for jm, js in zip(JM, JS))]
        vals = v if vals is None else [a.hull(b) for a, b in zip(vals, v)]
        sec = e if sec is None else [a.hull(b) for a, b in zip(sec, e)]
        d1 = [j.d for j in JS] if d1 is None else [a.hull(j.d) for a, j in zip(d1, JS)]
        d3 = [j.f for j in JS] if d3 is None else [a.hull(j.f) for a, j in zip(d3, JS)]
    J0, J1 = fun(Iv(I.lo)), fun(Iv(I.hi))
    for k in range(len(vals)):
        if d1[k].lo > 0 or d1[k].hi < 0:
            vals[k] = J0[k].v.hull(J1[k].v)
        if d3[k].lo > 0 or d3[k].hi < 0:
            sec[k] = J0[k].e.hull(J1[k].e)
    return vals, sec


class Box:
    """enclosures of the 21 products at the 4 corners and of their pure second derivatives."""

    def __init__(self, kind, b0, b1, z0, z1, nsub=16):
        self.kind = kind
        self.b = (Fr(b0), Fr(b1))
        self.z = (Fr(z0), Fr(z1))
        Bi = Iv(*self.b)
        Zi = Iv(*self.z)
        xv, xe = centred(lambda S: radial_jets(kind, S), Bi, nsub)
        yv, ye = centred(tilt_jets, Zi, nsub)
        self.dbb = [[x * y for y in yv] for x in xe]       # d2/db2 of x_i(b) y_l(z) over the box
        self.dzz = [[x * y for y in ye] for x in xv]       # d2/dz2
        self.corner = []
        for b, z in product(self.b, self.z):
            xs = [j.v for j in radial_jets(kind, Iv(b), False)]
            ys = [j.v for j in tilt_jets(Iv(z), False)]
            self.corner.append([[x * y for y in ys] for x in xs])
        self.db2 = (self.b[1] - self.b[0]) ** 2
        self.dz2 = (self.z[1] - self.z[0]) ** 2
        self.a_ext = (sqrt_iv(1 + B2 * self.z[0])[0], sqrt_iv(1 + B2 * self.z[1])[1])

    def lower(self, coef):
        """per corner: exact lower bound of sum coef_il x_i y_l over the box, i.e. the corner value
        minus (sup f_bb^+ db^2 + sup f_zz^+ dz^2)/8 (a lower bound of the bilinear interpolation
        error of a function whose pure second derivatives are bounded above)."""
        def up(M):
            s = Fr(0)
            for (i, l), c in coef.items():
                I = M[i][l]
                s += c * (I.hi if c > 0 else I.lo)
            return s
        pen = (max(Fr(0), up(self.dbb)) * self.db2 + max(Fr(0), up(self.dzz)) * self.dz2) / 8
        out = []
        for M in self.corner:
            s = Fr(0)
            for (i, l), c in coef.items():
                I = M[i][l]
                s += c * (I.lo if c > 0 else I.hi)
            out.append(s - pen)
        return out


# ------------------------------------------------------------------ symbolic coefficients

# y-side monomials c^p a^q ; reduced to the 7 tilt atoms 0..6 = (1, z, a, 1/a, 1/a^2, c, c/a)
_ATOM = {(0, 0): 0, (0, 1): 2, (0, -1): 3, (0, -2): 4, (1, 0): 5, (1, -1): 6}


def ymul(p, q):
    out = {}
    for (a1, b1), c1 in p.items():
        for (a2, b2), c2 in q.items():
            k = (a1 + a2, b1 + b2)
            out[k] = out.get(k, 0) + c1 * c2
    return out


def yreduce(p):
    """to atom coefficients; a^2 = 1 + beta^2 z (z = atom 1)."""
    out = [Fr(0)] * 7
    for (pc, qa), c in p.items():
        if c == 0:
            continue
        if (pc, qa) == (0, 2):
            out[0] += c
            out[1] += B2 * c
        else:
            assert (pc, qa) in _ATOM, ('monomial outside the 21 products', pc, qa)
            out[_ATOM[pc, qa]] += c
    return out


Y1 = {(0, 0): Fr(1)}
YA = {(0, 1): Fr(1)}
YIA = {(0, -1): Fr(1)}
YC = {(1, 0): Fr(1)}
YZ = {(0, 2): 1 / B2, (0, 0): -1 / B2}        # z = (a^2 - 1)/beta^2


def ysc(p, s):
    return {k: v * s for k, v in p.items()}


def yadd(*ps):
    out = {}
    for p in ps:
        for k, v in p.items():
            out[k] = out.get(k, 0) + v
    return out


def radial_forms(kind):
    """x-atom combinations for 1/r, 1/(r g), b/(r g)."""
    if kind == 2:
        return {0: 1, 2: 1}, {1: 2}, {0: 1, 2: -1}
    return {0: 1}, {1: 1}, {2: 1}


def xy(xform, yexpr):
    """dict (i, l) -> coef for sum_i xform[i] x_i * yexpr."""
    yr = yreduce(yexpr)
    out = {}
    for i, ci in xform.items():
        for l, cl in enumerate(yr):
            if cl:
                out[i, l] = out.get((i, l), 0) + ci * cl
    return out


def addc(*cs):
    out = {}
    for c in cs:
        for k, v in c.items():
            out[k] = out.get(k, 0) + v
    return {k: v for k, v in out.items() if v}


def cplx(j, h):
    x, y = Fr(1), Fr(0)
    for _ in range(j):
        x, y = x - y * h, y + x * h
    return x, y


class Plane:
    """the test direction M0 for a target j-1 steps after the pivot, turn parameter h, axis X."""

    def __init__(self, kind, eps, j, h, X, gX):
        assert 2 <= j <= 6 and 0 < h * j < 6
        self.kind, self.eps, self.j, self.h, self.X, self.gX = kind, eps, j, h, X, gX
        Aj, Bj = cplx(j, h)
        assert Bj > 0                                   # 0 < j theta < pi
        self.Q = 1 + h * h
        self.Aj, self.Bj = Aj, Bj
        self.Y = Aj + X * Bj
        self.Z = X * Aj - Bj
        assert self.Y ** 2 + self.Z ** 2 == gX ** 2 * self.Q ** j   # |M0| = 1

    def Bv(self, v, der=False):
        """B(v) = Y(1 - eps v) - Z v / a  (or dB/dv) as a y-expression."""
        if der:
            return yadd(ysc(Y1, -self.eps * self.Y), ysc(YIA, -self.Z))
        return yadd(ysc(Y1, self.Y * (1 - self.eps * v)), ysc(YIA, -self.Z * v))

    def coef(self, v, der=False, lam=None, u=None):
        """21 coefficients of the lower bound  B(v)/(gX r) [bracket]  of I/k (a:slopeformula)."""
        ir, irg, brg = radial_forms(self.kind)
        h, Y, Z, gX, eps, j = self.h, self.Y, self.Z, self.gX, self.eps, self.j
        K0 = 1 + h * self.Aj / self.Bj
        w = -h / (gX * self.Bj)                       # coefficient of r^-1 (n . M0) g_X Q^{j/2}
        terms = [xy(ir, ysc(Y1, K0)),
                 xy(irg, ysc(YC, w * Y)),
                 xy(brg, ysc(YIA, w * Z)),
                 xy(irg, ysc(ymul(YZ, YIA), w * Z * BETA))]
        if lam is not None:
            m = j - 2
            assert m >= 2
            Am, Bm = cplx(m, h)
            assert Bm > 0
            Qm = self.Q ** m
            e1 = 1 - eps * u
            c1 = lam * h / Bm                         # lambda_0 h Q^{m/2} / B_m   (n . V term)
            c2 = lam / (2 * gX * Qm)                  # lambda_0 h Q / B_2 / (g_X Q^{j/2})  (M0 . V term)
            Lq = self.Bj * lam * lam / (4 * Bm * Qm)  # P_0 lambda_0^2 / 2
            terms += [xy(brg, ysc(Y1, c1 * e1)),
                      xy(irg, ysc(YZ, c1 * e1 * BETA)),
                      xy(irg, ysc(YC, c1 * u)),
                      xy(ir, ysc(Y1, c2 * Y * u)),
                      xy(ir, ysc(YA, c2 * Z * e1)),
                      xy(ir, yadd(ysc(ymul(YA, YA), -Lq * e1 * e1), ysc(Y1, -Lq * u * u)))]
        br = addc(*terms)
        # multiply by B(v)/g_X: distribute the y-expression over the bracket's y-atoms
        Bv = self.Bv(v, der)
        inv_atom = {0: (0, 0), 2: (0, 1), 3: (0, -1), 4: (0, -2), 5: (1, 0), 6: (1, -1)}
        out = {}
        for (i, l), c in br.items():
            if l == 1:      # z atom
                ye = ymul(YZ, Bv)
            else:
                ye = ymul({inv_atom[l]: Fr(1)}, Bv)
            for l2, c2 in enumerate(yreduce(ye)):
                if c2:
                    out[i, l2] = out.get((i, l2), 0) + c * c2 / gX
        return {k: v for k, v in out.items() if v}

    def Bpos(self, v, der, box):
        """B(v) > 0 on the box: affine in 1/a, so check both extremes of a."""
        e = self.Bv(v, der)
        c0 = e.get((0, 0), 0)
        c1 = e.get((0, -1), 0)
        return all(c0 + c1 / a > 0 for a in box.a_ext)


# ------------------------------------------------------------------ proposal rules (parameters only)

def axis_rule(bm, zm):
    """a rational axis X = 2p/(1-p^2) (so g_X = (1+p^2)/(1-p^2) is rational), near
    t = (b+.6z)/sqrt((1+.36z)(1-z)); p on the 10^-6 grid (rule of z39angle.rational_axis /
    h40review.axis, read as specification; only a parameter choice)."""
    t2 = (bm + BETA * zm) ** 2 / ((1 + B2 * zm) * (1 - zm))
    lo, hi = 0, N
    while lo < hi:
        m = (lo + hi) // 2
        q = Fr(2 * m + 1, 2 * N)
        if t2 > (2 * q / (1 - q * q)) ** 2:
            lo = m + 1
        else:
            hi = m
    p = Fr(lo, N)
    return 2 * p / (1 - p * p), (1 + p * p) / (1 - p * p), lo


def turn_rule_L2(axis_p, eps100, j, l, r):
    """z39angle.turn (read as specification): integer bisection for a turn h."""
    t = 100 * (l + r)
    d = 200000 - eps100 * (l + r)
    x = 2 * axis_p * N
    g = N * N - axis_p * axis_p
    C = g * d - x * t
    S = g * t + x * d
    a, b = 1000, 1320000
    if S <= 0:
        return Fr(a, N)
    while a < b:
        m = (a + b) // 2
        n = 2 * m + 1
        u, v = 1, 0
        for _ in range(j - 1):
            u, v = 2 * N * u - n * v, 2 * N * v + n * u
        if v > 0 and S * u > C * v:
            a = m + 1
        else:
            b = m
    return Fr(a, N)


def turn_rule_L3(X, eps, j, l, r, start):
    """h40review.trial / h40mreview.trial (read as specification)."""
    mid = Fr(l + r, 2000)
    sn = X * (1 - eps * mid) + mid
    cs = 1 - eps * mid - X * mid
    a, b = start, {2: 2999500, 3: 1694545, 4: 985805, 5: 717841}[j]
    if sn <= 0:
        assert start > 0
        return Fr(a, N)
    while a < b:
        m = (a + b) // 2
        u, v = 1, 0
        for _ in range(j - 1):
            u, v = 2 * N * u - (2 * m + 1) * v, 2 * N * v + (2 * m + 1) * u
        if v >= 0 and sn * u > cs * v:
            a = m + 1
        else:
            b = m
    return Fr(a, N)


def isqrt_lo(x, m):
    """floor(sqrt(x) m)/m for a Fraction x (the two enclosure precisions used by the archive's
    multiplier proposals: m = 2^124 or 10^20); only a parameter choice."""
    return Fr(isqrt(m * m * x.numerator // x.denominator), m)


def lam_rule(P, u, eps, a2, lo_a):
    """z40angle.Joint / h40mreview.condition multiplier (read as specification), on the 10^-6 grid."""
    m = P.j - 2
    C, S = cplx(m, P.h)
    Y = C + P.X * S
    Z = P.X * C - S
    d = 1 - eps * u
    w = (Y * u + Z * d * lo_a) / (P.gX * (u * u + d * d * a2))
    return Fr((w * N + Fr(1, 2)).numerator // (w * N + Fr(1, 2)).denominator, N)
