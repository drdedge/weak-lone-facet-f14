"""lflib: exact (rational, outward-rounded) library for an independent re-derivation of the
two-path section test of "The Lone Facet Theorem" (Prop 8.1), for our trees 7719 (6+6),
7509 (5+7), 7077 (4+8).  Standard library only.  This is our own implementation.  The
formulas, the section constant and the box domain follow the preprint (10.5281/zenodo.25196536).

Conventions (paper Section 2; our reach13/orbit.py uses the same polar picture):
  * centroid at 0; P = {X : q_i . X <= 1}; poles q_i; root e is the longest pole, |e| = 1.
  * tree: every non-root pole q has a parent p with q . p > |q|^2 (strict comparison).
  * 6+6 (T7719, parent array [-1,0,1,2,3,4,5,0,7,8,9,10,11]): root plus two disjoint paths
    L_1..L_6 and S_1..S_6.
  * pivot j on a path: pole q_j = r (d e + s v), s = sqrt(1-d^2), v unit transverse to e,
    b = d/s (cotangent), k = C_j(d)/r.  Lemma 2.3 gives k >= 1.
  * plane of the section (Section 8.1, 6+6 row of the table: beta = 9/25, tau = 0):
    Y = (v_L + v_S)/2, z = |Y|^2, D = (v_L - v_S)/|v_L - v_S|, J = e + beta Y, K = D.
    Orthonormal frame (e, D, Yhat):  v_L = (0, sqrt(1-z), sqrt z), v_S = (0, -sqrt(1-z), sqrt z),
    J = (1, 0, beta sqrt z), K = (0, 1, 0).  Section points X = x J + y K.

Everything that enters a certificate is a Fraction or an interval of Fractions whose ends are
rounded outward to dyadics (PREC bits).  Square roots use math.isqrt.  C_k uses the Chebyshev
characterisation  C_k(cos t) = x^k,  x = cos(t/k) = the root of T_k(x) = cos t in [cos(pi/k), 1].
"""
from fractions import Fraction as Fr
from math import isqrt, floor, ceil
import functools

PREC = 64
_SC = 1 << PREC


def rdn(q):
    q = Fr(q)
    return Fr(floor(q * _SC), _SC)


def rup(q):
    q = Fr(q)
    return Fr(ceil(q * _SC), _SC)


def _ceil_sh(x, k):
    """ceil(x / 2^k) for an integer x."""
    return -((-x) >> k)


def _fl(q):
    """floor(q 2^PREC) for a rational q."""
    q = Fr(q)
    return (q.numerator << PREC) // q.denominator


def _cl(q):
    """ceil(q 2^PREC) for a rational q."""
    q = Fr(q)
    return -((-q.numerator << PREC) // q.denominator)


class I:
    """closed interval [a, b] / 2^PREC with integer ends a <= b (fixed point), every operation
    rounded outward.  .lo and .hi give the ends as Fractions.  Integer ends keep the hot path free
    of gcd normalisation; the values are exactly the 2^-PREC dyadics that rdn/rup produce."""
    __slots__ = ('a', 'b')

    def __init__(self, lo, hi=None):
        if hi is None:
            hi = lo
        self.a, self.b = _fl(lo), _cl(hi)
        if self.a > self.b:
            raise ValueError('empty interval')

    @classmethod
    def raw(cls, a, b):
        o = object.__new__(cls)
        o.a, o.b = a, b
        return o

    @property
    def lo(self):
        return Fr(self.a, _SC)

    @property
    def hi(self):
        return Fr(self.b, _SC)

    @staticmethod
    def _c(x):
        if isinstance(x, I):
            return x
        if isinstance(x, int):
            return I.raw(x << PREC, x << PREC)
        return I(x)

    def __add__(s, o):
        o = I._c(o); return I.raw(s.a + o.a, s.b + o.b)
    __radd__ = __add__

    def __sub__(s, o):
        o = I._c(o); return I.raw(s.a - o.b, s.b - o.a)

    def __rsub__(s, o):
        return I._c(o) - s

    def __neg__(s):
        return I.raw(-s.b, -s.a)

    def __mul__(s, o):
        o = I._c(o)
        p = (s.a * o.a, s.a * o.b, s.b * o.a, s.b * o.b)
        return I.raw(min(p) >> PREC, _ceil_sh(max(p), PREC))
    __rmul__ = __mul__

    def __truediv__(s, o):
        o = I._c(o)
        if o.a <= 0 <= o.b:
            raise ZeroDivisionError('interval division by an interval containing 0')
        q = [(x << PREC, y) for x in (s.a, s.b) for y in (o.a, o.b)]
        return I.raw(min(x // y for x, y in q), max(-((-x) // y) for x, y in q))

    def __rtruediv__(s, o):
        return I._c(o) / s

    def __repr__(self):
        return f'I[{self.a / _SC:.12g}, {self.b / _SC:.12g}]'


def sqrt_lo(q):
    """rational s <= sqrt(q), q >= 0, error <= 2^-PREC."""
    q = Fr(q)
    if q <= 0:
        return Fr(0)
    m = floor(q * _SC * _SC)
    return Fr(isqrt(m), _SC)


def sqrt_hi(q):
    """rational s >= sqrt(q), q >= 0."""
    q = Fr(q)
    if q <= 0:
        return Fr(0)
    m = ceil(q * _SC * _SC)
    s = isqrt(m)
    if s * s < m:
        s += 1
    return Fr(s, _SC)


def _isqrt_up(m):
    s = isqrt(m)
    return s + (s * s < m)


def isqrt_iv(x):
    """[sqrt(lo), sqrt(hi)] (negative parts clipped to 0), on the integer ends."""
    x = I._c(x)
    return I.raw(isqrt(max(x.a, 0) << PREC), _isqrt_up(max(x.b, 0) << PREC))


def root_lo(q, n):
    """rational lower bound of q^(1/n), q >= 0 (integer root at 2^-PREC)."""
    q = Fr(q)
    if q <= 0:
        return Fr(0)
    m = floor(q * _SC ** n)
    s = _iroot(m, n)
    return Fr(s, _SC)


def root_hi(q, n):
    q = Fr(q)
    if q <= 0:
        return Fr(0)
    m = ceil(q * _SC ** n)
    s = _iroot(m, n)
    if s ** n < m:
        s += 1
    return Fr(s, _SC)


def _iroot(m, n):
    """floor(m^(1/n)) for integer m >= 0."""
    if m < 2:
        return m
    x = 1 << ((m.bit_length() + n - 1) // n)
    while True:
        y = ((n - 1) * x + m // x ** (n - 1)) // n
        if y >= x:
            break
        x = y
    while x ** n > m:
        x -= 1
    while (x + 1) ** n <= m:
        x += 1
    return x


# ---------------------------------------------------------------- angular envelope C_k (2.4)

PI_LO = Fr(314159265, 10 ** 8)          # 3.14159265 < pi


def cheb(k, x):
    """T_k(x) by the three-term recurrence (exact)."""
    t0, t1 = Fr(1), Fr(x)
    if k == 0:
        return t0
    for _ in range(k - 1):
        t0, t1 = t1, 2 * x * t1 - t0
    return t1


@functools.lru_cache(maxsize=None)
def cos_pi_over_k_hi(k):
    """rational x0 >= cos(pi/k) for k >= 3: the Taylor partial sum p(y) = 1 - y^2/2 + y^4/24
    - y^6/720 + y^8/40320 satisfies cos y <= p(y) for |y| <= 9 (alternating series whose terms
    y^(2n)/(2n)! decrease from n = 4 on when y^2 <= 90, so stopping after a + term overestimates),
    and p is decreasing on [0, 3/2] (p'(y) = -y + y^3/6 - y^5/120 + y^7/5040 < 0 there), so with
    y = PI_LO/k <= pi/k <= pi/3 < 3/2:  cos(pi/k) <= cos(y) <= p(y)."""
    if k < 3:
        raise ValueError('k >= 3')
    y = PI_LO / k
    return 1 - y ** 2 / 2 + y ** 4 / 24 - y ** 6 / 720 + y ** 8 / 40320


CKEY = 16                                # C_k arguments are rounded up to 2^-CKEY (cache key)


def _cheb_ge(k, m, cd):
    """exact test T_k(m / 2^PREC) >= cd / 2^CKEY, with u_j = T_j(m/S) S^j in integers:
    u_0 = 1, u_1 = m, u_{j+1} = 2 m u_j - S^2 u_{j-1}."""
    u0, u1 = 1, m
    s2 = _SC * _SC
    for _ in range(k - 1):
        u0, u1 = u1, 2 * m * u1 - s2 * u0
    return u1 << CKEY >= cd * _SC ** k


@functools.lru_cache(maxsize=None)
def _C_hi_key(k, cd):
    """integer upper bound (scale 2^PREC) of C_k(c) at the dyadic c = cd / 2^CKEY in [-1, 1).
    On [cos(pi/k), 1] T_k increases from -1 to 1, and C_k(c) = x^k for its root x of T_k = c;
    bisection keeps T_k(hi) >= c, so hi >= x and hi^k >= C_k(c)."""
    if k == 1:
        return max(cd, 0) << (PREC - CKEY)
    if k == 2:
        return ((1 << CKEY) + cd) << (PREC - CKEY - 1)    # (1 + c)/2, exact
    lo = _cl(cos_pi_over_k_hi(k))                          # lo >= cos(pi/k)
    if _cheb_ge(k, lo, cd):
        hi = lo
    else:
        hi = _SC
        while hi - lo > 1 << (PREC - 48):
            mid = (lo + hi) >> 1
            if _cheb_ge(k, mid, cd):
                hi = mid
            else:
                lo = mid
    return -((-hi ** k) // _SC ** (k - 1))


def C_hi_int(k, c):
    """integer upper bound (scale 2^PREC) of C_k(c') for every c' <= c / 2^PREC (C_k is
    nondecreasing in c)."""
    if c >= _SC:
        return _SC
    cd = max(_ceil_sh(c, PREC - CKEY), -(1 << CKEY))
    return _SC if cd >= 1 << CKEY else _C_hi_key(k, cd)


def C_hi(k, c):
    """rigorous upper bound of C_k(c') for every c' <= c (Fraction in, Fraction out)."""
    return Fr(C_hi_int(k, _cl(c)), _SC)


# ---------------------------------------------------------------- Theorem 6.1 score

def F_hi(u_lo, v_lo):
    """upper bound of F(u,v) = 3 + 2u^(-1/3) - v^(2/3) for u >= u_lo > 0 (or u = inf), v >= v_lo >= 0."""
    t = Fr(3)
    if u_lo is not None:
        t += 2 / root_lo(Fr(u_lo), 3)
    v_lo = max(Fr(v_lo), Fr(0))
    t -= root_lo(v_lo * v_lo, 3)
    return t


def G_hi(a_lo):
    """upper bound of G(a) = 3/16 (2-a)_+^2 (1 + 3/a^2 + 2/a^3)^2 for a >= a_lo > 0 (G decreasing).

    The outer square is as in Theorem 6.1."""
    a = Fr(a_lo)
    if a >= 2:
        return Fr(0)
    return Fr(3, 16) * (2 - a) ** 2 * (1 + 3 / a ** 2 + 2 / a ** 3) ** 2


def score_hi(m_hi, b_lo, n_lo, l_lo):
    """upper bound of sum_sigma F(n_sigma/m, l_sigma/m) + G((b/m)^(1/3)); n_lo, l_lo are pairs
    (sigma = +, -); n_lo entries may be None for N_sigma = infinity."""
    s = Fr(0)
    for n, l in zip(n_lo, l_lo):
        s += F_hi(None if n is None else Fr(n) / m_hi, Fr(l) / m_hi)
    s += G_hi(root_lo(Fr(b_lo) / m_hi, 3))
    return s


# ---------------------------------------------------------------- planar polygons (exact)

def hull(points):
    """convex hull (ccw, no collinear points) of rational points, Andrew's monotone chain."""
    pts = sorted(set(points))
    if len(pts) <= 2:
        return pts

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
    lower, upper = [], []
    for p in pts:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(p)
    for p in reversed(pts):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(p)
    return lower[:-1] + upper[:-1]


def clip_x(poly, sgn):
    """part of a ccw polygon with sgn * x >= 0."""
    out = []
    n = len(poly)
    for i in range(n):
        p, q = poly[i], poly[(i + 1) % n]
        pin, qin = sgn * p[0] >= 0, sgn * q[0] >= 0
        if pin:
            out.append(p)
        if pin != qin:
            t = p[0] / (p[0] - q[0])
            out.append((p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])))
    return out


def mom_x2(poly):
    """12 * int x^2 dA over a ccw polygon (Green's theorem), exact.  This is the paper's
    M = J(1,0) = 12 int_0^inf t^2 W(t,0) dt when poly is the part with x >= 0."""
    s = Fr(0)
    n = len(poly)
    for i in range(n):
        (x1, y1), (x2, y2) = poly[i], poly[(i + 1) % n]
        s += (x1 * x1 + x1 * x2 + x2 * x2) * (x1 * y2 - x2 * y1)
    return s


def mom_x2_fan(poly):
    """second integration rule (cross-check): triangle fan from vertex 0,
    int x^2 over triangle = A/6 (a^2+b^2+c^2+ab+bc+ca), times 12."""
    s = Fr(0)
    p0 = poly[0]
    for i in range(1, len(poly) - 1):
        p1, p2 = poly[i], poly[i + 1]
        A = ((p1[0] - p0[0]) * (p2[1] - p0[1]) - (p2[0] - p0[0]) * (p1[1] - p0[1])) / 2
        a, b, c = p0[0], p1[0], p2[0]
        s += A / 6 * (a * a + b * b + c * c + a * b + b * c + c * a)
    return 12 * s


def boundary_at(poly, x):
    """(upper, lower) y of a convex ccw polygon at abscissa x (inside its x-range)."""
    ys = []
    n = len(poly)
    for i in range(n):
        p, q = poly[i], poly[(i + 1) % n]
        if (p[0] - x) * (q[0] - x) <= 0:
            if p[0] == q[0]:
                ys += [p[1], q[1]]
            else:
                t = (x - p[0]) / (q[0] - p[0])
                ys.append(p[1] + t * (q[1] - p[1]))
    return max(ys), min(ys)


# ---------------------------------------------------------------- 6+6 box bounds

BETA66 = Fr(9, 25)


def unit_dirs(n):
    """n rational points on the unit circle (Pythagorean parametrisation), roughly uniform."""
    import math
    out = [(Fr(-1), Fr(0))]
    for i in range(1, n):
        phi = -math.pi + 2 * math.pi * i / n
        t = Fr(round(math.tan(phi / 2) * 4096), 4096)
        out.append(((1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)))
    return sorted(set(out))


def arm_data(b, k):
    """intervals for d, s, r of a pivot-2 pole from boxes b = (lo, hi), k = (lo, hi), b > 0."""
    b = I(*b); kk = I(*k)
    den = isqrt_iv(1 + b * b)
    d = b / den
    s = 1 / den
    # monotone tightening: d increasing, s decreasing in b
    blo, bhi = Fr(b.lo), Fr(b.hi)
    d = I(max(d.lo, rdn(blo / sqrt_hi(1 + blo * blo))), min(d.hi, rup(bhi / sqrt_lo(1 + bhi * bhi))))
    s = I(max(s.lo, rdn(1 / sqrt_hi(1 + bhi * bhi))), min(s.hi, rup(1 / sqrt_lo(1 + blo * blo))))
    r = (1 + d) / (2 * kk)                         # C_2(d) = (1 + d)/2
    return d, s, r


def _mul_up(x, y):
    """ceil(x y / 2^PREC) for integers (fixed-point product rounded up)."""
    return _ceil_sh(x * y, PREC)


def cap_hi_int(nv_hi, cv_hi, c_lo):
    """integer (scale 2^PREC) upper bound of max{p.v : |p| <= 1, p.n >= c}
    = |v| cos((arccos cv - arccos c)_+), which is increasing in cv and decreasing in c.
    For cv < c the cosine is c cv + sqrt(1 - c^2) sqrt(1 - cv^2) (both roots rounded up; if c > 1
    the cap is empty and any value is a valid bound)."""
    if cv_hi >= c_lo:
        return nv_hi
    s2 = _SC * _SC
    g = (_mul_up(c_lo, cv_hi)
         + _mul_up(_isqrt_up(max(s2 - c_lo * c_lo, 0)), _isqrt_up(max(s2 - cv_hi * cv_hi, 0))))
    return _mul_up(nv_hi, min(_SC, g))


def cap_hi(nv_hi, cv_hi, c_lo):
    """Fraction wrapper of cap_hi_int."""
    return Fr(cap_hi_int(_cl(nv_hi), _cl(cv_hi), _fl(c_lo)), _SC)


def pre_66(box, beta=BETA66):
    """the box-only quantities of U_hi_66, computed once per box:
    z, and per arm (sign, A, B, r, c_lo) with n_2 . v = w_x A + sign w_y B,
    A = d + beta s z, B = s sqrt(1 - z), c = 2 r - d (the depth-1 cap level)."""
    zz = I(*box[4])
    cz = isqrt_iv(1 - zz)
    arms = []
    for sgn, bi, ki in ((1, box[0], box[1]), (-1, box[2], box[3])):
        d, s, r = arm_data(bi, ki)
        arms.append((sgn, d + beta * (s * zz), s * cz, r, (2 * r - d).a))
    return beta * beta * zz, arms


POLES66 = ('e', 'L1', 'L2', 'L3', 'L4', 'L5', 'L6', 'S1', 'S2', 'S3', 'S4', 'S5', 'S6')


def pole_U_66(wx, wy, pre):
    """integer (scale 2^PREC) upper bounds of q . v for each pole of POLES66, uniformly on the box
    behind pre = pre_66(box), v = w_x J + w_y K of any length (w_x, w_y intervals):
      e: e . v = w_x;   pivots q_2 = r n_2;   depth-1 poles q_1 = (e + p)/2 with |p| <= 1,
      p.n_2 >= 2 r - d (the comparison of q_2 on q_1);   depth j = 3..6 on each path:
      min(r |v| C_{j-1}(vhat.n_2), |v| C_{j+1}(vhat.e)) (Lemma 2.3 from the pivot, j - 2 steps,
      and from the root, j steps).  The deep bounds are nested: C_k is nondecreasing in k."""
    b2z, arms = pre
    nv = isqrt_iv(wx * wx * (1 + b2z) + wy * wy)       # |v|, |J|^2 = 1 + beta^2 z, J.K = 0
    ce = (wx / nv).b                                   # vhat . e
    croot = [C_hi_int(j + 1, ce) for j in (3, 4, 5, 6)]
    out = [wx.b]
    for sgn, A, B, r, c_lo in arms:
        wyB = wy * B
        nvdot = wx * A + (wyB if sgn > 0 else -wyB)    # n_2 . v
        cv = (nvdot / nv).b
        out.append(_ceil_sh(wx.b + cap_hi_int(nv.b, cv, c_lo), 1))
        out.append((r * nvdot).b)
        for j, cr in zip((3, 4, 5, 6), croot):
            out.append(_mul_up(nv.b, min(_mul_up(r.b, C_hi_int(j - 1, cv)), cr)))
    return out


def U_hi_66_pre(wx, wy, pre):
    """integer (scale 2^PREC) upper bound of h_Q(v) = max_i q_i . v (max of pole_U_66)."""
    return max(pole_U_66(wx, wy, pre))


def U_hi_66(omega, box, beta=BETA66):
    """Fraction upper bound of h_Q(v) for one direction omega (see U_hi_66_pre)."""
    return Fr(U_hi_66_pre(I(omega[0]), I(omega[1]), pre_66(box, beta)), _SC)


def M_hi_66(box, beta=BETA66):
    """upper bound of M = 12 int_0^1 x^2 W(x,0) dx: for 0 <= x <= 1 (root row e.X <= 1),
    W(x,0) <= sum_arms (1 - x q.J)/|q.K| with q the pivot (q.J > 0)."""
    zz = I(*box[4])
    cz = isqrt_iv(1 - zz)
    a0 = Fr(0); a1 = Fr(0)
    for bi, ki in ((box[0], box[1]), (box[2], box[3])):
        d, s, r = arm_data(bi, ki)
        qJ = r * (d + beta * s * zz)
        qK = r * s * cz
        if qK.lo <= 0:
            return None
        a0 += rup(1 / qK.lo)
        a1 += rdn(qJ.lo / qK.hi)
    x1 = min(Fr(1), a0 / a1) if a1 > 0 else Fr(1)
    return rup(12 * (a0 * x1 ** 3 / 3 - a1 * x1 ** 4 / 4))


# ---------------------------------------------------------------- M with predecessor cuts

def clip_half(poly, a, b, c):
    """part of a convex polygon (list of rational points, ccw) with a x + b y <= c."""
    out = []
    n = len(poly)
    for i in range(n):
        p, q = poly[i], poly[(i + 1) % n]
        fp, fq = a * p[0] + b * p[1] - c, a * q[0] + b * q[1] - c
        if fp <= 0:
            out.append(p)
        if (fp < 0 < fq) or (fq < 0 < fp):
            t = fp / (fp - fq)
            out.append((p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])))
    return out


def _phi_lo(x, y, lam, arm, b2z):
    """lower bound, uniform on the box, of phi = x + lam c - |X - lam n|, X = x J + y K, for one
    arm's depth-1 pole q_1 = (e + p)/2 (|p| <= 1, p.n >= c):  2 q_1 . X >= phi for every lam >= 0,
    because p.X = lam p.n + p.(X - lam n) >= lam c - |X - lam n|.  Returns a Fraction."""
    sgn, A, B, r, c_lo = arm
    X, Y, L_ = I(x), I(y), I(lam)
    YB = Y * B
    nX = X * A + (YB if sgn > 0 else -YB)                      # n . X
    q = X * X * (1 + b2z) + Y * Y - 2 * (L_ * nX) + L_ * L_    # |X - lam n|^2, |J|^2 = 1 + beta^2 z
    lc = L_ * I.raw(c_lo, c_lo)
    return Fr(X.a + lc.a - _isqrt_up(max(q.b, 0) << PREC), _SC)


def _arm_float(arm):
    sgn, A, B, r, c_lo = arm
    return sgn, float((A.a + A.b) / 2 / _SC), float((B.a + B.b) / 2 / _SC), min(c_lo / _SC, 1.0)


def _lam_and_phi(x, y, armf, j2):
    """float steering only: the best lam for phi at one point (closed form) and its phi."""
    import math
    sgn, A, B, c = armf
    a = x * A + sgn * y * B
    w = math.sqrt(max(x * x * j2 + y * y - a * a, 0.0))
    if c >= 1 - 1e-15:
        return 2.0 ** 24, x + a
    root = math.sqrt(1 - c * c)
    lam = a + c * w / root
    if lam < 0:
        return 0.0, x - math.sqrt(x * x * j2 + y * y)
    return lam, x + c * a - w * root


def _cut_ok(piece, arm, armf, j2, b2z):
    """exact: every vertex of the convex piece has phi > 2 for one common lam (phi is concave in X,
    so the whole piece lies outside the section).  lam is chosen in floats at the worst vertex."""
    if not piece:
        return True
    worst = min(piece, key=lambda p: _lam_and_phi(float(p[0]), float(p[1]), armf, j2)[1])
    lam = _lam_and_phi(float(worst[0]), float(worst[1]), armf, j2)[0]
    lam = Fr(int(lam * (1 << 20)), 1 << 20)
    return all(_phi_lo(p[0], p[1], lam, arm, b2z) > 2 for p in piece)


def _clip_f(poly, a, b, c):
    """float version of clip_half (steering only)."""
    out = []
    n = len(poly)
    for i in range(n):
        p, q = poly[i], poly[(i + 1) % n]
        fp, fq = a * p[0] + b * p[1] - c, a * q[0] + b * q[1] - c
        if fp <= 0:
            out.append(p)
        if (fp < 0 < fq) or (fq < 0 < fp):
            t = fp / (fp - fq)
            out.append((p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])))
    return out


def M_hi_66_cut(box, nslab=12, beta=BETA66, mom=None):
    """upper bound of M = 12 int_{x >= 0} x^2 dA over the section, from
      * the root row x <= 1 and the two pivot rows, maximised over the box: on each slab
        [x_k, x_k+1] the upper end max_box (1 - x q.J)/q.K is convex in x (a max of linear
        functions), so it lies under the secant of its endpoint bounds; likewise the lower end;
      * the predecessor cuts: q_1 . X <= 1 for each arm's depth-1 pole, i.e. phi <= 2 on the
        section.  On each slab the top (bottom) of the trapezoid is cut off along a line when
        _cut_ok proves phi > 2 on the removed piece for the L (S) arm.
    Floats only choose the lines; every removal is certified exactly.  None if z = 1.
    mom: the integration rule for the slab pieces (default mom_x2; the checker also uses the fan)."""
    if mom is None:
        mom = mom_x2
    b2z, arms = pre_66(box, beta)
    j2 = float((b2z.a + b2z.b) / 2 / _SC) + 1
    rows = []
    for arm in arms:
        sgn, A, B, r, c_lo = arm
        rA, rB = r * A, r * B
        if rB.a <= 0:
            return None
        rows.append((rA, rB))
    xs = [Fr(k, nslab) for k in range(nslab + 1)]
    yhi, ylo = [], []
    for x in xs:
        X = I(x)
        rA, rB = rows[0]
        yhi.append(Fr(((1 - X * rA) / rB).b, _SC))
        rA, rB = rows[1]
        ylo.append(Fr((-((1 - X * rA) / rB)).a, _SC))
    armfs = [_arm_float(a) for a in arms]

    def level(x, side, armf, ylim):
        """float: the y beyond which phi* > 2 on the vertical line x (side +1: above)."""
        far = ylim
        if _lam_and_phi(x, far, armf, j2)[1] <= 2:
            return None
        near = 0.0
        if _lam_and_phi(x, near, armf, j2)[1] > 2:
            return near
        for _ in range(50):
            m = (near + far) / 2
            if _lam_and_phi(x, m, armf, j2)[1] > 2:
                far = m
            else:
                near = m
        return far

    total = Fr(0)
    for k in range(nslab):
        x0, x1 = xs[k], xs[k + 1]
        big = max(abs(yhi[k]), abs(yhi[k + 1]), abs(ylo[k]), abs(ylo[k + 1])) + 1
        T = [(x0, -big), (x1, -big), (x1, big), (x0, big)]
        sl = (yhi[k + 1] - yhi[k]) / (x1 - x0)
        T = clip_half(T, -sl, Fr(1), yhi[k] - sl * x0)
        sl = (ylo[k + 1] - ylo[k]) / (x1 - x0)
        T = clip_half(T, sl, Fr(-1), sl * x0 - ylo[k])
        if len(T) < 3:
            continue
        Tf = [(float(p[0]), float(p[1])) for p in T]
        fx0, fx1 = float(x0), float(x1)
        for side, arm, armf in ((1, arms[0], armfs[0]), (-1, arms[1], armfs[1])):
            ylim = side * (max(abs(p[1]) for p in Tf) + 1)
            l0, l1 = level(fx0, side, armf, ylim), level(fx1, side, armf, ylim)
            if l0 is None or l1 is None:
                continue
            # removed piece: side * y >= side * (line through (x0, l0 + side t), (x1, l1 + side t))
            def piece_f(t):
                a0, a1 = l0 + side * t, l1 + side * t
                s = (a1 - a0) / (fx1 - fx0)
                return _clip_f(Tf, side * s, -side, side * (s * fx0 - a0))

            def ok(pc):
                if not pc:
                    return True
                worst = min(pc, key=lambda p: _lam_and_phi(p[0], p[1], armf, j2)[1])
                lam = _lam_and_phi(worst[0], worst[1], armf, j2)[0]
                for p in pc:
                    X0, Y0 = p
                    a = X0 * armf[1] + armf[0] * Y0 * armf[2]
                    d2 = X0 * X0 * j2 + Y0 * Y0 - 2 * lam * a + lam * lam
                    if X0 + lam * armf[3] - max(d2, 0) ** 0.5 <= 2 + 1e-12:
                        return False
                return True
            span = max(abs(p[1]) for p in Tf) + 1
            lo_t, hi_t = 0.0, span
            if not ok(piece_f(hi_t)):
                continue
            if ok(piece_f(lo_t)):
                hi_t = lo_t
            else:
                for _ in range(40):
                    m = (lo_t + hi_t) / 2
                    if ok(piece_f(m)):
                        hi_t = m
                    else:
                        lo_t = m
            for back in (0.0, 1e-9, 1e-6, 1e-4):
                t = hi_t + back
                a0 = Fr(round((l0 + side * t) * (1 << 30)), 1 << 30)
                a1 = Fr(round((l1 + side * t) * (1 << 30)), 1 << 30)
                s = (a1 - a0) / (x1 - x0)
                cut = (side * s, Fr(-side), side * (s * x0 - a0))      # removed: a x + b y <= c
                pc = clip_half(T, *cut)
                if _cut_ok(pc, arm, armf, j2, b2z):
                    T = clip_half(T, -cut[0], -cut[1], -cut[2])        # keep the complement
                    break
            if len(T) < 3:
                break
        if len(T) >= 3:
            total += mom(T)
    return total


def M_hi_66_best(box, beta=BETA66):
    """the smaller of the two M upper bounds (both valid; None if z = 1)."""
    m0, m1 = M_hi_66(box, beta), M_hi_66_cut(box, beta=beta)
    if m0 is None or m1 is None:
        return None
    return min(m0, m1)

@functools.lru_cache(maxsize=None)
def _dirs_iv(dirs):
    return tuple((I(w[0]), I(w[1])) for w in dirs)


def inner_polygon_66(box, dirs):
    """hull of the points omega / U(omega): each lies in the section because U bounds every
    q_i . v from above.  U is rounded up to 2^-40 to keep the point coordinates short."""
    pre = pre_66(box)
    pts = []
    for w, (wx, wy) in zip(dirs, _dirs_iv(tuple(dirs))):
        U = Fr(_ceil_sh(U_hi_66_pre(wx, wy, pre), PREC - 40), 1 << 40)
        pts.append((w[0] / U, w[1] / U))
    return hull(pts)


def N_lo_66(poly):
    return mom_x2(clip_x(poly, -1))


# ---------------------------------------------------------------- trial lower bound (6.10)/(6.11)

def chains(poly):
    """u(i, s): u_1(s) = y_up(-s), u_2(s) = -y_lo(-s) for a convex ccw polygon (exact, piecewise
    linear, concave in s), for -s inside the polygon's x-range."""
    import bisect
    n = len(poly)
    i0 = min(range(n), key=lambda i: (poly[i][0], poly[i][1]))
    i1 = max(range(n), key=lambda i: (poly[i][0], -poly[i][1]))
    # ccw: from leftmost to rightmost along the lower chain, then back along the upper chain
    low = []
    i = i0
    while True:
        low.append(poly[i])
        if i == i1:
            break
        i = (i + 1) % n
    up = []
    i = i1
    while True:
        up.append(poly[i])
        if i == i0:
            break
        i = (i + 1) % n
    up = up[::-1]
    lx = [p[0] for p in low]; ux = [p[0] for p in up]

    def ev(ch, xs, x):
        j = bisect.bisect_left(xs, x)
        if j < len(xs) and xs[j] == x:
            return ch[j][1]
        if j == 0 or j == len(xs):
            raise ValueError('outside the polygon')
        (x1, y1), (x2, y2) = ch[j - 1], ch[j]
        return y1 + (x - x1) * (y2 - y1) / (x2 - x1)

    def u(i, s):
        return ev(up, ux, -s) if i == 0 else -ev(low, lx, -s)
    return u


def trial_L_lo(poly, c0, nt, ns, nq):
    """rigorous lower bound of L_1 + L_2 (6.10) for the trial
        Omega = {0 <= t <= c0, 0 <= l <= r(t)},  r(t) = 1 - t/c0  (the cutoff t <= c0 (1 - l)),
        dmu = 24 t l dt dl  (total mass R = c0^2),
        cells: rho = l/r(t) in [k/ns, (k+1)/ns], ordered by k (so nondecreasing along every fibre),
        f_i(t,l) = (1 - l) u_i(t/(1 - l)), u_i the inner polygon's boundary at x = -s; this is <= the
        minimum over all rows at end i of (1-l)H_j + d_j t because t/(1-l) <= c0 <= s_max.
    Cell masses are (rho_{k+1}^2 - rho_k^2) c0^2, so the cell heights
        y_k = (2/3) (rho_{k+1}^3 - rho_k^3) / (rho_{k+1}^2 - rho_k^2)
    and the factor 3 sqrt(R)/2 = 3 c0/2 are rational.  The path integral
        int_Gamma f d(l y) = sum_k y_k int_cell f dl + sum_k f(t, rho_k r) rho_k r (y_k - y_{k-1}) + f(t, r) r (1 - y_last)
    is bounded below on each (t, rho) trapezoid by the least of the concave f at its four vertices
    (nt x nq trapezoids per cell), on each jump segment by the least end value, and the final jump
    (s = c0 there, f = (t/c0) u_i(c0)) is integrated exactly."""
    u = chains(poly)
    smax = -min(p[0] for p in poly)
    c0 = Fr(c0)
    if not 0 < c0 <= smax:
        raise ValueError('cutoff outside (0, s_max]')
    ts = [c0 * a / nt for a in range(nt + 1)]
    nr = ns * nq
    rh = [Fr(j, nr) for j in range(nr + 1)]
    yk = []
    for k in range(ns):
        a, b = Fr(k, ns), Fr(k + 1, ns)
        yk.append(Fr(2, 3) * (b ** 3 - a ** 3) / (b ** 2 - a ** 2))

    def Pt(t):          # antiderivative of 24 t r(t)
        return 12 * t * t - 8 * t ** 3 / c0
    wt = [Pt(ts[a + 1]) - Pt(ts[a]) for a in range(nt)]
    total = Fr(0)
    for i in (0, 1):
        Fv = [[None] * (nr + 1) for _ in range(nt + 1)]
        for a in range(nt + 1):
            r = 1 - ts[a] / c0
            for j in range(nr + 1):
                l = rh[j] * r
                # corner (t, l) = (0, 1): f = (1 - l) u_i(0) -> 0 (u_i bounded on [0, c0]; f continuous)
                Fv[a][j] = Fr(0) if l == 1 else (1 - l) * u(i, ts[a] / (1 - l))
        acc = Fr(0)
        for a in range(nt):
            for j in range(nr):
                k = j // nq
                fm = min(Fv[a][j], Fv[a + 1][j], Fv[a][j + 1], Fv[a + 1][j + 1])
                acc += yk[k] * (rh[j + 1] - rh[j]) * wt[a] * fm
            for k in range(1, ns):
                j = k * nq
                fm = min(Fv[a][j], Fv[a + 1][j])
                acc += (yk[k] - yk[k - 1]) * rh[j] * wt[a] * fm
        acc += (1 - yk[-1]) * u(i, c0) * 2 * c0 * c0
        total += acc
    return Fr(3, 2) * c0 * total


def trial_L_lo_groups(groups, c0, nt, ns, nq):
    """trial_L_lo with the assignment bonus of (6.9).  groups = [((poly_0, poly_1), (D_0, D_1)), ...]:
    at end i the rows of a group are bounded by the boundary u_i of poly_i (a polygon valid for the
    rows of the group that lie at end i) and receive the bonus l D_i (D_i >= 0 a lower bound of
    H_j - H*_i over the group; D_i = None: no row of the group lies at end i).  The retained rows
    form a group with D = (0, 0).  Then
        f_i(t, l) = min_g (1 - l) u_{g,i}(t/(1 - l)) + l D_{g,i},
    a minimum of concave functions, so the corner minima of trial_L_lo stay valid.  The final jump
    (l = r(t), where f_i = min_g (t/c0) u_{g,i}(c0) + (1 - t/c0) D_{g,i}, concave in t) is bounded
    on each t-interval by its least end value.  Every polygon used must reach x = -c0."""
    us = []
    c0 = Fr(c0)
    for polys, D in groups:
        ch = []
        for i in (0, 1):
            if D[i] is None:
                ch.append(None)
                continue
            if not 0 < c0 <= -min(p[0] for p in polys[i]):
                raise ValueError('cutoff outside (0, s_max] of a group polygon')
            ch.append(chains(polys[i]))
        us.append((ch, D))
    ts = [c0 * a / nt for a in range(nt + 1)]
    nr = ns * nq
    rh = [Fr(j, nr) for j in range(nr + 1)]
    yk = []
    for k in range(ns):
        a, b = Fr(k, ns), Fr(k + 1, ns)
        yk.append(Fr(2, 3) * (b ** 3 - a ** 3) / (b ** 2 - a ** 2))

    def Pt(t):
        return 12 * t * t - 8 * t ** 3 / c0
    wt = [Pt(ts[a + 1]) - Pt(ts[a]) for a in range(nt)]

    def f(i, t, l):
        best = None
        for ch, D in us:
            if D[i] is None:
                continue
            v = l * D[i] if l == 1 else (1 - l) * ch[i](i, t / (1 - l)) + l * D[i]
            best = v if best is None else min(best, v)
        return best
    total = Fr(0)
    for i in (0, 1):
        Fv = [[f(i, ts[a], rh[j] * (1 - ts[a] / c0)) for j in range(nr + 1)] for a in range(nt + 1)]
        acc = Fr(0)
        for a in range(nt):
            for j in range(nr):
                k = j // nq
                fm = min(Fv[a][j], Fv[a + 1][j], Fv[a][j + 1], Fv[a + 1][j + 1])
                acc += yk[k] * (rh[j + 1] - rh[j]) * wt[a] * fm
            for k in range(1, ns):
                j = k * nq
                acc += (yk[k] - yk[k - 1]) * rh[j] * wt[a] * min(Fv[a][j], Fv[a + 1][j])
            acc += (1 - yk[-1]) * wt[a] * min(Fv[a][nr], Fv[a + 1][nr])
        total += acc
    return Fr(3, 2) * c0 * total


# ---------------------------------------------------------------- assignment (Section 6.2) for 6+6

_BASE = (0, 1, 2, 7, 8)                       # e, L1, L2, S1, S2: kept on both sides
_DEEP = {'L': (6, 5, 4, 3), 'S': (12, 11, 10, 9)}   # deepest first
_LAMS = (Fr(0), Fr(1, 4), Fr(1, 2), Fr(1), Fr(2), Fr(4))


def _poly_cols(dirs, cols):
    """hull of omega / U, U = max of the given value columns (integers, scale 2^PREC), rounded up
    to 2^-40 and floored at 2^-40 (a direction where every bound is <= 0 contributes a far point,
    still inside the section)."""
    pts = []
    for k, w in enumerate(dirs):
        U = max(max(c[k] for c in cols), 1 << (PREC - 40))
        U = Fr(_ceil_sh(U, PREC - 40), 1 << 40)
        pts.append((w[0] / U, w[1] / U))
    return hull(pts)


def assign_score_66(box, dirs, m, b, trials):
    """upper bound of the Theorem 6.1 score over every simultaneous assignment (Section 6.2).

    References.  At the upper end (rows with q.K > 0) the reference minimises H = 1/(q.K), so it
    has q.K >= q_L2 . K >= kappa_up = (r_L B_L).lo; candidates are the poles whose bound of q.K
    reaches kappa_up (L2 always).  Likewise at the lower end with -q.K and S2.  Each pair of
    candidates is a case.  A reference other than a pivot gets the conditional bound
    q.V = q.(V + lam eps K) - lam eps q.K <= U(V + lam eps K) - lam kappa  (lam in _LAMS).
    Sides.  e, L1, L2, S1, S2 and the references are kept on both sides, which Section 6.2
    allows.  The other deep poles are assigned.  Their bounds are nested in depth on each path, so
    a side's polygon and its bonus group depend only on the deepest pole of each path it receives;
    for any assignment, the side without f1 (the deepest free pole of a path) holds at most f2,
    and the worst case puts f2 there.  That leaves two cases per pair of references (the paths'
    f1 on the same side or on opposite sides); every assignment is dominated by one of them.
    Bonus.  H*_i <= 1/kappa_i, and a row j at end i has H_j >= 1/U_j(eps_i K); D = the difference,
    if positive (nested: the deepest row of a group has the least).
    Returns the largest score bound over all cases (None if some case could not be evaluated)."""
    pre = pre_66(box)
    b2z, arms = pre
    dv = _dirs_iv(tuple(dirs))
    table = [pole_U_66(wx, wy, pre) for wx, wy in dv]
    cols = [[row[j] for row in table] for j in range(13)]
    kap = [(arm[3] * arm[2]).a for arm in arms]                  # r B lower ends, L then S
    K_up, K_lo = pole_U_66(I(0), I(1), pre), pole_U_66(I(0), I(-1), pre)
    cand = {0: [j for j in range(1, 13) if K_up[j] >= kap[0]], 1: [j for j in range(1, 13) if K_lo[j] >= kap[1]]}
    cand[0] = sorted(set(cand[0]) | {2}); cand[1] = sorted(set(cand[1]) | {8})
    Hstar = [Fr(_SC, kap[0]), Fr(_SC, kap[1])]                   # upper bounds of H*_i

    def D_of(j):
        out = []
        for i, KK in ((0, K_up), (1, K_lo)):
            if KK[j] <= 0:
                out.append(None)
            else:
                out.append(max(Fr(0), rdn(Fr(_SC, KK[j]) - Hstar[i])))
        return tuple(out)

    cond_cache = {}

    def cond_col(j, i):
        if (j, i) not in cond_cache:
            eps = 1 if i == 0 else -1
            col = []
            for wx, wy in dv:
                best = None
                for lam in _LAMS:
                    try:                       # V + lam eps K may vanish: skip that lam
                        v = ceil(pole_U_66(wx, wy + eps * lam, pre)[j] - lam * kap[i])
                    except ZeroDivisionError:
                        continue
                    best = v if best is None else min(best, v)
                col.append(best)
            cond_cache[(j, i)] = col
        return cond_cache[(j, i)]

    poly_cache = {}

    def poly_of(key, colist):
        if key not in poly_cache:
            poly_cache[key] = _poly_cols(dirs, colist)
        return poly_cache[key]

    worst = None
    for ru in cand[0]:
        for rl in cand[1]:
            if ru == rl:
                continue
            refcols, refkey = [], []
            for j, i, piv in ((ru, 0, 2), (rl, 1, 8)):
                if j == piv:
                    refcols.append(cols[j]); refkey.append((j, 'plain'))
                else:
                    refcols.append(cond_col(j, i)); refkey.append((j, i))
            free = {a: [j for j in _DEEP[a] if j not in (ru, rl)] for a in 'LS'}
            f1 = {a: (free[a][0] if free[a] else None) for a in 'LS'}
            f2 = {a: (free[a][1] if len(free[a]) > 1 else None) for a in 'LS'}
            for same in (True, False):
                side = {+1: {'L': f1['L'], 'S': f1['S'] if same else f2['S']},
                        -1: {'L': f2['L'], 'S': f2['S'] if same else f1['S']}}
                ns_, ls_ = [], []
                for sg in (+1, -1):
                    keep = [j for j in (side[sg]['L'], side[sg]['S']) if j is not None]
                    key = ('R', tuple(refkey), tuple(keep))
                    R = poly_of(key, [cols[j] for j in _BASE] + refcols + [cols[j] for j in keep])
                    groups = [((R, R), (Fr(0), Fr(0)))]
                    for a in 'LS':
                        j = side[-sg][a]
                        if j is not None:
                            B = poly_of(('B', j), [cols[j]])
                            groups.append(((B, B), D_of(j)))
                    smax = min(-min(p[0] for p in g[0][0]) for g in groups)  # every group reaches -c0
                    lbest = Fr(0)
                    for c0f, nt, ns, nq in trials:
                        lbest = max(lbest, trial_L_lo_groups(groups, Fr(c0f) * smax, nt, ns, nq))
                    ns_.append(N_lo_66(R)); ls_.append(lbest)
                sc = score_hi(m, b, tuple(ns_), tuple(ls_))
                if ASSIGN_DEBUG:
                    print(f'  refs {POLES66[ru]},{POLES66[rl]} same={same} side+ {side[1]} side- {side[-1]} '
                          f'n/m {[round(float(x / m), 3) for x in ns_]} l/m {[round(float(x / m), 3) for x in ls_]} '
                          f'score {float(sc):+.4f}')
                worst = sc if worst is None else max(worst, sc)
    return worst


ASSIGN_DEBUG = False


# ---------------------------------------------------------------- box tests

DOM66 = ((Fr(1, 10), Fr(7, 5)), (Fr(1), Fr(5, 4)), (Fr(1, 10), Fr(7, 5)), (Fr(1), Fr(5, 4)), (Fr(0), Fr(1)))


def box_of_word(word, dom=DOM66):
    """box of a binary word: bit i splits dimension i mod 5 at its midpoint (0 low, 1 high)."""
    bx = [list(iv) for iv in dom]
    for i, ch in enumerate(word):
        j = i % len(dom)
        mid = (bx[j][0] + bx[j][1]) / 2
        if ch == '0':
            bx[j][1] = mid
        elif ch == '1':
            bx[j][0] = mid
        else:
            raise ValueError('word must be binary')
    return tuple(tuple(iv) for iv in bx)


DIRS = None


TRIALS66 = ((1, 24, 1, 12), (1, 24, 4, 3))


def test_box_66(box, ndir=96, trials=TRIALS66):
    """(status, ratio, score), all exact:
        ratio = N_lo / M_hi (None where M is unbounded, i.e. the box touches z = 1);
        score = least Theorem 6.1 score upper bound over the trials (None if none was run);
        status 'A' if ratio > 8 (Lemma 5.2), else 'T' if score < 0, else 'U'.
    Trials are run only when the A test fails, and stop at the first negative score."""
    global DIRS
    if DIRS is None or len(DIRS) != ndir:
        DIRS = unit_dirs(ndir)
    m = M_hi_66_best(box)
    if m is None:
        return ('U', None, None)
    poly = inner_polygon_66(box, DIRS)
    n = N_lo_66(poly)
    if n > 8 * m:
        return ('A', n / m, None)
    smax = -min(p[0] for p in poly)
    best = None
    for c0f, nt, ns, nq in trials:
        l = max(Fr(0), trial_L_lo(poly, Fr(c0f) * smax, nt, ns, nq))
        sc = score_hi(m, n, (n, n), (l, l))
        if best is None or sc < best:
            best = sc
        if sc < 0:
            return ('T', n / m, sc)
    return ('U', n / m, best)
