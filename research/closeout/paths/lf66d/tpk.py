"""tpk (lf66d copy of lf66c/tpk.py): identical except for the c22low first-pole correction
(class FP, fp_prep, fp_gain, and the optional fp_own / fp_oth arguments of plane_test).
Original docstring follows.

tpk: our own exact two-pivot kernel (library).  Written from the text of the archive's
notes (l22right.md sections 1, 3, 4; c17baseline.md; a27angle.md), not from its code.

Arithmetic: Python integers at scale S = 2^40, every rounding outward (floor for lower,
ceil for upper bounds); square roots by isqrt; G_j upper values by integer bisection on
the Chebyshev branch.  Nothing here is a float in a deciding comparison.

Geometry (proofs in README section 'Kernel'):
  frame e = (1,0,0); pivot A = r(d, w, 0); pivot B = R(f, z*gam, z*sqrt(1-gam^2));
  support bound for every pole at vector P:
     H(P) = max( kap/2 (P_x + |P|),  r |P| G_jA(u.P/|P|),  R |P| G_jB(v.P/|P|) )
  (early poles and root in the ball of diameter [0, kap e]; pivot and later poles by the
  angular envelope with jA = 7 - depth).  The perspective |P| G(x/|P|) increases in both
  |P| and x (G concave increasing with G(0) > 0), so upper bounds may be inserted.
"""
from fractions import Fraction as F
from math import isqrt

S = 1 << 40
S2 = S * S
KT = 1 << 14              # G table spacing 1/KT


def lo(x):                # Fraction -> scaled int, floor
    return (x.numerator * S) // x.denominator


def hi(x):
    return -((-x.numerator * S) // x.denominator)


def mulu(a, b):
    return -((-a * b) // S)


def muld(a, b):
    return (a * b) // S


def divu(a, b):
    assert b > 0
    return -((-a * S) // b)


def divd(a, b):
    assert b > 0
    return (a * S) // b


def sqd(x):               # sqrt of scaled x, lower
    assert x >= 0
    return isqrt(x * S)


def squ(x):
    assert x >= 0
    r = isqrt(x * S)
    return r if r * r == x * S else r + 1


# ---------------------------------------------------------------- G_j tables
def _cheb(j, h):          # S^j * T_j(h/S) as an exact integer (recurrence)
    a, b = S, h           # T0 = 1, T1 = h  (scaled by S^k at step k: keep homogeneous)
    # homogeneous: T_{k+1} = 2 h T_k - S^2 T_{k-1}, with T_k scaled by S^k
    if j == 0:
        return 1
    A, B = 1, h           # T0*S^0, T1*S^1
    for _ in range(j - 1):
        A, B = B, 2 * h * B - S * S * A
    return B              # = S^j T_j(h/S)


def _branch_start(j):
    # smallest scaled h with h/S >= cos(pi/j)
    if j == 4:
        h = isqrt(S2 // 2)
        while 2 * h * h < S2:
            h += 1
        return h
    if j == 5:            # cos(pi/5) = (1+sqrt5)/4
        h = (S + isqrt(5 * S2)) // 4
        while not (4 * h - S > 0 and (4 * h - S) ** 2 >= 5 * S2):
            h += 1
        return h
    if j == 3:            # cos(pi/3) = 1/2
        return S // 2
    raise ValueError(j)


def make_table(j):
    """tab[k + KT] = upper bound (scaled) of G_j(x) for every x <= k/KT, k in [-KT, KT]."""
    hb = _branch_start(j)
    out = []
    h = hb
    for k in range(-KT, KT + 1):
        # target x = k/KT; need T_j(h/S) >= x  <=>  KT * S^j T_j >= k * S^j
        tgt = k * S ** j
        if KT * _cheb(j, h) < tgt:
            a, b = h, S
            while a + 1 < b:
                m = (a + b) // 2
                if KT * _cheb(j, m) < tgt:
                    a = m
                else:
                    b = m
            h = b
        assert KT * _cheb(j, h) >= tgt and h >= hb
        out.append(-((-h ** j) // S ** (j - 1)))        # ceil(S (h/S)^j)
    return out


_TAB = {}


def Gup(j, x):
    """upper bound (scaled) of G_j(x') for all x' <= x/S."""
    if j not in _TAB:
        _TAB[j] = make_table(j)
    k = -((-x * KT) // S)
    if k >= KT:
        return S
    if k < -KT:
        k = -KT
    return _TAB[j][k + KT]


def G3enc(c):
    """enclosure (lo, hi) scaled of G_3(c) = z^3, T_3(z) = c, z in [1/2, 1]; c scaled int."""
    a, b = S // 2, S
    tgt = c * S ** 2
    while a + 1 < b:
        m = (a + b) // 2
        if 4 * m ** 3 - 3 * S2 * m <= tgt:
            a = m
        else:
            b = m
    assert 4 * a ** 3 - 3 * S2 * a <= tgt <= 4 * b ** 3 - 3 * S2 * b or b == S
    return (a ** 3) // S2, -((-b ** 3) // S2)


# ---------------------------------------------------------------- arc maxima
class Arc:
    """cosine interval [c0, c1] (scaled ints, -S <= c0 <= c1 <= S) with sine enclosures."""
    __slots__ = ('c0', 'c1', 's0', 's1', 'slo', 'shi')

    def __init__(self, c0, c1):
        assert -S <= c0 <= c1 <= S
        self.c0, self.c1 = c0, c1
        self.s0 = (sqd(max(0, S - mulu(c0, c0))), squ(S - muld(c0, c0)))
        self.s1 = (sqd(max(0, S - mulu(c1, c1))), squ(S - muld(c1, c1)))
        m = max(c0 * c0, c1 * c1)
        n = 0 if c0 <= 0 <= c1 else min(c0 * c0, c1 * c1)
        self.slo = sqd(max(0, S - (-((-m) // S))))
        self.shi = squ(S - n // S)

    def up(self, px, py):
        """upper bound of max over c in [c0,c1] of c*px + sqrt(1-c^2)*py (px, py scaled)."""
        R = squ((px * px + py * py) // S + 1)
        v0 = (self.c0 * px + (self.s0[1] if py >= 0 else self.s0[0]) * py)
        v1 = (self.c1 * px + (self.s1[1] if py >= 0 else self.s1[0]) * py)
        v0 = -((-v0) // S); v1 = -((-v1) // S)
        if py <= 0:
            return min(max(v0, v1), R)
        # concave in c; maximiser c* = px / sqrt(px^2+py^2)
        n2 = px * px + py * py
        c1, c0 = self.c1, self.c0
        # c* >= c1 ?
        if c1 <= 0 <= px:
            ge1 = True
        elif px >= 0:      # c1 > 0
            ge1 = px * px * S2 >= c1 * c1 * n2
        elif c1 >= 0:
            ge1 = False
        else:              # px < 0, c1 < 0: px >= c1 R  <=>  px^2 <= c1^2 R^2
            ge1 = px * px * S2 <= c1 * c1 * n2
        if ge1:
            return min(v1, R)
        # c* <= c0 ?
        if c0 >= 0 >= px:
            le0 = True
        elif px <= 0:      # c0 < 0: px <= c0 R <=> px^2 >= c0^2 R^2
            le0 = px * px * S2 >= c0 * c0 * n2
        elif c0 <= 0:
            le0 = False
        else:              # px > 0, c0 > 0: px <= c0 R <=> px^2 <= c0^2 n2
            le0 = px * px * S2 <= c0 * c0 * n2
        if le0:
            return min(v0, R)
        return R

    def low(self, px, py):
        """lower bound of min over c of c*px + s*py."""
        return -self.up(-px, -py)


# ---------------------------------------------------------------- pivots
class Pivot:
    """pivot n = (c, s*dir); r in [rlo, rhi] (scaled); depth gives G index 7-depth."""
    __slots__ = ('arc', 'rlo', 'rhi', 'j')

    def __init__(self, arc, rlo, rhi, depth):
        self.arc, self.rlo, self.rhi, self.j = arc, rlo, rhi, 7 - depth

    def sup(self, x_up, E_up):
        """upper bound of r |P| G_j(n.P/|P|) given n.P <= x_up and |P| <= E_up (scaled)."""
        if x_up > E_up:
            x_up = E_up
        g = Gup(self.j, divu(x_up, E_up))
        return mulu(mulu(self.rhi, E_up), g)

    def dot_up(self, x_up):  # upper bound of r * (n.P) given n.P <= x_up
        return mulu(self.rhi if x_up >= 0 else self.rlo, x_up)


def make_pivot(c0, c1, rho0, rho1, depth):
    """axial cosine in [c0,c1], normalised radius rho = r / G_depth(c) in [rho0, rho1]."""
    arc = Arc(c0, c1)
    if depth == 2:
        rlo = muld(rho0, (S + c0) // 2); rhi = mulu(rho1, -((-(S + c1)) // 2))
    elif depth == 3:
        rlo = muld(rho0, G3enc(c0)[0]); rhi = mulu(rho1, G3enc(c1)[1])
    else:
        raise ValueError
    return Pivot(arc, max(rlo, 0), rhi, depth)


def make_pivot_actual(c0, c1, r0, r1, depth):
    return Pivot(Arc(c0, c1), r0, r1, depth)


# ---------------------------------------------------------------- the two tests
def gam_dot_up(g0, g1, py):
    """upper bound of gam*py over gam in [g0, g1] (all scaled)."""
    return -((-(g1 if py >= 0 else g0) * py) // S)


def early_up(kap, px, E_up):
    """upper bound of kap/2 (P_x + |P|): support of the root and of every pole before the pivot
    (all in the ball of diameter [0, kap e]); kap scaled."""
    return -((-kap * (px + E_up)) // (2 * S))


class Fan:
    """rational unit half circle (x <= 0) in a plane (x, y): P_u = (-(N^2-u^2), 2Nu) with
    |P_u| = N^2+u^2 exactly, u = N, N-1, ..., -N ((0,1) -> (-1,0) -> (0,-1))."""
    def __init__(self, N, ext=0):
        """ext > 0 continues the parametrisation to u = -N - ext (rays with x > 0, y < 0),
        which carries the part of {F < 0} in x > 0 for F = x + t y."""
        self.rays = []
        for u in range(N, -N - 1 - ext, -1):
            X = N * N - u * u; Y = 2 * N * u; E = N * N + u * u
            self.rays.append((-X * S, Y * S, E * S, X, Y))
        self.dets = []
        for a, b in zip(self.rays, self.rays[1:]):
            d = (-a[3]) * b[4] - a[4] * (-b[3])
            assert d != 0
            self.dets.append(abs(d))


def cut_lower(oth, g1, tn, td):
    """Lower bound of f(P,B)/t, the triangle removed from the positive region by the other pivot
    when gam < 0 (c17baseline.md:76-92): in own-plane coordinates the other pivot is (P, -B),
    P = R f, B = -R z gam; f(P,B) = (tP+B-t)_+^4 / ((tP+B) B^3), nondecreasing in P <= 1 and B >= 0
    (README); so lower bounds P_lo (clamped to <= 1) and B_lo are inserted.  Scaled; 0 if none."""
    if g1 >= 0:
        return 0
    B = muld(muld(oth.rlo, oth.arc.slo), -g1)
    if B <= 0:
        return 0
    c0 = oth.arc.c0
    P = muld(oth.rlo if c0 >= 0 else oth.rhi, c0)
    P = min(P, S)
    # with t = tn/td:  xn = td x S,  c = td (x - t) S,  and
    #   f/t = (x-t)^4/(x t B^3) = c^4 / (td^2 tn xn B^3)   (B scaled by S);  returned scaled by S.
    xn = tn * P + td * B
    c = xn - tn * S
    if c <= 0:
        return 0
    return (c ** 4 * S) // (td * td * tn * xn * B ** 3)


# ---------------------------------------------------------------- c22low first-pole correction
class FP:
    """c22low correction.  Data of a SECOND-pole pivot q2 = r n (n = u e + w v) needed by the first-pole correction
    (c22low.md (1)-(2); proof in lf66d/README.md section 'Correction').  All scaled ints:
    u in [c0, c1], r in [rlo, rhi], w in [wlo, whi], r - u in [rmu_lo, rmu_hi], 2r - u >= tru_lo."""
    __slots__ = ('c0', 'c1', 'rlo', 'rhi', 'wlo', 'whi', 'rmu_lo', 'rmu_hi', 'tru_lo')

    def prep(self, glo, ghi, opp_t=None):
        return fp_prep(self, glo, ghi, opp_t)


def make_fp(piv, rho0, rho1):
    """FP data of a depth-2 pivot built by make_pivot with normalised radius rho = 2r/(1+u) in
    [rho0, rho1] (scaled, 0 <= rho <= 1).  Coupled bounds: r - u = rho/2 - u(1 - rho/2)
    (increasing in rho, decreasing in u >= 0), 2r - u = rho - u(1 - rho) (same)."""
    f = FP()
    f.c0, f.c1 = piv.arc.c0, piv.arc.c1
    f.rlo, f.rhi = piv.rlo, piv.rhi
    f.wlo, f.whi = piv.arc.slo, piv.arc.shi
    assert 0 <= rho0 <= rho1 <= S
    h0 = rho0 // 2                       # <= rho0/2
    h1 = -((-rho1) // 2)                 # >= rho1/2
    if f.c0 >= 0:
        f.rmu_lo = h0 - mulu(f.c1, S - h0)
        f.rmu_hi = h1 - muld(f.c0, S - h1)
        f.tru_lo = rho0 - mulu(f.c1, S - rho0)
    else:
        f.rmu_lo = f.rmu_hi = f.tru_lo = -1      # correction never used (needs u >= 0)
    return f


def fp_prep(fp, glo, ghi, opp_t=None):
    """Tilt-independent part of the correction for the first pole of the arm of pivot fp, in a
    meridian plane xe + yD (D transverse unit) with g = v.D in [glo, ghi] (scaled).
    Hypotheses (c22low.md:17-19): 0 <= u < r, g w > delta = sqrt(1 - (2r-u)^2).
    Returns None (no correction) or (x0, Y, H2x0_lo, H2x0_hi, H21_lo, H21_hi) with
      Y  >= Y*  = 2(r-u)/(gw - delta) >= H_1(1)           (1)
      x0 >= x*  = (u+eta)/(r(1+u eta)), so H_1 <= H_2 on [x0, 1]   (2)
      Y < H_2(1) and x0 < 1, H_2(x) = (1/r - u x)/(g w),
    valid for every body whose parameters lie in the box.  opp_t = (tn, td): the opposite
    side form x - (tn/td) y; then x0 is also >= nu/(r(gw + nu u)) (vertex A >= 0).
    The opposite-side x0 depends on the tilt, so it is prepared per tilt."""
    if fp.c0 < 0 or fp.rmu_lo <= 0 or fp.tru_lo <= 0 or glo <= 0:
        return None
    glo = min(glo, S); ghi = min(ghi, S)
    tl = min(fp.tru_lo, S)
    dl = squ(S - muld(tl, tl))                       # delta (upper)
    Gw = muld(glo, fp.wlo)                           # g w (lower)
    if Gw <= dl:
        return None
    Y = divu(2 * fp.rmu_hi, Gw - dl)                 # first expression of (1)
    den = 2 * fp.rlo - divu(mulu(S - muld(glo, glo), mulu(fp.whi, fp.whi)), 2 * fp.rmu_lo)
    if den > 0:                                      # second expression of (1)
        Y = min(Y, divu(mulu(ghi, fp.whi) + dl, den))
    if glo >= S:
        eta = 0
    else:
        num = mulu(dl, squ(S - muld(glo, glo)))      # delta sqrt(1-g^2) (upper)
        m = muld(glo, sqd(4 * muld(fp.rlo, fp.rmu_lo)))   # g sqrt(4r(r-u)) = g sqrt(w^2-delta^2) (lower)
        if m <= 0:
            return None
        eta = divu(num, m)
        if eta >= S:
            return None                              # (u+eta)/(1+u eta) increasing needs eta < 1
    x0 = divu(fp.c1 + eta, muld(fp.rlo, S + muld(fp.c1, eta)))
    if opp_t is not None:
        tn, td = opp_t
        d = muld(fp.rlo, td * Gw + tn * fp.c0)       # r (td g w + tn u) (lower)
        if d <= 0:
            return None
        x0 = max(x0, divu(tn * S, d))                # nu / (r (g w + nu u)) (upper)
    if x0 >= S:
        return None
    gwh = mulu(ghi, fp.whi)                          # g w (upper)
    def h2lo(x):
        n_ = divd(S, fp.rhi) - mulu(fp.c1, x)
        return divd(n_, gwh) if n_ > 0 else 0
    def h2hi(x):
        return divu(max(divu(S, fp.rlo) - muld(fp.c0, x), 0), Gw)
    H21_lo = h2lo(S)
    if Y >= H21_lo:
        return None
    return (x0, Y, h2lo(x0), h2hi(x0), H21_lo, h2hi(S))


class PD:
    """e25third correction (e25third.md:17-50, formula (2)).  Data of a THIRD-pole pivot
    q3 = r(u e + w v) whose predecessor q2 = a e + sigma D + z satisfies a >= B sqrt(sigma^2+|z|^2)
    (cot theta_2 >= B).  u in [c0, c1] (any sign), r in [rlo, rhi], w in [wlo, whi]; Bn/Bd = B.
    Proof in lf66d/README.md section 'Predecessor correction'."""
    __slots__ = ('c0', 'c1', 'rlo', 'rhi', 'wlo', 'whi', 'Bn', 'Bd')

    def __init__(self, piv, Bn, Bd):
        self.c0, self.c1 = piv.arc.c0, piv.arc.c1
        self.rlo, self.rhi = piv.rlo, piv.rhi
        self.wlo, self.whi = piv.arc.slo, piv.arc.shi
        self.Bn, self.Bd = Bn, Bd

    def prep(self, glo, ghi, opp_t=None):
        return pd_prep(self, glo, ghi, opp_t)


def pd_prep(p, glo, ghi, opp_t=None):
    """Tilt-independent part of the predecessor correction in a meridian xe + yD, g = v.D in
    [glo, ghi] > 0.  With h = wg, d = w sqrt(1-g^2), V3(x) = (1/r - ux)/h (the pivot's line),
    V2(x) = (1 - ax)/sigma (the predecessor's line), formula (2):
        V2(x) <= (h + Bu + d)/r - Bx   for x >= (u + d/B)/r   (then also sigma > 0).
    Returns None or (x0, Y, V3x0_lo, V3x0_hi, V31_lo, V31_hi) with 0 <= Y, V2(1) <= Y < V3(1),
    V2(x0) <= V3(x0), 0 <= x0 < 1, and on the opposite side (opp_t = (tn, td), nu = tn/td)
    h + nu u > 0 and x0 >= nu/(r(h + nu u))."""
    if glo <= 0 or p.rlo <= 0 or p.wlo <= 0:
        return None
    glo = min(glo, S); ghi = min(ghi, S)
    Bn, Bd = p.Bn, p.Bd
    hlo = muld(glo, p.wlo); hhi = mulu(ghi, p.whi)      # h = w g
    if hlo <= 0:
        return None
    dhi = mulu(p.whi, squ(S - muld(glo, glo)))          # d = w sqrt(1-g^2) (upper)
    dB = -((-dhi * Bd) // Bn)                           # d/B (upper)
    N2 = hhi + (-((-Bn * p.c1) // Bd)) + dhi            # h + B u + d (upper)
    if N2 >= 0:
        q1 = divu(N2, p.rlo)                            # (h+Bu+d)/r (upper)
    else:
        q1 = -((-N2 * S) // p.rhi)
    Y = max(q1 - Bn * S // Bd, 0)                       # (2) at x = 1 (upper), clipped at 0
    n1 = divd(S, p.rhi) - p.c1                          # 1/r - u (lower)
    if n1 <= 0:
        return None
    V31_lo = divd(n1, hhi)
    d0 = V31_lo - Y                                     # <= V3(1) - (2)(1)
    if d0 <= 0:
        return None
    nu = p.c1 + dB                                      # u + d/B (upper)
    x0 = divu(nu, p.rlo) if nu > 0 else 0               # >= (u + d/B)/r
    mu = -p.c0                                          # -u <= mu
    if mu >= 0:
        L = divu(mu, hlo)                               # -u/h (upper)
    else:
        L = -((-mu * S) // hhi)
    L += -((-Bn * S) // Bd)                             # L >= B - u/h
    if L > 0:
        x0 = max(x0, S - (d0 * S) // L)                 # 1 - d0/L (upper)
    if opp_t is not None:
        tn, td = opp_t
        den = td * hlo + tn * p.c0                      # td (h + nu u) (lower), scaled
        if den <= 0:
            return None
        x0 = max(x0, divu(tn * S, muld(p.rlo, den)))
    if x0 >= S:
        return None
    def v3lo(x):
        n_ = divd(S, p.rhi) - mulu(p.c1, x)
        return divd(n_, hhi) if n_ > 0 else 0
    def v3hi(x):
        n_ = divu(S, p.rlo) - muld(p.c0, x)
        return divu(max(n_, 0), hlo)
    return (x0, Y, v3lo(x0), v3hi(x0), V31_lo, v3hi(S))


def fp_gain(prep, tn, td, opposite):
    """Lower bound (scaled) of 12 int F^2 over the triangle (x0, H2(x0)), (1, H2(1)), (1, Y),
    F = x + tau y in local coordinates, tau = +t (own side) or -t (opposite side):
    (1 - x0)(H2(1) - Y)(A^2+B^2+C^2+AB+AC+BC), A, B, C the vertex values of F (all >= 0)."""
    if prep is None:
        return 0
    x0, Y, a_lo, a_hi, b_lo, b_hi = prep
    if not opposite:
        A = x0 + tn * a_lo // td; B = S + tn * b_lo // td; C = S + tn * Y // td
    else:
        A = max(0, x0 + ((-tn * a_hi) // td)); B = max(0, S + ((-tn * b_hi) // td))
        C = max(0, S + ((-tn * Y) // td))
    sm = A * A + B * B + C * C + A * B + A * C + B * C
    return ((S - x0) * (b_lo - Y) * sm) // (S2 * S)


def plane_test(own, oth, g0, g1, kap, fan, tilts, lam_cap=8, cut=False, fp_own=None, fp_oth=None,
               stat=None, rot=None):
    """Meridian test in the plane spanned by e and own's transverse direction a.  In that
    plane oth's direction has transverse coordinate z*gam, gam = a.b in [g0, g1].
    F = x + t y.  M = 12 int F_+^2 <= (1+T)(h+1/t)(1+th)^2 (root and own pivot only);
    N = 12 int F_-^2 >= sum over consecutive fan rays of
        |det(lam_i P_i, lam_j P_j)| (m_i^2 + m_i m_j + m_j^2),  m = -F(lam P) >= 0.
    Returns the gap N - 8M (scaled, > 0) for the first tilt that excludes, else None.
    rot = (Cn, Cd) (lf66d, l22right.md:97-106): the plane X e + Y D with D = C a + sqrt(1-C^2) a',
    0 < C = Cn/Cd <= 1; own's in-plane transverse coefficient is then w C, and [g0, g1] must
    enclose oth's coefficient b.D (the caller computes it); the first-pole corrections are off."""
    arc = own.arc
    w_lo = arc.slo
    if rot is not None:
        Cn, Cd = rot
        w_lo = (w_lo * Cn) // Cd
        fp_own = fp_oth = None
    if w_lo <= 0 or own.rlo <= 0:
        return None
    lams = []
    for (px, py, E, X, Y) in fan.rays:
        pyo = py if rot is None else -((-py * Cn) // Cd)
        H = max(early_up(kap, px, E),
                own.sup(arc.up(px, pyo), E),
                oth.sup(oth.arc.up(px, gam_dot_up(g0, g1, py)), E), 1)
        lams.append(min(S2 // H, lam_cap * S))      # lam <= 1/H: lam P lies in the body
    hnum = divu(S, own.rlo) - arc.c0                   # 1/r - d (upper)
    if hnum <= 0:
        return None
    h = divu(hnum, w_lo)                               # (1/r - d)/w (upper)
    own_prep = None
    for (tn, td) in tilts:                             # t = tn/td
        den = w_lo * td - tn * arc.c1                  # td (w - t d) S (lower)
        if den <= 0:
            continue
        T = -((-tn * S2 * S) // (own.rlo * den))       # t/(r(w - t d)) (upper)
        one_th = S - ((-tn * h) // td)                 # 1 + t h (upper)
        h_t = h - ((-td * S) // tn)                    # h + 1/t (upper)
        M = mulu(mulu(S + T, h_t), mulu(one_th, one_th))
        if cut:
            M -= cut_lower(oth, g1, tn, td)
        if fp_own is not None:                         # own first pole: D = a, g = 1
            if own_prep is None:
                own_prep = [fp_own.prep(S, S, None)]
            gn = fp_gain(own_prep[0], tn, td, False)
            M -= gn
            if stat is not None and gn > 0:
                stat['own'] = stat.get('own', 0) + 1
        if fp_oth is not None and g1 < 0:              # other first pole: D = -a, g = -gam
            go = fp_gain(fp_oth.prep(-g1, -g0, (tn, td)), tn, td, True)
            M -= go
            if stat is not None and go > 0:
                stat['oth'] = stat.get('oth', 0) + 1
        N = 0
        prev = None
        for i, ((px, py, E, X, Y), lam) in enumerate(zip(fan.rays, lams)):
            v = X * td - tn * Y                        # td (-F(P)),  P = (-X, Y)
            if v < 0:
                prev = None
                continue
            m = lam * v // td                          # -F(lam P) (lower, scaled)
            if prev is not None:
                lp, mp = prev
                N += (fan.dets[i - 1] * lp * lam // S) * (mp * mp + mp * m + m * m) // S2
            prev = (lam, m)
        if N > 8 * M:
            return N - 8 * M
    return None


def cube_points(Z):
    """surface of the cube |Y|_inf = Z, unit squares cut along a diagonal; returns the
    vertices, the triangles (vertex indices), |det| of each triangle and norm enclosures."""
    faces = []
    for axis in range(3):
        for sgn in (-Z, Z):
            o = [k for k in range(3) if k != axis]
            def pt(a, b):
                v = [0, 0, 0]; v[axis] = sgn; v[o[0]] = a; v[o[1]] = b
                return tuple(v)
            for a in range(-Z, Z):
                for b in range(-Z, Z):
                    p, q, r_, s_ = pt(a, b), pt(a + 1, b), pt(a, b + 1), pt(a + 1, b + 1)
                    faces.append((p, s_, q)); faces.append((p, s_, r_))
    allp = sorted({v for t in faces for v in t})
    idx = {v: i for i, v in enumerate(allp)}
    tris, dets = [], []
    for (A, B, C) in faces:
        d = (A[0] * (B[1] * C[2] - B[2] * C[1]) - A[1] * (B[0] * C[2] - B[2] * C[0])
             + A[2] * (B[0] * C[1] - B[1] * C[0]))
        assert d != 0
        tris.append((idx[A], idx[B], idx[C])); dets.append(abs(d))
    norms = []
    for v in allp:
        n2 = (v[0] ** 2 + v[1] ** 2 + v[2] ** 2) * S2
        r = isqrt(n2)
        norms.append(r if r * r == n2 else r + 1)
    return allp, tris, dets, norms


def volume_test(A, B, g0, g1, kap, cube, lam_cap=8):
    """3-D volume moment test with T = (e + p + q).X:
    24 int T_+ <= 81/Delta,  Delta = r R w z sqrt(1-gam^2);  24 int T_- >= sum over surface
    triangles of |det(Y_i,Y_j,Y_k)| lam_i lam_j lam_k (m_i+m_j+m_k)_+,  m = -T(lam Y).
    Returns True iff (lower bound of 24 int T_-) * (lower bound of Delta) > 81 strictly."""
    pts, tris, dets, norms = cube
    garc = Arc(g0, g1)
    dl = muld(muld(muld(A.rlo, B.rlo), muld(A.arc.slo, B.arc.slo)), garc.slo)
    if dl <= 0:
        return False
    lam, mm = [], []
    for v, Ehi in zip(pts, norms):
        px, py, pz = v[0] * S, v[1] * S, v[2] * S
        ua = A.arc.up(px, py)                          # n_A . Y (upper)
        ub = B.arc.up(px, garc.up(py, pz))             # n_B . Y (upper)
        H = max(early_up(kap, px, Ehi), A.sup(ua, Ehi), B.sup(ub, Ehi), 1)
        l = min(S2 // H, lam_cap * S)
        Tup = px + A.dot_up(ua) + B.dot_up(ub)         # T(Y) (upper)
        lam.append(l)
        mm.append((l * (-Tup)) // S)                   # -T(lam Y) (lower)
    total = 0
    for (a, b, c), d in zip(tris, dets):
        s = mm[a] + mm[b] + mm[c]
        if s > 0:
            total += d * lam[a] * lam[b] * lam[c] * s // (S2 * S)
    return total * dl > 81 * S2


# ---------------------------------------------------------------- box cover driver
def cover(box, test, weights, max_nodes, min_width, log=None, absolute=False):
    """Depth-first bisection of a closed box (list of (lo, hi) Fractions).  test(box) returns
    a leaf label (str) if the whole closed box is excluded, else None.  Children are the two
    closed halves at the midpoint of the widest weighted side (width relative to the initial
    box, or absolute width if absolute=True, as in the archive's drivers).  Fails (returns False) if a box
    narrower than min_width in every side is reached or max_nodes is exceeded."""
    stack = [box]
    nodes = 0
    leaves = {}
    width0 = [hi_ - lo_ for lo_, hi_ in box]
    while stack:
        b = stack.pop()
        nodes += 1
        if nodes > max_nodes:
            return False, nodes, leaves, b
        lab = test(b)
        if lab is not None:
            leaves[lab] = leaves.get(lab, 0) + 1
            continue
        best, k = None, None
        for i, ((l, h), w0, wt) in enumerate(zip(b, width0, weights)):
            if w0 == 0 or h - l <= min_width:
                continue
            sc = (h - l) * wt if absolute else (h - l) / w0 * wt   # lf66d: absolute option
            if best is None or sc > best:
                best, k = sc, i
        if k is None:
            return False, nodes, leaves, b
        l, h = b[k]
        m = (l + h) / 2
        c1 = list(b); c1[k] = (l, m)
        c2 = list(b); c2[k] = (m, h)
        stack.append(c2); stack.append(c1)
        if log and nodes % 2000 == 0:
            log(nodes, len(stack))
    return True, nodes, leaves, None


# ---------------------------------------------------------------- inclined section (c26four)
def _sc(g0, g1):
    """enclosures of s' = sqrt((1+gam)/2), c' = sqrt((1-gam)/2) for gam in [g0, g1] (scaled)."""
    slo = sqd(max(0, (S + g0) // 2)); shi = squ(-((-(S + g1)) // 2))
    clo = sqd(max(0, (S - g1) // 2)); chi = squ(-((-(S - g0)) // 2))
    return slo, min(shi, S), clo, min(chi, S)


def _line1_lo(p, clo, chi, shi, an, ad):
    """lower bound of H(1) = (1/r - u)/(c w) - alpha s/c for pivot p (any sign of u)."""
    num = divd(S, p.rhi) - p.arc.c1
    if num >= 0:
        t = divd(num, mulu(chi, p.arc.shi))
    else:
        t = -((-num * S) // muld(clo, p.arc.slo))
    return t - (-((-an * divu(shi, clo)) // ad))


def incl_gain(p, Bn, Bd, An, Ad, slo, shi, clo, chi, an, ad, other1_lo):
    pr = incl_prep(p, Bn, Bd, An, Ad, slo, shi, clo, chi, an, ad, other1_lo)
    if pr is None:
        return 0
    x0, Y, H1 = pr
    return ((S - x0) * (H1 - Y) * (x0 * x0 + 2 * x0 * S + 3 * S2)) // (S2 * S)


def incl_prep(p, Bn, Bd, An, Ad, slo, shi, clo, chi, an, ad, other1_lo):
    """Lower bound (scaled) of 12 int x^2 over the predecessor triangle of pivot p in the inclined
    section Z = x(e + alpha E) + h D (c26four.md:40-96; proof lf66d/README 'Inclined section').
    Predecessor P e + Q with P >= B|Q|, |Q| <= A.  Hypotheses 0 <= u < r, r > u + A s w, Bw > u.
    incl_prep returns None or (x0, Y, H1_lo); incl_gain returns 0 if any hypothesis fails."""
    c0, c1 = p.arc.c0, p.arc.c1
    wlo, whi = p.arc.slo, p.arc.shi
    rlo, rhi = p.rlo, p.rhi
    if c0 < 0 or wlo <= 0 or clo <= 0 or rlo <= 0 or other1_lo < 0:
        return None
    if rlo <= c1 + (-((-An * mulu(shi, whi)) // Ad)):      # r > u + A s w
        return None
    if (Bn * wlo) // Bd <= c1:                             # B w > u
        return None
    al_lo = an * S // ad                                    # alpha (scaled, lower)
    al_hi = -((-an * S) // ad)                              # alpha (scaled, upper)
    # Y = (c w - sqrt(B^2 (r-u)^2 - (alpha r - s w)^2)) / r   (upper)
    rmu = rlo - c1                                          # r - u (lower, > 0)
    Brmu = (Bn * rmu) // Bd
    a1 = muld(al_lo, rlo) - mulu(shi, whi); a2 = mulu(al_hi, rhi) - muld(slo, wlo)
    am = max(abs(a1), abs(a2))
    rad = muld(Brmu, Brmu) - mulu(am, am)
    if rad < 0:
        return None
    Nu = mulu(chi, whi) - sqd(rad)
    Y = divu(Nu, rlo) if Nu >= 0 else -((-Nu * S) // rhi)
    Y = max(Y, 0)
    # crossing: Delta = r x - u >= max(0, D0/(F+E0), -D0/(F-E0))
    uw = divu(c1, wlo)                                      # u/w (upper)
    Bs = (Bn * S) // Bd                                     # B (lower)
    q = muld(Bs, Bs) - mulu(uw, uw)
    if q <= 0:
        return None
    Flo = muld(clo, sqd(q))
    E0lo = al_lo + muld(slo, divd(c0, whi)); E0hi = al_hi + mulu(shi, uw)
    D0lo = muld(slo, wlo) - mulu(al_hi, c1); D0hi = mulu(shi, whi) - muld(al_lo, c0)
    if Flo <= E0hi:
        return None
    dl = 0
    if D0hi > 0:
        dl = max(dl, divu(D0hi, Flo + E0lo))
    if D0lo < 0:
        dl = max(dl, divu(-D0lo, Flo - E0hi))
    x0 = divu(c1 + dl, rlo)
    if x0 >= S:
        return None
    H1 = _line1_lo(p, clo, chi, shi, an, ad)
    if H1 <= Y:
        return None
    return (x0, Y, H1)


def incl_test(A, B, g0, g1, kap, alphas, fan, lam_cap=8, cA=None, cB=None, stat=None):
    """Inclined central section Z = X(e + alpha E) + Y D (l22right.md:108-129, c26four.md):
    a = c'D + s'E, b' = -c'D + s'E;  F = X;  M = 12 int X_+^2 <= (J + 3K_+)/c' minus the two
    predecessor triangles (cA, cB = (Bn, Bd, An, Ad) or None);  N >= fan sum over the half plane
    X <= 0 with support bound H.  Returns gap N - 8M (scaled) for the first alpha that excludes."""
    if A.arc.slo <= 0 or B.arc.slo <= 0 or A.rlo <= 0 or B.rlo <= 0:
        return None
    slo, shi, clo, chi = _sc(g0, g1)
    if clo <= 0:
        return None
    def kterm(p):
        num = divu(S, p.rlo) - p.arc.c0
        return divu(num, p.arc.slo) if num >= 0 else -((-num * S) // p.arc.shi)
    J = divu(S, muld(A.rlo, A.arc.slo)) + divu(S, muld(B.rlo, B.arc.slo))
    KA, KB = kterm(A), kterm(B)
    for (an, ad) in alphas:
        K = KA + KB - (2 * an * slo) // ad
        M = divu(J + 3 * max(K, 0), clo)
        HA = _line1_lo(A, clo, chi, shi, an, ad); HB = _line1_lo(B, clo, chi, shi, an, ad)
        if cA is not None:
            gA = incl_gain(A, *cA, slo, shi, clo, chi, an, ad, HB)
            M -= gA
            if stat is not None and gA > 0:
                stat['inclA'] = stat.get('inclA', 0) + 1
        if cB is not None:
            gB = incl_gain(B, *cB, slo, shi, clo, chi, an, ad, HA)
            M -= gB
            if stat is not None and gB > 0:
                stat['inclB'] = stat.get('inclB', 0) + 1
        qa = A.arc.c0 + (an * muld(A.arc.slo, slo)) // ad    # d + alpha w s' (lower)
        qb = B.arc.c0 + (an * muld(B.arc.slo, slo)) // ad    # f + alpha z s' (lower)
        wcA_hi, wcA_lo = mulu(A.arc.shi, chi), muld(A.arc.slo, clo)
        zcB_hi, zcB_lo = mulu(B.arc.shi, chi), muld(B.arc.slo, clo)
        N = 0
        prev = None
        a2 = an * an; d2 = ad * ad
        for i, (px, py, E, X, Yr) in enumerate(fan.rays):
            n2 = ((d2 + a2) * X * X + d2 * Yr * Yr) * S2
            e = isqrt(n2)
            e = e if e * e == n2 else e + 1
            Eu = -((-e) // ad)                                # |P| (upper, scaled)
            xa = -X * qa + (Yr * wcA_hi if Yr >= 0 else Yr * wcA_lo)
            xb = -X * qb + (-Yr * zcB_lo if Yr >= 0 else -Yr * zcB_hi)
            H = max(early_up(kap, -X * S, Eu), A.sup(xa, Eu), B.sup(xb, Eu), 1)
            lam = min(S2 // H, lam_cap * S)
            m = lam * X                                       # -F(lam P) (scaled)
            if prev is not None:
                lp, mp = prev
                N += (fan.dets[i - 1] * lp * lam // S) * (mp * mp + mp * m + m * m) // S2
            prev = (lam, m)
        if N > 8 * M:
            return N - 8 * M
    return None


def rad_bound_up(c1, shi, d, Wn, Wd, K=32):
    """upper bound (scaled) of max_{W <= v <= 1} (d+v)/(d+1) (u v + w sqrt(1-v^2))_+ over u <= c1,
    0 <= w <= shi (u v increasing in u for v > 0), by K pieces of v."""
    best = 0
    for k in range(K):
        va = Fraction_to_scaled_lo(Wn, Wd, k, K)
        vb = Fraction_to_scaled_hi(Wn, Wd, k + 1, K)
        fac = -((-(d * S + vb)) // (d + 1))
        uv = mulu(c1, vb) if c1 >= 0 else mulu(c1, va)
        sq = squ(max(0, S - muld(va, va)))
        br = uv + mulu(shi, sq)
        if br > 0:
            best = max(best, mulu(fac, br))
    return best


def Fraction_to_scaled_lo(Wn, Wd, k, K):
    """floor(S * (W + (1-W) k/K)), W = Wn/Wd."""
    return (S * (Wn * K + (Wd - Wn) * k)) // (Wd * K)


def Fraction_to_scaled_hi(Wn, Wd, k, K):
    return -((-S * (Wn * K + (Wd - Wn) * k)) // (Wd * K))


def second_B(piv, rho0, rho1):
    """Inclined-section triangle data (Bn, Bd, An, Ad) for a SECOND pivot (c26four.md:101-109):
    A = 1/2 (first diameter ball), B = sqrt(P0/(1-P0)) lower, P0 = (1 + u z - w sqrt(1-z^2))/2, z = 2r - u = rho - u(1-rho)."""
    c0, c1 = piv.arc.c0, piv.arc.c1
    if c0 < 0:
        return None
    zlo = rho0 - mulu(c1, S - rho0)
    if zlo <= 0 or zlo > S:
        return None
    P0 = (S + muld(c0, zlo) - mulu(piv.arc.shi, squ(S - muld(zlo, zlo)))) // 2
    if P0 <= 0 or P0 >= S:
        return None
    return (sqd(divd(P0, S - P0)), S, 1, 2)


# ---------------------------------------------------------------- c17angles first-pole correction
class FP2:
    """c17angles.md:20-99 first-pole correction, OWN meridian only (D = a, g = 1), any sign of u.
    Second pole q2 = r(u e + w a), first pole projected to the meridian (P, S'):
    (2P-1)^2 + 4S'^2 <= 1 and uP + wS' >= r.  With r > u and p in [0, P]:
      on max(0, u/r) <= X <= 1, Y >= 0, the first-pole line is <= w(1 - pX)/(r - pu);
      P >= P0 = (1 + u z - w sqrt(1-z^2))/2, z = 2r - u (> 0).
    Proof in lf66d/README.md 'C5'."""
    __slots__ = ('c0', 'c1', 'rlo', 'rhi', 'wlo', 'whi', 'zlo')

    def __init__(self, piv, rho0, rho1):
        self.c0, self.c1 = piv.arc.c0, piv.arc.c1
        self.rlo, self.rhi = piv.rlo, piv.rhi
        self.wlo, self.whi = piv.arc.slo, piv.arc.shi
        # z = 2r - u = rho + u(rho - 1) = rho - u(1 - rho): lower bound over the box (0 <= rho <= 1)
        # (decreasing in u since 1 - rho >= 0, increasing in rho since 1 + u >= 0)
        assert 0 <= rho0 <= rho1 <= S
        self.zlo = rho0 - mulu(self.c1, S - rho0)

    def prep(self, glo, ghi, opp_t=None):
        if opp_t is not None or glo < S:
            return None
        c0, c1, rlo, rhi, wlo, whi = self.c0, self.c1, self.rlo, self.rhi, self.wlo, self.whi
        if wlo <= 0 or rlo <= c1 or rlo <= 0:
            return None
        z = min(self.zlo, S)
        if z <= 0:
            return None
        # P0 lower: u z >= c0 zlo if c0 >= 0, else u z >= c0 (z <= 1);  w sqrt(1-z^2) upper
        uz = muld(c0, z) if c0 >= 0 else c0
        P0 = (S + uz - mulu(whi, squ(S - muld(z, z)))) // 2
        p = max(P0, 0)
        den = rlo - (mulu(p, c1) if c1 >= 0 else 0)      # r - p u (lower): -p u >= -p max(u, 0)
        if den <= 0:
            return None
        Y = divu(mulu(whi, S - p), den)                   # w (1 - p)/(r - p u) (upper)
        x0 = divu(c1, rlo) if c1 > 0 else 0               # >= max(0, u/r)
        if x0 >= S:
            return None
        def h2lo(x):
            n_ = divd(S, rhi) - mulu(c1, x)
            return divd(n_, whi) if n_ > 0 else 0
        def h2hi(x):
            return divu(max(divu(S, rlo) - muld(c0, x), 0), wlo)
        H21 = h2lo(S)
        if Y >= H21:
            return None
        return (x0, Y, h2lo(x0), h2hi(x0), H21, h2hi(S))
