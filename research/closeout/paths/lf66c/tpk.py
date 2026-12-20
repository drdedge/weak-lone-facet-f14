"""tpk: our own exact two-pivot kernel (library).  Written from the text of the archive's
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


def plane_test(own, oth, g0, g1, kap, fan, tilts, lam_cap=8, cut=False):
    """Meridian test in the plane spanned by e and own's transverse direction a.  In that
    plane oth's direction has transverse coordinate z*gam, gam = a.b in [g0, g1].
    F = x + t y.  M = 12 int F_+^2 <= (1+T)(h+1/t)(1+th)^2 (root and own pivot only);
    N = 12 int F_-^2 >= sum over consecutive fan rays of
        |det(lam_i P_i, lam_j P_j)| (m_i^2 + m_i m_j + m_j^2),  m = -F(lam P) >= 0.
    Returns the gap N - 8M (scaled, > 0) for the first tilt that excludes, else None."""
    arc = own.arc
    w_lo = arc.slo
    if w_lo <= 0 or own.rlo <= 0:
        return None
    lams = []
    for (px, py, E, X, Y) in fan.rays:
        H = max(early_up(kap, px, E),
                own.sup(arc.up(px, py), E),
                oth.sup(oth.arc.up(px, gam_dot_up(g0, g1, py)), E), 1)
        lams.append(min(S2 // H, lam_cap * S))      # lam <= 1/H: lam P lies in the body
    hnum = divu(S, own.rlo) - arc.c0                   # 1/r - d (upper)
    if hnum <= 0:
        return None
    h = divu(hnum, w_lo)                               # (1/r - d)/w (upper)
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
def cover(box, test, weights, max_nodes, min_width, log=None):
    """Depth-first bisection of a closed box (list of (lo, hi) Fractions).  test(box) returns
    a leaf label (str) if the whole closed box is excluded, else None.  Children are the two
    closed halves at the midpoint of the widest weighted side.  Fails (returns False) if a box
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
            sc = (h - l) / w0 * wt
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
