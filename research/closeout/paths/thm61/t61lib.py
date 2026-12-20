"""t61lib: an independent evaluator for the two-sided section test (Jiang, Lone Facet
Theorem, volume.tex: Theorem 6.1, Lemmas 6.2-6.4, eqs. (6.7), (6.10), (6.11)).

Written from the TeX statements only; it imports nothing from other folders.
Numbers are generic: a context `Ctx('exact' | 'mp' | 'float')` supplies conversion, sqrt,
cube root and the tolerance.  Exact rationals are used to centre bodies; mp (mpmath, set
precision) for everything that needs roots.

Coordinates: a body is P = {X : q_j . X <= 1}.  For a frame (J, K, E) (any basis) the
coordinate rows are (u, b, c) = (q.J, q.K, q.E) and P = {(x, y, z) : u x + b y + c z <= 1}.
Everything below works in coordinate space; the theorem is affine invariant.
"""
import math
from fractions import Fraction as Fr
from itertools import combinations, product


class Ctx:
    def __init__(self, kind='float', dps=60):
        self.kind = kind
        if kind == 'float':
            self.c = float
            self.sqrt = math.sqrt
            self.cbrt = lambda x: math.copysign(abs(x) ** (1.0 / 3.0), x)
            self.tol = 1e-10
            self.inf = math.inf
        elif kind == 'mp':
            import mpmath
            self.mpmath = mpmath
            mpmath.mp.dps = dps
            self.c = mpmath.mpf
            self.sqrt = mpmath.sqrt
            self.cbrt = mpmath.cbrt
            self.tol = mpmath.mpf(10) ** (-(dps - 12))
            self.inf = mpmath.inf
        elif kind == 'exact':
            self.c = Fr
            self.sqrt = self.cbrt = None
            self.tol = Fr(0)
            self.inf = math.inf
        else:
            raise ValueError(kind)

    def cv(self, x):
        if self.kind == 'mp' and isinstance(x, Fr):
            return self.mpmath.mpf(x.numerator) / x.denominator
        return self.c(x)

    def pow32(self, x):       # x^(3/2)
        return x * self.sqrt(x)


# ---------------------------------------------------------------- 3-D polytopes

def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def det3(a, b, c):
    return (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def vertices(planes, ctx):
    """planes: list of (a, r) for a.X <= r.  Returns the list of vertices (deduplicated)."""
    tol = ctx.tol
    V = []
    n = len(planes)
    for i, j, k in combinations(range(n), 3):
        a, ra = planes[i]
        b, rb = planes[j]
        c, rc = planes[k]
        D = det3(a, b, c)
        if abs(D) <= tol:
            continue
        X = (det3((ra, a[1], a[2]), (rb, b[1], b[2]), (rc, c[1], c[2])) / D,
             det3((a[0], ra, a[2]), (b[0], rb, b[2]), (c[0], rc, c[2])) / D,
             det3((a[0], a[1], ra), (b[0], b[1], rb), (c[0], c[1], rc)) / D)
        s = 1 + abs(X[0]) + abs(X[1]) + abs(X[2])
        if all(dot(p, X) - r <= tol * s * (1 + abs(r)) for p, r in planes):
            if not any(max(abs(X[0] - Y[0]), abs(X[1] - Y[1]), abs(X[2] - Y[2])) <= 10 * tol * s
                       for Y in V):
                V.append(X)
    return V


def _face_order(F, a):
    n = [float(x) for x in a]
    m = math.sqrt(sum(x * x for x in n))
    n = [x / m for x in n]
    t = [1.0, 0.0, 0.0] if abs(n[0]) < 0.9 else [0.0, 1.0, 0.0]
    e1 = [t[1] * n[2] - t[2] * n[1], t[2] * n[0] - t[0] * n[2], t[0] * n[1] - t[1] * n[0]]
    m = math.sqrt(sum(x * x for x in e1))
    e1 = [x / m for x in e1]
    e2 = [n[1] * e1[2] - n[2] * e1[1], n[2] * e1[0] - n[0] * e1[2], n[0] * e1[1] - n[1] * e1[0]]
    cf = [sum(float(v[i]) for v in F) / len(F) for i in range(3)]
    def ang(v):
        w = [float(v[i]) - cf[i] for i in range(3)]
        return math.atan2(sum(w[i] * e2[i] for i in range(3)), sum(w[i] * e1[i] for i in range(3)))
    return sorted(F, key=ang)


def moments(planes, ctx, V=None):
    """(volume, (int x, int y, int z)) of {a.X <= r}; zero if lower-dimensional or empty."""
    if V is None:
        V = vertices(planes, ctx)
    z = ctx.c(0)
    if len(V) < 4:
        return z, (z, z, z), V
    nv = len(V)
    c0 = tuple(sum(v[i] for v in V) / nv for i in range(3))
    vol = z
    mom = [z, z, z]
    tol = ctx.tol
    for a, r in planes:
        F = [v for v in V if abs(dot(a, v) - r) <= 100 * tol * (1 + abs(r)) * (1 + sum(abs(x) for x in v))]
        if len(F) < 3:
            continue
        F = _face_order(F, a)
        p0 = F[0]
        for k in range(1, len(F) - 1):
            p1, p2 = F[k], F[k + 1]
            w = abs(det3(tuple(p0[i] - c0[i] for i in range(3)), tuple(p1[i] - c0[i] for i in range(3)),
                         tuple(p2[i] - c0[i] for i in range(3)))) / 6
            vol += w
            for i in range(3):
                mom[i] += w * (c0[i] + p0[i] + p1[i] + p2[i]) / 4
    return vol, tuple(mom), V


def centre_exact(Q):
    """Q: list of rational 3-vectors (poles); P = {q.X <= 1} must be bounded with 0 inside.
    Returns poles of the exactly centred translate and the list of facet indices kept."""
    E = Ctx('exact')
    planes = [(tuple(Fr(x) for x in q), Fr(1)) for q in Q]
    V = vertices(planes, E)
    keep = [i for i, (a, r) in enumerate(planes) if sum(1 for v in V if dot(a, v) == r) >= 3]
    planes = [planes[i] for i in keep]
    vol, mom, _ = moments(planes, E, V)
    assert vol > 0
    c = tuple(m / vol for m in mom)
    out = []
    for a, r in planes:
        s = 1 - dot(a, c)
        assert s > 0
        out.append(tuple(x / s for x in a))
    # verify
    planes2 = [(q, Fr(1)) for q in out]
    vol2, mom2, _ = moments(planes2, E)
    assert mom2 == (0, 0, 0), mom2
    return out, keep


def bounded(Q, big=1e4):
    F = Ctx('float')
    planes = [(tuple(float(x) for x in q), 1.0) for q in Q]
    box = [((1.0, 0, 0), big), ((-1.0, 0, 0), big), ((0, 1.0, 0), big), ((0, -1.0, 0), big),
           ((0, 0, 1.0), big), ((0, 0, -1.0), big)]
    V = vertices(planes + box, F)
    return bool(V) and max(max(abs(x) for x in v) for v in V) < big / 2


# ---------------------------------------------------------------- the section

class Section:
    """Coordinate rows of a centred polytope in a frame; Jiang Section 6.1 quantities."""

    def __init__(self, rows, ctx):
        self.ctx = ctx
        self.rows = rows                         # list of (u, b, c) in ctx numbers
        self.ends = ([], [])
        self.zero = []
        for j, (u, b, c) in enumerate(rows):
            if b > 0:
                self.ends[0].append(j)
            elif b < 0:
                self.ends[1].append(j)
            else:
                self.zero.append(j)
        self.H = {}; self.d = {}; self.s = {}
        for i in (0, 1):
            for j in self.ends[i]:
                u, b, c = rows[j]
                ab = abs(b)
                self.H[j] = 1 / ab; self.d[j] = u / ab; self.s[j] = c / ab
        self.planes = [((u, b, c), ctx.c(1)) for (u, b, c) in rows]

    # -- rays ---------------------------------------------------------------
    def ray(self, vx, vz, sets=None, extra=None):
        """Pieces of W along t -> (t vx, t vz), t >= 0, using rows in sets[i] at end i.
        Returns (pieces, T), pieces = [(ta, tb, a, e, act0, act1)] with W = a - e t on the piece,
        act_i the active row indices (all minimisers); T = None if W stays positive."""
        ctx = self.ctx
        tol = ctx.tol
        if sets is None:
            sets = self.ends
        lines = []
        for i in (0, 1):
            L = [(self.H[j], self.d[j] * vx + self.s[j] * vz, j) for j in sets[i]]
            lines.append(L)
        bps = {ctx.c(0)}
        for L in lines:
            for (h1, e1, _), (h2, e2, _) in combinations(L, 2):
                if e1 != e2:
                    t = (h1 - h2) / (e1 - e2)
                    if t > 0:
                        bps.add(t)
        bps = sorted(bps)
        pieces = []
        for k, ta in enumerate(bps):
            tb = bps[k + 1] if k + 1 < len(bps) else None
            tm = ta + min((tb - ta) / 2, 1) if tb is not None else ta + 1
            act = []
            a = ctx.c(0); e = ctx.c(0)
            for L in lines:
                vals = [(h - ee * tm, h, ee, j) for h, ee, j in L]
                mn = min(v[0] for v in vals)
                sc = tol * (1 + max(abs(h) + abs(ee * tm) for h, ee, _ in L))
                A = [v for v in vals if v[0] - mn <= sc]
                act.append(tuple(v[3] for v in A))
                a += A[0][1]; e += A[0][2]
            if tb is None:
                if e <= 0:
                    pieces.append((ta, None, a, e, act[0], act[1]))
                    return pieces, None
                T = a / e
                pieces.append((ta, T, a, e, act[0], act[1]))
                return pieces, T
            if a - e * tb <= 0:
                T = a / e
                pieces.append((ta, T, a, e, act[0], act[1]))
                return pieces, T
            pieces.append((ta, tb, a, e, act[0], act[1]))
        raise AssertionError

    def J(self, vx, vz, sets=None):
        pieces, T = self.ray(vx, vz, sets)
        if T is None:
            return self.ctx.inf
        tot = self.ctx.c(0)
        for ta, tb, a, e, _, _ in pieces:
            tot += 4 * a * (tb ** 3 - ta ** 3) - 3 * e * (tb ** 4 - ta ** 4)
        return tot

    # -- the Ball body and the shear ---------------------------------------
    def basics(self):
        ctx = self.ctx
        self.M = self.J(1, 0)
        self.N = self.J(-1, 0)
        self.A = ctx.cbrt(self.N / self.M) if ctx.kind != 'exact' else None
        pieces, T = self.ray(1, 0)
        lo = ctx.c(0); hi = ctx.c(0)
        for ta, tb, a, e, a0, a1 in pieces:
            w = tb ** 4 - ta ** 4
            lo += w * (min(self.s[j] for j in a0) + min(self.s[j] for j in a1))
            hi += w * (max(self.s[j] for j in a0) + max(self.s[j] for j in a1))
        self.lam_lo = lo / self.M
        self.lam_hi = hi / self.M
        return self

    def rho(self, theta):
        """radial function of L = {J >= M} in direction theta (floats or mp)."""
        ctx = self.ctx
        if ctx.kind == 'mp':
            m = ctx.mpmath
            return ctx.cbrt(self.J(m.cos(theta), m.sin(theta)) / self.M)
        return ctx.cbrt(self.J(math.cos(theta), math.sin(theta)) / self.M)

    def sheared(self, lam):
        """All shear-dependent quantities for slope lam (x' = x + lam z)."""
        ctx = self.ctx
        Q = {'lam': lam}
        sp = {j: self.s[j] - lam * self.d[j] for j in self.s}
        Q['sp'] = sp
        for sig in (1, -1):
            pieces, B = self.ray(-lam * sig, sig)
            Jv = ctx.c(0)
            C = [ctx.c(0), ctx.c(0)]
            for ta, tb, a, e, a0, a1 in pieces:
                Jv += 4 * a * (tb ** 3 - ta ** 3) - 3 * e * (tb ** 4 - ta ** 4)
                for i, act in ((0, a0), (1, a1)):
                    C[i] += self.H[act[0]] * ((tb / B) ** 3 - (ta / B) ** 3)
            Z = ctx.cbrt(Jv / self.M)
            # wedge moments
            wp = self.planes + [((ctx.c(-1), ctx.c(0), -lam), ctx.c(0)), ((ctx.c(0), ctx.c(0), ctx.c(-sig)), ctx.c(0))]
            wq = self.planes + [((ctx.c(1), ctx.c(0), lam), ctx.c(0)), ((ctx.c(0), ctx.c(0), ctx.c(-sig)), ctx.c(0))]
            wh = self.planes + [((ctx.c(0), ctx.c(0), ctx.c(-sig)), ctx.c(0))]
            vp, mp_, _ = moments(wp, ctx)
            vq, mq, _ = moments(wq, ctx)
            vh, mh, _ = moments(wh, ctx)
            xp = mp_[0] + lam * mp_[2]
            xq = -(mq[0] + lam * mq[2])
            p = 24 * xp / (self.M * Z)
            q = 24 * xq / (self.M * Z)
            V = 96 * sig * mh[2] / (self.M * Z * Z)
            Q[sig] = dict(B=B, C=C, Jv=Jv, Z=Z, p=p, q=q, S=p - q, V=V, I=24 * xq,
                          vol=vp + vq, volh=vh)
        return Q

    # -- assignments --------------------------------------------------------
    def assignments(self, Q):
        """Every admissible simultaneous assignment for the shear in Q: list of dicts with the
        references ref[i] and, per side sig, the sets I_{i,sig} (for N_sig) and the set of rows
        that may use the unassigned form on that side.  Ties are enumerated (both choices)."""
        ctx = self.ctx
        tol = ctx.tol
        sp = Q['sp']
        out = []
        refs = []
        for i in (0, 1):
            hmin = min(self.H[j] for j in self.ends[i])
            refs.append([j for j in self.ends[i] if self.H[j] - hmin <= tol * (1 + abs(hmin))])
        for r0, r1 in product(*refs):
            ref = (r0, r1)
            ties = []
            sign = {}
            for i in (0, 1):
                for j in self.ends[i]:
                    if j == ref[i]:
                        continue
                    dlt = sp[j] - sp[ref[i]]
                    if abs(dlt) <= tol * (1 + abs(sp[j])):
                        ties.append(j); sign[j] = 0
                    else:
                        sign[j] = 1 if dlt > 0 else -1
            for tc in product((1, -1), repeat=len(ties)):
                sg = dict(sign)
                tied = dict(zip(ties, tc))
                A = {'ref': ref, 'tied': tied}
                for sig in (1, -1):
                    I = ([], [])
                    un = set()
                    for i in (0, 1):
                        for j in self.ends[i]:
                            if j == ref[i]:
                                I[i].append(j); continue
                            if sg[j] == 0:
                                if tied[j] == sig:
                                    I[i].append(j)
                                un.add(j)            # sigma(s_j - s_ref) = 0 <= 0 on both sides
                            elif sg[j] == sig:
                                I[i].append(j)
                            else:
                                un.add(j)
                    A[sig] = dict(I=I, un=un)
                out.append(A)
        return out

    def N_sigma(self, I):
        return self.J(-1, 0, sets=I)

    def trial_rows(self, Q, A, sig, kappa=False):
        """Rows (alpha, beta, gamma, kappa) of f_i(t, l, y) = min(alpha + beta t + gamma l + kappa l y)
        for both ends on side sig (basic form for assigned rows, unassigned form otherwise)."""
        out = ([], [])
        sp = Q['sp']
        B = Q[sig]['B']
        z = self.ctx.c(0)
        for i in (0, 1):
            r = A['ref'][i]
            hs = self.H[r]
            for j in self.ends[i]:
                if j in A[sig]['un']:
                    k = B * abs(sp[j] - sp[r]) if kappa else z
                    out[i].append((self.H[j], self.d[j], -hs, k))
                else:
                    out[i].append((self.H[j], self.d[j], -self.H[j], z))
        return out


# ---------------------------------------------------------------- planar trial machinery

def clip(P, a, b, c):
    """Sutherland-Hodgman: keep a t + b l <= c."""
    out = []
    n = len(P)
    for k in range(n):
        p, q = P[k], P[(k + 1) % n]
        fp = a * p[0] + b * p[1] - c
        fq = a * q[0] + b * q[1] - c
        if fp <= 0:
            out.append(p)
        if (fp < 0 < fq) or (fq < 0 < fp):
            w = fp / (fp - fq)
            out.append((p[0] + w * (q[0] - p[0]), p[1] + w * (q[1] - p[1])))
    return out


def area(P):
    s = 0
    for k in range(len(P)):
        p, q = P[k], P[(k + 1) % len(P)]
        s += p[0] * q[1] - p[1] * q[0]
    return s / 2


def mu(P):
    """int_P 24 t l dt dl over a convex polygon."""
    if len(P) < 3:
        return 0
    s = 0
    p0 = P[0]
    for k in range(1, len(P) - 1):
        p1, p2 = P[k], P[k + 1]
        ar = abs((p1[0] - p0[0]) * (p2[1] - p0[1]) - (p1[1] - p0[1]) * (p2[0] - p0[0])) / 2
        st = p0[0] + p1[0] + p2[0]
        sl = p0[1] + p1[1] + p2[1]
        stl = p0[0] * p0[1] + p1[0] * p1[1] + p2[0] * p2[1]
        s += 2 * ar * (stl + st * sl)
    return s


class Trial:
    """Omega = {0 <= t <= T0, 0 <= l <= r(t)} with r piecewise linear through the knots
    (t_k, r_k), t_0 = 0, last t = T0, 0 <= r_k <= 1 (r concave not required; Omega is
    split into convex vertical strips).  Cells: either bands of g = l + c t with breakpoints
    gs, ordered by g (fibre monotone), or level sets (see L_levels)."""

    def __init__(self, ctx, knots):
        self.ctx = ctx
        self.knots = knots
        self.strips = []
        for (t1, r1), (t2, r2) in zip(knots, knots[1:]):
            if t2 > t1:
                self.strips.append([(t1, ctx.c(0)), (t2, ctx.c(0)), (t2, r2), (t1, r1)])
        self.R = sum(mu(s) for s in self.strips)

    def r(self, t):
        for (t1, r1), (t2, r2) in zip(self.knots, self.knots[1:]):
            if t1 <= t <= t2:
                return r1 + (r2 - r1) * (t - t1) / (t2 - t1)
        return self.ctx.c(0)

    def roof_integral(self, rows):
        """int 24 t r(t) f(t, r(t)) dt, f = min of rows (alpha, beta, gamma) (kappa ignored: y = 1
        on the roof contributes kappa r, added)."""
        ctx = self.ctx
        tot = ctx.c(0)
        for (t1, r1), (t2, r2) in zip(self.knots, self.knots[1:]):
            if t2 <= t1:
                continue
            q = (r2 - r1) / (t2 - t1)
            p = r1 - q * t1
            lin = [(al + ga * p + ka * p, be + (ga + ka) * q) for al, be, ga, ka in rows]
            bps = {t1, t2}
            for (a1, b1), (a2, b2) in combinations(lin, 2):
                if b1 != b2:
                    t = (a2 - a1) / (b1 - b2)
                    if t1 < t < t2:
                        bps.add(t)
            bps = sorted(bps)
            for ta, tb in zip(bps, bps[1:]):
                tm = (ta + tb) / 2
                a0, b0 = min(lin, key=lambda ab: ab[0] + ab[1] * tm)
                g = lambda t: 24 * t * (p + q * t) * (a0 + b0 * t)
                tot += (tb - ta) / 6 * (g(ta) + 4 * g(tm) + g(tb))
        return tot

    def band_cells(self, c, gs):
        ctx = self.ctx
        cells = []
        for g0, g1 in zip(gs, gs[1:]):
            parts = []
            for S in self.strips:
                P = clip(S, -c, ctx.c(-1), -g0)
                P = clip(P, c, ctx.c(1), g1) if len(P) >= 3 else P
                if len(P) >= 3:
                    parts.append(P)
            m = sum(mu(P) for P in parts)
            if m > 0:
                cells.append(parts)
        return cells

    def weights(self, masses):
        ctx = self.ctx
        out = []
        R0 = ctx.c(0)
        for m in masses:
            R1 = R0 + m
            out.append((ctx.pow32(R1) - ctx.pow32(R0)) / m)
            R0 = R1
        return out

    def regions(self, parts, rows):
        """split polygons by the active row: list of (row index, polygon)."""
        out = []
        for P0 in parts:
            for j, (al, be, ga, _) in enumerate(rows):
                P = P0
                for k, (a2, b2, g2, _) in enumerate(rows):
                    if k == j or len(P) < 3:
                        continue
                    P = clip(P, be - b2, ga - g2, a2 - al)
                if len(P) >= 3:
                    out.append((j, P))
        return out

    def L_bands(self, rows, c, gs):
        """(6.11) for y-independent rows on band cells ordered by g."""
        rows = dedup(rows)
        cells = self.band_cells(c, gs)
        masses = [sum(mu(P) for P in parts) for parts in cells]
        w = self.weights(masses)
        tot = 3 * self.ctx.sqrt(self.R) / 2 * self.roof_integral(rows)
        for wk, parts in zip(w, cells):
            for j, P in self.regions(parts, rows):
                tot += wk * (-rows[j][2]) * mu(P)
        return tot

    def L_levels(self, rows, order=None):
        """(6.11) with cells = level sets of -d_l f (rows with equal gamma grouped), sorted by
        increasing value (the order of Lemma ordering), or in a given permutation `order` of the
        distinct values (any order is allowed in (6.11) as a lower estimate)."""
        rows = dedup(rows)
        regs = self.regions(self.strips, rows)
        vals = sorted(set(-ga for _, _, ga, _ in rows))
        if order is not None:
            vals = [vals[k] for k in order]
        masses = []
        for v in vals:
            masses.append(sum(mu(P) for j, P in regs if -rows[j][2] == v))
        keep = [(v, m) for v, m in zip(vals, masses) if m > 0]
        w = self.weights([m for _, m in keep])
        tot = 3 * self.ctx.sqrt(self.R) / 2 * self.roof_integral(rows)
        for (v, m), wk in zip(keep, w):
            tot += wk * v * m
        return tot


def dedup(rows):
    out = []
    for r in rows:
        if r not in out:
            out.append(r)
    return out


# ---------------------------------------------------------------- (6.10) by direct path integration

def _min_affine_integral(fs, x0, x1):
    """int_{x0}^{x1} min_k (a_k + b_k x) dx."""
    if x1 <= x0:
        return 0
    bps = {x0, x1}
    for (a1, b1), (a2, b2) in combinations(fs, 2):
        if b1 != b2:
            x = (a2 - a1) / (b1 - b2)
            if x0 < x < x1:
                bps.add(x)
    bps = sorted(bps)
    tot = 0
    for xa, xb in zip(bps, bps[1:]):
        xm = (xa + xb) / 2
        a, b = min(fs, key=lambda ab: ab[0] + ab[1] * xm)
        tot += (a + b * xm) * (xb - xa)
    return tot


def path_integral(trial, rows, c, gs, t):
    """int over Gamma(t) of f d(l y) for band cells (ordered by g); rows (alpha,beta,gamma,kappa)."""
    ctx = trial.ctx
    cells = trial.band_cells(c, gs)
    masses = [sum(mu(P) for P in parts) for parts in cells]
    # y values per cell: mean of sqrt(p/R) over the rank interval
    R = trial.R
    ys = []
    R0 = ctx.c(0)
    for m in masses:
        R1 = R0 + m
        ys.append((ctx.pow32(R1) - ctx.pow32(R0)) * 2 / (3 * m * ctx.sqrt(R)))
        R0 = R1
    # band index of each nonempty cell, in g order
    gi = []
    k = 0
    for g0, g1 in zip(gs, gs[1:]):
        parts = []
        for S in trial.strips:
            P = clip(S, -c, ctx.c(-1), -g0)
            P = clip(P, c, ctx.c(1), g1) if len(P) >= 3 else P
            if len(P) >= 3:
                parts.append(P)
        if sum(mu(P) for P in parts) > 0:
            gi.append((g0, g1, ys[k])); k += 1
    rt = trial.r(t)
    segs = []
    for g0, g1, y in gi:
        a = max(ctx.c(0), g0 - c * t)
        b = min(rt, g1 - c * t)
        if b > a:
            segs.append((a, b, y))
    tot = ctx.c(0)
    for a, b, y in segs:
        fs = [(al + be * t, ga + ka * y) for al, be, ga, ka in rows]
        tot += y * _min_affine_integral(fs, a, b)
    for (a, b, y), (a2, b2, y2) in zip(segs, segs[1:]):
        le = b
        fs = [(al + be * t + ga * le, ka * le) for al, be, ga, ka in rows]
        tot += le * _min_affine_integral(fs, y, y2)
    if segs:
        le = segs[-1][1]
        y = segs[-1][2]
        fs = [(al + be * t + ga * le, ka * le) for al, be, ga, ka in rows]
        tot += le * _min_affine_integral(fs, y, ctx.c(1))
    return tot


def L_direct(trial, rows, c, gs, nsub=400, order=6):
    """(6.10): (3 sqrt R / 2) int 24 t int_Gamma f d(l y) dt, Gauss-Legendre on nsub pieces of
    [0, T0] split at the kink candidates."""
    ctx = trial.ctx
    T0 = trial.knots[-1][0]
    cand = {ctx.c(0), T0}
    for tk, _ in trial.knots:
        cand.add(tk)
    for g in gs:
        if c > 0:
            cand.add(g / c)
        for (t1, r1), (t2, r2) in zip(trial.knots, trial.knots[1:]):
            q = (r2 - r1) / (t2 - t1)
            p = r1 - q * t1
            if q + c != 0:
                t = (g - p) / (q + c)
                if t1 < t < t2:
                    cand.add(t)
    # kinks where the active row changes on a horizontal piece meet a cell or roof line
    bl = [(c, ctx.c(1), g) for g in gs] + [(ctx.c(0), ctx.c(1), ctx.c(0))]
    for (t1, r1), (t2, r2) in zip(trial.knots, trial.knots[1:]):
        q = (r2 - r1) / (t2 - t1)
        bl.append((-q, ctx.c(1), r1 - q * t1))
    yset = {ctx.c(0)}
    if any(r[3] != 0 for r in rows):
        R0 = ctx.c(0)
        for parts in trial.band_cells(c, gs):
            m = sum(mu(P) for P in parts)
            yset.add((ctx.pow32(R0 + m) - ctx.pow32(R0)) * 2 / (3 * m * ctx.sqrt(trial.R)))
            R0 += m
    for y in yset:
        for (a1, b1, g1, k1), (a2, b2, g2, k2) in combinations(rows, 2):
            A1, B1, C1 = b1 - b2, (g1 + k1 * y) - (g2 + k2 * y), a2 - a1
            for A2, B2, C2 in bl:
                D = A1 * B2 - A2 * B1
                if D != 0:
                    cand.add((C1 * B2 - C2 * B1) / D)
    cand = sorted(x for x in cand if 0 <= x <= T0)
    pts = []
    for a, b in zip(cand, cand[1:]):
        for k in range(nsub // max(1, len(cand) - 1) + 1):
            pts.append(a + (b - a) * k / (nsub // max(1, len(cand) - 1) + 1))
    pts.append(T0)
    pts = sorted(set(pts))
    if ctx.kind == 'mp':
        m = ctx.mpmath
        xs, ws = zip(*[(x, w) for x, w in _gl(order, ctx)])
    else:
        xs, ws = zip(*_gl(order, ctx))
    tot = ctx.c(0)
    for a, b in zip(pts, pts[1:]):
        h = (b - a) / 2
        for x, w in zip(xs, ws):
            t = a + h * (x + 1)
            tot += w * h * 24 * t * path_integral(trial, rows, c, gs, t)
    return 3 * ctx.sqrt(trial.R) / 2 * tot


_GL = {}


def _gl(n, ctx):
    key = (n, ctx.kind)
    if key in _GL:
        return _GL[key]
    if ctx.kind == 'mp':
        m = ctx.mpmath
        xs = []
        for k in range(1, n + 1):
            x = m.cos(m.pi * (k - m.mpf(1) / 4) / (n + m.mpf(1) / 2))
            for _ in range(100):
                p0, p1 = m.mpf(1), x
                for j in range(2, n + 1):
                    p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
                dp = n * (x * p1 - p0) / (x * x - 1)
                dx = p1 / dp
                x -= dx
                if abs(dx) < m.mpf(10) ** (-m.mp.dps + 5):
                    break
            p0, p1 = m.mpf(1), x
            for j in range(2, n + 1):
                p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
            dp = n * (x * p1 - p0) / (x * x - 1)
            xs.append((x, 2 / ((1 - x * x) * dp * dp)))
    else:
        xs = []
        for k in range(1, n + 1):
            x = math.cos(math.pi * (k - 0.25) / (n + 0.5))
            for _ in range(100):
                p0, p1 = 1.0, x
                for j in range(2, n + 1):
                    p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
                dp = n * (x * p1 - p0) / (x * x - 1)
                dx = p1 / dp
                x -= dx
                if abs(dx) < 1e-16:
                    break
            p0, p1 = 1.0, x
            for j in range(2, n + 1):
                p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
            dp = n * (x * p1 - p0) / (x * x - 1)
            xs.append((x, 2 / ((1 - x * x) * dp * dp)))
    _GL[key] = xs
    return xs


# ---------------------------------------------------------------- the score

def Ffun(ctx, u, v):
    if u == ctx.inf:
        a = ctx.c(0)
    else:
        a = 2 / ctx.cbrt(u)
    vv = ctx.cbrt(v * v) if v > 0 else ctx.c(0)
    return 3 + a - vv


def Gfun(ctx, a):
    if a >= 2:
        return ctx.c(0)
    return ctx.c(3) / 16 * (2 - a) ** 2 * (1 + 3 / a ** 2 + 2 / a ** 3) ** 2


def frame_rows(Q, J, K, E):
    return [(dot(q, J), dot(q, K), dot(q, E)) for q in Q]
