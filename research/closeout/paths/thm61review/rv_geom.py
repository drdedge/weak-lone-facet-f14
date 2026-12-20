"""rv_geom.py -- referee's own exact geometry for the independent checks of Theorem 6.1.
Standard library + mpmath (only for cube/square roots).  Nothing is imported from ../thm61.

All polygon/polytope arithmetic is generic in the number type: Fractions (exact) or floats (search).
Conventions follow volume.tex: rows u x + b y + c z <= 1, (H, d, s) = (1, u, c)/|b|,
chord W(x, z) = (min_{I1}(H - d x - s z) + min_{I2}(...))_+ .
"""
from fractions import Fraction as F
import itertools
import random


# ------------------------------------------------------------------ planar polygons
def clip(poly, a, b, c):
    """keep {a X + b Y + c >= 0} of a convex polygon (list of points, any orientation)."""
    out = []
    n = len(poly)
    for i in range(n):
        p = poly[i]; q = poly[(i + 1) % n]
        fp = a * p[0] + b * p[1] + c
        fq = a * q[0] + b * q[1] + c
        if fp >= 0:
            out.append(p)
        if (fp > 0 and fq < 0) or (fp < 0 and fq > 0):
            s = fp / (fp - fq)
            out.append((p[0] + s * (q[0] - p[0]), p[1] + s * (q[1] - p[1])))
    res = []
    for p in out:
        if not res or p != res[-1]:
            res.append(p)
    if len(res) > 1 and res[0] == res[-1]:
        res.pop()
    return res if len(res) >= 3 else []


def integ2(poly, f):
    """exact integral over a convex polygon of a polynomial f of degree <= 2 (edge-midpoint rule
    on a fan; the rule is exact for degree 2).  Orientation-independent (absolute area)."""
    if len(poly) < 3:
        return 0
    tot = 0
    p0 = poly[0]
    for p1, p2 in zip(poly[1:], poly[2:]):
        det = (p1[0] - p0[0]) * (p2[1] - p0[1]) - (p1[1] - p0[1]) * (p2[0] - p0[0])
        if det == 0:
            continue
        if det < 0:
            det = -det
        m = [((p0[0] + p1[0]) / 2, (p0[1] + p1[1]) / 2), ((p1[0] + p2[0]) / 2, (p1[1] + p2[1]) / 2),
             ((p0[0] + p2[0]) / 2, (p0[1] + p2[1]) / 2)]
        tot += det * sum(f(x, y) for x, y in m) / 6
    return tot


# ------------------------------------------------------------------ lower envelopes on a ray
def env_pieces(lines, t0, t1):
    """lines: list of (h, d), value h + d t.  Pieces [(a, b, index of a minimal line)] on [t0, t1]."""
    cuts = {t0, t1}
    for (h1, d1), (h2, d2) in itertools.combinations(lines, 2):
        if d1 != d2:
            t = (h2 - h1) / (d1 - d2)
            if t0 < t < t1:
                cuts.add(t)
    cuts = sorted(cuts)
    out = []
    for a, b in zip(cuts, cuts[1:]):
        m = (a + b) / 2
        j = min(range(len(lines)), key=lambda k: lines[k][0] + lines[k][1] * m)
        if out and out[-1][2] == j:
            out[-1] = (out[-1][0], b, j)
        else:
            out.append((a, b, j))
    return out


def ray(l1, l2):
    """the two ends' lines along a ray.  Returns (T, pieces) where T is the end of the positive
    interval of min(l1) + min(l2) (None if infinite) and pieces = [(a, b, j1, j2)] on [0, T]."""
    cuts = {0}
    for L in (l1, l2):
        for (h1, d1), (h2, d2) in itertools.combinations(L, 2):
            if d1 != d2:
                t = (h2 - h1) / (d1 - d2)
                if t > 0:
                    cuts.add(t)
    cuts = sorted(cuts)
    pieces = []
    for i, a in enumerate(cuts):
        b = cuts[i + 1] if i + 1 < len(cuts) else None
        m = (a + b) / 2 if b is not None else a + 1
        j1 = min(range(len(l1)), key=lambda k: l1[k][0] + l1[k][1] * m)
        j2 = min(range(len(l2)), key=lambda k: l2[k][0] + l2[k][1] * m)
        h = l1[j1][0] + l2[j2][0]; d = l1[j1][1] + l2[j2][1]
        # value h + d t on [a, b]; positive at a by construction (concave, positive at 0)
        if d < 0:
            z = -h / d
            if b is None or z <= b:
                pieces.append((a, z, j1, j2))
                return z, pieces
        if b is None:
            return None, pieces
        pieces.append((a, b, j1, j2))
    raise AssertionError


def Jray(l1, l2):
    """12 int_0^T t^2 (min l1 + min l2) dt, exact; (None, None, pieces) if the ray is infinite."""
    T, pieces = ray(l1, l2)
    if T is None:
        return None, None, pieces
    tot = 0
    for a, b, j1, j2 in pieces:
        h = l1[j1][0] + l2[j2][0]; d = l1[j1][1] + l2[j2][1]
        tot += 4 * h * (b ** 3 - a ** 3) + 3 * d * (b ** 4 - a ** 4)
    return tot, T, pieces


# ------------------------------------------------------------------ chord integrals on a quadrant
def quad_moments(r1, r2, big):
    """rows (h, a, b): value h + a X + b Y on the quadrant X, Y >= 0.
    Returns (int W, int X W, int Y W, max X, max Y) for W = (min r1 + min r2)_+, exactly."""
    box = [(0 * big, 0 * big), (big, 0 * big), (big, big), (0 * big, big)]
    I0 = I1 = I2 = 0
    mx = my = 0
    for j1, (h1, a1, b1) in enumerate(r1):
        p1 = box
        for k, (h, a, b) in enumerate(r1):
            if k != j1 and p1:
                p1 = clip(p1, a - a1, b - b1, h - h1)
        if not p1:
            continue
        for j2, (h2, a2, b2) in enumerate(r2):
            p = p1
            for k, (h, a, b) in enumerate(r2):
                if k != j2 and p:
                    p = clip(p, a - a2, b - b2, h - h2)
            if p:
                p = clip(p, a1 + a2, b1 + b2, h1 + h2)
            if not p:
                continue
            h, a, b = h1 + h2, a1 + a2, b1 + b2
            I0 += integ2(p, lambda X, Y: h + a * X + b * Y)
            I1 += integ2(p, lambda X, Y: X * (h + a * X + b * Y))
            I2 += integ2(p, lambda X, Y: Y * (h + a * X + b * Y))
            mx = max(mx, max(q[0] for q in p)); my = max(my, max(q[1] for q in p))
    return I0, I1, I2, mx, my


# ------------------------------------------------------------------ exactly centred polytopes
def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def hull_facets(pts):
    """brute-force facets (triples) of a simplicial polytope in general position; None otherwise."""
    fac = []
    n = len(pts)
    used = set()
    for i, j, k in itertools.combinations(range(n), 3):
        nrm = cross(sub(pts[j], pts[i]), sub(pts[k], pts[i]))
        if nrm == (0, 0, 0):
            return None
        s = [dot(nrm, sub(pts[l], pts[i])) for l in range(n) if l not in (i, j, k)]
        if any(v == 0 for v in s):
            return None                      # four coplanar points: reject
        if all(v < 0 for v in s):
            fac.append((i, j, k, nrm))
        elif all(v > 0 for v in s):
            fac.append((i, k, j, tuple(-c for c in nrm)))
        else:
            continue
        used.update((i, j, k))
    if len(used) != n:
        return None                          # some point is not a vertex
    return fac


def centred_poles(pts):
    """exact centring: returns (poles q_j with P = {q_j.X <= 1}, centred vertices)."""
    pts = [tuple(F(c) for c in p) for p in pts]
    fac = hull_facets(pts)
    if fac is None:
        return None
    o = tuple(sum(p[i] for p in pts) / len(pts) for i in range(3))
    vol = F(0); mom = [F(0)] * 3
    for i, j, k, nrm in fac:
        a, b, c = sub(pts[i], o), sub(pts[j], o), sub(pts[k], o)
        v = dot(a, cross(b, c))              # 6 * signed volume, positive for outward orientation
        assert v > 0
        vol += v
        for t in range(3):
            mom[t] += v * (a[t] + b[t] + c[t]) / 4
    cen = tuple(o[t] + mom[t] / vol for t in range(3))
    V = [sub(p, cen) for p in pts]
    poles = []
    vol2 = F(0); mom2 = [F(0)] * 3
    for i, j, k, nrm in fac:
        off = dot(nrm, V[i])
        assert off > 0
        poles.append(tuple(c / off for c in nrm))
        v = dot(V[i], cross(V[j], V[k]))
        vol2 += v
        for t in range(3):
            mom2[t] += v * (V[i][t] + V[j][t] + V[k][t]) / 4
    assert mom2 == [0, 0, 0], 'not exactly centred'
    return poles, V


def random_body(rng, nv, box=7):
    while True:
        pts = [tuple(rng.randint(-box, box) for _ in range(3)) for _ in range(nv)]
        if len(set(pts)) < nv:
            continue
        r = centred_poles(pts)
        if r is not None:
            return r


def random_frame(rng, poles, lim=3):
    """integer frame (J, K, E), det != 0, with b_j = q_j.K != 0 for all poles."""
    while True:
        Jv, Kv, Ev = [tuple(rng.randint(-lim, lim) for _ in range(3)) for _ in range(3)]
        if dot(Jv, cross(Kv, Ev)) == 0:
            continue
        if any(dot(q, Kv) == 0 for q in poles):
            continue
        return Jv, Kv, Ev


# ------------------------------------------------------------------ section data
class Section:
    """exact section data of a centred body in a frame, sheared so that x <= 1 supports L at (1,0).
    lam_shift: add this to the support slope (must stay admissible; default 0 = the active slope)."""

    def __init__(self, poles, frame):
        Jv, Kv, Ev = frame
        self.rows = []
        for q in poles:
            u, b, c = dot(q, Jv), dot(q, Kv), dot(q, Ev)
            assert b != 0
            self.rows.append((1 if b > 0 else 2, 1 / abs(b), u / abs(b), c / abs(b)))
        self.I = {i: [r[1:] for r in self.rows if r[0] == i] for i in (1, 2)}
        assert self.I[1] and self.I[2]
        # axial moments (shear-invariant)
        self.M, self.Tp, pcs = Jray([(H, -d) for H, d, s in self.I[1]], [(H, -d) for H, d, s in self.I[2]])
        self.N, self.Tm, _ = Jray([(H, d) for H, d, s in self.I[1]], [(H, d) for H, d, s in self.I[2]])
        # support slope from the active selection on (1, 0)
        lam = 0
        for a, b, j1, j2 in pcs:
            lam += (self.I[1][j1][2] + self.I[2][j2][2]) * (b ** 4 - a ** 4)
        self.lam = lam / self.M
        self.I = {i: [(H, d, s - self.lam * d) for H, d, s in self.I[i]] for i in (1, 2)}
        # references and assignment in the sheared frame
        self.ref = {}
        self.tau = {}
        self.unique = True
        for i in (1, 2):
            Hs = [r[0] for r in self.I[i]]
            j = Hs.index(min(Hs))
            if Hs.count(min(Hs)) > 1:
                self.unique = False
            self.ref[i] = j
            sr = self.I[i][j][2]
            self.tau[i] = []
            for k, (H, d, s) in enumerate(self.I[i]):
                if k == j:
                    self.tau[i].append(0)
                else:
                    if s == sr:
                        self.unique = False
                    self.tau[i].append(1 if s > sr else -1)
        self.side = {}
        big = F(10 ** 15)
        for sg in (1, -1):
            JV, B, _ = Jray([(H, -sg * s) for H, d, s in self.I[1]], [(H, -sg * s) for H, d, s in self.I[2]])
            R = quad_moments([(H, -d, -sg * s) for H, d, s in self.I[1]],
                             [(H, -d, -sg * s) for H, d, s in self.I[2]], big)
            Lq = quad_moments([(H, d, -sg * s) for H, d, s in self.I[1]],
                              [(H, d, -sg * s) for H, d, s in self.I[2]], big)
            assert max(R[3], R[4], Lq[3], Lq[4]) < big / 10
            self.side[sg] = dict(JV=JV, B=B, IR=R[1], IL=Lq[1], Vz=R[2] + Lq[2], xmax=R[3], tmax=Lq[3],
                                 vol=R[0] + Lq[0])
        # exact centroid equations of the body in the section (independent check of the centring)
        self.cx = sum(self.side[s]['IR'] - self.side[s]['IL'] for s in (1, -1))
        self.cz = self.side[1]['Vz'] - self.side[-1]['Vz']

    def axis_lines(self, sg, mode='assign'):
        """lines (H, d) of the relaxed axis integral N_sigma: reference + rows assigned to sg."""
        out = {}
        for i in (1, 2):
            if mode == 'assign':
                out[i] = [(H, d) for k, (H, d, s) in enumerate(self.I[i]) if self.tau[i][k] in (0, sg)]
            elif mode == 'refonly':            # NEGATIVE CONTROL (invalid)
                out[i] = [(H, d) for k, (H, d, s) in enumerate(self.I[i]) if self.tau[i][k] == 0]
            else:
                out[i] = [(H, d) for (H, d, s) in self.I[i]]
        return out

    def Nsig(self, sg, mode='assign'):
        L = self.axis_lines(sg, mode)
        return Jray(L[1], L[2])[0]

    def trial_rows(self, sg, mode='mixed'):
        """rows (h, d, c): f = min h + d t - c l.  basic: c = H_j.  unassigned: c = H_i^*."""
        out = {}
        for i in (1, 2):
            Hs = self.I[i][self.ref[i]][0]
            rows = []
            for k, (H, d, s) in enumerate(self.I[i]):
                un = (self.tau[i][k] == -sg)
                if mode == 'basic':
                    un = False
                elif mode == 'ctl_all':        # NEGATIVE CONTROL (invalid): unassigned form for all
                    un = self.tau[i][k] != 0
                elif mode == 'ctl_swap':       # NEGATIVE CONTROL (invalid): wrong side
                    un = (self.tau[i][k] == sg)
                rows.append((H, d, Hs if un else H))
            out[i] = sorted(set(rows))
        return out


# ------------------------------------------------------------------ trials
def omega_poly(T0, r0, r1, T1, one):
    """Omega = {0 <= t <= T0, 0 <= l <= min(r0, r1 (1 - t/T1))}, r0 <= 1."""
    z = 0 * one
    big = 10 ** 6 * one
    P = [(z, z), (big, z), (big, big), (z, big)]
    P = clip(P, -one, z, T0)
    P = clip(P, z, -one, r0)
    P = clip(P, -r1 / T1, -one, r1)
    return P


def roof_edges(P):
    """upper edges of a counter-clockwise convex polygon that has full fibres from l = 0."""
    out = []
    for p, q in zip(P, P[1:] + P[:1]):
        if p[0] > q[0]:
            out.append((q, p))               # increasing t
    return out


def is_ccw(P):
    s = 0
    for p, q in zip(P, P[1:] + P[:1]):
        s += p[0] * q[1] - p[1] * q[0]
    return s > 0


def mass(P):
    return integ2(P, lambda t, l: 24 * t * l)


def boundary_term(P, rows):
    """int 24 t r(t) f(t, r(t)) dt along the roof, exact (Simpson on each envelope piece)."""
    tot = 0
    for (t0, l0), (t1, l1) in roof_edges(P):
        be = (l1 - l0) / (t1 - t0); al = l0 - be * t0
        lines = [(h - c * al, d - c * be) for h, d, c in rows]
        for a, b, j in env_pieces(lines, t0, t1):
            h, d = lines[j]
            g = lambda t: 24 * t * (al + be * t) * (h + d * t)
            tot += (b - a) / 6 * (g(a) + 4 * g((a + b) / 2) + g(b))
    return tot


def level_cells(P, rows):
    """cells where each row is minimal, sorted by the l-coefficient c (= -df/dl): fibre monotone."""
    cells = []
    for j, (h, d, c) in enumerate(rows):
        p = P
        for k, (h2, d2, c2) in enumerate(rows):
            if k != j and p:
                p = clip(p, d2 - d, c - c2, h2 - h)
        if p and mass(p) > 0:
            cells.append((c, j, p))
    cells.sort(key=lambda x: (x[0], x[1]))
    return [p for c, j, p in cells]


def band_cells(P, fracs, T1, r1, one):
    """cells {th_{k-1} rho <= l <= th_k rho} with rho(t) = r1 (1 - t/T1) >= roof: fibre monotone."""
    out = []
    z = 0 * one
    th = [z] + list(fracs) + [one]
    for a, b in zip(th, th[1:]):
        p = clip(P, a * r1 / T1, one, -a * r1)        # l >= a rho
        if p and b < one:
            p = clip(p, -b * r1 / T1, -one, b * r1)   # l <= b rho
        if p and mass(p) > 0:
            out.append(p)
    return out


def trial_L(P, rows, cells, num, sqrt, order=None):
    """(6.11) for f = min rows on Omega = P with the given ordered cells:
       L = (3 sqrt R / 2) int 24 t r f(t, r) dt + sum_cells w_c int_c (-df/dl) dmu.
    num converts an exact number to the working real type; sqrt is its square root.
    Returns (L, R, chk) where chk = total mass of the pieces (must equal R).
    order: optional permutation of the cells (to test non-monotone orders)."""
    if order is not None:
        cells = [cells[k] for k in order]
    masses = [mass(c) for c in cells]
    R = sum(masses)
    inter = 0
    cum = 0
    chk = 0
    for cell, m in zip(cells, masses):
        w = (sqrt(num(cum + m)) ** 3 - sqrt(num(cum)) ** 3) / num(m)
        cum += m
        g = 0
        for j, (h, d, c) in enumerate(rows):
            p = cell
            for k, (h2, d2, c2) in enumerate(rows):
                if k != j and p:
                    p = clip(p, d2 - d, c - c2, h2 - h)
            if p:
                mm = mass(p)
                g += c * mm
                chk += mm
        inter = inter + w * num(g)
    bd = boundary_term(P, rows)
    return 3 * sqrt(num(R)) / 2 * num(bd) + inter, R, chk


def rng(seed):
    return random.Random(seed)
