"""quad48s: checks for claim 3 of S48l (the lattice/edge transport quadrature is a lower bound).

Our code only; stdlib + numpy (numpy only because ../lf48/w48.py, OUR re-typing of the archive's
a44weights, uses it).  Nothing from the archive is read or executed here.

Q1  triangle nodal rule  |det| (t1+t2+t3+t_i)  is the exact integral of 24 t g for affine g
    (exact Fractions; the reference integral is computed independently by Green's theorem)
Q2  edge rule  dt (4 t_i l_i + 2 (t1+t2)(l1+l2))  is the exact integral of 24 t l g dt
Q3  axis rule  (b-a)(2 t_i^2 + (a+b)^2)  is the exact integral of 12 t^2 g
Q4  concave integrand f = min of affine rows: the vertex-nodal rule on a lattice subdivision is
    <= the exact integral of 24 t f (random rational cases, exact by polygon clipping)
Q5  implementation: for sample plans of the first calculation, the node weights of OUR w48.nodes
    satisfy, exactly and for g in {1, t, l} and both rounding ends,
       sum_v kappa_v g(v) = sum_c w_c T_c(g) + sum_c (w_c Bot_c(g) - w_c' Top_c(g)) + roof Roof(g)
    i.e. they are the cell/edge form of Prop. 5.3 (thm61) with w lower/upper on the right sides;
    every jump is positive (asserted inside w48.nodes).
Q6  the stored axial table of w48.axial reproduces int 12 t^2 g to within rounding (g = 1, t).
Negative controls (each must FAIL):
  N1 triangle weight (sum t + 2 t_i);  N2 midpoint-evaluated rule on the thm61 example
  (triangle (0,0),(2,0),(0,1), f = min(0, 1 - t - 2l): exact -17/2, vertex rule -12, midpoint -8);
  N3 Q5 identity with the roof term omitted;  N4 Q5 identity with the jump taken as
  w_above,lo - w_below,lo (the wrong end) on the hi side.

usage: quad48s.py [--quick]
"""
import sys, os, random
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))

# ------------------------------------------------------------------ exact polynomial helpers
# polynomial in (t, l): dict {(p, q): coeff}


def pmul(a, b):
    out = {}
    for (p, q), c in a.items():
        for (r, s), d in b.items():
            out[p + r, q + s] = out.get((p + r, q + s), 0) + c * d
    return out


def affine(c0, ct, cl):
    return {(0, 0): F(c0), (1, 0): F(ct), (0, 1): F(cl)}


def upoly_pow_lin(a0, a1, k):
    """(a0 + a1 s)^k as list of coefficients in s"""
    out = [F(1)]
    for _ in range(k):
        nxt = [F(0)] * (len(out) + 1)
        for i, c in enumerate(out):
            nxt[i] += c * a0
            nxt[i + 1] += c * a1
        out = nxt
    return out


def umul(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, c in enumerate(a):
        for j, d in enumerate(b):
            out[i + j] += c * d
    return out


def uint01(a):
    return sum(c / (i + 1) for i, c in enumerate(a))


def area_integral(poly, P):
    """exact int_P poly dA over a counterclockwise polygon P (list of (t, l)) by Green:
    int t^p l^q dA = oint t^(p+1) l^q /(p+1) dl"""
    total = F(0)
    n = len(P)
    for k in range(n):
        (t0, l0), (t1, l1) = P[k], P[(k + 1) % n]
        dl = l1 - l0
        if dl == 0:
            continue
        for (p, q), c in poly.items():
            s = umul(upoly_pow_lin(t0, t1 - t0, p + 1), upoly_pow_lin(l0, dl, q))
            total += c * uint01(s) * dl / (p + 1)
    return total


def edge_integral(poly, p0, p1):
    """exact int poly dt along the segment p0 -> p1 (t increasing)"""
    (t0, l0), (t1, l1) = p0, p1
    total = F(0)
    for (p, q), c in poly.items():
        s = umul(upoly_pow_lin(t0, t1 - t0, p), upoly_pow_lin(l0, l1 - l0, q))
        total += c * uint01(s) * (t1 - t0)
    return total


def ev(poly, t, l):
    return sum(c * t ** p * l ** q for (p, q), c in poly.items())


def ccw(P):
    a = sum(P[k][0] * P[(k + 1) % len(P)][1] - P[(k + 1) % len(P)][0] * P[k][1] for k in range(len(P)))
    return P if a > 0 else P[::-1]


def det3(a, b, c):
    return abs((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]))


T24 = {(1, 0): F(24)}
TL24 = {(1, 1): F(24)}
T12 = {(2, 0): F(12)}


def tri_rule(tri, g, wrong=False):
    d = det3(*tri)
    st = sum(p[0] for p in tri)
    return sum(d * (st + (2 if wrong else 1) * p[0]) * ev(g, *p) for p in tri)


def edge_rule(p0, p1, g):
    dt = p1[0] - p0[0]
    s = 2 * (p0[0] + p1[0]) * (p0[1] + p1[1])
    return sum(dt * (4 * p[0] * p[1] + s) * ev(g, *p) for p in (p0, p1))


def axis_rule(a, b, g):
    return sum((b - a) * (2 * x * x + (a + b) ** 2) * ev(g, x, 0) for x in (a, b))


def rq(rng, lo, hi, den=97):
    return F(rng.randint(lo * den, hi * den), den)


def clip(P, c0, ct, cl):
    """keep c0 + ct t + cl l >= 0"""
    out = []
    n = len(P)
    for k in range(n):
        a, b = P[k], P[(k + 1) % n]
        va = c0 + ct * a[0] + cl * a[1]
        vb = c0 + ct * b[0] + cl * b[1]
        if va >= 0:
            out.append(a)
        if va * vb < 0:
            s = va / (va - vb)
            out.append((a[0] + s * (b[0] - a[0]), a[1] + s * (b[1] - a[1])))
    return out


def exact_min_integral(P, rows, weight):
    """int_P weight * min_j row_j exactly: split P into the regions where row j is minimal"""
    total = F(0)
    for j, (h, d, c) in enumerate(rows):
        Q = P
        for k, (h2, d2, c2) in enumerate(rows):
            if k != j and len(Q) >= 3:
                Q = clip(Q, h2 - h, d2 - d, c2 - c)   # row_k - row_j >= 0
        if len(Q) >= 3:
            total += area_integral(pmul(weight, affine(h, d, c)), ccw(Q))
    return total


def lattice(tri, n):
    a, b, c = tri

    def node(i, j):
        return tuple((x * (n - i - j) + y * i + z * j) / n for x, y, z in zip(a, b, c))
    for i in range(n):
        for j in range(n - i):
            yield (node(i, j), node(i + 1, j), node(i, j + 1))
            if i + j + 2 <= n:
                yield (node(i + 1, j), node(i, j + 1), node(i + 1, j + 1))


def main():
    quick = '--quick' in sys.argv
    rng = random.Random(4848)
    tally = {'check_pass': 0, 'check_fail': 0, 'control_fail': 0, 'control_pass': 0}

    def rep(name, passed, info='', control=False):
        if control:
            tally['control_pass' if passed else 'control_fail'] += 1
            word = 'PASS (CONTROL DID NOT FAIL!)' if passed else 'FAIL (as required)'
        else:
            tally['check_pass' if passed else 'check_fail'] += 1
            word = 'PASS' if passed else 'FAIL'
        print(f'{name}: {word} {info}', flush=True)

    # Q1-Q3 exactness on random rational data
    N = 200 if quick else 2000
    q1 = q2 = q3 = n1 = 0
    for _ in range(N):
        tri = [(rq(rng, 0, 3), rq(rng, 0, 1)) for _ in range(3)]
        g = affine(rq(rng, -5, 5), rq(rng, -5, 5), rq(rng, -5, 5))
        P = ccw(tri)
        exact = area_integral(pmul(T24, g), P)
        q1 += tri_rule(tri, g) == exact
        n1 += tri_rule(tri, g, wrong=True) == exact and det3(*tri) != 0 and exact != 0
        p0, p1 = sorted([(rq(rng, 0, 3), rq(rng, 0, 1)) for _ in range(2)])
        if p0[0] == p1[0]:
            p1 = (p1[0] + 1, p1[1])
        q2 += edge_rule(p0, p1, g) == edge_integral(pmul(TL24, g), p0, p1)
        a, b = sorted([rq(rng, 0, 3), rq(rng, 0, 3)])
        if a == b:
            b += 1
        q3 += axis_rule(a, b, g) == edge_integral(pmul(T12, g), (a, F(0)), (b, F(0)))
    rep('Q1 triangle rule exact (affine g)', q1 == N, f'{q1}/{N}')
    rep('Q2 edge rule exact (affine g)', q2 == N, f'{q2}/{N}')
    rep('Q3 axis rule exact (affine g)', q3 == N, f'{q3}/{N}')
    # Q4 concave lower bound
    M = 60 if quick else 400
    q4 = 0
    worst = None
    for _ in range(M):
        tri = [(rq(rng, 0, 3), rq(rng, 0, 1)) for _ in range(3)]
        if det3(*tri) == 0:
            tri[0] = (tri[0][0] + 1, tri[0][1])
        rows = [(rq(rng, -2, 2), rq(rng, -3, 3), rq(rng, -3, 3)) for _ in range(rng.randint(2, 4))]
        f = lambda t, l: min(h + d * t + c * l for h, d, c in rows)
        n = rng.randint(1, 4)
        rule = sum(det3(*s) * (sum(p[0] for p in s) + p[0]) * f(*p) for s in lattice(tri, n) for p in s)
        exact = exact_min_integral(ccw(tri), rows, T24)
        q4 += rule <= exact
        worst = (exact - rule) if worst is None else min(worst, exact - rule)
    rep('Q4 vertex rule <= exact for concave f', q4 == M, f'{q4}/{M}, min(exact - rule) = {float(worst):.3e}')
    # negative controls N1, N2
    rep('N1 wrong triangle weight (sum t + 2 t_i) exact', n1 == N, f'{n1}/{N} exact', control=True)
    tri = [(F(0), F(0)), (F(2), F(0)), (F(0), F(1))]
    rows = [(F(0), F(0), F(0)), (F(1), F(-1), F(-2))]
    exact = exact_min_integral(ccw(tri), rows, T24)
    f = lambda t, l: min(F(0), 1 - t - 2 * l)
    vertex = sum(det3(*tri) * (sum(p[0] for p in tri) + p[0]) * f(*p) for p in tri)
    mids = [((tri[i][0] + tri[(i + 1) % 3][0]) / 2, (tri[i][1] + tri[(i + 1) % 3][1]) / 2) for i in range(3)]
    # edge-midpoint rule for 24 t f: (area/3) * sum over midpoints of 24 t f; exact for affine f
    # (24 t f quadratic), but evaluated at midpoints it is not a lower bound for concave f
    area = F(det3(*tri), 2)
    mid = sum(area / 3 * 24 * m[0] * f(*m) for m in mids)
    print(f'   thm61 example: exact {exact}, vertex rule {vertex}, midpoint rule {mid}')
    rep('Q4b thm61 example: vertex rule <= exact', vertex <= exact and exact == F(-17, 2) and vertex == -12)
    rep('N2 midpoint-evaluated rule <= exact', mid <= exact, f'midpoint {mid} vs exact {exact}', control=True)

    # Q5/Q6 implementation identity on OUR w48 (first calculation)
    sys.path.insert(0, os.path.join(HERE, '..', 'lf48'))
    import w48
    plans = [('a44', F(14), 0, (160, 810, 490, 13, 1007, 1009), F('2.32'), 6),
             ('a44', F(14), 1, (160, 810, 490, 13, 1007, 1009), F('2.32'), 6),
             ('wall', F(0), 1, (160, 710, 495, 13, F('2.03')), F('2.32'), 4),
             ('a49', F(0), 1, (160, 720, 490, 13, 1165, 1009, F('2.03')), F('2.32'), 5)]
    if quick:
        plans = plans[:1]
    for kind, v, sign, tags, cut, n in plans:
        cells, bd, R, end = w48.plan(v, sign, tags, cut, kind)
        keys = w48._ranks(v, sign, tags, cut, cells, kind)
        both = [w48._weights(R, cells, keys, j) for j in [1, 2]]
        info = {}
        pts, end2 = w48.nodes(v, sign, tags, cut, n, info=info, kind=kind)
        good = True
        bad3 = bad4 = True
        for arm in range(2):
            wts = both[arm]
            roof = wts[-1]
            for g in (affine(1, 0, 0), affine(0, 1, 0), affine(0, 0, 1)):
                lhs = [sum(val[e] * ev(g, *node) for node, val in pts[arm].items()) for e in (0, 1)]
                rhs = [F(0), F(0)]
                rhs_noroof = [F(0), F(0)]
                rhs_wrong_hi = F(0)
                for i, (Pc, mass) in enumerate(cells):
                    pts_c = [(F(x, z), F(y, z)) for x, y, z in Pc]
                    lo, hi = wts[i]
                    Tc = area_integral(pmul(T24, g), ccw(pts_c))
                    Bot = Top = F(0)
                    for k in range(len(pts_c)):
                        a, b = pts_c[k], pts_c[(k + 1) % len(pts_c)]
                        if a[0] == b[0] or a[1] == b[1] == 0:
                            continue
                        if a[0] < b[0]:
                            Bot += edge_integral(pmul(TL24, g), a, b)
                        else:
                            Top += edge_integral(pmul(TL24, g), b, a)
                    rhs[0] += lo * Tc + lo * Bot - hi * Top
                    rhs[1] += hi * Tc + hi * Bot - lo * Top
                    rhs_wrong_hi += hi * Tc + hi * Bot - hi * Top
                Roof = sum(edge_integral(pmul(TL24, g), (x, y), (t, e)) for x, y, t, e in bd)
                rhs_noroof = list(rhs)
                rhs[0] += roof[0] * Roof
                rhs[1] += roof[1] * Roof
                rhs_wrong_hi += roof[1] * Roof
                good &= lhs == rhs
                bad3 &= lhs == rhs_noroof
                bad4 &= lhs[1] == rhs_wrong_hi
        rep(f'Q5 w48 cell/edge identity {kind} sign {sign} n {n}', good,
            f"cells {info['cells']} nodes {info['nodes']} min jump {float(info['minjump']):.4g}")
        rep(f'N3 identity without roof term {kind} sign {sign}', bad3, control=True)
        rep(f'N4 identity with wrong jump end {kind} sign {sign}', bad4, control=True)
        ax = w48.axial(end, 80)
        S = w48.S
        for g, name in ((affine(1, 0, 0), '1'), (affine(0, 1, 0), 't')):
            ex = edge_integral(pmul(T12, g), (F(0), F(0)), (end, F(0)))
            # columns: w0 = floor(w S), w1 = floor(w x S), w2 = ceil(w x S): use w0 (g=1) and w1/w2 (g=t)
            if name == '1':
                val_lo, val_hi = F(int(ax[:, 0].sum()), S), F(int(ax[:, 0].sum()) + len(ax), S)
            else:
                val_lo, val_hi = F(int(ax[:, 1].sum()), S), F(int(ax[:, 2].sum()), S)
            rep(f'Q6 axial table {kind} sign {sign} g={name}', val_lo <= ex <= val_hi,
                f'[{float(val_lo):.10f}, {float(val_hi):.10f}] contains {float(ex):.10f}')
    good = tally['check_fail'] == 0 and tally['control_pass'] == 0
    print(f"SUMMARY: checks {tally['check_pass']} pass / {tally['check_fail']} fail; "
          f"controls {tally['control_fail']} fail as required / {tally['control_pass']} did not fail")
    print('ALL OK' if good else 'NOT OK')
    sys.exit(0 if good else 1)


if __name__ == '__main__':
    main()
