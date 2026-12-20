"""rv_trial.py -- referee's checks of the trial functional: (6.10), (6.11), Prop. 5.1-5.3 of PROOF.md.

T1  (6.10) evaluated from its definition (path integral on every fibre, Gauss-Legendre in t between
    all breakpoints) equals the tabulation form (6.11)                      [PROOF Prop. 5.1]
T2  cell/edge form  sum_c w_c int_c 24 t f + sum_E dw_E int_E 24 t l f dt  equals (6.11), and all
    dw_E > 0 for band cells                                                 [PROOF Prop. 5.3]
T3  ordering lemma: for random permutations of the level cells, Lambda(perm) <= L(sorted)
                                                                            [PROOF Prop. 5.2]
T4  monotonicity in f: adding a row (g = min(f, row) <= f) never raises L for a fibre-monotone
    order; for a NON-monotone order it can raise Lambda (the "Caution" after Prop. 5.2 is real)
T5  quadrature wording: a positive rule that is exact for affine integrands is a lower bound when
    it uses the VERTEX values of f (nodal coefficients of the interpolant); the same rule applied
    to f at the edge midpoints can OVERestimate the integral of a concave f (exact example).
T6  the path identity of Lemma 6.2 step 3 on random step paths (exact, polynomial psi)

Run:  <venv-python> -IB rv_trial.py SEED NCASES
"""
import os
import random
import sys
from fractions import Fraction as F

import mpmath as mp

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rv_geom as g  # noqa: E402

mp.mp.dps = 40
OK = True


def mpf(x):
    return mp.mpf(x.numerator) / x.denominator if isinstance(x, F) else mp.mpf(x)


def check(name, cond):
    global OK
    print(('PASS  ' if cond else 'FAIL  ') + name)
    sys.stdout.flush()
    if not cond:
        OK = False


def rand_rows(rs, n):
    rows = set()
    while len(rows) < n:
        h = F(rs.randint(50, 300), 100)
        d = F(rs.randint(-200, 80), 100)
        c = F(rs.randint(20, 300), 100)
        rows.add((h, d, c))
    return sorted(rows)


def rand_omega(rs):
    T0 = F(rs.randint(50, 250), 100)
    r0 = F(rs.randint(40, 100), 100)
    r1 = F(rs.randint(60, 160), 100)
    T1 = T0 * F(rs.randint(80, 200), 100)
    return g.omega_poly(T0, r0, r1, T1, F(1)), T1, max(r1, 2 * r0)


def fibre_interval(poly, t):
    lo = hi = None
    n = len(poly)
    for i in range(n):
        p, q = poly[i], poly[(i + 1) % n]
        if p[0] == q[0]:
            if p[0] == t:
                for v in (p[1], q[1]):
                    lo = v if lo is None else min(lo, v); hi = v if hi is None else max(hi, v)
            continue
        if min(p[0], q[0]) <= t <= max(p[0], q[0]):
            v = p[1] + (q[1] - p[1]) * (t - p[0]) / (q[0] - p[0])
            lo = v if lo is None else min(lo, v); hi = v if hi is None else max(hi, v)
    return lo, hi


def direct_610(P, rows, cells):
    """(6.10) from the definition; cells in fibre-monotone order."""
    masses = [g.mass(c) for c in cells]
    R = sum(masses)
    ys = []
    cum = F(0)
    for m in masses:
        ys.append(mp.mpf(2) / 3 * (mp.sqrt(mpf(cum + m)) ** 3 - mp.sqrt(mpf(cum)) ** 3)
                  / (mpf(m) * mp.sqrt(mpf(R))))
        cum += m
    cuts = set()
    for c in cells:
        for j, (h, d, cc) in enumerate(rows):
            p = c
            for k, (h2, d2, c2) in enumerate(rows):
                if k != j and p:
                    p = g.clip(p, d2 - d, cc - c2, h2 - h)
            cuts.update(v[0] for v in p)
    cuts = sorted(cuts)

    def fibre(t):
        t = F(mp.nstr(t, 30))                 # exact rational abscissa
        segs = []
        for k, c in enumerate(cells):
            lo, hi = fibre_interval(c, t)
            if lo is not None and hi > lo:
                segs.append((lo, hi, k))
        segs.sort()
        assert all(a[2] < b[2] for a, b in zip(segs, segs[1:])), 'order is not fibre monotone'
        assert all(a[1] == b[0] for a, b in zip(segs, segs[1:])) and (not segs or segs[0][0] == 0)
        tot = mp.mpf(0)
        for n, (lo, hi, k) in enumerate(segs):
            lines = [(h + d * t, -c) for h, d, c in rows]
            val = F(0)
            for a, b, j in g.env_pieces(lines, lo, hi):
                val += lines[j][0] * (b - a) + lines[j][1] * (b * b - a * a) / 2
            tot += ys[k] * mpf(val)
            ynext = ys[segs[n + 1][2]] if n + 1 < len(segs) else mp.mpf(1)
            fb = min(u + v * hi for u, v in lines)
            tot += mpf(hi * fb) * (ynext - ys[k])
        return 24 * mpf(t) * tot
    tot = mp.mpf(0)
    for a, b in zip(cuts, cuts[1:]):
        tot += mp.quad(fibre, [mpf(a), mpf(b)], method='gauss-legendre', maxdegree=4)
    return 3 * mp.sqrt(mpf(R)) / 2 * tot


def edge_integral(edge, rows):
    (t0, l0), (t1, l1) = edge
    be = (l1 - l0) / (t1 - t0); al = l0 - be * t0
    lines = [(h - c * al, d - c * be) for h, d, c in rows]
    tot = 0
    for a, b, j in g.env_pieces(lines, t0, t1):
        h, d = lines[j]
        f = lambda t: 24 * t * (al + be * t) * (h + d * t)
        tot += (b - a) / 6 * (f(a) + 4 * f((a + b) / 2) + f(b))
    return tot


def on_roof(edge, P):
    (t0, l0), (t1, l1) = edge
    for (a0, b0), (a1, b1) in g.roof_edges(P):
        if ((t0 - a0) * (b1 - b0) == (l0 - b0) * (a1 - a0)
                and (t1 - a0) * (b1 - b0) == (l1 - b0) * (a1 - a0)):
            return True
    return False


def cell_edge_form(P, rows, cells):
    masses = [g.mass(c) for c in cells]
    R = sum(masses)
    w = []
    cum = F(0)
    for m in masses:
        w.append((mp.sqrt(mpf(cum + m)) ** 3 - mp.sqrt(mpf(cum)) ** 3) / mpf(m))
        cum += m
    wtop = 3 * mp.sqrt(mpf(R)) / 2
    tot = mp.mpf(0)
    minjump = None
    for k, c in enumerate(cells):
        area = F(0)
        for j, (h, d, cc) in enumerate(rows):
            p = c
            for k2, (h2, d2, c2) in enumerate(rows):
                if k2 != j and p:
                    p = g.clip(p, d2 - d, cc - c2, h2 - h)
            if p:
                area += g.integ2(p, lambda t, l: 24 * t * (h + d * t - cc * l))
        tot += w[k] * mpf(area)
        for e in g.roof_edges(c):
            if on_roof(e, P):
                dw = wtop - w[k]
            else:
                dw = w[k + 1] - w[k]          # bands: the cell above is the next band
            minjump = dw if minjump is None else min(minjump, dw)
            tot += dw * mpf(edge_integral(e, rows))
    return tot, minjump


def main():
    seed, ncase = int(sys.argv[1]), int(sys.argv[2])
    print('cmd:', ' '.join(sys.argv))
    rs = random.Random(seed)
    e1 = e2 = mp.mpf(0)
    minjump = None
    ordgap = None
    mono_bad = 0; mono_n = 0
    non_mono_up = 0; non_mono_n = 0; biggest = mp.mpf(0)
    for it in range(ncase):
        rows = rand_rows(rs, rs.randint(2, 6))
        P, T1, r1 = rand_omega(rs)
        lev = g.level_cells(P, rows)
        fr = sorted({F(rs.randint(1, 19), 20) for _ in range(rs.randint(1, 4))})
        bands = g.band_cells(P, fr, T1, r1, F(1))
        for cells in (lev, bands):
            L, R, chk = g.trial_L(P, rows, cells, mpf, mp.sqrt)
            assert chk == R == g.mass(P)
            if it < max(4, ncase // 10):
                Ld = direct_610(P, rows, cells)
                e1 = max(e1, abs(L - Ld) / (1 + abs(L)))
        L, R, chk = g.trial_L(P, rows, bands, mpf, mp.sqrt)
        Lc, mj = cell_edge_form(P, rows, bands)
        e2 = max(e2, abs(L - Lc) / (1 + abs(L)))
        minjump = mj if minjump is None else min(minjump, mj)
        # T3 ordering lemma
        Ls = g.trial_L(P, rows, lev, mpf, mp.sqrt)[0]
        for _ in range(3):
            order = list(range(len(lev))); rs.shuffle(order)
            Lp = g.trial_L(P, rows, lev, mpf, mp.sqrt, order)[0]
            ordgap = Ls - Lp if ordgap is None else min(ordgap, Ls - Lp)
        # T4 monotonicity in f, on a FIXED partition (bands), monotone and reversed order
        extra = rand_rows(rs, 1)[0]
        rows2 = sorted(set(rows) | {extra})
        Lb = g.trial_L(P, rows, bands, mpf, mp.sqrt)[0]
        Lb2 = g.trial_L(P, rows2, bands, mpf, mp.sqrt)[0]
        mono_n += 1
        if Lb2 > Lb + mp.mpf(10) ** -30:
            mono_bad += 1
        if len(bands) > 1:
            rev = list(range(len(bands)))[::-1]
            La = g.trial_L(P, rows, bands, mpf, mp.sqrt, rev)[0]
            La2 = g.trial_L(P, rows2, bands, mpf, mp.sqrt, rev)[0]
            non_mono_n += 1
            if La2 > La + mp.mpf(10) ** -30:
                non_mono_up += 1
                biggest = max(biggest, La2 - La)
    check('T1 (6.10) by definition == (6.11); max rel. diff %s' % mp.nstr(e1, 3), e1 < mp.mpf(10) ** -25)
    check('T2 cell/edge form == (6.11); max rel. diff %s; min jump %s' % (mp.nstr(e2, 3), mp.nstr(minjump, 5)),
          e2 < mp.mpf(10) ** -30 and minjump > 0)
    check('T3 ordering lemma: min over permutations of L(sorted) - Lambda(perm) = %s' % mp.nstr(ordgap, 5),
          ordgap > -mp.mpf(10) ** -30)
    check('T4a monotone order: lowering f never raised L (%d cases)' % mono_n, mono_bad == 0)
    print('      (reversed band order, g = min(f, extra row): Lambda rose in %d of %d cases)'
          % (non_mono_up, non_mono_n))
    # T4b exact example: two bands in the WRONG order, g = f - eps * tent across the interior edge.
    # Cell/edge form is linear in f:  Lambda(g) - Lambda(f) = -eps [ sum_c w_c int_c 24 t phi
    #                                                            + dw_E int_E 24 t l phi dt ].
    T0, T1, r1, th = F(1), F(2), F(1), F(1, 2)
    P = g.omega_poly(T0, F(5), r1, T1, F(1))              # roof l = 1 - t/2 on [0, 1]
    bands = g.band_cells(P, [th], T1, r1, F(1))           # edge E: l = (1 - t/2)/2
    assert len(bands) == 2
    ms = [g.mass(c) for c in bands]
    R = sum(ms)

    def wts(order):
        cum = F(0); w = {}
        for k in order:
            w[k] = (mp.sqrt(mpf(cum + ms[k])) ** 3 - mp.sqrt(mpf(cum)) ** 3) / mpf(ms[k])
            cum += ms[k]
        return w
    res = {}
    for dl in (F(1, 10), F(1, 100), F(1, 1000)):
        # phi = max(0, 1 - |l - th rho(t)|/dl), rho = 1 - t/2 ; it vanishes on the roof and on l = 0
        lo = g.clip(g.clip(bands[0], th * r1 / T1, F(1), dl - th * r1), F(0), F(1), F(0))   # l >= th rho - dl
        hi = g.clip(bands[1], -th * r1 / T1, -F(1), dl + th * r1)                           # l <= th rho + dl
        a_lo = g.integ2(lo, lambda t, l: 24 * t * (1 + (l - th * r1 * (1 - t / T1)) / dl))
        a_hi = g.integ2(hi, lambda t, l: 24 * t * (1 - (l - th * r1 * (1 - t / T1)) / dl))
        eE = F(0)
        for e in g.roof_edges(bands[0]):
            if not on_roof(e, P):
                (t0, l0), (t1, l1) = e
                be = (l1 - l0) / (t1 - t0); al = l0 - be * t0
                f3 = lambda t: 24 * t * (al + be * t)
                eE += (t1 - t0) / 6 * (f3(t0) + 4 * f3((t0 + t1) / 2) + f3(t1))
        for name, order in (('monotone', [0, 1]), ('reversed', [1, 0])):
            w = wts(order)
            res[name, dl] = -(w[0] * mpf(a_lo) + w[1] * mpf(a_hi) + (w[1] - w[0]) * mpf(eE))
    for k in sorted(res, key=lambda x: (x[0], -x[1])):
        print('      d Lambda / d eps for g = f - eps*tent(width %s), %s order: %s' % (k[1], k[0], mp.nstr(res[k], 8)))
    check('T4b fibre-monotone order: a pointwise lower bound lowers L (all widths)',
          all(v < 0 for k, v in res.items() if k[0] == 'monotone'))
    check('T4b NON-monotone order: a pointwise lower bound g <= f RAISES Lambda (thin tents) '
          '-- the caution after Prop. 5.2 is needed',
          res['reversed', F(1, 100)] > 0 and res['reversed', F(1, 1000)] > 0)

    # T5 exact example: triangle, weight 24 t, concave f = min(0, a)
    T = [(F(0), F(0)), (F(2), F(0)), (F(0), F(1))]
    a = lambda t, l: 1 - t - 2 * l            # a = +1 at (0,0); -1 at (2,0) and (0,1)
    f = lambda t, l: min(F(0), a(t, l))
    neg = g.clip(T, F(1), F(2), F(-1))        # region a <= 0
    exact = g.integ2(neg, lambda t, l: 24 * t * a(t, l))
    area = F(1)
    mids = [((T[i][0] + T[j][0]) / 2, (T[i][1] + T[j][1]) / 2, i, j) for i, j in ((0, 1), (1, 2), (0, 2))]
    q_mid = sum(area / 3 * 24 * m[0] * f(m[0], m[1]) for m in mids)                     # f at midpoints
    q_ver = sum(area / 3 * 24 * m[0] * (f(*T[m[2]]) + f(*T[m[3]])) / 2 for m in mids)   # nodal (vertex) form
    print('      exact int 24 t f = %s ; vertex-nodal rule = %s ; midpoint-evaluated rule = %s'
          % (exact, q_ver, q_mid))
    check('T5 vertex-nodal rule <= exact integral < midpoint-evaluated rule', q_ver <= exact < q_mid)
    # Simpson analogue in one variable: tent function on [0, 1], weight 1
    simpson_mid = F(1, 6) * (0 + 4 * 1 + 0)   # f(1/2) = 1 used at the midpoint
    simpson_nodal = F(1, 6) * (0 + 4 * 0 + 0)  # midpoint value of the interpolant of the endpoints
    check('T5 Simpson with f at the midpoint overestimates a concave tent: %s > 1/2 >= %s'
          % (simpson_mid, simpson_nodal), simpson_mid > F(1, 2) >= simpson_nodal)

    # T6 path identity: int_Gamma l Phi(y) d(l y) = r^2 Phi(1)/2 + int_0^r w int_{y(w)}^1 (Phi - y Phi') dv dw
    bad = 0
    for _ in range(300):
        n = rs.randint(1, 5)
        b = sorted({F(rs.randint(1, 99), 100) for _ in range(n)})        # jump positions, last = r
        r = b[-1]
        ys = sorted({F(rs.randint(1, 99), 100) for _ in range(len(b))})
        if len(ys) < len(b):
            continue
        ys = ys + [F(1)]
        phi = [F(rs.randint(-30, 30), 10) for _ in range(rs.randint(1, 4))]

        def pv(p, x):
            return sum(c * x ** i for i, c in enumerate(p))

        def pint(p, x0, x1):
            return sum(c * (x1 ** (i + 1) - x0 ** (i + 1)) / (i + 1) for i, c in enumerate(p))
        hpoly = [c * (1 - i) for i, c in enumerate(phi)]                   # Phi - y Phi'
        lhs = F(0); rhs = r * r * pv(phi, F(1)) / 2
        a_prev = F(0)
        for k, bk in enumerate(b):
            lhs += ys[k] * pv(phi, ys[k]) * (bk * bk - a_prev * a_prev) / 2     # horizontal: l y Phi(y) dl
            lhs += bk * bk * pint(phi, ys[k], ys[k + 1])                        # vertical:   l^2 Phi(y) dy
            rhs += (bk * bk - a_prev * a_prev) / 2 * pint(hpoly, ys[k], F(1))
            a_prev = bk
        if lhs != rhs:
            bad += 1
    check('T6 path identity (Lemma 6.2 step 3), exact, 300 random step paths', bad == 0)
    print('ALL PASS' if OK else 'SOME FAIL')
    print('rc=%d' % (0 if OK else 1))


if __name__ == '__main__':
    main()
