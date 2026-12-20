"""bertab: independent exact check of what the pole-4/5/6 tables (R7) must MEAN between grid nodes.

The node test replayed by ../lf66/ber66.py (a24) and ../lf66b/ber26.py (a26) uses, at every grid
node (b, x, y) [b = cot theta_2, x = -cot theta_4, y = -cot theta_5], the table values
  h  (pole-4 radial lower bound), l (pole-5 radial lower bound), o, p (offsets).
These values are rebuilt by ber66.node_tables (re-typed archive rule).  For the rows to be valid for
EVERY body in a grid box, the multilinear interpolants I[.] over the box must satisfy (README S66l):
  (F1)  I[h] * Abar          <= 2 P(b) (1 + x^2)                 => I[h] <= H4 = 2P(1+x^2)/A
  (F2)  I[l] * Abar * u      <= 2 P(b) (1 + x^2)(1 + y^2)        => I[l] <= H5 = H4 (1+y^2)/u
  (F3)  I[o] * Abar          <= I[h]                            => I[o] <= H4/Sigma4,  Sigma4 = A
  (F4)  I[p] * (Abar + u)    <= I[l]                            => I[p] <= H5/Sigma5,  Sigma5 = A + u
with A = 1 - b x + sqrt(1+b^2) sqrt(1+x^2), u = 1 + x y, P the piecewise-affine scale, and Abar the
bilinear interpolant of the rounded-up node values of A (A is separately convex, so A <= Abar).
This script checks F1-F4 on every box with OUR OWN exact tensor-Bernstein test (Fractions), with
bisection if a coefficient is negative, independently of the archive's loss rule.  It also checks
A_up >= A at the nodes, positivity of h, l, o, p, and that the stored offset columns of every band
file equal the rebuilt o, p.

usage: python3 -IB bertab.py ZIP RANGE DIR66 DIRGEO [--control h|o]
  RANGE a24: DIRGEO = ../lfread (proto66), tables tmp/a24z<s>.npz
  RANGE a26: DIRGEO = ../lf66b (geo26),   tables tmp/a25z<s>.npz
  --control h : every h and l raised by 0.2% (must FAIL somewhere);  --control o : o, p raised by 2%.
"""
import sys, io, zipfile, time
from fractions import Fraction as F
from math import comb, isqrt
import numpy as np

# ---------- tiny exact polynomial algebra in 3 variables on [0,1]^3 ----------

def pmul(p, q):
    r = {}
    for a, u in p.items():
        for b, v in q.items():
            k = (a[0] + b[0], a[1] + b[1], a[2] + b[2])
            r[k] = r.get(k, 0) + u * v
    return r


def padd(p, q, c=1):
    r = dict(p)
    for k, v in q.items():
        r[k] = r.get(k, 0) + c * v
    return r


def lin(c0, c1, var):
    """c0 + (c1 - c0) * t_var"""
    e = [0, 0, 0]; e[var] = 1
    return {(0, 0, 0): F(c0), tuple(e): F(c1) - F(c0)}


def multilin(vals, vars_):
    """multilinear interpolant on [0,1]^d; vals indexed by corner bits in the order of vars_"""
    if not vars_:
        return {(0, 0, 0): F(vals)}
    v = vars_[0]
    p0 = multilin(vals[0], vars_[1:]); p1 = multilin(vals[1], vars_[1:])
    e = [0, 0, 0]; e[v] = 1; t = {tuple(e): F(1)}; one = {(0, 0, 0): F(1)}
    return padd(pmul(p0, padd(one, t, -1)), pmul(p1, t))


def degs(p):
    return [max(k[i] for k in p) for i in range(3)]


def bernstein_min(p, elev=(0, 0, 0)):
    d0 = degs(p)
    n = [max(a, b) for a, b in zip(d0, elev)]
    # convert per variable: coefficient array a[i,j,k] -> b
    a = np.zeros([d + 1 for d in n], dtype=object); a[...] = F(0)
    for k, v in p.items():
        a[k] += v
    # (the conversion below works for any target degree n >= the actual degree: degree elevation)
    for ax in range(3):
        d = n[ax]
        if d == 0:
            continue
        b = np.zeros_like(a); b[...] = F(0)
        for kk in range(d + 1):
            for i in range(kk + 1):
                w = F(comb(kk, i), comb(d, i))
                idx_b = [slice(None)] * 3; idx_b[ax] = kk
                idx_a = [slice(None)] * 3; idx_a[ax] = i
                b[tuple(idx_b)] = b[tuple(idx_b)] + w * a[tuple(idx_a)]
        a = b
    return min(a.flat)


def corners_min(p):
    n = degs(p); m = None
    for c in np.ndindex(2, 2, 2):
        v = sum(val * (c[0] ** k[0]) * (c[1] ** k[1]) * (c[2] ** k[2]) for k, val in p.items())
        m = v if m is None else min(m, v)
    return m


def sub(p, ax, a0, a1):
    """substitute t_ax -> a0 + (a1 - a0) t_ax"""
    r = {}
    for k, v in p.items():
        e = k[ax]
        for i in range(e + 1):
            kk = list(k); kk[ax] = i
            c = comb(e, i) * a0 ** (e - i) * (a1 - a0) ** i
            r[tuple(kk)] = r.get(tuple(kk), 0) + v * c
    return r


def nonneg(p, elev, depth=0, maxdepth=9):
    """True if p >= 0 on [0,1]^3 (Bernstein, bisect), False if a corner is < 0 or depth exhausted."""
    if bernstein_min(p, elev) >= 0:
        return True, depth
    if corners_min(p) < 0 or depth >= maxdepth:
        return False, depth
    n = degs(p); axes = [i for i in range(3) if n[i] > 0]; ax = axes[depth % len(axes)]
    best = depth
    for a0, a1 in ((F(0), F(1, 2)), (F(1, 2), F(1))):
        ok, d = nonneg(sub(p, ax, a0, a1), elev, depth + 1, maxdepth)
        if not ok:
            return False, d
        best = max(best, d)
    return True, best


# ---------- the check ----------

def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    ctl = sys.argv[sys.argv.index('--control') + 1] if '--control' in sys.argv else None
    zp, rng, d66, dgeo = args[:4]
    sys.path.insert(0, d66); sys.path.insert(0, dgeo)
    import ber66
    P = __import__('proto66' if rng == 'a24' else 'geo26')
    tab = 'tmp/a24z{}.npz' if rng == 'a24' else 'tmp/a25z{}.npz'
    t0 = time.time()
    h, l, o, p = [np.array(a) for a in ber66.node_tables(P)]   # shapes (B, X, Y); h, o constant in y
    B, X, Y = P.B, P.X, P.Y
    print(rng, 'grid', len(B), len(X), len(Y), 'node tables', round(time.time() - t0, 1), 's', flush=True)
    # stored offsets of every band equal the rebuilt ones
    with zipfile.ZipFile(zp) as zf:
        for s in P.S[:-1]:
            with zf.open(tab.format(s)) as fh:
                z = np.load(io.BytesIO(fh.read()), allow_pickle=False)['z']
            assert np.array_equal(z[..., 0].astype(object), o) and np.array_equal(z[..., 1].astype(object), p), s
    print('stored offset columns (o, p) of all', len(P.S) - 1, 'band files equal the rebuilt tables')
    assert all(v > 0 for a in (h, l, o, p) for v in a.flat)
    if ctl == 'h':
        h = h * 1002 // 1000; l = l * 1002 // 1000
    if ctl == 'o':
        o = o * 102 // 100; p = p * 102 // 100
    G = 10 ** 6
    # true values (Fractions)
    bt = [F(b, 1000) for b in B]; xt = [F(x, 1000) for x in X]; yt = [F(y, 1000) for y in Y]
    Pt = [F(P.scale(b), G) for b in B]
    Aup = {}
    for i, b in enumerate(B):
        for j, x in enumerate(X):
            n = G * (G + b * b) * (G + x * x)
            r = isqrt(n) + 1
            assert r * r > n                                  # rounded up
            Aup[i, j] = F((G - b * x) * 1000 + r, 10 ** 9)   # >= 1 - bx + g sqrt(1+x^2)
    H = lambda v: F(int(v), 10 ** 12)
    O = lambda v: F(int(v), 10 ** 6)
    fails = {k: [] for k in ('F1', 'F2', 'F3', 'F4')}
    # Bernstein degrees used (degree elevation where the archive's own form has higher degree)
    EL = {'F1': (2, 2, 0), 'F3': (2, 2, 0), 'F2': (2, 3, 3), 'F4': (2, 2, 2)}
    stats = {k: [0, 0, None] for k in fails}      # boxes, bisected, min Bernstein coefficient (unsplit)
    for i in range(len(B) - 1):
        Pp = lin(Pt[i], Pt[i + 1], 0)
        for j in range(len(X) - 1):
            x0, x1 = xt[j], xt[j + 1]
            xp = lin(x0, x1, 1)
            onex2 = padd({(0, 0, 0): F(1)}, pmul(xp, xp))
            Ab = multilin([[Aup[i, j], Aup[i, j + 1]], [Aup[i + 1, j], Aup[i + 1, j + 1]]], [0, 1])
            Ih = multilin([[H(h[i, j, 0]), H(h[i, j + 1, 0])], [H(h[i + 1, j, 0]), H(h[i + 1, j + 1, 0])]], [0, 1])
            Io = multilin([[O(o[i, j, 0]), O(o[i, j + 1, 0])], [O(o[i + 1, j, 0]), O(o[i + 1, j + 1, 0])]], [0, 1])
            two_P_x = pmul({(0, 0, 0): F(2)}, pmul(Pp, onex2))
            for name, poly in (('F1', padd(two_P_x, pmul(Ih, Ab), -1)), ('F3', padd(Ih, pmul(Io, Ab), -1))):
                st = stats[name]; st[0] += 1
                m = bernstein_min(poly, EL[name])
                st[2] = m if st[2] is None else min(st[2], m)
                if m < 0:
                    st[1] += 1
                    ok, _ = nonneg(poly, EL[name])
                    if not ok:
                        fails[name].append((B[i], X[j]))
            for k in range(len(Y) - 1):
                yp = lin(yt[k], yt[k + 1], 2)
                oney2 = padd({(0, 0, 0): F(1)}, pmul(yp, yp))
                u = padd({(0, 0, 0): F(1)}, pmul(xp, yp))
                c8 = lambda T, f: multilin([[[f(T[i + a, j + bb, k + c]) for c in (0, 1)] for bb in (0, 1)] for a in (0, 1)], [0, 1, 2])
                Il = c8(l, H); Ip = c8(p, O)
                f2 = padd(pmul(two_P_x, oney2), pmul(pmul(Il, Ab), u), -1)
                f4 = padd(Il, pmul(Ip, padd(Ab, u)), -1)
                for name, poly in (('F2', f2), ('F4', f4)):
                    st = stats[name]; st[0] += 1
                    m = bernstein_min(poly, EL[name])
                    st[2] = m if st[2] is None else min(st[2], m)
                    if m < 0:
                        st[1] += 1
                        ok, _ = nonneg(poly, EL[name])
                        if not ok:
                            fails[name].append((B[i], X[j], Y[k]))
        print('b-interval', B[i], B[i + 1], 'done', round(time.time() - t0, 1), 's',
              {k: len(v) for k, v in fails.items()}, flush=True)
    for k in ('F1', 'F2', 'F3', 'F4'):
        n, nb, m = stats[k]
        print(f'{k}: boxes {n}, needed bisection {nb}, failed {len(fails[k])}, '
              f'least unsplit Bernstein coefficient {float(m):.4e}', fails[k][:3])
    bad = sum(len(v) for v in fails.values())
    print('PASS' if not bad else 'FAIL', 'control=' + str(ctl))
    sys.exit(0 if not bad else 1)


if __name__ == '__main__':
    main()
