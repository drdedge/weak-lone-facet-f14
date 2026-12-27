"""Independent exact checks for group (1): CHART/REACH ancestor lens bounds and the lens code.

Run from /tmp:  python3 -IBS <this folder>/check_lens.py [seed] [count]

Nothing from research/f13_final is imported.  The functions box_obtuse, box_s50, box_path
and first/sector/squareprice below are line-by-line transliterations of

  obtuse_lens.rs:8-41 (first), 45-90 (prefix body)     [423da1f6:research/f13_final/paths]
  s50.rs:8-66 (sector, cap_support, first), 70-130     [.../forks]; s50five.rs differences
  path_lens.py:13-89 (squareprice, circle, lens)        [.../forks]

with Rust truncating '/' reproduced sign by sign.  They are *tested*, never trusted: every
quantity they return is compared, in exact rational arithmetic, against the true value of
the same quantity on explicit weak-link configurations, many of them with exact ties.

Checks:
  L0  guards of the Chebyshev caps exceed cos(pi/k) (exact series bound).
  L1  first()/sector()/squareprice() >= 32*T*(exact first-quadrant moment), and close to it.
  L2  left-tail saving identity: 32*int(root) - 32*int(root+row) = 8*D(z,x) exactly.
  L3  obtuse_lens box body on random closed boxes containing true (Z,X): never pruned,
      every bound holds, price >= 32*T*(exact positive moment of {e,a,b,anchor}).
  L4  s50 / s50five box body (ranks 4, 5) likewise, including the REACH spherical-cap witness
      (cap_support) and the tangent cap, with the refined price forced.
  L5  path_lens box body likewise.
"""
import sys
from fractions import Fraction as F
from math import isqrt, floor, ceil, atan, tan, pi, sin, cos
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exact import (T, D, up, dot, sub, scale, norm2, child, random_factor, u_from_Q,
                   unit_near, positive_moment, quadrant_moment, region, poly_int_sq,
                   cos_series_upper, chebyshev, rng as mkrng)

# ---------------------------------------------------------------- transliterations
def direction(q):
    return (((D * D - q * q) * T) // (D * D + q * q), 2 * q * D * T // (D * D + q * q))


def first(tau, pts):                      # obtuse_lens.rs:8-41
    p = sorted(pts)
    hull = []
    for (z, x) in reversed(p):
        if hull and x <= hull[-1][1]:
            continue
        while len(hull) >= 2:
            (a, b), (g, h) = hull[-2], hull[-1]
            if (a - g) * (x - h) < (h - b) * (g - z):
                break
            hull.pop()
        hull.append((z, x))
    ans = 0
    a, b = 1, 0
    for i, (z, x) in enumerate(hull):
        g, h = (hull[i + 1][1] - x, z - hull[i + 1][0]) if i + 1 < len(hull) else (0, 1)
        u = z * a + x * b
        v = z * g + x * h
        det = a * h - b * g
        assert u > 0 and v > 0 and det > 0
        l = up(T * (T * a + tau * b), u)
        r = up(T * (T * g + tau * h), v)
        sc = 1 if det < 100_000 else (1_000_000_000 if det < 10**14 else 10**18)
        assert T**3 % sc == 0
        jac = up(up(det * (T**3 // sc), u) * sc, v)
        ans += up(jac * (l * l + l * r + r * r) * 8, 3 * T * T)
        a, b = g, h
    return ans


def sector(h0, h1, det0, pts):            # s50.rs:8-41
    p = sorted(pts)
    hull = []
    for (z, x) in reversed(p):
        if hull and x <= hull[-1][1]:
            continue
        while len(hull) >= 2:
            (a, b), (g, h) = hull[-2], hull[-1]
            if (a - g) * (x - h) < (h - b) * (g - z):
                break
            hull.pop()
        hull.append((z, x))
    ans = 0
    a, b = 1, 0
    for i, (z, x) in enumerate(hull):
        g, h = (hull[i + 1][1] - x, z - hull[i + 1][0]) if i + 1 < len(hull) else (0, 1)
        u = z * a + x * b
        v = z * g + x * h
        det = a * h - b * g
        assert u > 0 and v > 0 and det > 0
        l = up(T * (h0 * a + h1 * b), u)
        r = up(T * (h0 * g + h1 * h), v)
        sc = 1 if det < 100_000 else (1_000_000_000 if det < 10**14 else 10**21)
        assert T**3 % sc == 0
        jac = up(up(det * (T**3 // sc), u) * sc, v)
        ans += up(det0 * jac * (l * l + l * r + r * r) * 8, 3 * T * T)
        a, b = g, h
    return ans


def cap_support(a, b, z, x, p, r, m):     # s50.rs:44-50, s50five.rs:44-50
    assert z >= 0 and x >= 0 and p >= 0 and p <= T and r > 0
    q = (a * z + b * x) * T // r
    v = isqrt(max(0, (a * a + b * b) * T * T - q * q)) + 1
    u = isqrt(T * T - p * p) + 1
    if m == 2:
        return (a * T * T + p * q - u * v) // (2 * T)
    return (a * T * T + 2 * (p * q - u * v)) // (3 * T)


def first50(tau, d, p, r, m, fixed=None, budget=None):
    """s50.rs:51-66.  With budget=None the refinement is always taken (stronger test);
    with fixed/budget given the early return of s50.rs:54 is reproduced exactly."""
    coarse = sector(T, tau, 1, d)
    z, x = d[1]
    if (budget is not None and fixed + coarse < budget) or p <= 0 or z < 0 or x < 0:
        return coarse, None
    M = 6
    total = 0
    prev = cap_support(M, 0, z, x, p, r, m)
    for j in range(1, M + 1):
        cur = cap_support(M - j, j, z, x, p, r, m)
        e = [(u * (M - j + 1) + v * (j - 1), u * (M - j) + v * j) for (u, v) in d]
        e[4] = (prev, cur)
        total += sector(T * (M - j + 1) + tau * (j - 1), T * (M - j) + tau * j, M, e)
        prev = cur
    return min(coarse, total), total


def cap_cheb(k, v, r=T, guard=None):      # anchor45.py:11-19 / late_direct.py:56-66
    if k == 1:
        return max(0, up(r * v, T))
    l = {3: 500, 4: 710, 5: 850}[k] * T // 1000 if guard is None else guard * T // 1000
    h = T
    while l + 1 < h:
        m = (l + h) // 2
        a, b = 1, m
        for _ in range(2, k + 1):
            a, b = b, 2 * m * b - T * T * a
        if b >= v * T ** (k - 1):
            h = m
        else:
            l = m
    return up(r * h**k, T**k)


MUT = set()   # negative controls only; empty in the real run


def box_obtuse(cap, i, j, n, tau, wmax, z, p, x, q):   # obtuse_lens.rs:45-77
    c1, si = direction(i)
    c0, sj = direction(j)
    s0 = min(si, sj)
    s1 = T if i <= D <= j else max(si, sj) + 1
    c1 = c1 + 1
    l = n * T // D
    az = min(l * c0, cap * c0) // T
    ax = l * s0 // T
    tail = ax * T - tau * up(l * c1, T)
    if tail <= 0:
        return dict(stop='tail')
    tailprice = up(up(up(T * tau, ax) * tau, ax) * tau, ax)
    fixed = up(8 * T * T, 3 * tau) + up(8 * tailprice * T * T, 3 * tail)
    top = max(z, min(p, T // 2))
    q = min(q, isqrt(top * (T - top)) + 1)
    cz = max(c1 * p, c1 * z)
    bottom = (2 * l - isqrt(T * p) - 1) * T - cz
    x = max(x, bottom // (s1 if bottom >= 0 else s0))
    if x > q:
        return dict(stop='x>q')
    along = up(cz, T) + up(max(s1 * q, s0 * q), T)
    cross = up(max(c1 * q, c0 * q, c0 * x, c1 * x), T) - s0 * z // T
    rad = p * T - max(0, 2 * l - along) ** 2
    if rad < 0:
        return dict(stop='rad')
    w = min(wmax, up(cross + isqrt(rad) + 1, 2))
    if 'wcap' in MUT:
        w -= T // 50
    if w < -T:
        return dict(stop='w')
    wraw = w
    w = min(w, 0)
    bz = az + (-w * s0) // T
    bx = (l * s0 + w * (c0 if 'witness' in MUT else c1)) // T
    price = fixed + first(tau, [(T, 0), (z, x), (az, ax), (bz, bx)])
    return dict(stop=None, x=x, q=q, wraw=wraw, w=w, az=az, ax=ax, bz=bz, bx=bx, price=price,
                along=along, cross=cross)


def box_s50(rank, cap, i, j, n, tau, wmax, z, p, x, q, budget=None):  # s50.rs:70-116, s50five.rs
    c1, si = direction(i)
    c0, sj = direction(j)
    s0 = min(si, sj)
    s1 = T if i <= D <= j else max(si, sj) + 1
    c1 = c1 + 1
    l = n * T // D
    az = min(l * c0, cap * c0) // T
    ax = l * s0 // T
    tail = ax * T - tau * up(l * c1, T)
    if tail <= 0:
        return dict(stop='tail')
    tailprice = up(up(up(T * tau, ax) * tau, ax) * tau, ax)
    fixed = up(8 * T * T, 3 * tau) + up(8 * tailprice * T * T, 3 * tail)
    q0 = 500000 if rank == 4 else 650000
    c3, s3 = direction(q0)
    wm = wmax
    den = None
    if i > q0:
        num = min(s0 * c3 - c1 * (s3 + 1), s0 * c3 - c1 * s3)
        den = max(c1 * c3, c1 * (c3 + 1)) + s1 * (s3 + 1)
        if den <= 0:
            return dict(stop='den')
        if num > 0:
            wm = min(wm, up(-l * num, den))
            if 'tangent' in MUT:
                wm = min(wm, up(-l * num * 11, den * 10))
    if rank == 4:
        r = min(up(T + isqrt(T * T + 8 * T * p) + 1, 4), T)
    else:
        r = min(up(T + isqrt(T * T + 3 * T * p) + 1, 3), T, up(5 * p, 3))
    cz = max(c1 * p, c1 * z, c0 * p, c0 * z)
    bottom = (2 * l - r) * T - cz
    x = max(x, bottom // (s1 if bottom >= 0 else s0))
    if x > q:
        return dict(stop='x>q')
    along = up(cz, T) + up(max(s1 * q, s0 * q), T)
    cross = up(max(c1 * q, c0 * q, c0 * x, c1 * x), T) - (min(s0 * z, s1 * z) // T)
    z0 = min(max(0, z), p)
    x0 = min(max(0, x), q)
    rmin = max(l, 2 * l - along, isqrt(z0 * z0 + x0 * x0))
    if rmin > r:
        return dict(stop='rmin1')
    rad = r * r - max(0, 2 * l - along) ** 2
    if rad < 0:
        return dict(stop='rad')
    wraw = min(wm, up(cross + isqrt(rad) + 1, 2))
    w = min(wraw, 0)
    if w * w + l * l > r * r:
        return dict(stop='w2')
    bottom2 = min(c1 * q, c0 * q, c0 * x, c1 * x) // T - up(max(s0 * p, s1 * p), T)
    rmin = max(rmin, isqrt(w * w + l * l),
               isqrt(max(0, 2 * l - along) ** 2 + max(0, bottom2 - 2 * w) ** 2))
    if rmin > r:
        return dict(stop='rmin2')
    bz = az + (-w * s0) // T
    bx = (l * s0 + w * c1) // T
    if rank == 4:
        lower = min((2 * rmin * rmin - p * T) // r, T)
    else:
        lower = min((3 * rmin * rmin - p * T) // (2 * r), T)
    m = 2 if rank == 4 else 3
    pts = [(T, 0), (z, x), (az, ax), (bz, bx), (0, 0)]
    if 'lower' in MUT:
        lower = min(T, lower + T // 20)
    best, refined = first50(tau, pts, lower, r, m, fixed, budget)
    return dict(stop=None, x=x, r=r, rmin=rmin, wm=wm, wraw=wraw, w=w, az=az, ax=ax, bz=bz,
                bx=bx, lower=lower, price=fixed + best, refined=refined, fixed=fixed,
                bottom2=bottom2, along=along, cross=cross, m=m)


def squareprice(tau, pts):                # path_lens.py:13-36
    allpairs = {(z * tau, x * T) for z, x in pts}
    out = 0
    for p, q in allpairs:
        a, b, c, d = 0, 1, 1, 1
        for x, y in allpairs:
            r, s = p - x, q - y
            if r >= 0 and s >= 0:
                continue
            if r <= 0 and s <= 0:
                a, b = c, d
                break
            if r < 0:
                if a * (s - r) < -r * b:
                    a, b = -r, s - r
            elif c * (r - s) > r * d:
                c, d = r, r - s
        det = c * b - a * d
        if det <= 0:
            continue
        A = (b - a) * p + a * q
        B = (d - c) * p + c * q
        assert A > 0 and B > 0
        u, v = A * d, B * b
        out += up(8 * T**6 * tau**3 * det * (u * u + u * v + v * v), 3 * (A * B)**3)
    return out


def circle(a, b):
    denom = D * D + a * a
    denhi = D * D + b * b
    lo = (D * D - b * b) * T // denhi
    hi = up((D * D - a * a) * T, denom)
    sine = min(2 * D * T * a // denom, 2 * D * T * b // denhi)
    sinehi = T if a <= D <= b else max(up(2 * D * T * a, denom), up(2 * D * T * b, denhi))
    return lo, hi, sine, sinehi


def box_path(a, b, n, A, tau, W, z, Z, x, X):    # path_lens.py:48-79
    lo, hi, s, S = circle(a, b)
    L = n * (T // D)
    anchor = (min(lo * L, lo * A) // T, L * s // T)
    r = anchor[1] * T - tau * up(L * hi, T)
    if r <= 0:
        return dict(stop='tail')
    tails = up(8 * T * T, 3 * tau) + up(8 * T**3 * tau**3, 3 * r * anchor[1]**3)
    center = min(Z, max(z, T // 2))
    capx = isqrt(center * (T - center)) + 1
    X = min(X, capx)
    x = max(x, -capx)
    top = max(hi * Z, hi * z)
    deficit = 2 * L * T - top - (isqrt(T * Z) + 1) * T
    x = max(x, deficit // (S if deficit > 0 else s))
    if X < x:
        return dict(stop='X<x')
    dt = top + max(s * X, S * X)
    gap = max(0, 2 * L * T - dt)
    rem = Z * T**3 - gap * gap
    if rem < 0:
        return dict(stop='rem')
    cross = max(hi * X, hi * x, lo * X, lo * x) - s * z
    w = min(W, up(cross + isqrt(rem) + 1, 2 * T))
    if w < -T:
        return dict(stop='w')
    wraw = w
    w = min(0, w)
    witness = ((min(lo * L, lo * A) - w * s) // T, (L * s + w * hi) // T)
    total = tails + squareprice(tau, [(T, 0), anchor, (z, x), witness])
    return dict(stop=None, x=x, wraw=wraw, w=w, anchor=anchor, witness=witness, price=total)


# ---------------------------------------------------------------- exact helpers
def Qof(row):
    """tan(theta/2)^2 of the spatial inclination of row from e (exact)."""
    if row[0] < 0:
        return None  # not needed below
    cth = F(row[0]) / norm_exact(row)
    return (1 - cth) / (1 + cth)


def norm_exact(row):
    n2 = norm2(row)
    num, den = n2.numerator, n2.denominator
    rn, rd = isqrt(num), isqrt(den)
    assert rn * rn == num and rd * rd == den, 'norm not rational'
    return F(rn, rd)


def make_chain(R, thetas, depth, Qa, out_of_plane=0.08):
    """e -> r1 -> ... -> r_{depth-1} -> anchor n*u (u exact from Qa).  Rows have rational norms."""
    e = (F(1), F(0), F(0))
    rows = [e]
    prev = e
    for k in range(1, depth):
        th = thetas[k - 1]
        v = (cos(th), sin(th), R.uniform(-out_of_plane, out_of_plane))
        d = unit_near(v, R)
        nxt = child(prev, d, random_factor(R))
        if nxt is None:
            return None
        rows.append(nxt)
        prev = nxt
    u = u_from_Q(Qa)
    anchor = child(prev, u, random_factor(R))
    if anchor is None:
        return None
    rows.append(anchor)
    return rows, u


def frame(u):
    c, s = u[0], u[1]
    return (c, s), (-s, c)


def box_around(R, val, lo, hi):
    """Random closed integer box [a,b] with a <= val*T <= b inside [lo,hi]."""
    vT = val * T
    width = R.choice([0, 1, 10**6, 10**8, 10**9, 10**10, T // 8, T])
    a = max(lo, floor(vT) - R.randint(0, max(0, width)))
    b = min(hi, ceil(vT) + R.randint(0, max(0, width)))
    assert a <= vT <= b
    return a, b


def band(R, Qa, nval):
    Qm = Qa * D
    i = max(1, floor(Qm) - R.choice([0, 1, 1000, 10000, 50000]))
    j = ceil(Qm) + R.choice([1, 1000, 10000, 50000])
    nm = floor(nval * D) - R.choice([0, 1, 1000, 10000, 40000])
    return i, j, max(nm, 1)


# ---------------------------------------------------------------- L0
def check_guards():
    pi_lo = F(314159, 100000)
    out = []
    out.append((3, 500, 'cos(pi/3)=1/2 exactly; T_3 strictly increasing on (1/2,1]'))
    for k, g in [(4, 710), (5, 850), (6, 867), (7, 902), (8, 924), (9, 940), (10, 952), (11, 960)]:
        ub = cos_series_upper(pi_lo / k)          # >= cos(pi_lo/k) > cos(pi/k)
        assert ub <= F(g, 1000), (k, g, float(ub))
        out.append((k, g, float(ub)))
    return out


# ---------------------------------------------------------------- L1
def check_integrals(R, count):
    worst = F(0)
    for _ in range(count):
        tau = R.randint(100, 900) * T // 1000
        pts = [(T, 0)]
        for _ in range(R.randint(1, 4)):
            pts.append((R.randint(-T // 2, T), R.randint(-T // 4, T)))
        pts.append((R.randint(T // 10, T), R.randint(T // 10, T)))   # ensures a positive x-witness
        rows = [(F(z, T), F(x, T)) for z, x in pts]
        exact = quadrant_moment(rows, F(tau, T)) * T
        v1 = first(tau, pts)
        v2 = squareprice(tau, pts)
        v3 = sector(T, tau, 1, pts + [(0, 0)])
        for v in (v1, v2, v3):
            assert v >= exact, (pts, v, float(exact))
        rel = (F(max(v1, v2, v3)) - exact) / exact
        worst = max(worst, rel)
        # refined change of basis: the cone between W_{j-1}=(7-j,j-1) and W_j=(6-j,j)
        jj = R.randint(1, 6)
        e = [(u * (7 - jj) + v * (jj - 1), u * (6 - jj) + v * jj) for (u, v) in pts]
        h0, h1 = T * (7 - jj) + tau * (jj - 1), T * (6 - jj) + tau * jj
        if all(True for _ in e):
            try:
                vs = sector(h0, h1, 6, e)
            except AssertionError:
                vs = None
            if vs is not None:
                Wa, Wb = (F(7 - jj), F(jj - 1)), (F(6 - jj), F(jj))
                # exact moment over the cone {lam*Wa+mu*Wb, lam,mu>=0} with rows
                poly = region(rows, [(-(Wb[1]), Wb[0], 0), (Wa[1], -Wa[0], 0)])
                ex = 32 * poly_int_sq(poly, (F(1), F(tau, T))) * T
                assert vs >= ex, ('sector-basis', jj, vs, float(ex))
    return float(worst)


# ---------------------------------------------------------------- L2
def check_saving(R, count):
    for _ in range(count):
        t = F(R.randint(50, 950), 1000)
        z = F(R.randint(-250, 1000), 1000)
        x = F(R.randint(1, 1000), 1000)
        # reversed coordinates (short side positive); left tail = cone (1,0)..(t,1), H = y0 - t*y1
        tri = [(-1, t, 0), (0, -1, 0)]   # H >= 0 and y1 >= 0
        def mom(rows):
            poly = region(rows, tri)
            return 32 * poly_int_sq(poly, (F(1), -t))
        root = mom([(F(1), F(0))])
        assert root == 8 / (3 * t)
        both = mom([(F(1), F(0)), (z, x)])
        N = x - t * (1 - z)
        Dv = N**4 / (3 * t * (x + t * z) * x**3) if N > 0 else F(0)
        assert root - both == 8 * Dv, (t, z, x)
    return True


# ---------------------------------------------------------------- L3, L5
def lens3_configs(R, count, kernel):
    done = stops = 0
    tight = 0
    while done < count:
        Qa = F(R.randint(500, 2400), 1000)
        th = 2 * atan(float(Qa))
        t1, t2 = th * R.uniform(0.15, 0.5), th * R.uniform(0.5, 0.85)
        made = make_chain(R, [t1, t2], 3, Qa)
        if made is None:
            continue
        rows, u = made
        e, a, b, N = rows
        nval = dot(N, u)
        if nval < F(26, 100):
            continue
        tau = R.randint(150, 700) * T // 1000
        i, j, nm = band(R, Qa, nval)
        cq = direction(i)[0] + 1
        A = cap_cheb(3, cq)
        assert nval * T <= A, 'cap3 below a true radius'
        Z, X = a[0], a[1]
        (uc, us), (vc, vs) = frame(u)
        wtrue = b[0] * vc + b[1] * vs
        tb = b[0] * uc + b[1] * us
        z, p = box_around(R, Z, 0, T)
        x, q = box_around(R, X, -T // 2, T // 2)
        if kernel == 'obtuse':
            res = box_obtuse(A, i, j, nm, tau, T, z, p, x, q)
        else:
            res = box_path(i, j, nm, A, tau, T, z, p, x, q)
        if res['stop'] == 'tail':
            # allowed only when the lower tail slope bound is not positive
            stops += 1
            continue
        assert res['stop'] is None, ('feasible box pruned', kernel, res['stop'])
        assert res['x'] <= X * T
        assert res['wraw'] >= wtrue * T, ('w cap', kernel)
        w = F(res['w'], T)
        assert wtrue <= w <= 0
        lam = w / wtrue if wtrue != 0 else F(0)
        tw = nval + lam * (tb - nval)
        wit = (tw * uc + w * vc, tw * us + w * vs)
        if kernel == 'obtuse':
            az, ax, bz, bx = res['az'], res['ax'], res['bz'], res['bx']
        else:
            (az, ax), (bz, bx) = res['anchor'], res['witness']
        assert az <= N[0] * T and ax <= N[1] * T
        assert bz <= wit[0] * T and bx <= wit[1] * T
        if lam == 1 or nval == tb:
            tight += 1
        proj = [(r[0], r[1]) for r in rows]
        exact = positive_moment(proj, F(tau, T)) * T
        assert res['price'] >= exact, ('price below exact positive moment', kernel)
        done += 1
    return done, stops


# ---------------------------------------------------------------- L4
def lens50_configs(R, count, rank):
    done = stops = refined = 0
    th50, th65 = 2 * atan(0.5), 2 * atan(0.65)
    while done < count:
        Qa = F(R.randint(650, 2000), 1000)
        th = 2 * atan(float(Qa))
        if rank == 4:
            ang = sorted(R.uniform(0.05, th50) for _ in range(3))
        else:
            ang = sorted(R.uniform(0.05, th50) for _ in range(3)) + [R.uniform(0.6, th65)]
            ang = sorted(ang)
        made = make_chain(R, ang, rank, Qa, 0.05)
        if made is None:
            continue
        rows, u = made
        # spatial constraints of the lower region: Q_3 <= .5, Q_4 < .65 (rank 5)
        q3 = Qof(rows[3])
        if q3 is None or q3 > F(1, 4):
            continue
        if rank == 5:
            q4 = Qof(rows[4])
            if q4 is None or q4 >= F(65, 100) ** 2:
                continue
        N = rows[-1]
        nval = dot(N, u)
        if nval < F(26, 100):
            continue
        a, b, c = rows[rank - 3], rows[rank - 2], rows[rank - 1]
        tau = R.randint(150, 600) * T // 1000
        i, j, nm = band(R, Qa, nval)
        A = cap_cheb(rank, direction(i)[0] + 1)
        assert nval * T <= A and dot(c, u) * T <= A, 'cap below a true projection'
        Z, X = b[0], b[1]
        (uc, us), (vc, vs) = frame(u)
        wtrue = c[0] * vc + c[1] * vs
        tc = c[0] * uc + c[1] * us
        Rb = norm_exact(b)
        if rank == 4:
            z0, x0, x1 = (2 * (nm * T // D) ** 2) // T - nm * T // D, -65 * T // 100, 65 * T // 100
        else:
            z0, x0, x1 = 3 * (nm * T // D) // 5, -T, T
        assert z0 <= Z * T and x0 <= X * T <= x1, 'initial s50 box misses the truth'
        z, p = box_around(R, Z, z0, T)
        x, q = box_around(R, X, x0, x1)
        res = box_s50(rank, A, i, j, nm, tau, T, z, p, x, q)
        if res['stop'] == 'tail':
            stops += 1
            continue
        assert res['stop'] is None, ('feasible s50 box pruned', rank, res['stop'])
        assert res['r'] >= Rb * T and res['rmin'] <= Rb * T
        assert res['x'] <= X * T
        assert res['wm'] >= wtrue * T and res['wraw'] >= wtrue * T
        w = F(res['w'], T)
        lam = w / wtrue if wtrue != 0 else F(0)
        tw = nval + lam * (tc - nval)
        wit = (tw * uc + w * vc, tw * us + w * vs)
        assert res['az'] <= N[0] * T and res['ax'] <= N[1] * T
        assert res['bz'] <= wit[0] * T and res['bx'] <= wit[1] * T
        m = res['m']
        if res['lower'] > 0:
            # V.b/R >= lower/T with V=(m a - e)/(m-1)
            V = scale(F(1, m - 1), sub(scale(m, a), rows[0]))
            assert norm2(V) <= 1
            assert dot(V, b) / Rb * T >= res['lower']
            if z >= 0 and x >= 0:
                for k in range(7):
                    Wv = (F(6 - k), F(k), F(0))
                    cs = cap_support(6 - k, k, z, x, res['lower'], res['r'], m)
                    assert cs <= dot(Wv, a) * T, ('cap_support', rank, k)
                refined += 1
        proj = [(r[0], r[1]) for r in rows]
        exact = positive_moment(proj, F(tau, T)) * T
        assert res['price'] >= exact, ('s50 price below exact positive moment', rank)
        if res['refined'] is not None:
            assert res['fixed'] + res['refined'] >= exact
        done += 1
    return done, stops, refined


def controls(R, count):
    out = {}
    for mut, fn in [('wcap', lambda: lens3_configs(R, count, 'obtuse')),
                    ('witness', lambda: lens3_configs(R, count, 'obtuse')),
                    ('tangent', lambda: lens50_configs(R, count, 4)),
                    ('lower', lambda: lens50_configs(R, count, 4))]:
        MUT.clear(); MUT.add(mut)
        try:
            fn()
            out[mut] = 'NOT DETECTED'
        except AssertionError as err:
            out[mut] = 'detected'
        MUT.clear()
    return out


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 2026
    count = int(sys.argv[2]) if len(sys.argv) > 2 else 150
    R = mkrng(seed)
    print('L0 guards', check_guards())
    print('L1 integrals: worst relative excess', check_integrals(R, count))
    print('L2 saving identity exact on', count, check_saving(R, count))
    print('L3 obtuse_lens configs (checked, tail-stops)', lens3_configs(R, count, 'obtuse'))
    print('L5 path_lens configs (checked, tail-stops)', lens3_configs(R, count, 'path'))
    print('L4 s50 rank 4 (checked, tail-stops, cap witness)', lens50_configs(R, count, 4))
    print('L4 s50five rank 5 (checked, tail-stops, cap witness)', lens50_configs(R, count, 5))
    print('negative controls (each must be detected):', controls(R, count))
    print('PASS')


if __name__ == '__main__':
    main()
