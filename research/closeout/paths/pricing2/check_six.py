"""Independent exact checks for group (3): the inputs that six39.py composes.

Run from /tmp:  python3 -IBS <this folder>/check_six.py [seed] [count]

Nothing from research/f13_final is imported.  The functions below transliterate
forks/late_direct.py:47-146 (direction, limits, cap, normbound, grid, lower_along, pre, pos)
as six39.py:7-41 calls them, and six39.py:17-24 (the negative floor and the 'upper' cap).
They are tested on explicit exact 3+9 long arms e -> l1 -> ... -> l9 with weak links (half
of them ties) satisfying the lower-region hypotheses of LOW39 at the sixth crossing:
Q_3 <= .5, Q_4 < .65, Q_5 < .65, Q_6 >= .65.

  X1  normbound(6,i) >= n*T  and  cap(4,-cos theta_j)-exit: n*F_4(pi-theta_6) >= 1/3 is
      never contradicted by a configuration that has a witness at or below l6.
  X2  floor pts (six39.py:17-23): at every knot of grid(tau), every row of depth <= 5 and
      every short row (depth <= 3) scores <= max(b, pol[3]) / T.
  X3  'upper' (six39.py:19,24): every row l6..l9 scores <= end / T, and every row other
      than the two terminal short rows scores <= max(end,b) / T.
  X4  pos(6,i,j,L,tau) >= 32*T*(exact positive moment of {e, l5, l6}).
  X5  sup over Q>=0 of |u''(Q)| = 4/(1+Q^2)^(3/2) <= 4, so the six39 allowance
      sum w|W| U (dQ)^2/2 is the chord bound n|W| sup|u''| (dQ)^2/8 (exact check at
      rational Q of |u''|^2 = 16/(1+Q^2)^3).
"""
import sys
from fractions import Fraction as F
from math import isqrt, floor, ceil, atan, cos, sin, pi
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exact import T, up, dot, norm2, child, random_factor, u_from_Q, unit_near, positive_moment, rng as mkrng
from check_lens import squareprice, make_chain, Qof, norm_exact

MUT = set()   # negative controls only
N = 80
guards = [0, 0, 0, 500, 710, 810, 867, 902, 924, 940, 952, 960]


def direction(q):
    r = 1000000 + q * q
    return (1000000 - q * q) * T // r, 2 * q * 1000 * T // r


def limits(i, j):
    c, s = direction(i)
    d, t = direction(j)
    return d, c + 1, min(s, t), T if i <= 1000 <= j else max(s, t) + 1


C0, S0 = direction(650)


def cap(k, v, r=T):
    if k == 1:
        return max(0, up(r * v, T))
    l, h = guards[k] * T // 1000, T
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


def normbound(k, i):
    c, s = direction(i)
    cost = cap(k, c + 1)
    delta = up(max((c + 1) * C0, (c + 1) * (C0 + 1)) + (s + 1) * (S0 + 1), T)
    if i >= {4: 970, 5: 900}.get(k, 850):
        delta = up(delta * cap(k - 1, C0 + 1), T)
    return min(cost, delta)


def grid(tau):
    out = []
    for l in range(-N, N + 1):
        x = l * T // N
        z = -T + abs(x) - tau * x // T
        r = isqrt(z * z + x * x) + 1
        cosine = up(z * T, r if z <= 0 else r - 1)
        pol = [0, up(z + r, 2)] + [cap(k + 1, cosine, r) for k in range(2, 11)]
        cone = r if z > 0 and abs(x) * C0 <= z * (S0 + 1) else max(0, up(max(C0 * z, (C0 + 1) * z) + (S0 + 1) * abs(x), T))
        out.append((z, x, r, pol, cone))
    return out


def lower_along(g, L, R):
    if g == 1:
        return L
    start = guards[g]
    if (start * T // 1000) ** g * R >= L * T**g:
        return -R
    l, h = start * T // 1000, T
    while l + 1 < h:
        t = (l + h) // 2
        if t**g * R <= L * T**g:
            l = t
        else:
            h = t
    a, b = 1, l
    for _ in range(2, g + 1):
        a, b = b, 2 * l * b - T * T * a
    return b * R // T**g


def pre(k, i, j, L):
    c, C, s, S = limits(i, j)
    bounds = []
    for d in range(2, k):
        g = k - d
        cuts = [L] + [jj * T // 1000 for jj in (650, 750, 830, 880, 920, 950, 975, 1000) if jj * T // 1000 > L]
        for a, b in zip(cuts, cuts[1:]):
            Z = (2 * a * a // T - a) if d == 2 else C0 * a // T
            if a * 2 > T:
                Z = max(Z, d * a * a // T - (d - 1) * a)
            al = max(((g + 1) * L * L - (g - 1) * b * b) // (2 * L), lower_along(g, L, b))
            X = al - up(max(c * Z, C * Z, c * b, C * b), T)
            maxX = isqrt(b * b - max(Z, 0) ** 2) + 1
            X = max(-maxX, X * T // (S if X >= 0 else s))
            if 'pre' in MUT:
                X += T // 10
            if X <= maxX:
                bounds.append((d, Z, b, X, maxX, a))
    return bounds


def pos(k, i, j, L, tau):
    c, C, s, S = limits(i, j)
    A = normbound(k, i)
    az, ax = min(c * L, c * A) // T, s * L // T
    yield1 = up(8 * T * T, 3 * tau)
    tail = ax * T - tau * up(L * C, T)
    if tail <= 0:
        return None
    yield2 = up(8 * T**3 * tau**3, 3 * ax**3 * tail)
    num = s * C0 - max(C * S0, C * (S0 + 1))
    den = max(C * C0, C * (C0 + 1)) + S * (S0 + 1)
    if den <= 0:
        return 0
    w = min(0, up(-L * num, den))
    bz, bx = (min(c * L, c * A) - s * w) // T, (L * s + C * w) // T
    return yield1 + yield2 + squareprice(tau, [(T, 0), (az, ax), (bz, bx)])


def floor_and_upper(i, j, L, U, tau, bounds):     # six39.py:17-24
    c, C, s, S = limits(i, j)
    pts, upper = [], []
    for z, x, r, pol, cone in grid(tau):
        v = max(c * z, C * z) + max(s * x, S * x)
        end = up(U * cap(4, up(v, r if v <= 0 else r - 1), r), T)
        if 'end' in MUT:
            end = end * 9 // 10
        b = pol[2]
        for k, Z, Rb, X, Y, _ in bounds:
            if k > 2:
                b = max(b, min(pol[k], cone, up(max(z * Rb, z * Z) + max(X * x, Y * x), T)))
        pts.append((z, x, max(b, pol[3])))
        upper.append((max(end, b), r, end, b))
    return pts, upper


def chain9(R):
    th50, th65 = 2 * atan(0.5), 2 * atan(0.65)
    Qa = F(R.randint(650, 1800), 1000)
    ang = sorted([R.uniform(0.05, th50) for _ in range(3)] + [R.uniform(0.5, th65) for _ in range(2)])
    made = make_chain(R, ang, 6, Qa, 0.05)
    if made is None:
        return None
    rows, u = made
    q3, q4, q5 = Qof(rows[3]), Qof(rows[4]), Qof(rows[5])
    if None in (q3, q4, q5) or q3 > F(1, 4) or q4 >= F(65, 100)**2 or q5 >= F(65, 100)**2:
        return None
    prev = rows[-1]
    th6 = 2 * atan(float(Qa))
    for k in range(3):
        th = th6 + R.uniform(-0.6, 1.2)
        d = unit_near((cos(th), sin(th), R.uniform(-0.4, 0.4)), R)
        nxt = child(prev, d, random_factor(R))
        if nxt is None:
            return None
        rows.append(nxt)
        prev = nxt
    # short arm e -> A -> B -> C on the other side (negative transverse)
    short = []
    prev = rows[0]
    for th in sorted(R.uniform(0.05, 2.5) for _ in range(3)):
        d = unit_near((cos(th), -sin(th), R.uniform(-0.3, 0.3)), R)
        nxt = child(prev, d, random_factor(R))
        if nxt is None:
            return None
        short.append(nxt)
        prev = nxt
    return rows, short, u, Qa


def check_curvature(R, count):
    for _ in range(count):
        Q = F(R.randint(0, 5000), 1000)
        # u(Q) = ((1-Q^2)/(1+Q^2), 2Q/(1+Q^2)); exact second derivative
        den = 1 + Q * Q
        u0 = (1 - Q * Q) / den
        u1 = 2 * Q / den
        # derivatives by the rational formulas d/dQ
        du0 = -4 * Q / den**2
        du1 = 2 * (1 - Q * Q) / den**2
        d2u0 = (12 * Q * Q - 4) / den**3
        d2u1 = (4 * Q**3 - 12 * Q) / den**3
        assert d2u0**2 + d2u1**2 == F(16) / den**3
        assert d2u0**2 + d2u1**2 <= 16
    return True


def run(seed, count):
    R = mkrng(seed)
    print('X5 curvature identity', check_curvature(R, count))
    done = tries = exits = 0
    while done < count:
        tries += 1
        got = chain9(R)
        if got is None:
            continue
        rows, short, u, Qa = got
        e = rows[0]
        anchor = rows[6]
        n = dot(anchor, u)
        if n < F(26, 100):
            continue
        i = max(650, floor(Qa * 1000) - R.choice([0, 1, 5, 13]))
        j = min(2550, ceil(Qa * 1000) + R.choice([1, 5, 13]))
        if i >= j:
            continue
        l = floor(n * 1000) - R.choice([0, 1, 5, 9])
        L = l * T // 1000
        hb = ceil(n * 1000) + R.choice([1, 5, 9])
        U = min(hb * T // 1000, normbound(6, i))
        assert n * T <= normbound(6, i), 'normbound below the true radius'
        assert U >= L
        # X1: the exit '3*U*cap(4,-cos theta_j) < T^2' needs every witness row to score < 1/3
        far = cap(4, -direction(j)[0])
        best_witness = max(-r[0] for r in rows[6:])
        if 3 * U * far < T * T:
            exits += 1
            assert best_witness < F(1, 3), 'six39 early exit with a feasible witness'
        tau = R.randint(250, 500) * T // 1000
        bounds = pre(6, i, j, L)
        # every depth-d row (d = 3,4,5) lies in some box of its depth
        for d in (3, 4, 5):
            row = rows[d]
            Rr = norm_exact(row)
            inside = [bx for bx in bounds if bx[0] == d and bx[5] <= Rr * T <= bx[2]
                      and bx[1] <= row[0] * T and bx[3] <= row[1] * T <= bx[4]]
            assert inside, ('pre: no box holds the depth', d)
        pts, upper = floor_and_upper(i, j, L, U, tau, bounds)
        for (z, x, r, pol, cone), (_, _, fl), (upv, _, end, b) in zip(grid(tau), pts, upper):
            W = (F(z, T), F(x, T), F(0))
            for row in rows[:6] + short:
                assert dot(row, W) * T <= fl, 'floor below a row'
            for row in rows[6:]:
                assert dot(row, W) * T <= end, 'suffix cap below a row'
            for row in rows + short[:1]:
                assert dot(row, W) * T <= upv, 'other-row cap below a row'
        P = pos(6, i, j, L, tau)
        if P is not None:
            proj = [(r[0], r[1]) for r in (e, rows[5], anchor)]
            assert P >= positive_moment(proj, F(tau, T)) * T, 'pos below the exact positive moment'
        done += 1
    return dict(checked=done, tries=tries, early_exits=exits)


def controls(seed, count):
    out = {}
    for mut in ('end', 'pre'):
        MUT.clear(); MUT.add(mut)
        try:
            run(seed + 7, count)
            out[mut] = 'NOT DETECTED'
        except AssertionError:
            out[mut] = 'detected'
    MUT.clear()
    return out


if __name__ == '__main__':
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 2026
    count = int(sys.argv[2]) if len(sys.argv) > 2 else 60
    print('stats', run(seed, count))
    print('negative controls (each must be detected):', controls(seed, count))
    print('PASS')
