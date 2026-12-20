"""V9: fixed opposite-arm (guard) rows.  Independent exact re-proof (Fractions only).

Frame (s40cross.md:5-10, arms.tex): e, D, w orthonormal, z = s^2 in [0,.08], c = sqrt(1-z), beta = .6,
J = e + beta s w (|J|^2 = 1 + beta^2 z), test vector Y = -p J + h D_side for a row of height h at time t,
with p = t -+ eps h (eps = .07) depending on the side convention of the row (given per row below).

Claim per row: every pole q of the opposite arm reached from a source pivot of depth n (cotangent b,
b in [bl, bh]) within j-1 further steps satisfies q.Y < 1 along the row, t in [0, T].

Derivation (re-derived here).  Steps of the pivot chain shrink radii by the cosine of the step angle
(diameter-ball property; setup.tex angular envelope).  If the source pivot is q_n = |q_n| n_hat with
k = G_n(b/g)/|q_n| >= 1, and the target q is reached in <= j-1 steps, then q.Y = |q||Y| cos(psi) is a
product of j cosines (the j-1 steps and the final projection angle psi) whose angles sum to at least
Phi = angle(n_hat, Y) (spherical triangle inequality); by log-concavity of cos on (-pi/2, pi/2) the
product is <= cos^j(Phi/j) when positive (padding zero steps if fewer).  Here
   n_hat . Y = -q0/(g m),  q0 = h c + p (b + beta z),  m = |Y| = sqrt(h^2 + (1+beta^2 z) p^2),
so   k q.Y <= G_n(b/g) m G_j(-q0/(g m)),  G_j(x) = cos^j(arccos(x)/j).                       (V9.1)
It suffices that the right side is < 1 (then q.Y < 1/k <= 1).  Along a row, Y is affine in t, so each
q.Y is affine and the endpoint (or polyline node) check covers the segment.  The L3 extra lines are
used scaled, Y(lambda t, lambda h) = lambda Y(t, h) with lambda <= k_L, and mixed integrals use the
factor (1-l) <= 1: both keep q.Y < 1.

Exact test on a box [bl,bh] x [z0,z1] (own design):
   rho >= G_n(b/g)  (b/g increasing in b; G_2(y) = (1+y)/2, G_3 = u^3 with u from exact bisection);
   m1 >= m, q_lo <= q0, x_hi >= -q0/(g m) from interval bounds;
   if rho m1 < 1: done.  Else v = least point of the 2^-40 grid in [v0, 1] with T_j(v) >= x_hi, where v0 is
   rational with v0 > cos(pi/j) (checked exactly); on [cos(pi/j), 1] T_j is increasing, so
   arccos(v) <= arccos(x)/j and G_j(x) <= v^j.  Pass iff rho m1 v^j < 1 (strict).  Otherwise bisect.
Prefix (root, first poles, long second pole) and the short (1.65, 0) row (s40domain.md:94-98) are
re-derived in the functions below.

Negative control (--neg): every row's Y is scaled by sigma = 1.02 / (float max of the right side of
(V9.1) over a 161 x 9 grid); the float maximum then equals 1.02 > 1 at an explicit point, and the exact
cover must fail (depth limit) for every row.
usage: python3 -IB v9.py [--neg]
"""
import sys, os, math
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ang as A

BETA = Fr(3, 5)
EPS = Fr(7, 100)
ZMAX = Fr(2, 25)
T = Fr(58, 25)
G = 10 ** 6
GRID = 40
DEPTH = 36

# L2 (z39angle.py:49-51, a39inverse.py:45-52)
P2 = (1990000, 280000)
Q2 = (1850000, 500000)
W2 = (2160000, 100000)
U2 = [(0, 1950), (1400, 2202), (1700, 2142), (1950, 1962), (2100, 1602), (2140, 1262)]
A2LINES = [(1950000, 180000), (2482000, -200000), (3366000, -720000), (6642000, -2400000), (19452000, -8500000)]
# L3 (s40cross.py:16-19, s40inverse.py:9-12)
L3 = (1650000, 420000)
S3 = (1450000, 550000)
S63 = (1730000, 210000)
REVERSE = [(0, 1560), (400, 1710), (800, 1810), (1200, 1830), (1600, 1790), (1900, 1745), (2100, 1665), (2140, 1365)]
LAST = [(1560000, 375000), (1610000, 250000), (1770000, 50000), (1950000, -100000), (2030000, -150000),
        (2505000, -400000), (17415000, -7500000)]

V0 = {3: Fr(1, 2) + Fr(1, 1 << GRID), 4: Fr(70711, 100000), 5: Fr(80902, 100000), 6: Fr(86603, 100000)}


def check_v0():
    assert V0[3] > Fr(1, 2)                                 # cos(pi/3) = 1/2
    assert V0[4] ** 2 > Fr(1, 2)                            # cos(pi/4)^2 = 1/2
    assert 4 * V0[5] - 1 > 0 and (4 * V0[5] - 1) ** 2 > 5   # cos(pi/5) = (1+sqrt5)/4
    assert V0[6] ** 2 > Fr(3, 4)                            # cos(pi/6)^2 = 3/4


def Tj(j, v):
    a, b = Fr(1), v
    for _ in range(j - 1):
        a, b = b, 2 * v * b - a
    return b


def sq(x):
    return A.sqrt_iv(Fr(x), 100)


def rho_hi(n, bh):
    if n == 2:
        gl, gh = sq(1 + bh * bh)
        y = bh / gl if bh >= 0 else bh / gh
        return (1 + y) / 2
    assert n == 3
    return A.u3_iv(bh).hi ** 3


def box_ok(n, j, h, p, bl, bh, z0, z1):
    rho = rho_hi(n, bh)
    m1 = sq(h * h + (1 + BETA * BETA * z1) * p * p)[1]
    m0 = sq(h * h + (1 + BETA * BETA * z0) * p * p)[0]
    c_lo = sq(1 - z1)[0]
    q_lo = h * c_lo + (p * (bl + BETA * z0) if p >= 0 else p * (bh + BETA * z1))
    b2max = max(bl * bl, bh * bh)
    b2min = 0 if bl <= 0 <= bh else min(bl * bl, bh * bh)
    if q_lo > 0:
        x_hi = -q_lo / (sq(1 + b2max)[1] * m1)
    else:
        x_hi = -q_lo / (sq(1 + b2min)[0] * m0)
    if rho * m1 < 1:
        return True
    if x_hi >= 1:
        return False
    v0 = V0[j]
    if Tj(j, v0) >= x_hi:
        v = v0
    else:
        lo, hi = v0, Fr(1)          # T_j(lo) < x_hi <= 1 = T_j(1)
        D = 1 << GRID
        L, H = math.floor(lo * D), D
        while H - L > 1:
            mid = (L + H) // 2
            if Tj(j, Fr(mid, D)) >= x_hi:
                H = mid
            else:
                L = mid
        v = Fr(H, D)
        assert v >= v0 and Tj(j, v) >= x_hi
    return rho * m1 * v ** j < 1


def cover(n, j, h, p, bl, bh, z0, z1, d=0, stats=None):
    if box_ok(n, j, h, p, bl, bh, z0, z1):
        return 1
    if d >= DEPTH:
        raise RuntimeError(('cover fails', n, j, float(h), float(p), float(bl), float(bh), float(z0), float(z1)))
    if bh - bl > 2 * (z1 - z0):
        c = (bl + bh) / 2
        return cover(n, j, h, p, bl, c, z0, z1, d + 1) + cover(n, j, h, p, c, bh, z0, z1, d + 1)
    c = (z0 + z1) / 2
    return cover(n, j, h, p, bl, bh, z0, c, d + 1) + cover(n, j, h, p, bl, bh, c, z1, d + 1)


def fmax(n, j, h, p, bl, bh):
    """float max of the right side of (V9.1) on a grid (evidence / negative-control scaling)."""
    best = (-1, None)
    h, p, bl, bh = float(h), float(p), float(bl), float(bh)
    for i in range(161):
        b = bl + (bh - bl) * i / 160
        g = math.hypot(1, b)
        y = b / g
        rho = (1 + y) / 2 if n == 2 else math.cos(math.acos(y) / 3) ** 3
        for k in range(9):
            z = .08 * k / 8
            m = math.sqrt(h * h + (1 + .36 * z) * p * p)
            q = h * math.sqrt(1 - z) + p * (b + .6 * z)
            x = max(-1, min(1, -q / (g * m)))
            v = rho * m * math.cos(math.acos(x) / j) ** j
            if v > best[0]:
                best = (v, (b, z))
    return best


def chords(nodes):
    """nodes (t, h) in thousandths -> lines (intercept, slope) in millionths."""
    out = []
    for (a, h), (b, k) in zip(nodes, nodes[1:]):
        s = Fr(k - h, b - a)
        i = Fr(h) - s * a
        assert (i * 1000).denominator == (s * G).denominator == 1
        out.append((int(i * 1000), int(s * G)))
    return out


def tests():
    """(label, n, j, h, p, bl, bh) for every guard node."""
    out = []
    for t in (Fr(0), T):
        h = Fr(P2[0] + P2[1] * t, G)
        out.append((f'L2 P 1.99+.28t t={t}', 2, 4, h, t + EPS * h, Fr(8, 100), Fr(1334, 1000)))
        h = Fr(Q2[0] + Q2[1] * t, G)
        out.append((f'L2 Q 1.85+.50t t={t}', 2, 4, h, t - EPS * h, Fr(1, 10), Fr(8, 10)))
        h = Fr(W2[0] + W2[1] * t, G)
        out.append((f'L2 W 2.16+.10t t={t}', 2, 5, h, t - EPS * h, Fr(1, 10), Fr(8, 10)))
    for t, hh in U2:
        t, h = Fr(t, 1000), Fr(hh, 1000)
        out.append((f'L2 S7 node t={t}', 2, 6, h, t - EPS * h, Fr(1, 10), Fr(8, 10)))
    for t in (Fr(0), T):
        h = Fr(L3[0] + L3[1] * t, G)
        out.append((f'L3 L 1.65+.42t t={t}', 2, 4, h, t + EPS * h, Fr(8, 100), Fr(1334, 1000)))
        h = Fr(S63[0] + S63[1] * t, G)
        out.append((f'L3 S6 1.73+.21t t={t}', 3, 4, h, t - EPS * h, Fr(-14, 100), Fr(170, 100)))
    for t, hh in REVERSE:
        t, h = Fr(t, 1000), Fr(hh, 1000)
        out.append((f'L3 REVERSE node t={t}', 3, 5, h, t - EPS * h, Fr(-14, 100), Fr(170, 100)))
    for t in (Fr(0), T):   # s40domain.md:71 reverse from S3 (W <= g G_3, so G_3 is conservative)
        h = Fr(199, 100) + Fr(28, 100) * t
        out.append((f'S3 reverse 1.99+.28t t={t}', 3, 3, h, t + EPS * h, Fr(-9, 100), Fr(162, 100)))
    return out


def polyline_checks():
    # L2 S7: archive lines = chords, slopes strictly decreasing (lower envelope = polyline)
    assert chords(U2) == A2LINES
    assert all(x[1] > y[1] for x, y in zip(A2LINES, A2LINES[1:]))
    # L3: s40cross.lines() chords of REVERSE == s40inverse LAST, strictly decreasing slopes
    assert chords(REVERSE) == LAST
    assert all(x[1] > y[1] for x, y in zip(LAST, LAST[1:]))
    # lower envelope of LAST at each node equals the node (and each line is active on its chord)
    for i, (t, h) in enumerate(REVERSE):
        w = min(a + c * Fr(t, 1000) for a, c in LAST)
        assert w == h * 1000, (t, h, w)
    for i, (t, h) in enumerate(U2):
        w = min(a + c * Fr(t, 1000) for a, c in A2LINES)
        assert w == h * 1000
    return 'polyline: S7 chords == a39inverse A (5 lines), REVERSE chords == LAST (7 lines); envelopes = polylines'


def prefix_checks():
    out = []
    d = Fr(62469, 100000)
    assert d * d * 41 < 16                   # d < 4/sqrt41 <= actual long-second axial cosine
    assert 1 - d - 2 * d * d + 3 * EPS < 0   # (1+d)(sqrt(1-d^2) m - d p) decreasing in d >= this d
    for t in (Fr(0), T):
        # L2 rows P (p = t + eps h) and Q (p = t - eps h): root and first poles (z39angle guards)
        for name, row, sg in (('P', P2, 1), ('Q', Q2, -1), ('L3 L', L3, 1), ('L3 S', S3, -1)):
            h = Fr(row[0] + row[1] * t, G)
            p = t + sg * EPS * h
            assert h > 0 and p > -1, (name, t)                                  # root e: -p < 1
            assert h * h + BETA ** 2 * ZMAX * p * p < 4 * (1 + p), (name, t)     # first poles: m_full < 2 + p
            if name.startswith('L3'):
                # long second pole: radius <= (1+d)/2, support <= (1+d)/2 (sqrt(1-d^2) m - d p), m^2 = h^2 + b^2 z p^2
                m = sq(h * h + BETA ** 2 * ZMAX * p * p)[1]
                rad = sq(1 - d * d)[1]
                assert p >= -EPS * h
                val = (1 + d) * (rad * m - d * p) / 2
                assert val < 1, (name, t, float(val))
                out.append((name, float(t), 'long2 support <', float(val)))
        # S3 incoming: L3 L row below the L2 P guard
        assert L3[0] + t * L3[1] <= P2[0] + t * P2[1]
    # short (1.65, 0) row and its reverse 1.99+.28t (s40domain.md:94-98), Y = -p0 J + h D_s, p0 = t - eps h
    for t in (Fr(0), T):
        for h in (Fr(165, 100), -(Fr(199, 100) + Fr(28, 100) * t)):
            p0 = t - EPS * h
            assert -p0 < 1
            m = sq(h * h + (1 + BETA ** 2 * ZMAX) * p0 * p0)[1]
            assert m < 2 + p0, (t, h)
    n = sq(1 + EPS ** 2 * BETA ** 2 * ZMAX)[1]
    d = Fr(4, 5)
    # derivative (x2) of (1+d)(n rho +- eps d) <= n (1-d-2d^2)/rho + 3 eps; for d in [.8,1): <= -1.8 n + .21
    assert (1 - d - 2 * d * d) / Fr(3, 5) == Fr(-9, 5) and -Fr(9, 5) * 1 + 3 * EPS < 0
    same = Fr(165, 100) * (1 + d) / 2 * (n * Fr(3, 5) + EPS * d)
    rev = Fr(199, 100) * (1 + d) / 2 * (n * Fr(3, 5) - EPS * d)
    assert same < 1 and rev < 1, (float(same), float(rev))
    s08 = sq(ZMAX)[1]
    assert Fr(4, 5) - BETA * s08 > 0                                  # same-side support decreases in t
    assert (1 + Fr(28, 100) * EPS) * (Fr(4, 5) - BETA * s08) > Fr(28, 100)  # reverse support decreases in t
    out.append(('S2 vs 1.65 same side at t=0', float(same)))
    out.append(('S2 vs 1.99 reverse at t=0', float(rev)))
    return out


def main():
    neg = '--neg' in sys.argv
    check_v0()
    if not neg:
        print(polyline_checks())
        for r in prefix_checks():
            print('prefix', r)
    total = 0
    failed = 0
    for lab, n, j, h, p, bl, bh in tests():
        fm, at = fmax(n, j, h, p, bl, bh)
        if neg:
            sig = Fr(1.02 / fm).limit_denominator(10 ** 9)
            h2, p2 = h * sig, p * sig
            fm2, at2 = fmax(n, j, h2, p2, bl, bh)
            try:
                cnt = cover(n, j, h2, p2, bl, bh, Fr(0), ZMAX)
                print(f'NEG {lab}: scaled by {float(sig):.6f}, float max {fm2:.6f} at b,z={at2}: NOT rejected ({cnt} boxes)')
            except RuntimeError as e:
                failed += 1
                print(f'NEG {lab}: scaled by {float(sig):.6f}, float max {fm2:.6f} at b,z=({at2[0]:.4f},{at2[1]:.3f}): rejected')
            continue
        cnt = cover(n, j, h, p, bl, bh, Fr(0), ZMAX)
        total += cnt
        print(f'{lab:32s} n={n} j={j} h={float(h):.5f} p={float(p):.5f} b=[{float(bl)},{float(bh)}]  boxes {cnt:6d}  float max RHS {fm:.6f}')
    if neg:
        k = len(tests())
        print(f'NEG rejected {failed}/{k}')
        assert failed == k
        print('PASS v9 --neg (all controls rejected)')
    else:
        print('PASS v9', len(tests()), 'guard nodes', total, 'boxes')


if __name__ == '__main__':
    main()
