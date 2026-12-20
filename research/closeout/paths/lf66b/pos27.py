"""pos27: our own exact replay of the a27 positive-side budget m(k) = 3.50 + 8.5(k-1) >= M (the arm's
share of the positive axial moment), on the 40 b-intervals x [1, 1.255] (tmp/e27upper.json: the cut
tree; -3 = split k, 10^6 = direct leaf (third-pole line only), 0 <= j < 10^6 = cut rho = j/10^6).

Re-typed from the TEXT of tmp/e27check.md ("Positive cap") and tmp/e27check.py; nothing is imported
from the archive.  Derivation of every test in README (item P27).  Exact rationals; square roots
enclosed at 2^-60 as in the archive (outward).
usage: python3 -IB pos27.py PROOF_DATA_ZIP LF66B_DIR [--perturb]   (--perturb: m - 1%)
"""
import sys, json, zipfile
from fractions import Fraction as F
from math import isqrt

sys.path.insert(0, sys.argv[2])
import geo27 as P

L = F(7, 5); BETA = F(9, 25); u60 = 1 << 60


def down(x):
    return F(isqrt(x.numerator * u60 * u60 // x.denominator), u60)


def up(x):
    return down(x) + F(1, u60)


def chart(l, h, p, q):
    """rows (b, P(b), X(b)) at both ends; X = tangent at the midpoint of the convex (1+b^2)/P(b)."""
    b = (l + h) / 2; v = (p + q) / 2
    V = (1 + b * b) / v
    slope = (2 * b - V * (q - p) / (h - l)) / v
    a = V + (l - b) * slope; z = V + (h - b) * slope
    assert a > 0 and z > 0 and p ** 2 >= 1 + l * l and q ** 2 >= 1 + h * h     # X > 0, P >= g at knots
    return ((l, p, a), (h, q, z))


def leaf(s, t, rows, k, r, m, j):
    (l, _, xa), (h, _, xb) = rows
    assert type(j) is int and 0 <= j <= 10 ** 6
    w = F(j, 10 ** 6)
    z = t * t; c = down(1 - z)
    assert c > F('.97')
    if j == 10 ** 6:            # rho = 1: (4kP - 3(b + beta s^2))/c <= m at the 4 corners (bilinear)
        return all(4 * p * v - 3 * (d + BETA * z) <= c * m[2 * i + a]
                   for i, (d, p, x) in enumerate(rows) for a, v in enumerate((k, r)))
    f = F(3, 4) * (1 - w ** 4) / (1 - w ** 3)           # 12x^2-centroid of [rho, 1]
    # domain conditions (u = q2.D > 0 and q2.J <= 1), worst corner k = r, V = X/r
    if any(x <= (max(d, 0) + F(2, 3) * BETA * t * (1 + t)) * r for d, p, x in rows):
        return False
    if not all(x > (max(d, 0) + t / L) * r for d, p, x in rows):
        if l <= 0 or not all(3 * l * (x - d * r) > z * r for d, p, x in rows):
            return False
    for i, v in enumerate((k, r)):
        vals = []
        for j0, (d, p, x) in enumerate(rows):
            Pc = L * (f * x - d * v); Q = v - BETA * f * x
            if Pc <= t * abs(Q):
                return False
            H = max(v * up(1 - o) - down(Pc * Pc - o * Q * Q) for o in (s * s, z)) + v * (z - s * s) ** 2 / 28
            C = m[2 * j0 + i] - w ** 3 * (4 * p * v - 3 * w * (d + BETA * z)) / c
            D = 4 * (1 - w ** 3) * H
            if x * C < D:
                return False
            vals.append((C, D))
        if xa * vals[1][0] + xb * vals[0][0] < vals[0][1] + vals[1][1]:    # middle Bernstein control
            return False
    return True


def main():
    zp = sys.argv[1]; perturb = '--perturb' in sys.argv
    with zipfile.ZipFile(zp) as zf:
        tree = json.loads(zf.read('tmp/e27upper.json'))
    assert len(tree) == len(P.B) - 1
    stats = dict(direct=0, cut=0, ksplit=0, bsplit=0); bad = []
    s, t = F(0), F(24, 100)
    for (bl, bh), rec in zip(zip(P.B, P.B[1:]), tree):
        l, h = F(bl, 1000), F(bh, 1000)
        p, q = F(P.scale(bl), 10 ** 6), F(P.scale(bh), 10 ** 6)
        mm = [F(P.m_of_k(kk), 10 ** 7) * (F(99, 100) if perturb else 1) for kk in (1000, 1255)]
        m = (mm[0], mm[1], mm[0], mm[1])
        it = iter(rec)
        ok = [True]

        def go(k, r, m):
            d = next(it)
            if d == -3:
                stats['ksplit'] += 1
                a, b, c, e = m; j = (k + r) / 2; y, w = (a + b) / 2, (c + e) / 2
                go(k, j, (a, y, c, w)); go(j, r, (y, b, w, e)); return
            assert d != -2      # (no b-splits are stored; asserted)
            stats['direct' if d == 10 ** 6 else 'cut'] += 1
            if not leaf(s, t, chart(l, h, p, q), k, r, m, d):
                ok[0] = False
        go(F(1), F('1.255'), m)
        assert next(it, None) is None
        if not ok[0]:
            bad.append(bl)
    print('b-intervals', len(tree), 'leaves/splits', stats, 'failed', len(bad), bad[:5])
    print('PASS' if not bad else 'FAIL')
    sys.exit(0 if not bad else 1)


if __name__ == '__main__':
    main()
