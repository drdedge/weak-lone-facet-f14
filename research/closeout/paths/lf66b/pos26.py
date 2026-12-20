"""pos26 (copy of ../lf66/pos66.py for the a26 range, b in [1, 1.4]; only B and the file names changed).
pos66: our own exact replay of the 6+6 positive-side budget m >= M (tmp/a26pos.json against the
stored m of tmp/a24neg<s>.json), for the 468 (b,k) rectangles of the 13 s-bands.

Re-implemented by hand from the archive's TEXT (tmp/a24domain.md section 2, tmp/a24positive.py);
nothing is imported from the archive.  Every rational test is exact (Fractions, square roots
enclosed with isqrt at 2^-64).  The derivation of each test is in README.md (item R4).

usage: python3 -IB pos66.py PROOF_DATA_ZIP [--perturb]
  --perturb: negative control, lowers every stored corner m by 1% (must FAIL somewhere).
"""
import sys, json, zipfile
from fractions import Fraction as F
from math import isqrt

BETA = F(9, 25)
B = list(range(1000, 1401, 50)); K = [1000, 1018, 1255]
S = [0, 50, 80, 105, 125, 145, 160, 175, 190, 200, 210, 220, 230, 240]


def scale(b):                      # P(b) in millionths at the node b (a24grid.py:13-15, re-typed)
    d = 10 ** 6 + b * b
    return 2 * d * 10 ** 9 // (isqrt(d * 10 ** 12) + b * 10 ** 6 + 1) - 1876


def sq_lo(u):
    assert u >= 0
    return F(isqrt((u.numerator << 128) // u.denominator), 1 << 64)


def sq_hi(u):
    return sq_lo(u) + F(1, 1 << 64)


def corner_ok(s, t, l, h, k, r, p, q, m):
    """second pole only: 12 int_0^1 x^2 y2 = (4kP - 3(b+beta s^2))/c <= m at the 4 corners."""
    c = sq_lo(1 - t * t)
    return all(4 * a * u - 3 * (b + BETA * t * t) <= c * v
               for b, a, y in [(l, p, m[:2]), (h, q, m[2:])] for u, v in zip((k, r), y))


def first_ok(s, t, l, h, k, r, p, q, m, j, L):
    """second pole on [0,rho], first pole on [rho,1] (rho = j)."""
    c = sq_lo(1 - t * t); ct = sq_hi(1 - s * s)
    if not 0 < j < 1 or L <= 0:
        return False
    f = F(3, 4) * (1 - j ** 4) / (1 - j ** 3)
    bm = (l + h) / 2; am = (p + q) / 2; A = (1 + bm * bm) / am
    slope = (2 * bm - A * (q - p) / (h - l)) / am          # A'(bm), A=(1+b^2)/P(b) convex
    V = lambda u, d: 2 * (A + (u - bm) * slope) / d - u     # lower bound of g*tau
    g = sq_hi(1 + h * h)
    w = c / g
    tau = min(F(1), min(V(l, r), V(h, r)) / g)
    if tau <= 0 or w * tau <= F('.101') or (w * tau - F('.101')) ** 2 < (1 - w * w) * (1 - tau * tau):
        return False
    for u, d, M in [(l, p, m[:2]), (h, q, m[2:])]:
        U = f - L * u
        C = 4 * d * j ** 3 / c
        Bv = []
        for a0, m0 in zip((k, r), M):
            v = L * V(u, a0) + f - 2
            R = v * v - U * U; W = (L - BETA * f) ** 2
            if v <= 0 or R <= t * t * W:
                return False
            y = max(L * ct - sq_lo(R - s * s * W), L * sq_hi(1 - t * t) - sq_lo(R - t * t * W)) \
                + L * (t * t - s * s) ** 2 / 28
            n = 4 * (1 - j ** 3) * y - 3 * (u + BETA * t * t) * j ** 4 / c
            if C * a0 + n > m0:
                return False
            Bv.append(n)
        if 2 * C * k * r + k * Bv[0] + r * Bv[1] > r * M[0] + k * M[1]:
            return False
    return True


def replay(z, tree, stats):
    s, t, l, h, k, r = [F(u, 1000) for u in z[:6]]
    p, q = [F(scale(b), 10 ** 6) for b in z[2:4]]
    m = tuple(F(u, 10 ** 7) for u in z[6:])
    it = iter(tree)
    def go(l, h, k, r, p, q, m):
        v = next(it)
        assert 4 * min(p, q) > 3 * h + 6 * BETA and sq_lo(1 - t * t) > F('.97')
        if v == [0]:
            stats['direct'] += 1
            return corner_ok(s, t, l, h, k, r, p, q, m)
        if v[0] == 1:
            stats['cap'] += 1
            assert len(v) == 3
            return first_ok(s, t, l, h, k, r, p, q, m, F(v[1], 100000), F(v[2], 10 ** 7))
        assert v in ([2], [3])
        a, b, c, e = m
        if v == [2]:
            stats['bsplit'] += 1
            j = (l + h) / 2; u = (p + q) / 2; M = ((a + c) / 2, (b + e) / 2)
            o1 = go(l, j, k, r, p, u, (a, b, *M)); o2 = go(j, h, k, r, u, q, (*M, c, e))
            return o1 and o2
        stats['ksplit'] += 1
        j = (k + r) / 2; y, w = (a + b) / 2, (c + e) / 2
        o1 = go(l, h, k, j, p, q, (a, y, c, w)); o2 = go(l, h, j, r, p, q, (y, b, w, e))
        return o1 and o2
    ok = go(l, h, k, r, p, q, m)
    assert next(it, None) is None
    return ok


def main():
    zp = sys.argv[1]; perturb = '--perturb' in sys.argv
    with zipfile.ZipFile(zp) as zf:
        pos = json.loads(zf.read('tmp/a26pos.json'))
        recs = {}
        for s in S[:-1]:
            for r in json.loads(zf.read(f'tmp/a26neg{s}.json')):
                recs[r[0], r[2], r[3]] = r[4]
    # rectangles must be exactly the B x K tiling of every band, corner m = stored record m
    want = [(s, t, l, h, k, r) for s, t in zip(S, S[1:]) for l, h in zip(B, B[1:]) for k, r in zip(K, K[1:])]
    assert [tuple(z[:6]) for z, _ in pos] == want
    for z, _ in pos:
        assert z[6:] == [recs[z[0], u, v] for u in z[2:4] for v in z[4:6]]
    stats = dict(direct=0, cap=0, bsplit=0, ksplit=0)
    bad = []
    for z, tree in pos:
        zz = list(z)
        if perturb:
            zz[6:] = [x * 99 // 100 for x in zz[6:]]
        if not replay(zz, tree, stats):
            bad.append(z[:6])
    print('rectangles', len(pos), 'leaves/splits', stats, 'FAILED', len(bad), bad[:5])
    print('PASS' if not bad else 'FAIL')
    sys.exit(0 if not bad else 1)


if __name__ == '__main__':
    main()
