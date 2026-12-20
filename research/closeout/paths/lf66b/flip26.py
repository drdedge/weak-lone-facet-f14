"""flip26: our own exact replay of the common opposite-arm row 2.04 - .10t for b in [.1, 1.4]
(tmp/a25flip.json: tangent points and lower ordinates), i.e. item R3 of the combined a24 + a26 range.
Re-typed from the TEXT of tmp/c25flip.md and tmp/a25flip.py; nothing is imported from the archive.

Checks (derivation in README, R3-flip):
 (i)  opposite-side envelope tests on 5/1000-wide b-cells, k = 1 (the worst k):
      j=4 t=0 h=2.04 b in [.1,1.4]; j=5 t=0 h=2.04 b in [.1,1]; j=5 t=2.32 h=1.808 b in [.1,1.4];
      j=5 h=1.75 at t=0 and t=2.28, b in [.1,1.4];
 (ii) for j=3 (this arm, b in [1,1.4]) and j=5 (other arm, b in [.1,1.4]), on .02-wide b-cells and
      k in {1, 1.25}: the 39 stored lower ordinates at t = 0,.06,..,2.28 pass the own-side envelope
      test, and N - 8M is computed exactly (N: exact integral of 12 t^2 x the piecewise-linear
      ordinate; M: (4 k H_hi - 3(b + beta S^2))/.97 at the worse b end); the verdict needs
      min_j3 + min_j5 > 0.
 Envelope test (tangent G_j <= a + d x, verified on the branch): rhs = k Hmin - d (p - b t) > 0 and
      rhs^2 > a^2 (1+b^2)(h^2 + t^2 (1 + beta^2 S^2)) at b = l, u.
usage: python3 -IB flip26.py PROOF_DATA_ZIP [--perturb]   (--perturb: every stored ordinate + .01, capped at 1.75)
"""
import sys, json, zipfile
from fractions import Fraction as F
from math import isqrt

G = 10 ** 6
S = F(24, 100); BETA = F(36, 100)


def lo(x):
    return F(isqrt((x.numerator << 112) // x.denominator), 1 << 56)


def hi(x):
    return lo(x) + F(1, 1 << 56)


def H_lo(b):
    return 2 * (1 + b * b) / (hi(1 + b * b) + b)


def H_hi(b):
    return 2 * (1 + b * b) / (lo(1 + b * b) + b)


def Hmin(l, u):
    """lower bound of H = 2g^2/(g+b) on [l,u]: H' has the sign of 2b - g (zero at b = 1/sqrt3),
    minimum 8/(3 sqrt 3) > 1.5396."""
    if 3 * l * l >= 1:
        return H_lo(l)
    if 3 * u * u <= 1:
        return H_lo(u)
    return F('1.5396')


def tangent(j, zi):
    """upper tangent a + d x of G_j(x) = cos^j(arccos(x)/j) at x = T_j(z), on the concave branch."""
    z = F(zi, G)
    assert 0 < z < 1
    if j == 5:
        assert z > F('.81')         # 16z^4 - 12z^2 + 1 > 0 and 6z^2 > 1: concave branch (lf66 R3)
        d = z ** 4 / (16 * z ** 4 - 12 * z * z + 1); a = z ** 5 - d * (16 * z ** 5 - 20 * z ** 3 + 5 * z)
    elif j == 4:
        assert z > F('.708')        # 8z^2 - 4 > 0 (z > 1/sqrt2) and concavity, see README
        d = z * z / (8 * z * z - 4); a = z ** 4 - d * (8 * z ** 4 - 8 * z * z + 1)
    else:
        assert j == 3 and z > F(1, 2)   # G_3 <= a + dx on all of [-1,1]: (v-z)^2(v+2z)/(4z^2-1) >= 0
        d = z * z / (4 * z * z - 1); a = 2 * z * d
    assert a > 0 and d > 0
    return a, d


def ok(j, l, u, k, t, h, zi, opposite):
    a, d = tangent(j, zi)
    p = -h + S * S * max(F(0), h / F('1.97') - BETA * t) if opposite else h - F(3, 100) * min(F(0), h)
    R = h * h + t * t * (1 + S * S * BETA ** 2)
    for b in (l, u):
        rhs = k * Hmin(l, u) - d * (p - b * t)
        if not (rhs > 0 and rhs * rhs > a * a * (1 + b * b) * R):
            return False
    return True


def main():
    zp = sys.argv[1]; perturb = '--perturb' in sys.argv
    with zipfile.ZipFile(zp) as zf:
        ext, out = json.loads(zf.read('tmp/a25flip.json'))
    # constants used in the argument
    assert S * S + F('.97') ** 2 < 1 and 27 * F('1.5396') ** 2 < 64
    assert (1 + F('1.4') / lo(1 + F('1.4') ** 2)) / 2 < 2 / F('2.04')     # q5.D < 0 after a flip
    fails = []; it = iter(ext); n1 = 0
    for j, t, h, first, end in [(4, F(0), F('2.04'), 100, 1400), (5, F(0), F('2.04'), 100, 1000),
                                (5, F('2.32'), F('1.808'), 100, 1400), (5, F(0), F('1.75'), 100, 1400),
                                (5, F('2.28'), F('1.75'), 100, 1400)]:
        assert h == F('2.04') - t / 10 or h == F('1.75')
        for m in range(first, end, 5):
            n1 += 1
            if not ok(j, F(m, 1000), F(m + 5, 1000), F(1), t, h, next(it), True):
                fails.append(('ext', j, t, m))
    assert next(it, None) is None
    print('opposite envelope cells', n1, 'failed', len(fails))
    step = F(6, 100); vals = {}; n2 = 0
    it = iter(out)
    for j, first in [(3, 1000), (5, 100)]:
        best = None
        for m in range(first, 1400, 20):
            for K in (1000, 1250):
                jj, mm, kk, data = next(it)
                assert (jj, mm, kk) == (j, m, K) and len(data) == 39
                l = F(m, 1000); u = l + F(2, 100); k = F(K, 1000)
                assert 4 * Hmin(l, u) > 3 * u + 6 * BETA     # M increases with s^2 on this cell (k >= 1)
                M = max((4 * k * H_hi(b) - 3 * (b + BETA * S * S)) / F('.97') for b in (l, u))
                N = F(0); hs = []
                for i, (v, zi) in enumerate(data):
                    t = i * step; h = min(F(v, G) + F(1, 100), F('1.75')) if perturb else F(v, G)
                    assert h <= F('1.75')
                    n2 += 1
                    if not ok(j, l, u, k, t, h, zi, False):
                        fails.append(('knot', j, m, K, i))
                    hs.append((t, h))
                for (a, f), (b, g) in zip(hs, hs[1:]):     # exact integral of 12 x^2 times the chord
                    sl = (g - f) / (b - a)
                    N += 12 * ((f - sl * a) * (b ** 3 - a ** 3) / 3 + sl * (b ** 4 - a ** 4) / 4)
                val = N - 8 * M
                if best is None or val < best[0]:
                    best = (val, m, K)
        vals[j] = best
        print('j', j, 'cells', len([1 for _ in range(first, 1400, 20)]) * 2, 'min N-8M', float(best[0]), 'at', best[1:])
    assert next(it, None) is None
    tot = vals[3][0] + vals[5][0]
    print('knot tests', n2, 'failed', len(fails), fails[:5])
    print('combined lower bound of N - 8M (must be > 0):', float(tot))
    good = not fails and tot > 0
    print('PASS' if good else 'FAIL')
    sys.exit(0 if good else 1)


if __name__ == '__main__':
    main()
