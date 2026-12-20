"""flip27: the opposite-arm row 2.04 - .10t for a pivot-3 arm (b2 >= 1.4, b3 in [-.02, 1.30]) and the
mixed (pivot 2 / pivot 3) flip contradiction; our own code from the TEXT of tmp/a27domain.md
("截面与反向行") and tmp/a27flip.py.  The archive stores no data for this step, so the lower
ordinates and tangent points are proposed here by our own float search and then verified exactly.

 (a) poles 1, 2 of the pivot-3 arm: q2.D > -.49 on .01 cells of b3 (radius theorem r3 > .8 G3, A);
     q1.D <= -.49 is impossible (diameter balls), so .49 (2.04) < 1 gives the row at t = 0.
 (b) poles 3..6: G3(b/g) [a |X| + d (p - b t)/g] < 1 with the G4 tangent (a, d), at t = 0 (b = 1.30)
     and at t = 2.32 (h = 1.808), t = 2.28 (h = 1.75) on .001 cells of b3.
 (c) mixed flip: on .01 cells of b3 and p3 = g/r3 in {pl, 1.25 ph}: 39 own-side ordinates verified
     with the G4 envelope against p3, N - 8M computed exactly; min + 21.784210 (flip26, j = 3 part)
     must be > 0.
usage: python3 -IB flip27.py LF66B_DIR [--perturb]   (--perturb: ordinates + .05 in (c), 2.04 -> 2.20)
"""
import sys
from fractions import Fraction as Q
from math import acos, cos, hypot, floor, sqrt

sys.path.insert(0, sys.argv[1])
import flip26 as f

S = Q('.24'); R = Q('1.4'); D = Q('.36'); G6 = 10 ** 6
lo, hi = f.lo, f.hi


def G3(b, upper):
    """enclosure of G3(b/g) = cos^3(arccos(b/g)/3)."""
    g = 1 + b * b
    u = (max if upper else min)(b / lo(g), b / hi(g))
    i, j = 500000000, 1000000000
    while i + 1 < j:
        m = (i + j) // 2; z = Q(m, 10 ** 9)
        if 4 * z ** 3 - 3 * z < u:
            i = m
        else:
            j = m
    z = Q(j if upper else i, 10 ** 9)
    assert (4 * z ** 3 - 3 * z >= u) if upper else (4 * z ** 3 - 3 * z < u)
    return z ** 3


def tpoint(j, b, t, h0, R2):
    x = (h0 - b * t) / hypot(1, b) / sqrt(R2)
    return min(999999, round(G6 * cos(acos(min(1., max(-1., x))) / j)))


def end(t, h, l, b, fails):
    p = -h + S * S * max(Q(0), h / Q('1.97') - D * t)
    M = t * t * (1 + S * S * D * D) + h * h
    zi = tpoint(4, float(b), float(t), float(p), float(M))
    a, d = f.tangent(4, zi)
    for r in (l, b):
        num = p - r * t
        gq = hi(1 + r * r) if num <= 0 else lo(1 + r * r)          # outward
        if not G3(b, True) * (a * hi(M) + d * num / gq) < 1:
            fails.append(('end', float(t), float(h), float(l))); return


def own(l, u, p, t, fails):
    """largest certified own-side ordinate (float search, exact check) with the G4 envelope vs p."""
    def ok_f(hh):
        v = hh - .03 * min(hh, 0.)
        for b in (float(l), float(u)):
            z = hypot(1, b) * hypot(float(t), .24 * .36 * float(t), hh)
            if z and z * cos(acos(max(-1., min(1., (v - b * float(t)) / z))) / 4) ** 4 >= float(p):
                return False
        return True
    a_, b_ = (0. if ok_f(0.) else -.86), 1.75
    for _ in range(30):
        m = (a_ + b_) / 2
        if ok_f(m):
            a_ = m
        else:
            b_ = m
    for cut in [50, 200, 600, 1200, 3000, 6000, 10000, 20000, 30000]:
        v = floor(a_ * G6) - cut; h = Q(v, G6)
        h0 = h - Q(3, 100) * min(Q(0), h)
        R2 = h * h + t * t * (1 + S * S * D * D)
        zi = tpoint(4, float((l + u) / 2), float(t), float(h0), float(R2))
        if f.ok(4, l, u, p / f.Hmin(l, u), t, h, zi, False):
            return h
    fails.append(('own', float(l), float(p), float(t)))
    return Q(-175, 100)


def main():
    perturb = '--perturb' in sys.argv
    fails = []
    # (a)
    assert 1 - Q('.49') ** 2 > 0
    for i in range(-2, 130):
        a = Q(i, 100); b = a + Q('.01')
        if not max(b, 0) - Q('.49') * Q('.97') + S / lo(1 + R * R) < Q('.8') * G3(a, False) * lo(1 + max(a, 0) ** 2):
            fails.append(('q2', i))
    assert Q('.97') / hi(1 + Q('1.3') ** 2) > Q('.59') and Q('.8') * Q('.85') ** 3 > Q('.49')
    assert (Q('.5') - Q('.0995')) ** 2 + Q('.49') ** 2 > Q(1, 4)     # q1.D <= -.49 forces q1.e < .5995 < .60
    r1 = Q('.775'); assert r1 * r1 > Q('.60')
    q1n3 = -Q('.49') * Q('.59') + hi(r1 * r1 - Q('.49') ** 2) * hi(1 - Q('.59') ** 2)
    assert (q1n3 + r1) / 2 < Q('.49') and Q('.49') * Q('2.04') < 1
    # (b)
    h0 = Q('2.20') if perturb else Q('2.04')
    end(Q(0), h0, Q('1.3'), Q('1.3'), fails)
    n_end = 1
    for t, h in [(Q('2.32'), Q('1.808')), (Q('2.28'), Q('1.75'))]:
        for i in range(-20, 1300):
            end(t, h, Q(i, 1000), Q(i + 1, 1000), fails); n_end += 1
    print('(a) q1, q2 cells: 132; (b) envelope cells', n_end, 'failed so far', len(fails))
    # (c)
    res = []; step = Q(6, 100)
    turn = lambda b: (b * b - 1) / (b * b + 1)
    m3 = R ** 3 - 3 * R
    assert turn(Q('.745')) < m3 / lo(1 + R * R) ** 3 and m3 / hi(1 + R * R) ** 3 < turn(Q('.746'))
    for i in range(-20, 1300, 10):
        l = Q(i, 1000); u = l + Q('.01')
        gmin = lo(1 + max(Q(0), l) ** 2)
        pl = gmin / G3(u, True)
        if u <= Q('.745'):
            pl = max(pl, f.H_lo(R) * gmin * gmin / (1 + R * u))
        ph = hi(1 + max(l * l, u * u)) / G3(l, False)
        assert pl < 5 * ph / 4 and pl > u + D * S * S
        for p in (pl, 5 * ph / 4):
            M = (4 * p - 3 * l) / Q('.97')
            hs = []
            for j in range(39):
                t = j * step
                h = own(l, u, p, t, fails) + (Q(5, 100) if perturb else 0)
                if perturb and h <= Q('1.75'):
                    zi = tpoint(4, float((l + u) / 2), float(t), float(h), float(h * h + t * t))
                    if not f.ok(4, l, u, p / f.Hmin(l, u), t, h, zi, False):
                        fails.append(('perturbed', float(l), j))
                assert -Q('1.75') <= h <= Q('1.75') or perturb
                hs.append((t, min(h, Q('1.75'))))
            N = Q(0)
            for (a, fa), (b, fb) in zip(hs, hs[1:]):
                sl = (fb - fa) / (b - a)
                N += 12 * ((fa - sl * a) * (b ** 3 - a ** 3) / 3 + sl * (b ** 4 - a ** 4) / 4)
            res.append((N - 8 * M, i, float(p)))
    v, i, p = min(res)
    tot = v + Q('21.784210')
    print('(c) cells', len(res), 'min N-8M (pivot-3 part)', float(v), 'at b3 =', i / 1000, 'p3 =', p,
          '; + 21.784210 (pivot-2 j=3 part, flip26) =', float(tot))
    print('FAILS', len(fails), fails[:6])
    good = not fails and tot > 0
    print('PASS' if good else 'FAIL')
    sys.exit(0 if good else 1)


if __name__ == '__main__':
    main()
