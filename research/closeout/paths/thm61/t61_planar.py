"""Lemma 6.3 (S_+ + S_- >= -G(A)) and (6.12) on centred convex polygons, in exact rationals.

Lemma 6.3 is a statement about one planar convex body L with centroid 0 (after the
normalisations of volume.tex:40-55), so random and adversarial polygons test it completely:
  1. L := polygon, translated to its centroid, scaled so that L meets the positive x-axis at 1;
  2. a support line x + lam z = 1 at (1, 0) (every slope in the support cone: both ends and the
     middle when (1, 0) is a vertex), shear x' = x + lam z;
  3. Z_+-, K_sig, p, q, S, V exactly; A = length of the negative axis chord.
Checks (exact): S_+ + S_- + G(A) >= 0; (6.12) both forms; V <= B0 + (-S)_+^2 for every S;
the centroid equations; the intermediate bounds V^R >= p^2 + 3, V^L >= 4 sqrt q (as V^L^2 >= 16 q),
q >= A^2, p <= P* - 2k with k from the support at (0, 1).
Then an adversarial search (floats, (1+1)-ES on the vertices) for the smallest margin of
Lemma 6.3, per band of A, re-checked exactly after rounding the vertices to rationals.
usage: python3 -IB t61_planar.py SEED NRAND NSEARCH
"""
import math
import os
import random
import sys
from fractions import Fraction as Fr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def hull(pts):
    pts = sorted(set(pts))
    if len(pts) < 3:
        return pts
    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
    lo, up = [], []
    for p in pts:
        while len(lo) >= 2 and cross(lo[-2], lo[-1], p) <= 0:
            lo.pop()
        lo.append(p)
    for p in reversed(pts):
        while len(up) >= 2 and cross(up[-2], up[-1], p) <= 0:
            up.pop()
        up.append(p)
    return lo[:-1] + up[:-1]


def clip(P, a, b, c):
    out = []
    n = len(P)
    for k in range(n):
        p, q = P[k], P[(k + 1) % n]
        fp = a * p[0] + b * p[1] - c
        fq = a * q[0] + b * q[1] - c
        if fp <= 0:
            out.append(p)
        if (fp < 0 < fq) or (fq < 0 < fp):
            w = fp / (fp - fq)
            out.append((p[0] + w * (q[0] - p[0]), p[1] + w * (q[1] - p[1])))
    return out


def moments(P):
    """area, int x, int z, int x^2 ... of a CCW polygon."""
    a = mx = mz = 0
    n = len(P)
    for k in range(n):
        x0, z0 = P[k]
        x1, z1 = P[(k + 1) % n]
        cr = x0 * z1 - x1 * z0
        a += cr
        mx += (x0 + x1) * cr
        mz += (z0 + z1) * cr
    return a / 2, mx / 6, mz / 6


def chord_z(P, x):
    """[zmin, zmax] of the polygon on the vertical line at x (None if empty)."""
    zs = []
    n = len(P)
    for k in range(n):
        (x0, z0), (x1, z1) = P[k], P[(k + 1) % n]
        if x0 == x1:
            if x0 == x:
                zs += [z0, z1]
            continue
        if min(x0, x1) <= x <= max(x0, x1):
            zs.append(z0 + (z1 - z0) * (x - x0) / (x1 - x0))
    return (min(zs), max(zs)) if zs else None


def chord_x(P, z):
    xs = []
    n = len(P)
    for k in range(n):
        (x0, z0), (x1, z1) = P[k], P[(k + 1) % n]
        if z0 == z1:
            if z0 == z:
                xs += [x0, x1]
            continue
        if min(z0, z1) <= z <= max(z0, z1):
            xs.append(x0 + (x1 - x0) * (z - z0) / (z1 - z0))
    return (min(xs), max(xs))


def G(a):
    if a >= 2:
        return Fr(0)
    return Fr(3, 16) * (2 - a) ** 2 * (1 + Fr(3) / a ** 2 + Fr(2) / a ** 3) ** 2


def isqrt_frac_ge(x, y):
    """exact test x >= sqrt(y) for x, y >= 0 Fractions."""
    return x >= 0 and x * x >= y


def normalise(P):
    """centre, scale to positive axis 1. returns polygon (CCW) and A."""
    a, mx, mz = moments(P)
    c = (mx / a, mz / a)
    P = [(x - c[0], z - c[1]) for x, z in P]
    lo, hi = chord_x(P, Fr(0))
    P = [(x / hi, z / hi) for x, z in P]
    return P, -lo / hi


def slopes(P):
    """support cone at (1, 0): range of lam with x + lam z <= 1 on P (vertices)."""
    lo, hi = None, None
    # x + lam z <= 1 at every vertex: for z > 0: lam <= (1 - x)/z ; z < 0: lam >= (1 - x)/z
    for x, z in P:
        if z > 0:
            v = (1 - x) / z
            hi = v if hi is None or v < hi else hi
        elif z < 0:
            v = (1 - x) / z
            lo = v if lo is None or v > lo else lo
        else:
            assert x <= 1
    return lo, hi


def analyse(P0, lam):
    """all quantities for the centred normalised polygon P0 and support slope lam."""
    P = [(x + lam * z, z) for x, z in P0]
    A = -chord_x(P, Fr(0))[0]
    zl, zh = chord_z(P, Fr(0))
    out = {'A': A}
    Ss = {}
    for sg, Z in ((1, zh), (-1, -zl)):
        H = clip(P, 0, -sg, 0)                      # sg z >= 0
        Hp = clip(H, -1, 0, 0)                      # x >= 0
        Hm = clip(H, 1, 0, 0)                       # x <= 0
        ap, mxp, _ = moments(Hp) if len(Hp) > 2 else (0, 0, 0)
        am, mxm, _ = moments(Hm) if len(Hm) > 2 else (0, 0, 0)
        ah, _, mzh = moments(H)
        p = 6 * mxp / Z
        q = -6 * mxm / Z
        V = 24 * sg * mzh / Z ** 2
        # K_sig in (x, u) coordinates
        K = [(x, sg * z / Z) for x, z in H]
        if sg == -1:
            K = list(reversed(K))
        # V^R: x >= 0 part; V^L: x <= 0 part
        KR = clip(K, -1, 0, 0)
        KL = clip(K, 1, 0, 0)
        VR = 24 * moments(KR)[2] if len(KR) > 2 else 0
        VL = 24 * moments(KL)[2] if len(KL) > 2 else 0
        # support at (0, 1) of K: u <= 1 + d x ; k = 1/A - d >= 0
        dlo, dhi = None, None
        for x, u in K:
            if x > 0:
                v = (u - 1) / x
                dlo = v if dlo is None or v > dlo else dlo
            elif x < 0:
                v = (u - 1) / x
                dhi = v if dhi is None or v < dhi else dhi
        Ps = 3 + 2 / A
        out[sg] = dict(Z=Z, p=p, q=q, S=p - q, V=V, VR=VR, VL=VL, dlo=dlo, dhi=dhi)
        Ss[sg] = p - q
    out['l63'] = Ss[1] + Ss[-1] + G(A)
    out['cen1'] = out[1]['Z'] * out[1]['S'] + out[-1]['Z'] * out[-1]['S']
    out['cen2'] = out[1]['Z'] ** 2 * out[1]['V'] - out[-1]['Z'] ** 2 * out[-1]['V']
    Ps = 3 + 2 / A
    B0 = Ps ** 2 + 3 + 4 * A
    C0 = A ** 4 + 3 + 4 * A
    m = {}
    for sg in (1, -1):
        D = out[sg]
        S, V = D['S'], D['V']
        m['vc%+d' % sg] = (V - S * S - C0 - 2 * A * A * S) if S >= 0 else (B0 - V + S * S)
        m['vcU%+d' % sg] = B0 + max(-S, 0) ** 2 - V
        m['VR%+d' % sg] = D['VR'] - D['p'] ** 2 - 3
        m['VL2%+d' % sg] = D['VL'] ** 2 - 16 * D['q']     # V^L >= 4 sqrt q
        m['qA%+d' % sg] = D['q'] - A * A
        # p <= P* - 2k for every admissible d (k = 1/A - d); worst is the largest k, i.e. smallest d
        d = D['dlo'] if D['dlo'] is not None else D['dhi']
        k = 1 / A - d
        m['k%+d' % sg] = k
        m['pk%+d' % sg] = Ps - 2 * k - D['p']
    out['m'] = m
    return out


def rand_poly(rng, n):
    while True:
        pts = []
        for _ in range(n):
            r = math.sqrt(rng.random())
            th = rng.uniform(0, 2 * math.pi)
            sx = rng.choice([1, 1, 1, 3, 0.3])
            pts.append((Fr(round(1e4 * r * math.cos(th) * sx)), Fr(round(1e4 * r * math.sin(th)))))
        H = hull(pts)
        if len(H) >= 3 and moments(H)[0] > 0:
            return H


def all_lams(P):
    lo, hi = slopes(P)
    if lo is None or hi is None:
        return [lo if hi is None else hi]
    return [lo] if lo == hi else [lo, hi, (lo + hi) / 2]


def margins_exact(H):
    P, A = normalise(H)
    res = []
    for lam in all_lams(P):
        res.append(analyse(P, lam))
    return res


def ffloat(vs):
    """float objective for the search: Lemma 6.3 margin (min over slopes), and A."""
    try:
        H = hull([(Fr(x).limit_denominator(10 ** 9), Fr(z).limit_denominator(10 ** 9)) for x, z in vs])
        if len(H) < 3:
            return None
        R = margins_exact(H)
        A = R[0]['A']
        if A >= 2:
            return None
        return min(float(r['l63'] / G(r['A'])) for r in R), float(A), H
    except (ZeroDivisionError, AssertionError, ValueError):
        return None


def main():
    seed = int(sys.argv[1]); nrand = int(sys.argv[2]); nsearch = int(sys.argv[3])
    rng = random.Random(seed)
    worst = {}
    wbody = {}
    def upd(k, v, tag):
        if k not in worst or v < worst[k]:
            worst[k] = v; wbody[k] = tag
    nchk = 0
    bad = []
    for it in range(nrand):
        H = rand_poly(rng, rng.randint(3, 12))
        for r in margins_exact(H):
            nchk += 1
            assert r['cen1'] == 0 and r['cen2'] == 0
            upd('l63', r['l63'], 'rand%d' % it)
            for k, v in r['m'].items():
                if k.startswith('k'):
                    continue
                fam = k.rstrip('+-1')
                upd(fam, v, 'rand%d' % it)
                if v < 0:
                    bad.append((k, it, float(v)))
            if r['l63'] < 0:
                bad.append(('l63', it, float(r['l63'])))
    print('random polygons: %d (polygon, slope) cases, exact; violations: %d' % (nchk, len(bad)))
    for k in sorted(worst):
        print('  min %-6s = %.6e   (%s)' % (k, float(worst[k]), wbody[k]))
    # triangles: exact A over (1/2, 2]; the bound is attained as A -> 2?
    print('triangles through a vertex direction (A = 2 exactly):')
    for tri in ([(Fr(-2), Fr(0)), (Fr(1), Fr(-3)), (Fr(1), Fr(3))], [(Fr(-2), Fr(0)), (Fr(1), Fr(-1)), (Fr(1), Fr(5))],
                [(Fr(-2), Fr(1, 3)), (Fr(1), Fr(-2)), (Fr(1), Fr(7, 3))]):
        H = hull(tri)
        for r in margins_exact(H):
            print('   A = %s  S+ + S- + G(A) = %s  (G = %s)' % (r['A'], r['l63'], G(r['A'])))
    # adversarial search in A-bands
    bands = [(0.5, 1.0), (1.0, 1.4), (1.4, 1.7), (1.7, 1.9), (1.9, 1.98), (1.98, 2.0)]
    print('adversarial (1+1)-ES on vertices, minimising the relative slack (S+ + S- + G(A))/G(A) within each A band')
    print('(0 = the bound G is attained, < 0 = violation); exact re-check of the best polygon:')
    for lo, hi in bands:
        best = None
        for start in range(nsearch):
            n = rng.randint(3, 8)
            vs = [(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(n)]
            cur = ffloat(vs)
            step = 0.3
            if cur is None:
                continue
            def score(c):
                if c is None:
                    return 1e9
                v, A, _ = c
                pen = 0 if lo <= A <= hi else 10 + abs(A - (lo + hi) / 2)
                return v + pen
            sc = score(cur)
            for _ in range(150):
                vs2 = [(x + rng.gauss(0, step), z + rng.gauss(0, step)) for x, z in vs]
                c2 = ffloat(vs2)
                s2 = score(c2)
                if s2 <= sc:
                    vs, cur, sc = vs2, c2, s2
                    step *= 1.5
                else:
                    step *= 0.9
                step = max(step, 1e-6)
            if cur is not None and lo <= cur[1] <= hi and (best is None or cur[0] < best[0]):
                best = cur
        if best is None:
            print('   A in [%.2f, %.2f]: no feasible polygon found' % (lo, hi))
            continue
        R = margins_exact(best[2])
        mn = min(R, key=lambda r: r['l63'])
        print('   A in [%.2f, %.2f]: min relative slack %.6f: S+ + S- + G(A) = %.6e at A = %.6f, G(A) = %.6e, %d vertices; '
              'other margins min %.3e; exact sign %s' % (lo, hi, float(mn['l63'] / G(mn['A'])), float(mn['l63']), float(mn['A']), float(G(mn['A'])),
                                                          len(best[2]), float(min(v for k, v in mn['m'].items() if not k.startswith('k'))),
                                                          'OK' if all(r['l63'] >= 0 for r in R) else 'VIOLATION'))
        if any(r['l63'] < 0 for r in R):
            bad.append(('search', lo, hi))
    print('TOTAL violations:', len(bad))
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
