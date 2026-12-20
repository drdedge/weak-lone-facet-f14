"""rv_planar.py -- referee's exact test of Lemma 6.3 and of (6.12) on planar convex bodies.

Lemma 6.3 only concerns the planar convex body L: centroid 0, axial interval [-A, 1], supporting
line x = 1 at (1, 0) (after the shear).  For a rational convex polygon every quantity
(A, Z_+-, p, q, S, V, G(A), B0, C0) is rational, so every inequality is decided exactly.

Tests (all in Fractions; own code, rv_geom.clip / integ2):
  eq65   Z_+ S_+ + Z_- S_- == 0 and Z_+^2 V_+ == Z_-^2 V_-        (exact identities)
  l63    S_+ + S_- + G(A) >= 0                                      (Lemma 6.3)
  vcL    V - S^2 - C0(A') - 2 A'^2 S >= 0 when S >= 0               (6.12), also for every A' <= A
  vcU    B0(A') + (-S)_+^2 - V >= 0                                 (6.12), also for every A' <= A
  support cone: when (1, 0) is a vertex of L, both extreme admissible slopes and one in between.
Adversarial part: (1+1)-ES on the vertices minimising l63/G(A), vcL and vcU (exact evaluation).

Run:  python3 -IB rv_planar.py SEED NRANDOM NSEARCH
"""
import math
import os
import random
import sys
from fractions import Fraction as F

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rv_geom import clip, integ2  # noqa: E402


def hull(pts):
    pts = sorted(set(pts))
    if len(pts) < 3:
        return []

    def half(seq):
        h = []
        for p in seq:
            while len(h) >= 2 and ((h[-1][0] - h[-2][0]) * (p[1] - h[-2][1])
                                   - (h[-1][1] - h[-2][1]) * (p[0] - h[-2][0])) <= 0:
                h.pop()
            h.append(p)
        return h
    lo = half(pts); up = half(pts[::-1])
    return lo[:-1] + up[:-1]


def centre(P):
    a = integ2(P, lambda x, z: 1)
    cx = integ2(P, lambda x, z: x) / a
    cz = integ2(P, lambda x, z: z) / a
    return [(x - cx, z - cz) for x, z in P]


def axis_hits(P):
    """intersections of the polygon boundary with the x-axis: (x_min, x_max) and the admissible
    support slopes at the right hit (list of 1 or 2 values of lambda: x + lambda z = const)."""
    xs = []
    n = len(P)
    lams = []
    for i in range(n):
        p, q = P[i], P[(i + 1) % n]
        if (p[1] > 0 and q[1] < 0) or (p[1] < 0 and q[1] > 0):
            x = p[0] + (q[0] - p[0]) * p[1] / (p[1] - q[1])
            xs.append((x, [-(q[0] - p[0]) / (q[1] - p[1])]))
        elif p[1] == 0:
            r = P[i - 1]
            ll = []
            for a in (r, q):
                if a[1] != 0:
                    ll.append(-(a[0] - p[0]) / (a[1] - p[1]))
            xs.append((p[0], ll))
    xs.sort(key=lambda t: t[0])
    return xs[0][0], xs[-1][0], xs[-1][1]


def z_hits(P):
    zs = []
    n = len(P)
    for i in range(n):
        p, q = P[i], P[(i + 1) % n]
        if (p[0] > 0 and q[0] < 0) or (p[0] < 0 and q[0] > 0):
            zs.append(p[1] + (q[1] - p[1]) * p[0] / (p[0] - q[0]))
        elif p[0] == 0:
            zs.append(p[1])
    return min(zs), max(zs)


def Gq(a):
    return F(3, 16) * max(2 - a, 0) ** 2 * (1 + 3 / a ** 2 + 2 / a ** 3) ** 2


def evaluate(P, lam_choice=0, thetas=()):
    """P: convex polygon with exact centroid 0 (rational).  Returns dict of exact margins."""
    xmin, xmax, lams = axis_hits(P)
    P = [(x / xmax, z) for x, z in P]
    lams = sorted(l / xmax for l in lams)
    if len(lams) == 1:
        lam = lams[0]
    else:
        lam = [lams[0], lams[-1], (lams[0] + lams[-1]) / 2][lam_choice % 3]
    P = [(x + lam * z, z) for x, z in P]
    assert max(x for x, z in P) == 1, 'x = 1 is not a supporting line'
    xmin, xmax, _ = axis_hits(P)
    assert xmax == 1
    A = -xmin
    zm, zp = z_hits(P)
    Z = {1: zp, -1: -zm}
    assert Z[1] > 0 and Z[-1] > 0 and A > 0
    S = {}; V = {}; pq = {}
    for sg in (1, -1):
        K = clip(P, F(0), F(sg), F(0))
        K = [(x, sg * z / Z[sg]) for x, z in K]
        p = 6 * integ2(clip(K, F(1), F(0), F(0)), lambda x, u: x)
        q = 6 * integ2(clip(K, F(-1), F(0), F(0)), lambda x, u: -x)
        V[sg] = 24 * integ2(K, lambda x, u: u)
        S[sg] = p - q
        pq[sg] = (p, q)
    assert Z[1] * S[1] + Z[-1] * S[-1] == 0, '(6.5a) fails: polygon not centred?'
    assert Z[1] ** 2 * V[1] == Z[-1] ** 2 * V[-1], '(6.5b) fails'
    out = dict(A=A, l63=S[1] + S[-1] + Gq(A), G=Gq(A), vcL=None, vcU=None, S=S, V=V, Z=Z, pq=pq)
    for th in (F(1),) + tuple(thetas):
        a = th * A
        Ps = 3 + 2 / a; B0 = Ps * Ps + 3 + 4 * a; C0 = a ** 4 + 3 + 4 * a
        for sg in (1, -1):
            if S[sg] >= 0:
                m = V[sg] - S[sg] ** 2 - C0 - 2 * a * a * S[sg]
                out['vcL'] = m if out['vcL'] is None else min(out['vcL'], m)
            m = B0 + max(-S[sg], 0) ** 2 - V[sg]
            out['vcU'] = m if out['vcU'] is None else min(out['vcU'], m)
    return out


def rand_poly(rs, n, den=1000):
    while True:
        ex = rs.uniform(.2, 5)
        ph = rs.uniform(0, 6.283)
        pts = []
        for _ in range(n):
            a = rs.uniform(0, 6.283)
            r = rs.uniform(.3, 1) if rs.random() < .5 else 1.0
            x, z = r * math.cos(a) * ex, r * math.sin(a)
            x, z = x * math.cos(ph) - z * math.sin(ph), x * math.sin(ph) + z * math.cos(ph)
            pts.append((F(round(x * den), den), F(round(z * den), den)))
        H = hull(pts)
        if len(H) >= 3:
            return centre(H)


def vertex_on_axis(P, k):
    """shear z -> z - (v_z/v_x) x so that vertex k lies on the positive x-axis (if v_x > 0)."""
    v = P[k]
    if v[0] <= 0:
        return None
    m = v[1] / v[0]
    return [(x, z - m * x) for x, z in P]


def main():
    seed, nrand, nsearch = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    print('cmd:', ' '.join(sys.argv))
    rs = random.Random(seed)
    th = (F(1, 2), F(9, 10), F(1, 10))
    worst = {}
    viol = 0

    def note(o, tag):
        nonlocal viol
        for key in ('l63', 'vcL', 'vcU'):
            v = o[key]
            if v is None:
                continue
            if v < 0:
                viol += 1
                print('VIOLATION', key, float(v), tag)
            if key not in worst or v < worst[key][0]:
                worst[key] = (v, float(o['A']), tag)
        if o['G'] > 0:
            rel = o['l63'] / o['G']
            if 'rel' not in worst or rel < worst['rel'][0]:
                worst['rel'] = (rel, float(o['A']), tag)
    amin, amax = 9, 0
    for it in range(nrand):
        P = rand_poly(rs, rs.randint(3, 9))
        o = evaluate(P, 0, th)
        note(o, 'rand%d' % it)
        amin = min(amin, float(o['A'])); amax = max(amax, float(o['A']))
        if it % 4 == 0:                      # support-cone case: a vertex at (1, 0)
            Q = vertex_on_axis(P, rs.randrange(len(P)))
            if Q is not None:
                for c in range(3):
                    note(evaluate(Q, c, th), 'rand%d/vertex/lam%d' % (it, c))
    print('random polygons: %d, A range [%.4f, %.4f]' % (nrand, amin, amax))
    # exact special families
    tri = centre([(F(-2), F(0)), (F(1), F(1)), (F(1), F(-1))])
    o = evaluate(tri); note(o, 'triangle A=2')
    print('triangle with vertex (-2,0): A = %s, l63 = %s, G = %s' % (o['A'], o['l63'], o['G']))
    for k in range(1, 40):
        # thin triangles and trapezoids through the whole range of A
        a = F(k, 20)
        for Q in ([(F(-1), F(0)), (F(1), a), (F(1), -a / 3)], [(F(0), F(1)), (F(3), F(0)), (F(0), -a)],
                  [(F(-1), F(-1)), (F(2), F(-1)), (a, F(1)), (F(-1), F(1))],
                  [(F(-3), a / 7), (F(1), F(2)), (F(2), F(0)), (F(1), -a)]):
            H = hull(Q)
            if len(H) >= 3:
                note(evaluate(centre(H), 0, th), 'family k=%d' % k)
    # adversarial searches
    for target in ('rel', 'vcL', 'vcU'):
        best = None
        for st in range(6):
            n = rs.randint(3, 7)
            P = rand_poly(rs, n, 200)
            raw = [(float(x), float(z)) for x, z in P]

            def val(raw):
                H = hull([(F(round(x * 10 ** 4), 10 ** 4), F(round(z * 10 ** 4), 10 ** 4)) for x, z in raw])
                if len(H) < 3:
                    return None, None
                try:
                    o = evaluate(centre(H), 0, th)
                except (AssertionError, ZeroDivisionError, IndexError):
                    return None, None
                if target == 'rel':
                    return (o['l63'] / o['G'] if o['G'] > 0 else None), o
                return o[target], o
            cur, o = val(raw)
            step = .2
            for it in range(nsearch):
                new = [(x + step * rs.gauss(0, 1), z + step * rs.gauss(0, 1)) for x, z in raw]
                if rs.random() < .1 and len(new) < 9:
                    new.append((rs.gauss(0, 1), rs.gauss(0, 1)))
                v, o2 = val(new)
                if v is None:
                    continue
                note(o2, 'search-%s' % target)
                if cur is None or v < cur:
                    raw, cur, o = new, v, o2
                else:
                    step = max(step * .985, 1e-4)
            if cur is not None and (best is None or cur < best[0]):
                best = (cur, o)
        print('search %-4s: min %.6e at A = %.6f (S+ = %.5f, S- = %.5f)'
              % (target, float(best[0]), float(best[1]['A']), float(best[1]['S'][1]), float(best[1]['S'][-1])))
        sys.stdout.flush()
    print('--- smallest exact margins (value, A, where)')
    for key in sorted(worst):
        print('%-4s %.9e  A=%.6f  %s' % (key, float(worst[key][0]), worst[key][1], worst[key][2]))
    print('violations: %d' % viol)
    print('rc=%d' % (1 if viol else 0))


if __name__ == '__main__':
    main()
