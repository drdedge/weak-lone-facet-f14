"""Exact check of C5 (sector integration with integer outward rounding).

Usage: python3 -IBS c5_check.py ARCHIVE_ROOT [trials] [seed]
  ARCHIVE_ROOT = directory holding research/f13_final from `git archive 423da1f6`.

The pinned functions are NOT imported.  Their source text is read from the
archive, the single function definitions are cut out with `ast`, and each is
executed alone in a namespace holding only T, up, isqrt and a stub `cover`
whose trial() returns our random trial points (README 1.4).  No module-level
code of any reader runs.  Every comparison is against an exact rational
integral computed here from first principles.

Parts
  F  fan exactness: for every integer t in 1..999 (tau = t*T/1000) the fan rays
     of late_direct.grid (N = 80) and of the anchor39/third39 charts (N = 100)
     satisfy H(W_l) = -(T - |x_l|) exactly and det(W_l, W_{l+1}) = -T^2/N exactly,
     and the end rays lie on H = 0.
  N  negative side: for random polar row sets, random upper supports u_l >= G(W_l)
     and random trial points, each pinned reprice (paths/price.py,
     turns/anchor39.py with clamp False/True, turns/third39.py) and
     late_direct.negative give at most T * 4 * int_{K cap E, H<0} H^2 (exact).
  P  positive side: late_direct.squareprice(tau, pts) >= T * 32 * int over the
     first quadrant of {x : p.x <= 1 for all p in pts} of H^2 (exact), and the
     two tail formulas of late_direct.pos equal the exact tail integrals.
  C  negative controls: the constant 3N/2 instead of 3N, and supports scaled by 0.9,
     must be detected.
"""
import ast, random, sys
from fractions import Fraction as Fr
from math import isqrt
from pathlib import Path

T = 64_000_000_000
def up(a, b): return -(-a//b)

def extract(path, name):
    src = Path(path).read_text()
    tree = ast.parse(src)
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name == name:
            return ast.get_source_segment(src, node)
    raise KeyError(name)

class Stub:
    pts = []
    def trial(self): return self.pts

def load(root):
    W = Path(root)/'research/f13_final'
    fns = {}
    for key, rel, name in [('price', 'paths/price.py', 'reprice'),
                           ('anchor39', 'turns/anchor39.py', 'reprice'),
                           ('third39', 'turns/third39.py', 'reprice'),
                           ('negative', 'forks/late_direct.py', 'negative'),
                           ('square', 'forks/late_direct.py', 'squareprice')]:
        code = extract(W/rel, name)
        ns = {'T': T, 'up': up, 'isqrt': isqrt, 'cover': Stub(), 'N': 80}
        exec(compile(code, '%s:%s' % (rel, name), 'exec'), ns)
        fns[key] = (ns[name], ns)
    return fns

# ---------------- exact planar geometry ----------------
def polygon(rows):
    """Vertices (ccw) of {x : a.x <= 1 for a in rows}, rows real Fractions; must be bounded."""
    import math
    lines = [(Fr(a), Fr(b)) for a, b in rows]
    verts = []
    for i in range(len(lines)):
        for j in range(i+1, len(lines)):
            (a1, b1), (a2, b2) = lines[i], lines[j]
            det = a1*b2 - a2*b1
            if det == 0: continue
            x = (b2 - b1)/det
            y = (a1 - a2)/det
            if all(a*x + b*y <= 1 for a, b in lines):
                verts.append((x, y))
    verts = list(set(verts))
    assert len(verts) >= 3
    cx = sum(v[0] for v in verts)/len(verts); cy = sum(v[1] for v in verts)/len(verts)
    verts.sort(key=lambda v: math.atan2(float(v[1] - cy), float(v[0] - cx)))
    return verts

def clip(poly, a, b, c):
    """Keep a x + b y <= c (exact Sutherland-Hodgman)."""
    out = []
    n = len(poly)
    for i in range(n):
        P, Q = poly[i], poly[(i+1) % n]
        fp, fq = a*P[0] + b*P[1] - c, a*Q[0] + b*Q[1] - c
        if fp <= 0: out.append(P)
        if (fp < 0 < fq) or (fq < 0 < fp):
            s = fp/(fp - fq)
            out.append((P[0] + s*(Q[0] - P[0]), P[1] + s*(Q[1] - P[1])))
    return out

def int_sq(poly, h):
    """Exact integral of (h.x)^2 over a convex polygon (fan from vertex 0)."""
    if len(poly) < 3: return Fr(0)
    tot = Fr(0)
    P0 = poly[0]
    for i in range(1, len(poly) - 1):
        P, Q = poly[i], poly[i+1]
        area = ((P[0] - P0[0])*(Q[1] - P0[1]) - (Q[0] - P0[0])*(P[1] - P0[1]))/2
        f = [h[0]*V[0] + h[1]*V[1] for V in (P0, P, Q)]
        tot += abs(area)*(f[0]**2 + f[1]**2 + f[2]**2 + f[0]*f[1] + f[0]*f[2] + f[1]*f[2])/6
    return tot

# ---------------- fans ----------------
def fan_late(tau, N=80):
    out = []
    for l in range(-N, N+1):
        x = l*T//N
        z = -T + abs(x) - tau*x//T
        out.append((z, x))
    return out

def fan_anchor(tau):
    out = []
    for idx in range(-100, 101):
        x = idx*T//100
        z = abs(x) - T - tau*x//T
        out.append((z, x))
    return out

def part_F():
    assert T % (1000*80) == 0 and T % (1000*100) == 0
    for t in range(1, 1000):
        tau = t*T//1000
        assert tau*1000 == t*T
        for fan, N in ((fan_late(tau), 80), (fan_anchor(tau), 100)):
            for z, x in fan:
                assert z*T + tau*x == -(T - abs(x))*T          # H = z + tau x / T exactly
            for (z, x), (v, y) in zip(fan, fan[1:]):
                assert z*y - v*x == -T*T//N
            assert fan[0][0]*T + tau*fan[0][1] == 0 and fan[-1][0]*T + tau*fan[-1][1] == 0
    print('F: fans exact for all t = 1..999 (H = -(T-|x|), det = -T^2/N, ends on H = 0)', flush=True)

def random_rows(rnd, tau):
    """Polar rows (integers, |row| <= T) with a bounded section; root (T, 0) included."""
    import math
    rows = [(T, 0)]
    while True:
        for _ in range(rnd.randint(3, 7)):
            ang = rnd.uniform(0, 6.283)
            r = rnd.uniform(.25, 1)
            rows.append((int(T*r*math.cos(ang)), int(T*r*math.sin(ang))))
        # bounded section <=> 0 interior to conv(rows) <=> consecutive angular gaps < pi (exact cross test)
        srt = sorted(set(rows), key=lambda p: math.atan2(p[1], p[0]))
        if len(srt) >= 3 and all(srt[i][0]*srt[(i+1) % len(srt)][1] - srt[i][1]*srt[(i+1) % len(srt)][0] > 0
                                 for i in range(len(srt))):
            real = [(Fr(a, T), Fr(b, T)) for a, b in rows]
            return rows, polygon(real)
        rows = rows[:1]

def exact_negative(poly, tau):
    h = (Fr(1), Fr(tau, T))            # H = Z + tau X (real)
    neg = clip(poly, h[0], h[1], Fr(0))
    return int_sq(neg, h)

def exact_positive_quadrant(pts, tau):
    real = [(Fr(a, T), Fr(b, T)) for a, b in pts]
    # region: Z >= 0, X >= 0, p.x <= 1; bounded since some p has p_z>0 and some p_x>0
    big = Fr(10**6)
    poly = [(Fr(0), Fr(0)), (big, Fr(0)), (big, big), (Fr(0), big)]
    for a, b in real:
        poly = clip(poly, a, b, Fr(1))
    return int_sq(poly, (Fr(1), Fr(tau, T)))

def part_N(fns, trials, rnd):
    worst = {}
    for trial in range(trials):
        tau = rnd.randint(30, 900)*T//1000
        rows, poly = random_rows(rnd, tau)
        exact = T*4*exact_negative(poly, tau)
        for key in ('price', 'anchor39', 'third39', 'negative'):
            fan = fan_late(tau) if key == 'negative' else fan_anchor(tau)
            G = [max(a*z + b*x for a, b in rows) for z, x in fan]    # T * support (T units * T)
            assert all(g > 0 for g in G)
            ub = [up(g, T) + (0 if rnd.random() < .5 else rnd.randint(0, T//50)) for g in G]
            stub = fns[key][1]['cover']
            # trial points choose tangents only: all rows (so c > 0) plus random extras
            stub.pts = list(rows) + [(rnd.randint(-T, T), rnd.randint(-T, T)) for _ in range(rnd.randint(0, 4))]
            if key == 'negative':
                val = fns[key][0]([(z, x, u) for (z, x), u in zip(fan, ub)])
            elif key == 'price':
                val = fns[key][0]([(z, x, u, 0) for (z, x), u in zip(fan, ub)])[0]
            else:
                clamp = rnd.random() < .5
                val = fns[key][0]([(z, x, u, 0) for (z, x), u in zip(fan, ub)], clamp)[0]
            assert val <= exact, ('C5 negative side exceeds exact integral', key, trial, val, float(exact))
            # tight comparison: the exact inner-triangle sum over the same fan with the same
            # integer supports, computed geometrically (int_sq over each triangle 0, W/u, W'/v)
            hreal = (Fr(1), Fr(tau, T))
            fansum = Fr(0)
            for (z, x), (v, y), uu, vv in zip(fan, fan[1:], ub, ub[1:]):
                P1 = (Fr(z, uu), Fr(x, uu)); P2 = (Fr(v, vv), Fr(y, vv))
                fansum += int_sq([(Fr(0), Fr(0)), P1, P2], hreal)
            fansum *= 4*T
            assert fansum <= exact
            if key == 'negative':
                assert fansum - len(fan) <= val <= fansum, ('negative(): not the floored fan sum', trial)
            else:
                # the tangent sum is below the fan sum (convexity), whatever the trial points
                assert val <= fansum, ('tangent bound above the fan sum', key, trial)
            if exact > 0:
                worst[key] = max(worst.get(key, Fr(0)), Fr(val)/exact)
    print('N: %d random sections; every pinned lower bound <= T*4*int_{H<0} H^2 (exact); '
          'max ratio: %s' % (trials, ', '.join('%s %.6f' % (k, float(v)) for k, v in sorted(worst.items()))),
          flush=True)

def part_P(fns, trials, rnd):
    sq = fns['square'][0]
    worst = Fr(10**9); used = 0
    for trial in range(trials):
        tau = rnd.randint(30, 900)*T//1000
        pts = [(T, 0)]
        for _ in range(rnd.randint(1, 5)):
            pts.append((rnd.randint(-T//3, T), rnd.randint(1, T)))
        # squareprice asserts positive supports at winner endpoints; keep instances it accepts
        try:
            val = sq(tau, pts)
        except AssertionError:
            continue
        exact = T*32*exact_positive_quadrant(pts, tau)
        assert val >= exact, ('squareprice below exact', trial, val, float(exact))
        assert val - exact <= len(pts)**2, ('squareprice not the exact sum rounded up', trial)
        worst = min(worst, Fr(val)/exact); used += 1
    # tails of late_direct.pos (lines 136-139) against the exact tail regions
    for trial in range(trials):
        tau = rnd.randint(30, 900)*T//1000
        az, ax = rnd.randint(-T//2, T), rnd.randint(T//10, T)
        tail = ax*T - tau*az
        if tail <= 0: continue
        y1 = up(8*T*T, 3*tau)
        y2 = up(8*T**3*tau**3, 3*ax**3*tail)
        big = Fr(10**6); tr = Fr(tau, T)
        left = [(Fr(0), Fr(0)), (Fr(1), Fr(0)), (Fr(1), -big), (Fr(0), -big)]
        left = clip(left, -Fr(1), -tr, Fr(0))                 # H >= 0
        right = [(Fr(0), Fr(0)), (Fr(0), big), (-big, big), (-big, Fr(0))]
        right = clip(right, -Fr(1), -tr, Fr(0))
        right = clip(right, Fr(az, T), Fr(ax, T), Fr(1))
        e1, e2 = T*32*int_sq(left, (Fr(1), tr)), T*32*int_sq(right, (Fr(1), tr))
        assert y1 >= e1 and y1 - e1 < 1, ('left tail', trial)
        assert y2 >= e2 and y2 - e2 < 1, ('right tail', trial)
    print('P: %d squareprice instances (of %d drawn) >= T*32*int_quadrant H^2 (exact) and within '
          '#pairs units of it (min ratio %.12f); tails 8T^2/(3tau), 8T^3tau^3/(3ax^3 tail) are the exact '
          'tail integrals rounded up' % (used, trials, float(worst)), flush=True)

def part_C(fns, root, rnd):
    # (i) the sector constant 3N replaced by 3N/2 (twice the price) must exceed the exact integral
    # (ii) supports scaled by .9 (an outer, not an inner, polygon) must exceed it somewhere
    code = extract(Path(root)/'research/f13_final/forks/late_direct.py', 'negative')
    ns = {'T': T, 'up': up, 'N': 40}
    exec(compile(code, 'control', 'exec'), ns)
    wrong = ns['negative']
    hit1 = hit2 = False
    for trial in range(200):
        tau = rnd.randint(30, 900)*T//1000
        rows, poly = random_rows(rnd, tau)
        exact = T*4*exact_negative(poly, tau)
        fan = fan_late(tau)
        G = [max(a*z + b*x for a, b in rows) for z, x in fan]
        ub = [up(g, T) for g in G]
        if wrong([(z, x, u) for (z, x), u in zip(fan, ub)]) > exact: hit1 = True
        val2 = fns['negative'][0]([(z, x, max(1, 9*u//10)) for (z, x), u in zip(fan, ub)])
        if val2 > exact: hit2 = True
        if hit1 and hit2: break
    assert hit1 and hit2
    print('C: negative controls detected (constant 3N/2 instead of 3N; supports scaled by .9)', flush=True)

def main():
    root = sys.argv[1]
    trials = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    rnd = random.Random(seed)
    fns = load(root)
    part_F()
    part_N(fns, trials, rnd)
    part_P(fns, trials, rnd)
    part_C(fns, root, rnd)
    print('C5 check PASS', flush=True)

if __name__ == '__main__':
    main()
