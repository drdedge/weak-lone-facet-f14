"""turncost.py: checks for Lemma 4.6 (principles.tex:1609-1686, 'Intermediate directions'),
equations (4.18) turn1, (4.19) turn2 and (4.20) turn-dual (PDF numbering), and for its
specialisation a:slopeformula (arms.tex:1186-1217).

Part A (exact, Fractions in the field Q(rho), rho^2 = 1 + h^2): for rational h and every
composition t of j with j*theta < pi:
  A1 the leading-minor formula det H_[1,r] = h^r sin(t_{r+1} theta) / prod_{nu <= r+1} sin(m_nu theta),
     computed by the tridiagonal recurrence (so H is positive definite: every sine is > 0);
  A2 stationarity d_{m_i} X_{i-1} + d_{m_{i+1}} X_{i+1} = H_ii X_i (both coordinates);
  A3 E(X) = d_j (n0.np - c_j) as an identity in a = n0.np (checked at two values; E(X) is affine in a);
  A4 the a:slopeformula constants for p = 2, t_1 = m = j-2: P_0 = H_11 = h B_j/(B_m B_2),
     R_0 = X_1, P_0 alpha_1 = h Q^{m/2}/B_m, P_0 beta_1 = h Q/B_2, d_j c_j = h A_j/B_j, d_j = h Q^{j/2}/B_j.
Part B (mpmath, 40 digits): random weak comparison chains in R^3 (including ties q_i.q_{i-1} = |q_i|^2
  and repeated vectors), random compositions and theta in (0, pi/j): margins of (4.18), (4.19),
  (4.20) must be >= 0.  Equality family: bent equal-turn chains (non-planar, every comparison tight)
  give equality in (4.18) and (4.19) with W != 0.
Negative controls (--neg): on the equality family, H scaled by 1.01 must violate (4.18); dropping the
  -1/2 z H^-1 z term must violate (4.20) for some multiplier; theta replaced by a value > pi/j breaks
  the hypothesis (sin(j theta) <= 0) and (4.18) fails on some chain.

usage: python -BEs -I turncost.py [--neg] [samples] [seed]
"""
import sys, random, itertools
from fractions import Fraction as Fr
import mpmath as mp

NEG = '--neg' in sys.argv
ARGS = [a for a in sys.argv[1:] if not a.startswith('--')]
SAMPLES = int(ARGS[0]) if ARGS else 3000
SEED = int(ARGS[1]) if len(ARGS) > 1 else 11
mp.mp.dps = 40
OUT = []


def log(s):
    OUT.append(s)
    print(s, flush=True)


# ---------------------------------------------------------------- Part A: exact algebra in Q(rho)
class R:
    """a + b rho with rho^2 = Qv (a, b Fractions)"""
    Qv = None

    def __init__(self, a, b=0):
        self.a, self.b = Fr(a), Fr(b)

    def __add__(s, o):
        o = o if isinstance(o, R) else R(o)
        return R(s.a + o.a, s.b + o.b)

    __radd__ = __add__

    def __neg__(s):
        return R(-s.a, -s.b)

    def __sub__(s, o):
        return s + (-(o if isinstance(o, R) else R(o)))

    def __rsub__(s, o):
        return R(o) - s

    def __mul__(s, o):
        o = o if isinstance(o, R) else R(o)
        return R(s.a * o.a + s.b * o.b * R.Qv, s.a * o.b + s.b * o.a)

    __rmul__ = __mul__

    def inv(s):
        n = s.a * s.a - s.b * s.b * R.Qv
        assert n != 0
        return R(s.a / n, -s.b / n)

    def __truediv__(s, o):
        o = o if isinstance(o, R) else R(o)
        return s * o.inv()

    def __rtruediv__(s, o):
        return R(o) * s.inv()

    def __eq__(s, o):
        o = o if isinstance(o, R) else R(o)
        return s.a == o.a and s.b == o.b

    def __hash__(s):
        return hash((s.a, s.b))


def cplx(m, h):
    x, y = Fr(1), Fr(0)
    for _ in range(m):
        x, y = x - y * h, y + x * h
    return x, y


def rho_pow(m):
    Qv = R.Qv
    return R(Qv ** (m // 2)) if m % 2 == 0 else R(0, Qv ** (m // 2))


def exact_part():
    count = {'A1': 0, 'A2': 0, 'A3': 0, 'A4': 0}
    for h in (Fr(1, 10), Fr(1, 4), Fr(1, 3), Fr(1, 2), Fr(3, 4), Fr(2, 7)):
        R.Qv = 1 + h * h
        jmax = 2
        while True:
            j = jmax + 1
            if j * h < 6 and all(cplx(l, h)[1] > 0 for l in range(1, j + 1)):
                jmax = j
            else:
                break
        jmax = min(jmax, 9)
        sinr = lambda m: R(cplx(m, h)[1]) / rho_pow(m)
        cosr = lambda m: R(cplx(m, h)[0]) / rho_pow(m)
        d = lambda m: R(h) / sinr(m)
        c = cosr
        for j in range(2, jmax + 1):
            assert j * h < 6 and all(cplx(l, h)[1] > 0 for l in range(1, j + 1))   # 0 < j theta < pi
            for cuts in itertools.chain.from_iterable(itertools.combinations(range(1, j), r) for r in range(j)):
                t = (0,) + cuts + (j,)
                p = len(t) - 1
                m = [t[i] - t[i - 1] for i in range(1, p + 1)]          # m[0] = m_1
                Hd = [d(m[i - 1]) * c(m[i - 1]) + d(m[i]) * c(m[i]) for i in range(1, p)]
                Ho = [-d(m[i]) for i in range(1, p - 1)]                  # H_{i,i+1}
                # A1 leading minors
                D = [R(1)]
                for r in range(1, p):
                    v = Hd[r - 1] * D[r - 1]
                    if r >= 2:
                        v = v - Ho[r - 2] * Ho[r - 2] * D[r - 2]
                    D.append(v)
                    want = R(h ** r) * sinr(t[r + 1])
                    for nu in range(1, r + 2):
                        want = want / sinr(m[nu - 1])
                    assert v == want, ('A1', h, t, r)
                    count['A1'] += 1
                # stationary X_i = alpha_i n0 + beta_i np
                al = [sinr(j - t[i]) / sinr(j) if 0 < t[i] < j else None for i in range(p + 1)]
                be = [sinr(t[i]) / sinr(j) if 0 < t[i] < j else None for i in range(p + 1)]
                al[0], be[0], al[p], be[p] = R(1), R(0), R(0), R(1)
                for i in range(1, p):
                    for co in (al, be):
                        assert d(m[i - 1]) * co[i - 1] + d(m[i]) * co[i + 1] == Hd[i - 1] * co[i], ('A2', h, t, i)
                    count['A2'] += 1
                # A3 E(X) = d_j (a - c_j)
                for a in (Fr(0), Fr(1, 3)):
                    dot = lambda i, k: al[i] * al[k] + be[i] * be[k] + (al[i] * be[k] + be[i] * al[k]) * a
                    E = R(0)
                    for i in range(1, p + 1):
                        E = E + d(m[i - 1]) * (dot(i - 1, i) - c(m[i - 1]) * (dot(i - 1, i - 1) + dot(i, i)) / 2)
                    assert E == d(j) * (R(a) - c(j)), ('A3', h, t, a)
                    count['A3'] += 1
                # A4 slope-formula constants
                if p == 2 and t[1] == j - 2 and j >= 3:
                    mm = j - 2
                    Aj, Bj = cplx(j, h)
                    Am, Bm = cplx(mm, h)
                    A2, B2 = cplx(2, h)
                    P0 = R(h * Bj / (Bm * B2))
                    assert Hd[0] == P0
                    assert al[1] == sinr(2) / sinr(j) and be[1] == sinr(mm) / sinr(j)
                    assert P0 * al[1] == R(h) * rho_pow(mm) / Bm and P0 * be[1] == R(h * R.Qv / B2)
                    assert d(j) * c(j) == R(h * Aj / Bj) and d(j) == R(h) * rho_pow(j) / Bj
                    count['A4'] += 1
    log(f'Part A exact (Q(rho)): leading minors {count["A1"]}, stationarity {count["A2"]}, '
        f'E(X) identities {count["A3"]}, slope-formula constant sets {count["A4"]}: ALL PASS')


# ---------------------------------------------------------------- Part B: chains in R^3 (mpmath)
def vec(*x):
    return mp.matrix([mp.mpf(v) for v in x])


def dotv(a, b):
    return sum(a[i] * b[i] for i in range(3))


def norm(a):
    return mp.sqrt(dotv(a, a))


def rnd_unit(rng):
    while True:
        v = vec(rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1))
        if norm(v) > 1e-3:
            return v / norm(v)


def weak_chain(rng, j):
    q = [rnd_unit(rng) * mp.mpf(rng.uniform(.5, 2))]
    for _ in range(1, j):
        r = rng.random()
        prev = q[-1]
        if r < .15:
            q.append(prev)                                   # repeated vector (tie, padding)
        else:
            xi = 1 if r < .45 else mp.mpf(rng.random()) ** .5    # xi = 1: tie q.p = |q|^2
            q.append(prev / 2 + rnd_unit(rng) * (norm(prev) / 2) * xi)
    return q


def compositions(j, rng):
    cuts = sorted(rng.sample(range(1, j), rng.randint(0, j - 1)))
    return (0,) + tuple(cuts) + (j,)


def lemma_margins(q, Y, t, theta, Hscale=1, zs=None, drop_dual=False):
    j = t[-1]
    p = len(t) - 1
    m = [t[i] - t[i - 1] for i in range(1, p + 1)]
    h = mp.tan(theta)
    cm = lambda k: mp.cos(k * theta)
    dm = lambda k: h / mp.sin(k * theta)
    n = [q[t[i]] / norm(q[t[i]]) for i in range(p)] + [Y / norm(Y)]
    T = dotv(q[j - 1], Y) / (norm(q[0]) * norm(Y) * mp.cos(theta) ** j)
    assert T > 0
    X = [n[0]] + [(mp.sin((j - t[i]) * theta) * n[0] + mp.sin(t[i] * theta) * n[p]) / mp.sin(j * theta)
                  for i in range(1, p)] + [n[p]]
    W = [n[i] - X[i] for i in range(1, p)]
    H = mp.zeros(max(p - 1, 1), max(p - 1, 1))
    for i in range(1, p):
        H[i - 1, i - 1] = dm(m[i - 1]) * cm(m[i - 1]) + dm(m[i]) * cm(m[i])
        if i < p - 1:
            H[i - 1, i] = H[i, i - 1] = -dm(m[i])
    H = H * Hscale
    quad = mp.mpf(0)
    for a in range(p - 1):
        for b in range(p - 1):
            quad += H[a, b] * dotv(W[a], W[b])
    lin = dm(j) * (dotv(n[0], n[p]) - cm(j))
    m418 = lin - quad / 2 - p * (T ** (mp.mpf(1) / p) - 1)
    m419 = 1 / T - (1 - lin + quad / 2)
    m420 = None
    if zs is not None and p >= 2:
        Hi = H ** -1
        rhs = sum(dotv(zs[a], X[a + 1]) for a in range(p - 1))
        if not drop_dual:
            rhs -= sum(Hi[a, b] * dotv(zs[a], zs[b]) for a in range(p - 1) for b in range(p - 1)) / 2
        m420 = quad / 2 - rhs
    return m418, m419, m420


def perp_multiplier(rng, n, scale):
    v = rnd_unit(rng)
    v = v - n * dotv(v, n)
    return v * mp.mpf(scale)


def bent_chain(rng, t, theta):
    """equal turns theta inside each segment, every comparison an equality, non-planar segment
    directions: then T = 1 and (4.18), (4.19) hold with equality while W != 0."""
    j = t[-1]
    p = len(t) - 1
    n0 = rnd_unit(rng)
    dirs = [n0]
    for i in range(1, p + 1):
        ang = (t[i] - t[i - 1]) * theta
        w = rnd_unit(rng)
        w = w - dirs[-1] * dotv(w, dirs[-1])
        w = w / norm(w)
        dirs.append(dirs[-1] * mp.cos(ang) + w * mp.sin(ang))
    q = [n0]
    for i in range(1, p + 1):
        a, b = dirs[i - 1], dirs[i]
        ang = (t[i] - t[i - 1]) * theta
        perp = (b - a * mp.cos(ang)) / mp.sin(ang)
        for s in range(1, t[i] - t[i - 1] + 1):
            if t[i - 1] + s > j - 1:
                break
            u = a * mp.cos(s * theta) + perp * mp.sin(s * theta)
            q.append(u * norm(q[-1]) * mp.cos(theta))
    assert len(q) == j
    return q, dirs[p]


def float_part():
    rng = random.Random(SEED)
    worst = [mp.inf, mp.inf, mp.inf]
    bad = 0
    for it in range(SAMPLES):
        j = rng.randint(2, 8)
        q = weak_chain(rng, j)
        for a in range(1, j):                                   # weak comparison (with tolerance)
            assert dotv(q[a], q[a - 1]) - dotv(q[a], q[a]) > -mp.mpf(10) ** -35
        while True:
            Y = rnd_unit(rng) * mp.mpf(rng.uniform(.2, 3))
            if dotv(q[j - 1], Y) > 0:
                break
        t = compositions(j, rng)
        theta = mp.mpf(rng.uniform(.02, .98)) * mp.pi / j
        p = len(t) - 1
        zs = [perp_multiplier(rng, q[t[i]] / norm(q[t[i]]), rng.uniform(-3, 3)) for i in range(1, p)]
        res = lemma_margins(q, Y, t, theta, zs=zs)
        for k, v in enumerate(res):
            if v is not None:
                worst[k] = min(worst[k], v)
                bad += v < -mp.mpf(10) ** -30
    log(f'Part B random weak chains ({SAMPLES}, seed {SEED}, ties ~45 %): least margins '
        f'(4.18) {mp.nstr(worst[0], 5)}, (4.19) {mp.nstr(worst[1], 5)}, (4.20) {mp.nstr(worst[2], 5)}; '
        f'violations {bad}')
    # equality family
    worst_eq = [mp.inf, -mp.inf]
    wnorm = mp.inf
    for it in range(300):
        j = rng.randint(3, 8)
        t = compositions(j, rng)
        if len(t) < 3:
            t = (0, 1, j)
        theta = mp.mpf(rng.uniform(.05, .95)) * mp.pi / j
        q, Y = bent_chain(rng, t, theta)
        m418, m419, _ = lemma_margins(q, Y, t, theta)
        worst_eq[0] = min(worst_eq[0], m418, m419)
        worst_eq[1] = max(worst_eq[1], abs(m418), abs(m419))
        p = len(t) - 1
        n = [q[t[i]] / norm(q[t[i]]) for i in range(p)] + [Y / norm(Y)]
        X1 = (mp.sin((j - t[1]) * theta) * n[0] + mp.sin(t[1] * theta) * n[p]) / mp.sin(j * theta)
        wnorm = min(wnorm, norm(n[1] - X1))
    log(f'equality family (300 bent equal-turn chains): |margin| <= {mp.nstr(worst_eq[1], 3)} '
        f'(equality), least |W_1| = {mp.nstr(wnorm, 3)} (> 0: the quadratic term is active and sharp)')
    return bad == 0 and worst_eq[1] < mp.mpf(10) ** -25


def neg_part():
    rng = random.Random(SEED + 1)
    v1 = 0
    for it in range(100):
        j = rng.randint(3, 8)
        t = compositions(j, rng)
        if len(t) < 3:
            t = (0, 1, j)
        theta = mp.mpf(rng.uniform(.05, .95)) * mp.pi / j
        q, Y = bent_chain(rng, t, theta)
        m418, _, _ = lemma_margins(q, Y, t, theta, Hscale=mp.mpf('1.01'))
        v1 += m418 < 0
    log(f'NEG (H x 1.01 on the equality family): (4.18) violated in {v1}/100')
    v2 = 0
    for it in range(200):
        j = rng.randint(3, 8)
        q = weak_chain(rng, j)
        while True:
            Y = rnd_unit(rng)
            if dotv(q[j - 1], Y) > 0:
                break
        t = compositions(j, rng)
        if len(t) < 3:
            t = (0, 1, j)
        theta = mp.mpf(rng.uniform(.1, .9)) * mp.pi / j
        p = len(t) - 1
        zs = [perp_multiplier(rng, q[t[i]] / norm(q[t[i]]), rng.uniform(5, 40)) for i in range(1, p)]
        _, _, m420 = lemma_margins(q, Y, t, theta, zs=zs, drop_dual=True)
        v2 += m420 < 0
    log(f'NEG (drop -1/2 z.H^-1 z in (4.20), large multipliers): violated in {v2}/200')
    v3 = 0
    for it in range(400):
        j = rng.randint(3, 6)
        theta = mp.pi / j * mp.mpf(rng.uniform(1.02, 1.4))          # outside the hypothesis, < pi/2
        if mp.sin(j * theta) == 0 or mp.cos(theta) <= 0:
            continue
        t = (0, j)
        # planar equal-turn chain at angle phi with the extremal radii; Y at the end
        phi = mp.mpf(rng.uniform(.3, 1.4)) * mp.pi / j
        q = [vec(mp.cos(s * phi), mp.sin(s * phi), 0) * mp.cos(phi) ** s for s in range(j)]
        Y = vec(mp.cos(j * phi), mp.sin(j * phi), 0)
        if dotv(q[-1], Y) <= 0:
            continue
        m418, _, _ = lemma_margins(q, Y, t, theta)
        v3 += m418 < 0
    log(f'NEG (theta > pi/j, outside the hypothesis; p = 1): (4.18) violated in {v3} of the planar chains tried')
    return v1 > 0 and v2 > 0 and v3 > 0


if __name__ == '__main__':
    if NEG:
        ok = neg_part()
        log('rc=PASS (all controls rejected)' if ok else 'rc=FAIL (a control was not rejected)')
    else:
        exact_part()
        ok = float_part()
        log('rc=PASS' if ok else 'rc=FAIL')
    sys.exit(0 if ok else 1)
