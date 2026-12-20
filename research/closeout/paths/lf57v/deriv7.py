"""deriv7: independent floating-point checks of the inequality behind the angular rows (V7).
This is evidence for the derivation in README section 2, not a proof step (the proof steps are the
exact checks in v7.py).  Nothing from the archive is used.

(1) encoding: our 21-coefficient form (ang.Plane.coef, exact) evaluated at a point (b, z) equals
    the right side of (a:slopeformula) computed directly from 3-vectors n, M0, R0, V.
(2) soundness: for random comparison chains q_0 (the pivot, |q_0| = r/k) -> ... -> q_{j-1}
    (each q_i on or inside the ball with diameter [0, q_{i-1}]), with q_{j-1}.K > 0 and, for the
    conditional form, a predecessor q_{j-2} with q_{j-2}.K > 0 and any multiplier lambda:
        I/k >= bound(b, z, v [, u])     I = 1/(q.K), v = -I q.J, u = -q'.J/(q'.K).
    Chains are drawn near the extremal configuration of Lemma 4.6 (equal turns in the plane of
    n_0 and M_0), where the inequality is nearly tight, and also at random.
usage: python3 -IB deriv7.py [SAMPLES] [SEED] [--neg]
--neg: negative control, every bound raised by 0.2 %; the near-tight samples must then violate it.
"""
import sys, os, math, random
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ang as A  # noqa: E402

BETA = 0.6


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def add(*vs):
    return [sum(c) for c in zip(*vs)]


def sc(s, v):
    return [s * x for x in v]


def norm(v):
    return math.sqrt(dot(v, v))


def unit(v):
    n = norm(v)
    return [x / n for x in v]


def frame(z, side):
    s = math.sqrt(z)
    e, D, w = [1.0, 0, 0], [0, 1.0, 0], [0, 0, 1.0]
    J = add(e, sc(BETA * s, w))
    Di = D if side > 0 else sc(-1, D)
    return e, Di, w, J, s


def u3(b):
    g = math.hypot(1, b)
    return math.cos(math.acos(b / g) / 3)


def radius(kind, b):
    g = math.hypot(1, b)
    return (1 + b / g) / 2 if kind == 2 else u3(b) ** 3


def eval_coef(kind, coef, b, z):
    g = math.hypot(1, b)
    if kind == 2:
        U = g - b
        xs = [1, U, U * U]
    else:
        u = u3(b)
        xs = [1 / u ** 3, 1 / (g * u ** 3), b / (g * u ** 3)]
    a = math.sqrt(1 + BETA ** 2 * z)
    c = math.sqrt(1 - z)
    ys = [1, z, a, 1 / a, 1 / a ** 2, c, c / a]
    return sum(float(cf) * xs[i] * ys[l] for (i, l), cf in coef.items())


def direct_formula(kind, P, b, z, v, side, lam=None, u=None):
    """(a:slopeformula) from 3-vectors."""
    e, Di, w, J, s = frame(z, side)
    eps = float(P.eps)
    g = math.hypot(1, b)
    c = math.sqrt(1 - z)
    n = unit(add(sc(b, e), sc(c, Di), sc(s, w)))
    a = norm(J)
    E = sc(1 / a, J)
    h, Q, j = float(P.h), 1 + float(P.h) ** 2, P.j
    Aj, Bj = (float(x) for x in A.cplx(j, P.h))
    Y, Z, gX = float(P.Y), float(P.Z), float(P.gX)
    M0 = sc(1 / (gX * Q ** (j / 2)), add(sc(Y, Di), sc(Z, E)))
    Bv = Y * (1 - eps * v) - Z * v / a
    r = radius(kind, b)
    br = 1 + h * Aj / Bj - h * Q ** (j / 2) / Bj * dot(n, M0)
    if lam is not None:
        m = j - 2
        Am, Bm = (float(x) for x in A.cplx(m, P.h))
        th = math.atan(h)
        P0 = h * Bj / (Bm * 2 * h)
        R0 = sc(1 / math.sin(j * th), add(sc(math.sin(2 * th), n), sc(math.sin(m * th), M0)))
        Ki = add(Di, sc(-eps, J))
        V = add(J, sc(u, Ki))
        l0 = float(lam) / Q ** (m / 2)
        br += P0 * (l0 * dot(R0, V) - l0 * l0 / 2 * dot(V, V))
    return Bv / (gX * r) * br


def rot(p, q, ang):
    """rotate unit p towards unit q (in their plane) by ang."""
    q2 = unit(add(q, sc(-dot(p, q), p)))
    return add(sc(math.cos(ang), p), sc(math.sin(ang), q2))


def sample_chain(rng, q0, target_dir, j, tight):
    """q_0 .. q_{j-1}: q_i on (tight) or inside the ball with diameter [0, q_{i-1}]."""
    qs = [q0]
    th_tot = math.acos(max(-1, min(1, dot(unit(q0), target_dir))))
    for i in range(1, j):
        p = unit(qs[-1])
        if tight:
            ang = th_tot / j + rng.gauss(0, 0.02)
            d = rot(p, target_dir, ang)
            d = unit(add(d, [rng.gauss(0, 0.01) for _ in range(3)]))
        else:
            d = unit(add(p, [rng.gauss(0, 0.35) for _ in range(3)]))
        cosang = dot(d, p)
        if cosang <= 0:
            return None
        L = norm(qs[-1]) * cosang * (1 if tight else rng.uniform(0.85, 1))
        qs.append(sc(L, d))
    return qs


def main():
    args = [x for x in sys.argv[1:] if not x.startswith('--')]
    NEG = '--neg' in sys.argv
    S = int(args[0]) if args else 20000
    rng = random.Random(int(args[1]) if len(args) > 1 else 7)
    # (1) encoding
    worst_enc = 0.0
    for _ in range(400):
        kind = rng.choice((2, 3))
        side = rng.choice((1, -1)) if kind == 2 else 1
        eps = Fr(7, 100) * side
        b = rng.uniform(0.1, 1.3) if kind == 2 else rng.uniform(-0.14, 1.7)
        z = rng.uniform(0, 0.08)
        j = rng.choice((2, 3, 4, 5, 6)) if kind == 2 else rng.choice((2, 3, 4, 5))
        h = Fr(rng.randint(1000, 5000000 // j), 10 ** 6)
        p = Fr(rng.randint(1, 999999), 10 ** 6)
        X, gX = 2 * p / (1 - p * p), (1 + p * p) / (1 - p * p)
        try:
            P = A.Plane(kind, eps, j, h, X, gX)
        except AssertionError:
            continue
        v = Fr(rng.randint(-600, 14000), 1000)
        lam = u = None
        if j >= 4 and rng.random() < 0.7:
            lam = Fr(rng.randint(-2000000, 2000000), 10 ** 6)
            u = Fr(rng.randint(-600, 5000), 1000)
        f1 = eval_coef(kind, P.coef(v, False, lam, u), b, z)
        f2 = direct_formula(kind, P, b, z, float(v), side, lam, None if u is None else float(u))
        worst_enc = max(worst_enc, abs(f1 - f2) / max(1, abs(f2)))
    print('encoding: max relative difference coef-form vs vector formula', worst_enc)
    assert worst_enc < 1e-9
    # (2) soundness on chains
    stats = {}
    for it in range(S):
        kind = rng.choice((2, 3))
        side = rng.choice((1, -1)) if kind == 2 else 1
        eps = 0.07 * side
        b = rng.uniform(0.1, 1.3) if kind == 2 else rng.uniform(-0.14, 1.7)
        z = rng.uniform(0, 0.08)
        k = rng.uniform(1, 1.285)
        e, Di, w, J, s = frame(z, side)
        g = math.hypot(1, b)
        c = math.sqrt(1 - z)
        n = unit(add(sc(b, e), sc(c, Di), sc(s, w)))
        r = radius(kind, b)
        q0 = sc(r / k, n)
        Ki = add(Di, sc(-eps, J))
        j = rng.choice((2, 3, 4, 5, 6)) if kind == 2 else rng.choice((2, 3, 4, 5))
        # a test direction M0 from a random turn h and axis X
        h = Fr(rng.randint(2000, int(3000000 / j)), 10 ** 6)
        pp = Fr(rng.randint(1, 999999), 10 ** 6)
        X, gX = 2 * pp / (1 - pp * pp), (1 + pp * pp) / (1 - pp * pp)
        try:
            P = A.Plane(kind, Fr(7, 100) * side, j, h, X, gX)
        except AssertionError:
            continue
        a = norm(J)
        Q = 1 + float(h) ** 2
        M0 = unit(add(sc(float(P.Y), Di), sc(float(P.Z) / a, J)))
        tight = rng.random() < 0.7
        qs = sample_chain(rng, q0, M0, j, tight)
        if qs is None:
            continue
        q = qs[-1]
        if dot(q, Ki) <= 0 or dot(q, M0) <= 0:
            continue
        I = 1 / dot(q, Ki)
        v = -I * dot(q, J)
        Bv = float(P.Y) * (1 - eps * v) - float(P.Z) * v / a
        if Bv <= 0:
            continue
        cases = [('direct', None, None)]
        if j >= 4:
            qp = qs[-2]
            if dot(qp, Ki) > 0:
                u = -dot(qp, J) / dot(qp, Ki)
                for _ in range(2):
                    cases.append(('cond', Fr(rng.randint(-1500000, 1500000), 10 ** 6), u))
        for name, lam, u in cases:
            # exact coefficients at rational v, u near the float values; compare in float
            vf = Fr(v).limit_denominator(10 ** 12)
            uf = None if u is None else Fr(u).limit_denominator(10 ** 12)
            bound = eval_coef(kind, P.coef(vf, False, lam, uf), b, z) * (1.002 if NEG else 1)
            gap = (I / k - bound) / (I / k)
            key = (kind, name, 'tight' if tight else 'rand')
            st = stats.setdefault(key, [0, 1e9])
            st[0] += 1
            st[1] = min(st[1], gap)
    bad = False
    for key in sorted(stats):
        cnt, mn = stats[key]
        print('soundness', key, 'samples', cnt, 'min relative gap (I/k - bound)/(I/k)', f'{mn:.3e}')
        bad |= mn < -1e-9
    if NEG:
        hit = [key for key in stats if stats[key][1] < 0]
        print('NEG-CONTROL', 'rejected in', sorted(hit))
        assert any(k[1] == 'direct' for k in hit) and any(k[1] == 'cond' for k in hit)
        print('PASS deriv7 negative control')
        return
    print('FAIL' if bad else 'PASS', 'deriv7')
    if bad:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
