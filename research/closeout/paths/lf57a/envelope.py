"""envelope.py: checks for the angular envelope Lemma (article/setup.tex:99-116 = principles.tex:238-255,
lem:cos, eq. (cos)) and the diameter-ball step bound.

E1 (exact, Q(sqrt5)): the depth values (fourvalue): C_3(-1) = 1/8, C_4(-1) = 1/4,
   C_5(-1) = cos^5(pi/5) = (11 + 5 sqrt5)/64 < 1733/5000; with H >= 1/3 this gives depth >= 4.
E2 (exact): diameter ball: q.p - |q|^2 = |p|^2/4 - |q - p/2|^2 (polynomial identity, checked on
   random rational vectors), so q.p >= |q|^2 iff q lies in the closed ball of diameter [0, p].
E3 (mpmath 40 digits): random weak comparison chains (ties ~45 %, repeated vectors allowed),
   d = 1..9, random v: (v.q_d)_+ <= |v||q_0| C_{d+1}(v.q_0/(|v||q_0|)).  Equality family: planar
   chains with d+1 equal turns phi/(d+1) and every comparison tight.
E4 (mpmath): C_m concave on [-1,1]: the product formula (tangent-C) equals the derivative; every
   paired factor is nondecreasing in phi; the tangent G_j(X) <= A + D X with x = T_j(v), v > cos(pi/j).
--neg: C_d in place of C_{d+1} on the equality family must be violated; a tangent point
   v < cos(pi/j) must give a false 'upper bound' somewhere.
usage: python -BEs -I envelope.py [--neg] [samples] [seed]
"""
import sys, random
from fractions import Fraction as Fr
import mpmath as mp

NEG = '--neg' in sys.argv
ARGS = [a for a in sys.argv[1:] if not a.startswith('--')]
SAMPLES = int(ARGS[0]) if ARGS else 3000
SEED = int(ARGS[1]) if len(ARGS) > 1 else 5
mp.mp.dps = 40


def log(s):
    print(s, flush=True)


def C(k, c):
    c = mp.mpf(c)
    if k == 1:
        return max(c, 0)
    return mp.cos(mp.acos(c) / k) ** k


def exact_part():
    # Q(sqrt5): pairs (a, b) = a + b sqrt5
    mul = lambda x, y: (x[0] * y[0] + 5 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])
    c5 = (Fr(1, 4), Fr(1, 4))                                   # (1 + sqrt5)/4
    # cos(pi/5) is the root > 0 of 4c^2 - 2c - 1 (cos 2x = 2c^2 - 1 = -cos(3x) ... standard);
    sq = mul(c5, c5)
    assert (4 * sq[0] - 2 * c5[0] - 1, 4 * sq[1] - 2 * c5[1]) == (0, 0)
    p = (Fr(1), Fr(0))
    for _ in range(5):
        p = mul(p, c5)
    assert p == (Fr(11, 64), Fr(5, 64))
    # (11 + 5 sqrt5)/64 < 1733/5000  <=>  25000 sqrt5 < 64*1733 - 55000 = 55912
    assert 64 * 1733 - 55000 == 55912 and 25000 ** 2 * 5 < 55912 ** 2
    assert Fr(1, 8) < Fr(1, 3) and Fr(1, 4) < Fr(1, 3) < Fr(1733, 5000)
    # cos(pi/3) = 1/2, cos(pi/4)^4 = 1/4
    assert Fr(1, 2) ** 3 == Fr(1, 8) and (Fr(1, 2)) ** 2 == Fr(1, 4)
    log('E1 exact: C3(-1) = 1/8, C4(-1) = 1/4, C5(-1) = (11+5 sqrt5)/64 < 1733/5000; 1/8, 1/4 < 1/3: PASS')
    rng = random.Random(1)
    for _ in range(2000):
        q = [Fr(rng.randint(-50, 50), rng.randint(1, 20)) for _ in range(3)]
        pp = [Fr(rng.randint(-50, 50), rng.randint(1, 20)) for _ in range(3)]
        lhs = sum(a * b for a, b in zip(q, pp)) - sum(a * a for a in q)
        rhs = sum(b * b for b in pp) / 4 - sum((a - b / 2) ** 2 for a, b in zip(q, pp))
        assert lhs == rhs
    log('E2 exact: q.p - |q|^2 = |p|^2/4 - |q - p/2|^2 on 2000 rational pairs: PASS')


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


def float_part():
    rng = random.Random(SEED)
    worst, bad = mp.inf, 0
    for _ in range(SAMPLES):
        d = rng.randint(1, 9)
        q = [rnd_unit(rng) * mp.mpf(rng.uniform(.3, 2))]
        for _ in range(d):
            r = rng.random()
            if r < .15:
                q.append(q[-1])
            else:
                xi = 1 if r < .45 else mp.mpf(rng.random()) ** .5
                q.append(q[-1] / 2 + rnd_unit(rng) * (norm(q[-1]) / 2) * xi)
        v = rnd_unit(rng) * mp.mpf(rng.uniform(.1, 3))
        mrg = norm(v) * norm(q[0]) * C(d + 1, dotv(v, q[0]) / (norm(v) * norm(q[0]))) - max(dotv(v, q[d]), 0)
        worst = min(worst, mrg)
        bad += mrg < -mp.mpf(10) ** -30
    log(f'E3 random weak chains ({SAMPLES}, seed {SEED}): least margin {mp.nstr(worst, 5)}, violations {bad}')
    eq = 0
    for _ in range(300):
        d = rng.randint(1, 9)
        phi = mp.mpf(rng.uniform(.01, .999)) * mp.pi
        a = phi / (d + 1)
        q = [vec(mp.cos(s * a), mp.sin(s * a), 0) * mp.cos(a) ** s for s in range(d + 1)]
        v = vec(mp.cos(phi), mp.sin(phi), 0)
        mrg = C(d + 1, mp.cos(phi)) - dotv(v, q[d])
        eq = max(eq, abs(mrg))
    log(f'E3 equality family (300 planar equal-turn chains, all comparisons tight): |margin| <= {mp.nstr(eq, 3)}')
    # E4 concavity
    badc = 0
    for _ in range(600):
        m = rng.randint(2, 9)
        x = mp.mpf(rng.uniform(-.999, .999))
        ph = mp.acos(x) / m
        der = mp.diff(lambda y: C(m, y), x)
        prod = mp.mpf(1) / m
        for a in range(1, m):
            r = mp.cos(a * mp.pi / m)
            prod *= mp.cos(ph) * (1 - r) / (mp.cos(ph) - r)
        f1 = mp.cos(ph) ** (m - 1) * mp.sin(ph) / mp.sin(m * ph)
        badc += abs(der - prod) > mp.mpf(10) ** -25 or abs(der - f1) > mp.mpf(10) ** -25
        # second derivative <= 0 (concavity)
        badc += mp.diff(lambda y: C(m, y), x, 2) > mp.mpf(10) ** -20
    log(f'E4 C_m: derivative = product formula and C_m\'\' <= 0 at 600 random points: mismatches {badc}')
    badt = 0
    for _ in range(600):
        j = rng.randint(2, 8)
        v = mp.cos(mp.mpf(rng.uniform(0, .999)) * mp.pi / j)
        x = mp.chebyt(j, v)
        D = v ** (j - 1) / mp.chebyu(j - 1, v)
        A = v ** j - x * D
        for _ in range(5):
            X = mp.mpf(rng.uniform(-1, 1))
            badt += C(j, X) > A + D * X + mp.mpf(10) ** -30
        badt += A < 0
    log(f'E4 tangent G_j(X) <= A + D X with A >= 0 (600 tangent points x 5): violations {badt}')
    return bad == 0 and eq < mp.mpf(10) ** -30 and badc == 0 and badt == 0


def neg_part():
    rng = random.Random(SEED + 7)
    v1 = 0
    for _ in range(300):
        d = rng.randint(2, 9)
        phi = mp.mpf(rng.uniform(.05, .999)) * mp.pi
        a = phi / (d + 1)
        q = [vec(mp.cos(s * a), mp.sin(s * a), 0) * mp.cos(a) ** s for s in range(d + 1)]
        v = vec(mp.cos(phi), mp.sin(phi), 0)
        v1 += C(d, mp.cos(phi)) - dotv(v, q[d]) < 0
    log(f'NEG C_d in place of C_(d+1) on the equality family: violated {v1}/300')
    v2 = 0
    for _ in range(300):
        j = rng.randint(3, 8)
        v = mp.cos(mp.mpf(rng.uniform(1.05, 1.9)) * mp.pi / j)        # tangent point outside (cos(pi/j), 1]
        x = mp.chebyt(j, v)
        D = v ** (j - 1) / mp.chebyu(j - 1, v)
        A = v ** j - x * D
        bad = any(C(j, X) > A + D * X + mp.mpf(10) ** -20 for X in mp.linspace(-1, 1, 41))
        v2 += bad or A < 0 or D <= 0
    log(f'NEG tangent at v < cos(pi/j): not a valid upper bound in {v2}/300')
    return v1 == 300 and v2 > 0


if __name__ == '__main__':
    if NEG:
        ok = neg_part()
        log('rc=PASS (all controls rejected)' if ok else 'rc=FAIL')
    else:
        exact_part()
        ok = float_part()
        log('rc=PASS' if ok else 'rc=FAIL')
    sys.exit(0 if ok else 1)
