"""rv_algebra.py -- referee's independent exact checks of the finite-dimensional algebra used in
PROOF.md (Theorem 6.1, Lemmas 6.2-6.4).  Standard library only (Fractions); own polynomial
arithmetic and own Sturm sequences.  Does not import anything from ../thm61.

Run:  python3 -IB rv_algebra.py
"""
from fractions import Fraction as F
import random
import sys

OK = True


def check(name, cond):
    global OK
    print(('PASS  ' if cond else 'FAIL  ') + name)
    if not cond:
        OK = False


# ---------- univariate polynomials: lists of Fractions, low degree first ----------
def trim(p):
    p = [F(c) for c in p]
    while p and p[-1] == 0:
        p.pop()
    return p


def padd(p, q):
    n = max(len(p), len(q))
    return trim([(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)])


def pscale(p, c):
    return trim([c * a for a in p])


def psub(p, q):
    return padd(p, pscale(q, -1))


def pmul(p, q):
    if not p or not q:
        return []
    r = [F(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return trim(r)


def ppow(p, n):
    r = [F(1)]
    for _ in range(n):
        r = pmul(r, p)
    return r


def pder(p):
    return trim([i * p[i] for i in range(1, len(p))])


def pval(p, x):
    r = F(0)
    for c in reversed(p):
        r = r * x + c
    return r


def pdivmod(p, q):
    p = trim(p); q = trim(q)
    out = [F(0)] * max(1, len(p) - len(q) + 1)
    while len(p) >= len(q):
        c = p[-1] / q[-1]
        k = len(p) - len(q)
        out[k] = c
        p = psub(p, pmul([F(0)] * k + [c], q))
    return trim(out), p


def pgcd(p, q):
    while q:
        p, q = q, pdivmod(p, q)[1]
    return p


def sturm_count(p, a, b):
    """number of distinct real roots of p in the half-open interval (a, b]."""
    g = pgcd(p, pder(p))
    if len(g) > 1:
        p = pdivmod(p, g)[0]                  # square-free part, same distinct roots
    seq = [p, pder(p)]
    while seq[-1]:
        seq.append(pscale(pdivmod(seq[-2], seq[-1])[1], -1))
    seq.pop()

    def var(x):
        s = [pval(q, x) for q in seq]
        s = [v for v in s if v != 0]
        return sum(1 for u, v in zip(s, s[1:]) if (u > 0) != (v > 0))
    return var(a) - var(b)


X = [F(0), F(1)]
rnd = random.Random(61)


def rq(lo, hi):
    return F(rnd.randint(lo * 1000, hi * 1000), 1000)


# ---- (6.3): C^4/D^3 - (4 C T^3 - 3 D T^4) with T = s C/D  is  (C^4/D^3)(3s^4 - 4s^3 + 1)
quart = [1, 0, 0, -4, 3]
check('(6.3)  3s^4-4s^3+1 = (s-1)^2 (3s^2+2s+1)',
      trim(quart) == pmul(ppow([-1, 1], 2), [1, 2, 3]))
check('(6.3)  3s^2+2s+1 has no real root (disc<0)', 4 - 12 < 0)
bad = 0
for _ in range(2000):
    C, D, s = rq(1, 9) + 1, rq(0, 9) + F(1, 7), rq(0, 5) + F(1, 9)
    T = s * C / D
    if C ** 4 / D ** 3 - (4 * C * T ** 3 - 3 * D * T ** 4) != C ** 4 / D ** 3 * pval(quart, s):
        bad += 1
check('(6.3)  identity at 2000 rational points', bad == 0)

# ---- Lemma 1.2(c): C = T D from the two expressions of int r^2 g
#  g affine pieces, g(1)=0:  int_0^1 r^3 g' = -3 int r^2 g ;  g' = -T*delta_k on I_k
#  int r^2 g = C/3 - T D/4 ,  int r^3 g' = -T D/4   =>  -TD/4 = -C + 3TD/4
bad = 0
for _ in range(300):
    n = rnd.randint(1, 5)
    cuts = sorted({F(rnd.randint(1, 99), 100) for _ in range(n - 1)})
    r = [F(0)] + cuts + [F(1)]
    T = rq(1, 5) + 1
    # continuous piecewise-affine g with g(1) = 0 : choose slopes, integrate backwards
    slopes = [rq(-3, 3) for _ in range(len(r) - 1)]         # delta_k := -g'/T
    vals = [F(0)]
    for k in reversed(range(len(r) - 1)):
        vals.append(vals[-1] + T * slopes[k] * (r[k + 1] - r[k]))   # g(r_k) = g(r_{k+1}) + T d_k dr
    vals.reverse()
    # on I_k: g(rr) = Hk - T d_k rr  with Hk = vals[k] + T d_k r_k
    Hs = [vals[k] + T * slopes[k] * r[k] for k in range(len(r) - 1)]
    C = sum(Hs[k] * (r[k + 1] ** 3 - r[k] ** 3) for k in range(len(r) - 1))
    D = sum(slopes[k] * (r[k + 1] ** 4 - r[k] ** 4) for k in range(len(r) - 1))
    if C != T * D:
        bad += 1
check('Lemma 1.2(c)  C = T D for continuous selections with zero terminal width (300 cases)', bad == 0)

# ---- Lemma 6.2 step 7 (AM-GM)
check('AM-GM  s^3-3s+2 = (s-1)^2 (s+2)', trim([2, -3, 0, 1]) == pmul(ppow([-1, 1], 2), [2, 1]))

# ---- Lemma 3.1: sum C_i = 12 int y^2 g  when  h = g - y g', g(1) = 0  (g polynomial test functions)
bad = 0
for _ in range(200):
    g = [rq(-3, 3) for _ in range(rnd.randint(1, 5))]
    g = pmul(g, [1, -1])                                  # g(1) = 0
    h = psub(g, pmul(X, pder(g)))

    def integ(p):
        return sum(c / (i + 1) for i, c in enumerate(p))
    if 3 * integ(pmul([0, 0, 1], h)) != 12 * integ(pmul([0, 0, 1], g)):
        bad += 1
check('(6.8a) 3 int y^2 (g - y g\') = 12 int y^2 g for g(1)=0 (200 polynomials)', bad == 0)

# ---- Step 5: 2 int_0^1 y D(y) dy = (1/3) * 3 int y^2 h  with D(a) = int_a^1 h
bad = 0
for _ in range(200):
    h = [rq(-3, 3) for _ in range(rnd.randint(1, 5))]
    Hh = [F(0)] + [c / (i + 1) for i, c in enumerate(h)]  # antiderivative
    Dp = psub([pval(Hh, 1)], Hh)

    def integ(p):
        return sum(c / (i + 1) for i, c in enumerate(p))
    if 2 * integ(pmul(X, Dp)) != integ(pmul([0, 0, 1], h)):
        bad += 1
check('Jensen target: int_0^R D(sqrt(p/R)) dp = R C/3 (polynomial h, 200 cases)', bad == 0)

# ---- (6.13): affine case 12 int (1+ct)^2 = (3+2c)^2 + 3
#   12 (1 + c + c^2/3) = 12 + 12 c + 4 c^2
check('(6.13) affine equality 12 int_0^1 (1+ct)^2 = (3+2c)^2+3',
      trim([12, 12, 4]) == padd(ppow([3, 2], 2), [3]))
# (6.13) on random concave piecewise-linear f with f(0)=1 (exact)
bad = 0; worst = None
for _ in range(4000):
    n = rnd.randint(1, 6)
    cuts = sorted({F(rnd.randint(1, 199), 200) for _ in range(n - 1)})
    r = [F(0)] + cuts + [F(1)]
    sl = sorted((rq(-6, 6) for _ in range(len(r) - 1)), reverse=True)   # decreasing slopes: concave
    v = [F(1)]
    for k in range(len(r) - 1):
        v.append(v[-1] + sl[k] * (r[k + 1] - r[k]))
    d = F(0); q2 = F(0)
    for k in range(len(r) - 1):
        a, b, fa, m = r[k], r[k + 1], v[k], sl[k]
        # f = fa + m (t-a)
        c0 = fa - m * a
        d += 6 * (c0 * (b ** 2 - a ** 2) / 2 + m * (b ** 3 - a ** 3) / 3)
        q2 += 12 * (c0 * c0 * (b - a) + c0 * m * (b ** 2 - a ** 2) + m * m * (b ** 3 - a ** 3) / 3)
    gap = q2 - d * d - 3
    if gap < 0:
        bad += 1
    if worst is None or gap < worst:
        worst = gap
check('(6.13) 12 int f^2 >= d^2+3 on 4000 random concave PL f (sign-unrestricted); min gap %.3e'
      % float(worst), bad == 0)

# ---- Lemma 6.3 constants
A = X
A2 = pmul(A, A)
# A^2 (B0 - C0) = (3A+2)^2 - A^6
lhs = psub(ppow([2, 3], 2), ppow(A, 6))
rhs = pmul(pmul([2, -1], ppow([1, 1], 2)), [2, 3, 0, 1])
check('A^2(B0-C0) = (3A+2)^2 - A^6 = (2-A)(A+1)^2(A^3+3A+2)', lhs == rhs)
C0 = [3, 4, 0, 0, 1]
check('3 C0 - (A+1)^4 = 2 (A-2)^2 (A+1)^2',
      psub(pscale(C0, 3), ppow([1, 1], 4)) == pscale(pmul(ppow([-2, 1], 2), ppow([1, 1], 2)), 2))
bad = 0
for _ in range(3000):
    a = rq(0, 4) + F(1, 97)
    Ps = 3 + 2 / a
    B0 = Ps * Ps + 3 + 4 * a
    c0 = a ** 4 + 3 + 4 * a
    G = F(3, 16) * max(2 - a, 0) ** 2 * (1 + 3 / a ** 2 + 2 / a ** 3) ** 2
    if a <= 2:
        if not (B0 - c0 >= 0 and (B0 - c0) ** 2 / (16 * a * a * c0) <= G):
            bad += 1
    else:
        if not (B0 < c0):
            bad += 1
    # upper-bound chain
    k, q, S = rq(0, 5), rq(0, 9), rq(-9, 9)
    if (Ps - 2 * k) ** 2 + 3 + 4 * a + 4 * k * q != B0 + 4 * k * (k - Ps + q):
        bad += 1
    if B0 + 4 * k * (-S - k) != B0 + S * S - (2 * k + S) ** 2:
        bad += 1
    # quadratic maximum t (Delta - 2 a^2 t) <= Delta^2 / (8 a^2)
    t = rq(0, 9); Dl = B0 - c0
    if t * (Dl - 2 * a * a * t) > Dl * Dl / (8 * a * a):
        bad += 1
    # 12 int_0^A (1-t/A)^2 = 4A ; 6 int_0^A t(1-t/A) = A^2 ; 24k int_0^A t(1-t/A) = 4 k A^2
    if 12 * (a - a + a / 3) != 4 * a or 6 * (a * a / 2 - a * a / 3) != a * a:
        bad += 1
check('Lemma 6.3: (B0-C0)^2/(16 A^2 C0) <= G(A) for A<=2, B0<C0 for A>2, chain identities '
      '(3000 rational points)', bad == 0)

# lower-bound (ii): q^2/T^3 + 3T - 4 sqrt q = sqrt q (3s^4-4s^3+1)/s^3 with T = s sqrt q -> same quartic
check('q^2/T^3+3T >= 4 sqrt(q): quartic 3s^4-4s^3+1 has exactly the double root s=1 on (0,inf)',
      sturm_count(quart, F(0), F(10 ** 6)) == 1 and pval(quart, 1) == 0 and pval(pder(quart), 1) == 0)

# ---- G monotone, convex; G(beta^(1/3)) convex, on (0,2);  G = (3/16) N / a^6
N = pmul(ppow([2, -1], 2), ppow([2, 3, 0, 1], 2))
N1 = pder(N); N2 = pder(N1)
P1 = psub(pmul(X, N1), pscale(N, 6))                       # sign of G'
P2 = padd(psub(pmul(A2, N2), pscale(pmul(X, N1), 12)), pscale(N, 42))   # sign of G''
P3 = padd(psub(pmul(A2, N2), pscale(pmul(X, N1), 14)), pscale(N, 54))   # sign of d2/dbeta2 G(beta^(1/3))
q1, r1 = pdivmod(P1, [2, -1])
check("G' : a N' - 6 N = (2-a) Q1, Q1 < 0 on (0,2]",
      r1 == [] and sturm_count(q1, F(0), F(2)) == 0 and pval(q1, 1) < 0 and pval(q1, 0) <= 0)
check("G'': a^2 N'' - 12 a N' + 42 N > 0 on (0,2]",
      sturm_count(P2, F(0), F(2)) == 0 and pval(P2, 1) > 0)
check("(G o cbrt)'': a^2 N'' - 14 a N' + 54 N > 0 on (0,2]",
      sturm_count(P3, F(0), F(2)) == 0 and pval(P3, 1) > 0)
check("G is C^1 at a = 2: N(2) = N'(2) = 0", pval(N, 2) == 0 and pval(N1, 2) == 0)
# values at 0+: Q1(0), P2(0), P3(0)
print('      Q1(0)=%s  P2(0)=%s  P3(0)=%s  (signs as a -> 0+)' % (pval(q1, 0), pval(P2, 0), pval(P3, 0)))


# direct midpoint-convexity test of the full score in the five ratios (exact where possible, floats)
def Gf(a):
    return 3.0 / 16 * max(2 - a, 0.0) ** 2 * (1 + 3 / a ** 2 + 2 / a ** 3) ** 2


def Psi(x):
    be, n1, n2, l1, l2 = x
    return (6 + 2 * n1 ** (-1 / 3) + 2 * n2 ** (-1 / 3) - l1 ** (2 / 3) - l2 ** (2 / 3)
            + Gf(be ** (1 / 3)))


bad = 0; worst = 1e9
for _ in range(200000):
    x = [rnd.uniform(1e-3, 12), rnd.uniform(1e-3, 12), rnd.uniform(1e-3, 12),
         rnd.uniform(0, 12), rnd.uniform(0, 12)]
    y = [rnd.uniform(1e-3, 12), rnd.uniform(1e-3, 12), rnd.uniform(1e-3, 12),
         rnd.uniform(0, 12), rnd.uniform(0, 12)]
    w = rnd.random()
    z = [w * a + (1 - w) * b for a, b in zip(x, y)]
    gap = w * Psi(x) + (1 - w) * Psi(y) - Psi(z)
    worst = min(worst, gap)
    if gap < -1e-9 * (1 + abs(Psi(z))):
        bad += 1
check('score: convexity in the five ratios, 200000 random chords (float); min gap %.2e' % worst,
      bad == 0)

# ---- the paper's sentence "products of nonnegative decreasing convex functions are convex":
#      true in one variable, false for functions of different variables
f = lambda x, y: max(1 - x, 0) * max(1 - y, 0)
check('counterexample (two variables): (1-x)_+(1-y)_+ violates midpoint convexity',
      f(F(1, 2), F(1, 2)) > (f(F(0), F(1)) + f(F(1), F(0))) / 2)

# ---- Lemma 6.4: Jensen with weights alpha_k m_k / sum; exact check of the weight identity
bad = 0
for _ in range(500):
    K = rnd.randint(2, 5)
    al = [rq(0, 3) + F(1, 50) for _ in range(K)]
    m = [rq(0, 9) + F(1, 3) for _ in range(K)]
    a = [rq(0, 9) for _ in range(K)]
    M_ = sum(x * y for x, y in zip(al, m))
    if sum(x * y for x, y in zip(al, a)) / M_ != sum((x * y / M_) * (z / y) for x, y, z in zip(al, m, a)):
        bad += 1
check('Lemma 6.4: combined ratio = sum omega_k (a_k/m_k), omega_k = alpha_k m_k / sum (500 cases)',
      bad == 0)

print('ALL PASS' if OK else 'SOME FAIL')
sys.exit(0 if OK else 1)
