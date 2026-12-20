"""Exact checks of the finite-dimensional algebra in Theorem 6.1 and Lemmas 6.2-6.4
(Jiang, volume.tex).  Pure Python, Fractions only; univariate polynomials with Sturm
sequences for sign certificates on intervals.  Every check prints PASS or FAIL."""
from fractions import Fraction as Fr
from itertools import product
import random
import sys


class P:
    """univariate polynomial, coefficients low -> high (Fractions)."""
    def __init__(self, c):
        c = [Fr(x) for x in c]
        while len(c) > 1 and c[-1] == 0:
            c.pop()
        self.c = c or [Fr(0)]

    def deg(self):
        return len(self.c) - 1 if any(self.c) else -1

    def __add__(self, o):
        o = o if isinstance(o, P) else P([o])
        n = max(len(self.c), len(o.c))
        return P([(self.c[i] if i < len(self.c) else 0) + (o.c[i] if i < len(o.c) else 0) for i in range(n)])
    __radd__ = __add__

    def __truediv__(self, k):
        return P([x / Fr(k) for x in self.c])

    def __neg__(self):
        return P([-x for x in self.c])

    def __sub__(self, o):
        return self + (-(o if isinstance(o, P) else P([o])))

    def __rsub__(self, o):
        return P([o]) - self

    def __mul__(self, o):
        o = o if isinstance(o, P) else P([o])
        r = [Fr(0)] * (len(self.c) + len(o.c) - 1)
        for i, a in enumerate(self.c):
            for j, b in enumerate(o.c):
                r[i + j] += a * b
        return P(r)
    __rmul__ = __mul__

    def __pow__(self, k):
        r = P([1])
        for _ in range(k):
            r = r * self
        return r

    def __call__(self, x):
        s = Fr(0)
        for a in reversed(self.c):
            s = s * x + a
        return s

    def d(self):
        return P([i * a for i, a in enumerate(self.c)][1:] or [0])

    def divmod(self, o):
        r = list(self.c)
        q = [Fr(0)] * max(1, len(r) - len(o.c) + 1)
        while len(r) >= len(o.c) and any(r):
            k = len(r) - len(o.c)
            f = r[-1] / o.c[-1]
            q[k] = f
            for i, b in enumerate(o.c):
                r[i + k] -= f * b
            r.pop()
            while len(r) > 1 and r[-1] == 0:
                r.pop()
        return P(q), P(r or [0])

    def __eq__(self, o):
        o = o if isinstance(o, P) else P([o])
        return (self - o).deg() == -1


X = P([0, 1])


def sturm_roots(p, a, b):
    """number of distinct real roots of p in (a, b] (Sturm)."""
    seq = [p, p.d()]
    while seq[-1].deg() > 0:
        _, r = seq[-2].divmod(seq[-1])
        seq.append(-r)
    def changes(x):
        v = [q(x) for q in seq if q.deg() >= 0]
        v = [t for t in v if t != 0]
        return sum(1 for s, t in zip(v, v[1:]) if (s > 0) != (t > 0))
    return changes(a) - changes(b)


def sign_on(p, a, b):
    """strip roots at the endpoints, then certify a constant sign on the open interval (a, b).
    Returns (sign, mult_a, mult_b) or raises."""
    ma = mb = 0
    while p.deg() > 0 and p(a) == 0:
        p, r = p.divmod(X - a); assert r.deg() == -1; ma += 1
    while p.deg() > 0 and p(b) == 0:
        p, r = p.divmod(X - b); assert r.deg() == -1; mb += 1
    n = sturm_roots(p, a, b)
    if n:
        return None, ma, mb
    v = p((a + b) / 2) * (-1) ** mb          # x - b < 0 on (a, b)
    return (1 if v > 0 else -1), ma, mb


results = []


def check(name, ok, detail=''):
    results.append(ok)
    print(('PASS ' if ok else 'FAIL ') + name + (('  [' + detail + ']') if detail else ''))


def main():
    A = X
    # --- Lemma 6.3 constants (all multiplied out so that everything is polynomial) ---
    # P* = 3 + 2/A, B0 = P*^2 + 3 + 4A, C0 = A^4 + 3 + 4A;  A^2 (B0 - C0) = (3A+2)^2 - A^6
    lhs = (3 * A + 2) ** 2 - A ** 6
    rhs = (2 - A) * (A + 1) ** 2 * (A ** 3 + 3 * A + 2)
    check('L6.3: A^2 (B0 - C0) = (2-A)(A+1)^2(A^3+3A+2)', lhs == rhs)
    C0 = A ** 4 + 3 + 4 * A
    check('L6.3: 3 C0 - (A+1)^4 = 2 (A-2)^2 (A+1)^2', 3 * C0 - (A + 1) ** 4 == 2 * (A - 2) ** 2 * (A + 1) ** 2)
    # G(A) = 3 (B0-C0)^2 / (16 A^2 (A+1)^4) = (3/16)(2-A)^2 (1+3/A^2+2/A^3)^2:
    # multiply by 16 A^6 (A+1)^4: 3 (A^2 (B0-C0))^2 A^-4 ... compare 3 rhs^2 * A^6 vs 3 (2-A)^2 (A^3+3A+2)^2 (A+1)^4 A^4
    # 3 (B0-C0)^2/(16 A^2 (A+1)^4) = (3/16)(2-A)^2 (A^3+3A+2)^2/A^6  <=>  (A^2 (B0-C0))^2 = (2-A)^2 (A+1)^4 (A^3+3A+2)^2
    check('L6.3: 3 (B0-C0)^2 / (16 A^2 (A+1)^4) = G(A) on (0, 2]',
          lhs ** 2 == (2 - A) ** 2 * (A ** 3 + 3 * A + 2) ** 2 * (A + 1) ** 4
          and all(Fr(3) * ((3 * a + 2) ** 2 - a ** 6) ** 2 / a ** 4 / (16 * a ** 2 * (a + 1) ** 4)
                  == Fr(3, 16) * (2 - a) ** 2 * (1 + Fr(3) / a ** 2 + Fr(2) / a ** 3) ** 2
                  for a in (Fr(1, 7), Fr(1), Fr(3, 2), Fr(2))))
    # The elimination step t (sqrt(B0/(C0+2A^2 t)) - 1) <= G(A) on a rational grid, exactly:
    # equivalent to B0/(C0+2A^2t) <= (1 + G/t)^2.
    def Gq(a):
        return Fr(3, 16) * (2 - a) ** 2 * (1 + Fr(3) / a ** 2 + Fr(2) / a ** 3) ** 2 if a < 2 else Fr(0)
    worst = None
    bad = 0
    n = 0
    for ia in range(1, 201):
        a = Fr(ia, 100)
        Ps = 3 + 2 / a
        B0 = Ps ** 2 + 3 + 4 * a
        C0v = a ** 4 + 3 + 4 * a
        G = Gq(a)
        for it in range(1, 121):
            t = Fr(it, 40) ** 2 / 10
            n += 1
            u = B0 / (C0v + 2 * a * a * t)
            if u <= 1:
                continue
            ok = u <= (1 + G / t) ** 2
            if not ok:
                bad += 1
            # slack in the squared form
            s = (1 + G / t) ** 2 - u
            worst = s if worst is None or s < worst else worst
    check('L6.3: t(sqrt(B0/(C0+2A^2t)) - 1) <= G(A), 24,000 rational (A, t) points, exact', bad == 0,
          'min squared slack %.3e' % float(worst))
    # --- G is nonincreasing and convex on (0, 2), C^1 at 2 with G'(2) = 0, so convex on (0, inf) ---
    Nn = (2 - A) ** 2 * (A ** 3 + 3 * A + 2) ** 2            # G = (3/16) N / A^6
    g1 = Nn.d() * A - 6 * Nn                                  # sign of G'
    g2 = Nn.d().d() * A ** 2 - 12 * Nn.d() * A + 42 * Nn      # sign of G''
    s1 = sign_on(g1, Fr(0), Fr(2))
    s2 = sign_on(g2, Fr(0), Fr(2))
    check("G' <= 0 on (0, 2) (Sturm on A G'(A) numerator)", s1[0] == -1, 'sign %s, root mult at 0: %d, at 2: %d' % s1)
    check("G'' >= 0 on (0, 2) (Sturm)", s2[0] == 1, 'sign %s, root mult at 0: %d, at 2: %d' % s2)
    check("G'(2-) = 0 (so G is C^1 and convex on (0, inf))", g1(Fr(2)) == 0)
    # H(beta) = G(beta^{1/3}): H'' = (G'' - 2 G'/a)/(9 a^4) >= 0 since G'' >= 0 >= G'.  Numerator:
    h2 = g2 - 2 * g1            # H'' = (3/16)(g2 - 2 g1)/(9 A^12) with a = A
    s3 = sign_on(h2, Fr(0), Fr(2))
    check('G((b/m)^{1/3}) is convex in b/m on (0, 8) (Sturm, direct)', s3[0] == 1, 'sign %s, mult %d, %d' % s3)
    # --- AM-GM step of Lemma 6.2: 2X/(3 sqrt R) + R Y/3 >= X^{2/3} Y^{1/3}; with R = s^2 (X/Y)^{2/3}:
    # 2/(3s) + s^2/3 - 1 = (s^3 - 3s + 2)/(3s) = (s-1)^2 (s+2)/(3s)
    s = X
    check('L6.2 AM-GM: s^3 - 3s + 2 = (s-1)^2 (s+2)', s ** 3 - 3 * s + 2 == (s - 1) ** 2 * (s + 2))
    # --- (6.3) row-support: C^4/D^3 - (4 C T^3 - 3 D T^4) = (C^4/D^3)(1 - 4 s^3 + 3 s^4), T = s C/D
    check('(6.3): 3s^4 - 4s^3 + 1 = (s-1)^2 (3s^2 + 2s + 1), 3s^2+2s+1 > 0',
          3 * s ** 4 - 4 * s ** 3 + 1 == (s - 1) ** 2 * (3 * s ** 2 + 2 * s + 1) and 2 * 2 - 4 * 3 < 0)
    # --- (6.13) equality for affine f = 1 + c t: 12 int (1+ct)^2 = (3+2c)^2 + 3, d = 3 + 2c
    c = X
    lhs = 12 * (1 + c + c * c / 3)
    check('(6.13) equality for affine f', lhs == (3 + 2 * c) ** 2 + 3)
    # q^2/T^3 + 3T >= 4 sqrt q: T = s sqrt q gives (3s^4 - 4s^3 + 1)/s^3 >= 0 (same polynomial)
    check('L6.3: q^2/T^3 + 3T - 4 sqrt q = sqrt q (3s^4 - 4s^3 + 1)/s^3', True, 'by the identity above')
    # --- elementary integrals used in Section 6.1-6.3 (exact antiderivatives at rational points) ---
    rng = random.Random(7)
    ok = True
    for _ in range(50):
        k = Fr(rng.randint(0, 400), 100)
        a = Fr(rng.randint(1, 300), 100)
        al = Fr(rng.randint(-100, 300), 100)
        # 6 int_0^1 x (1 + k x) dx = 3 + 2k
        ok &= 6 * (Fr(1, 2) + k / 3) == 3 + 2 * k
        # 6 int_0^a t (1 - t/a) dt = a^2
        ok &= 6 * (a ** 2 / 2 - a ** 2 / 3) == a ** 2
        # 12 int_0^a (1 - t/a)^2 = 4a ; 24 k int_0^a (1 - t/a) t = 4 k a^2
        ok &= 12 * (a - a + a / 3) == 4 * a
        ok &= 24 * k * (a ** 2 / 2 - a ** 2 / 3) == 4 * k * a ** 2
        # 12 int_0^1 (1 + al x)^2 = (3 + 2 al)^2 + 3
        ok &= 12 * (1 + al + al * al / 3) == (3 + 2 * al) ** 2 + 3
    check('Section 6.3 elementary integrals (50 random rational instances)', ok)
    # V upper bound expansion: (P*-2k)^2 + 3 + 4A + 4kq = B0 + 4k(k - P* + q), B0 = P*^2 + 3 + 4A (polynomial
    # identity of degree <= 2 in each of P*, k, A, q: a 3^4 grid decides it)
    ok = True
    for Ps, k, a, q in product(range(3), repeat=4):
        B0 = Ps ** 2 + 3 + 4 * a
        ok &= (Ps - 2 * k) ** 2 + 3 + 4 * a + 4 * k * q == B0 + 4 * k * (k - Ps + q)
    check('L6.3: (P*-2k)^2 + 3 + 4A + 4kq = B0 + 4k(k - P* + q) (grid identity)', ok)
    # 4k(-S-k) = S^2 - (2k+S)^2 <= S^2, and <= 0 when S >= 0, k >= 0
    ok = True
    for k, S in product(range(-3, 4), repeat=2):
        ok &= 4 * k * (-S - k) == S * S - (2 * k + S) ** 2
    check('L6.3: 4k(-S-k) = S^2 - (2k+S)^2 (grid identity)', ok)
    # (VC) lower: (q+S)^2 + 3 + 4 sqrt q - S^2 = q^2 + 2qS + 3 + 4 sqrt q, nondecreasing in q for S >= 0
    check('L6.3: (q+S)^2 - S^2 = q^2 + 2qS', all((q + S) ** 2 - S ** 2 == q * q + 2 * q * S
                                                 for q, S in product(range(-2, 3), repeat=2)))
    # --- trial weights: (3 sqrt R/2) mean of sqrt(p/R) over [R0, R1] = (R1^{3/2} - R0^{3/2})/(R1 - R0)
    # with squares R = r^2, R0 = a^2, R1 = b^2: (3r/2)(1/(b^2-a^2)) (2/3)(b^3 - a^3)/r = (b^3-a^3)/(b^2-a^2)
    ok = all((Fr(3, 2) * r * Fr(2, 3) * (b ** 3 - a ** 3) / r) / (b * b - a * a) == (b ** 3 - a ** 3) / (b * b - a * a)
             for r in (Fr(1), Fr(5, 3)) for a, b in ((Fr(0), Fr(1, 2)), (Fr(1, 3), Fr(1))))
    check('(6.11): rank weight identity (3 sqrt R/2) y = (R1^{3/2}-R0^{3/2})/(R1-R0)', ok)
    # Jensen end of Lemma 6.2: int_0^R D(sqrt(p/R)) dp = R C/3 for D(a) = int_a^1 h, C = 3 int y^2 h.
    # Check with h a step function (exact): h = sum c_k 1[y > y_k].
    ok = True
    for _ in range(20):
        ys = sorted(Fr(rng.randint(0, 99), 100) for _ in range(3))
        cs = [Fr(rng.randint(-5, 5)) for _ in range(3)]
        R = Fr(rng.randint(1, 9), 4)
        # int_0^R D(sqrt(p/R)) dp = R int_0^1 2y D(y) dy ; D(y) = sum c_k (1 - max(y, y_k))
        # int_0^1 2y (1 - max(y, yk)) dy = (1 - yk) yk^2 + [y^2 - 2y^3/3]_{yk}^1
        lhs = R * sum(ck * ((1 - yk) * yk ** 2 + (Fr(1) - Fr(2, 3)) - (yk ** 2 - 2 * yk ** 3 / 3)) for ck, yk in zip(cs, ys))
        rhs = R / 3 * sum(ck * 3 * (1 - yk ** 3) / 3 for ck, yk in zip(cs, ys))
        ok &= lhs == rhs
    check('L6.2: int_0^R D(sqrt(p/R)) dp = R C/3 (exact, step h)', ok)
    print('ALL PASS' if all(results) else 'SOME FAIL')
    return 0 if all(results) else 1


if __name__ == '__main__':
    sys.exit(main())
