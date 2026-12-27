"""Re-derive the left-tail saving of SORTED.md l.135-141 / construct/TWO.md l.46-52.

Claim: on the positive fan W(u) = (1, -u), 0 <= u <= 1/tau, height 1 - tau*u,
root support 1, a parent row (p, -X) with X > 0 has support p + uX, which beats
the root for u > u0 = (1-p)/X.  The section integral (factor 1/4 dropped,
linear parametrisation has unit Jacobian) drops by at least
    8 * int_{u0}^{1/tau} (1 - tau u)^2 (1 - (p+uX)^-4) du
and the claim is that this equals  8[X - tau(1-p)]_+^4 / (3 tau (tau p + X) X^3).
Hand proof (exact): put w = p + uX, A = X + tau p.  Then 1 - tau u = (A - tau w)/X,
du = dw/X, w runs from 1 to A/tau, and
  X^3 I = int_1^{A/tau} (A - tau w)^2 (1 - w^-4) dw
        = (A-tau)^3/(3tau) + tau^3/(3A) - A^2/3 + A tau - tau^2 = (A - tau)^4/(3 tau A),
since 3 tau A times the middle expression expands to A^4-4A^3tau+6A^2tau^2-4Atau^3+tau^4.
With A - tau = X - tau(1-p) this is the claim.  The numerical check below only
guards against a transcription slip (its residual is quadrature error).
Run with the venv python (-BEs); uses sympy if present, else mpmath quadrature.
"""
try:
    import sympy as sp
    t, p, X, u = sp.symbols('tau p X u', positive=True)
    u0 = (1 - p) / X
    I = sp.integrate((1 - t * u) ** 2 * (1 - (p + u * X) ** -4), (u, u0, 1 / t))
    d = sp.simplify(8 * I - 8 * (X - t * (1 - p)) ** 4 / (3 * t * (t * p + X) * X ** 3))
    print('symbolic difference:', d)
    assert d == 0
    print('IDENTITY HOLDS (sympy)')
except ImportError:
    import mpmath as mp, random
    mp.mp.dps = 40
    random.seed(7); worst = 0
    for _ in range(3000):
        t = random.uniform(.05, .95); p = random.uniform(0, 1); X = random.uniform(.01, 1)
        u0 = (1 - p) / X
        if u0 >= 1 / t: continue
        I = mp.quad(lambda u: (1 - t * u) ** 2 * (1 - (p + u * X) ** -4), [u0, 1 / t])
        f = 8 * (X - t * (1 - p)) ** 4 / (3 * t * (t * p + X) * X ** 3)
        worst = max(worst, abs(8 * I - f) / f)
    print('max relative difference over 3000 random cases:', mp.nstr(worst, 5))
    assert worst < 1e-12
    print('IDENTITY HOLDS (numerically, mpmath 40 digits)')
