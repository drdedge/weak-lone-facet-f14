"""Exact rational geometry shared by the pricing2 checks (stdlib only, no reader imports).

Conventions: the plane E of the probe is spanned by e=(1,0,0) and f=(0,1,0); a vector of
R^3 projects to E by dropping its third coordinate.  Integer quantities use the readers'
scale T = 64*10^9 where noted.
"""
from fractions import Fraction as F
import random

T = 64_000_000_000
D = 1_000_000


def up(a, b):
    """Ceiling of a/b for b>0 (identical to the readers' -(-a//b))."""
    assert b > 0
    return -((-a) // b)


def unit_from_params(p, q):
    """Exact rational unit vector (inverse stereographic projection from -e)."""
    s = 1 + p * p + q * q
    return ((1 - p * p - q * q) / s, 2 * p / s, 2 * q / s)


def unit_near(v, rng, den=4000):
    """Rational unit vector close to the float direction v (v need not be unit)."""
    import math
    n = math.sqrt(sum(c * c for c in v))
    x, y, z = (c / n for c in v)
    if x <= -0.999:
        x = -0.999
    p = F(y / (1 + x)).limit_denominator(den) + F(rng.randint(-3, 3), 50 * den)
    q = F(z / (1 + x)).limit_denominator(den) + F(rng.randint(-3, 3), 50 * den)
    return unit_from_params(p, q)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def scale(c, a):
    return tuple(c * x for x in a)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def norm2(a):
    return dot(a, a)


def child(parent, direction, factor):
    """Row sigma*direction with weak link to parent: sigma = factor*(direction . parent).

    factor = 1 gives an exact tie |q|^2 = q.p.  Returns None if the link is impossible.
    """
    t = dot(direction, parent)
    if t <= 0:
        return None
    return scale(factor * t, direction)


def random_factor(rng):
    """Tie (1) with probability 1/2, otherwise a rational in [0.93, 1)."""
    if rng.random() < 0.5:
        return F(1)
    return F(rng.randint(930, 999), 1000)


def u_from_Q(Q):
    """Exact in-plane unit direction with half-angle tangent Q."""
    Q = F(Q)
    return ((1 - Q * Q) / (1 + Q * Q), 2 * Q / (1 + Q * Q), F(0))


def clip(poly, a, b, c):
    """Clip a convex polygon (list of 2-D Fraction points) by a*y0 + b*y1 <= c."""
    out = []
    n = len(poly)
    for k in range(n):
        P, Q = poly[k], poly[(k + 1) % n]
        fp = a * P[0] + b * P[1] - c
        fq = a * Q[0] + b * Q[1] - c
        if fp <= 0:
            out.append(P)
        if (fp < 0 < fq) or (fq < 0 < fp):
            t = fp / (fp - fq)
            out.append((P[0] + t * (Q[0] - P[0]), P[1] + t * (Q[1] - P[1])))
    return out


def tri_int_sq(A, B, C, h):
    """Exact integral of h(y)^2 over triangle ABC, h linear: h(y)=h0*y0+h1*y1."""
    area = abs((B[0] - A[0]) * (C[1] - A[1]) - (C[0] - A[0]) * (B[1] - A[1])) / 2
    ha, hb, hc = (h[0] * P[0] + h[1] * P[1] for P in (A, B, C))
    return area * (ha * ha + hb * hb + hc * hc + ha * hb + hb * hc + hc * ha) / 6


def poly_int_sq(poly, h):
    tot = F(0)
    for k in range(1, len(poly) - 1):
        tot += tri_int_sq(poly[0], poly[k], poly[k + 1], h)
    return tot


def region(rows, halfplanes=(), big=10**7):
    """Polygon {y: y.q <= 1 for q in rows} intersected with extra half-planes (a,b,c)."""
    poly = [(F(-big), F(-big)), (F(big), F(-big)), (F(big), F(big)), (F(-big), F(big))]
    for a, b, c in halfplanes:
        poly = clip(poly, F(a), F(b), F(c))
    for q in rows:
        poly = clip(poly, F(q[0]), F(q[1]), F(1))
    for P in poly:
        assert abs(P[0]) < big and abs(P[1]) < big, 'region unbounded'
    return poly


def positive_moment(rows, tau):
    """Exact 32 * integral of H^2 over {H>=0} cap {y.q<=1}, H = y0 + tau*y1.

    32*int = 8P in the readers' notation (P = 4*int with the radial 1/4 removed).
    """
    poly = region(rows, [(-1, -tau, 0)])
    return 32 * poly_int_sq(poly, (F(1), tau))


def quadrant_moment(rows, tau):
    """Exact 32 * integral of H^2 over the closed first quadrant cap {y.q<=1}."""
    poly = region(rows, [(-1, 0, 0), (0, -1, 0)])
    return 32 * poly_int_sq(poly, (F(1), tau))


def cos_series_upper(x, terms=7):
    """Partial cosine series through x^(2(terms-1)); an upper bound when terms is odd and 0<x<2."""
    from math import factorial
    return sum((-1) ** m * x ** (2 * m) / factorial(2 * m) for m in range(terms))


def chebyshev(k, x):
    a, b = F(1), F(x)
    if k == 0:
        return a
    for _ in range(2, k + 1):
        a, b = b, 2 * x * b - a
    return b


def rng(seed):
    return random.Random(seed)
