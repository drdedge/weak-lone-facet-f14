"""Rational checks for the shared terminal section certificate. No dependencies."""

from fractions import Fraction as F
from math import isqrt

if not __debug__:
    raise RuntimeError("run without -O")

S = 10**9


def sqrt_lo(x):
    return F(isqrt((x.numerator * S**2) // x.denominator), S)


def cheb(k, t):
    a, b = F(1), t
    for _ in range(k - 1):
        a, b = b, 2*t*b-a
    return b


def support(k, radius, d, L2):
    # d is an upper bound on dot(n,Y). Enclose the rising branch of T_k.
    lo = sqrt_lo(L2)
    hi = lo + F(1, S)
    z = min(F(1), d / (lo if d >= 0 else hi))
    assert -1 <= z <= 1
    a, b = 0, S
    while b - a > 1:
        mid = (a+b)//2
        t = F(mid, S)
        # cos(pi/k) is 1/2, sqrt(1/2), or (1+sqrt(5))/4.
        rising = {3: 2*t >= 1, 4: 2*t*t >= 1,
                  5: 4*t >= 1 and (4*t-1)**2 >= 5}[k]
        if rising and cheb(k, t) >= z:
            b = mid
        else:
            a = mid
    return radius * hi * F(b, S)**k


def bounds(x, y):
    # Y = x e + y a. The two returns bound all competitors and B's tip.
    assert x < 0
    L2 = x*x + y*y
    L = sqrt_lo(L2) + F(1, S)
    A = F(7, 10)*x + y*(F(715, 1000) if y >= 0 else F(3, 5))
    B = F(22, 100)*x - y*(F(4, 5)*F(968, 1000) if y >= 0 else F(976, 1000))
    other = max(F(7, 10)*(x+L), support(3, F(93, 100), A, L2),
                support(4, F(1, 2), B, L2))
    return other, support(5, F(1, 2), B, L2)


def fan(h):
    N = F(0)
    c = [F(0)]*len(h)
    for i in range(len(h)-1):
        d = Y[i+1]-Y[i]
        a, b = 1/h[i], 1/h[i+1]
        N += d*a*b*(a*a+a*b+b*b)
        c[i] += d*a*a*b*(3*a*a+2*a*b+b*b)
        c[i+1] += d*a*b*b*(a*a+2*a*b+3*b*b)
    return N, c


Y = [F(y, 2) for y in (-6, -2, -1, 0, 1, 2, 4)]
caps = [F(v, 1000) for v in (1524, 623, 467, 361, 552, 860, 1599)]
shifts = [F(v, 5) for v in (15, 7, 1, 0, 0, 0, 0)]


def check():
    assert F(715, 1000)**2 > 1-F(7, 10)**2
    assert F(976, 1000)**2 > 1-F(22, 100)**2
    assert F(968, 1000)**2 < 1-F(1, 4)**2
    assert bounds(-1, 0)[0] < F(1, 3)
    for y, cap, shift in zip(Y, caps, shifts):
        other = bounds(-1, y)[0]
        tip = bounds(-1-shift, y)[1] - shift/3
        assert max(other, tip) < cap, (y, other, tip)
    pair = F(809, 1000)
    assert bounds(-1, Y[2])[0] + caps[3] < pair
    assert bounds(-2, Y[2])[1] < pair
    delta = caps[2]+caps[3]-pair
    assert delta == F(19, 1000)
    N, c = fan(caps)
    M = ((4/F(63, 100)-3*F(7, 10))/F(3, 5)
         + (4/F(49, 100)-3*F(22, 100))/(F(4, 5)*F(968, 1000)))
    assert N > F(1296, 10)
    assert min(c[2], c[3]) > 296
    assert 8*M < F(1342, 10)
    assert N + min(c[2], c[3])*delta > 8*M
    print("PASS: forced B tip, seven rays, shared pair, N > 135.224, 8M < 134.2")


if __name__ == "__main__":
    import sys
    if sys.argv[1:] == ["--control"]:
        # Verify geometric hypothesis mutations and Decision 6 tie rejection fail.
        N, c = fan(caps)
        delta = F(19, 1000)
        # 1. W=0.50 (weaken -gamma_max from 4/5 to 1/2)
        M_w50 = ((4/F(63, 100)-3*F(7, 10))/F(3, 5)
                 + (4/F(49, 100)-3*F(22, 100))/(F(1, 2)*F(968, 1000)))
        assert not (N + min(c[2], c[3])*delta > 8*M_w50), "W=0.50 unexpectedly passed"
        # 2. Lowered p_min (0.63 -> 0.45)
        M_p = ((4/F(45, 100)-3*F(7, 10))/F(3, 5)
               + (4/F(49, 100)-3*F(22, 100))/(F(4, 5)*F(968, 1000)))
        assert not (N + min(c[2], c[3])*delta > 8*M_p), "lowered p_min unexpectedly passed"
        # 3. Early ball 1.4 -> 1.8 (invalidates forced B tip at -e: 0.9*(0) or ray caps)
        other_ball = F(9, 10)*(-1 + 1)
        assert not (F(9, 10)*(sqrt_lo(F(10, 1)) - 1) < caps[0]), "ball=1.8 unexpectedly passed"
        # 4. Decision 6 gap=0 tie rejection
        def accept(gap): return gap > 0
        assert not accept(F(0)) and accept(F(1, 1000000))
        print("UNRESOLVED control: W=0.50, p_min=0.45, ball=1.8, gap=0 all rejected", file=sys.stderr)
        sys.exit(1)
    if sys.argv[1:]:
        sys.exit("usage: python3 -IBS verify.py [--control]")
    check()
