"""Rational checks for the transfer lemmas in TRANSFER.md."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("run with assertions enabled")


def T(k, x):
    a, b = Q(1), x
    for _ in range(k-1):
        a, b = b, 2*x*b-a
    return b


def floor_check(k, rho, v):
    # Find t with T_k(t) <= v and rho*t^k > .4*(1+v).
    a, b = Q(3, 4), Q(1)
    assert k in (3,4) and T(k,a) < v
    for _ in range(32):
        t = (a+b)/2
        if T(k,t) <= v:
            a = t
        else:
            b = t
    assert T(k,a) <= v and rho*a**k > Q(2,5)*(1+v)


def cone_check(k,d,v):
    # r_pre <= (k-2+d)/(k-1), k = B pivot depth.
    m = k-2
    assert k in (3,4) and 1 > d > v > 0
    assert m*d+2*d*d > 1
    assert (m+2*d)**2*v*v*(1-d*d) < (m*d+2*d*d-1)**2*(1-v*v)
    assert d*d*(1-v) > (1-d*d)*(1+v)
    # At the worst corner the upper bound is strictly below G2.
    a = (1+v)*(m+1)/(2*(m+d)) - d*v
    assert a > 0 and a*a > (1-d*d)*(1-v*v)


def check():
    assert Q(77,200) > Q(50,143)
    assert Q(78,200) > Q(50,143)
    for j, rho, vmax in [(3,'0.67','0.2288'),(3,'0.78','0.80'),
                          (4,'0.616','0.2222'),(4,'0.80','0.80')]:
        floor_check(j,Q(rho),Q(vmax))
    for d,v in [('0.90','0.10'),('0.92','0.30'),('0.95','0.50'),
                ('0.97','2/3'),('0.98','0.80')]:
        for j in (3,4):
            cone_check(j,Q(d),Q(v))
    c = Q('0.7926')
    assert (1+c)/(2*c) < Q('1.175')
    assert (2+c)/(3*c) < Q('1.175')
    assert (1+Q(20,27))/(2*Q(20,27)) == Q('1.175')
    assert (2+Q(80,101))/(3*Q(80,101)) == Q('1.175')
    print("PASS short floors, four long floors, ten cone caps, early balls")


if __name__ == "__main__":
    import sys
    if sys.argv[1:] == ["--control"]:
        # 1. Lowered long floor rho=0.60 at j=3, vmax=0.80 must fail floor_check.
        failed = False
        try:
            floor_check(3, Q('0.60'), Q('0.80'))
        except AssertionError:
            failed = True
        assert failed, "rho=0.60 unexpectedly passed floor_check"
        # 2. Weakened predecessor cosine d=0.70 must fail early ball 1.175 check.
        assert not ((1 + Q('0.70')) / (2 * Q('0.70')) < Q('1.175'))
        # 3. Weakened predecessor cosine d=0.80, v=0.80 must fail cone_check.
        cone_failed = False
        try:
            cone_check(3, Q('0.80'), Q('0.80'))
        except AssertionError:
            cone_failed = True
        assert cone_failed, "d=0.80, v=0.80 unexpectedly passed cone_check"
        # 4. Decision 6 strict > tie rejection
        def accept(gap): return gap > 0
        assert not accept(Q(0))
        print("UNRESOLVED control: rho=0.60, d=0.70 ball<1.175, d=0.80 cone, gap=0 all rejected", file=sys.stderr)
        sys.exit(1)
    if sys.argv[1:]:
        sys.exit("usage: python3 -IBS transfer.py [--control]")
    check()
