"""Two-arm certificate using contiguous winner intervals. Python 3.9+."""
from fractions import Fraction as F
from math import isqrt

if not __debug__:
    raise RuntimeError("run without -O")

S = 10**9
Y = [F(a, 8) for a in (-48,-24,-16,-12,-8,-6,-4,-2,0,1,2,4,6,8,12,16,24,48)]


def lower(x):
    return F(isqrt(x.numerator * S**2 // x.denominator), S)


def upper(x):
    return lower(x) + F(1, S)


def up(x):
    return F(-((-x.numerator * S) // x.denominator), S)


def bound(k, r, d, length2):
    # d bounds n.Y above. Stay on the increasing Chebyshev branch.
    # For k=4,5 these starting values lie just above cos(pi/k).
    L = lower(length2)
    R = L + F(1, S)
    z = min(F(1), d / (L if d >= 0 else R))
    assert z >= -1
    if k == 2:
        return up(r*(R+d)/2)
    lo = {3:500000000, 4:707106782, 5:809016995}[k]
    hi = S
    while hi-lo > 1:
        t = (lo+hi)//2
        a,b = 1,t
        for _ in range(k-1):
            a,b = b,2*t*b-S*S*a
        if b*z.denominator >= z.numerator*S**k:
            hi = t
        else:
            lo = t
    return up(r*R*F(hi,S)**k)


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


def credit(arm, rows, weights, tip):
    # Rows are (early or preterminal, A tip, B tip). Drop all
    # coordinates at which this tip has no possible advantage.
    active = []
    budget = 0
    for y,row,c in zip(Y,rows,weights):
        b = max(row[0],row[3-arm])
        if row[arm] > b:
            w = min(c, F((c.numerator*1000)//c.denominator,1000))
            if w > 0:
                active.append((y,w,b))
                budget += w*(row[arm]-b)
    extra = 0
    for i in range(len(active)):
        x = y = cost = 0
        for slope,w,b in active[i:]:
            x -= w
            y += w*slope
            cost += w*b
            extra = max(extra,tip(arm,x,y)-cost)
    return max(0,budget-extra)


def certificate(box, gamma=F(-4,5)):
    u,U,p,P,v,V,q,Q = box
    assert 0 <= u <= U < 1 and 0 <= v <= V < 1
    assert 0 < p <= P <= 1 and 0 < q <= Q <= 1
    assert -1 <= gamma < 1
    C = lower((1-gamma)/2)
    assert C > 0
    w,W = C*lower(1-U*U),upper(1-u*u)
    z,Z = C*lower(1-V*V),upper(1-v*v)

    def tip(arm,x,y,pre=0):
        assert x < 0
        if arm == 1:
            return bound(3-pre,P,u*x+y*(W if y >= 0 else w),x*x+y*y)
        return bound(5-pre,Q,v*x-y*(z if y >= 0 else Z),x*x+y*y)

    def row(y):
        base = max(F(7,10)*(upper(1+y*y)-1),
                   tip(1,-1,y,1),tip(2,-1,y,1))
        return base,tip(1,-1,y),tip(2,-1,y)

    def width(a,b,r):
        return max((4/r-3*d)/lower(1-d*d) for d in (a,b))

    M8 = 8*(width(u,U,p)+width(v,V,q))/C
    rows = [row(y) for y in Y]
    N,c = fan(list(map(max,rows)))
    gains = [credit(arm,rows,c,tip) for arm in (1,2)]
    return (N,*gains,M8)


def check():
    assert 2*707106782**2 > S*S and (4*809016995-S)**2 > 5*S*S
    for a,b in [(63,75),(75,84),(84,94)]:
        box = tuple(F(t,100) for t in (60,80,a,b,18,28,47,54))
        n,A,B,m = certificate(box)
        assert n+A+B-m > 1
        if a == 84:
            assert n+A < m and n+B < m
        print("PASS p/0.01",a,b,"N, gain A, gain B, 8M (rounded down to .001)",
              *(int(x*1000) for x in (n,A,B,m)), "gap >",int(n+A+B-m))


if __name__ == "__main__":
    import sys
    if sys.argv[1:] == ["--control"]:
        # Verify geometric hypothesis mutations fail on the tightest box (84..94).
        box_ok = tuple(F(t,100) for t in (60,80,84,94,18,28,47,54))
        n, A, B, m = certificate(box_ok)
        assert n + A + B - m > 0
        # 1. W=0.50 (gamma = -0.50 -> C = sqrt((1-gamma)/2) lowered)
        n1, A1, B1, m1 = certificate(box_ok, gamma=F(-1,2))
        assert not (n1 + A1 + B1 - m1 > 0), "gamma=-0.50 unexpectedly passed"
        # 2. Lowered q_min (0.47 -> 0.35)
        box_q = tuple(F(t,100) for t in (60,80,84,94,18,28,35,54))
        n2, A2, B2, m2 = certificate(box_q)
        assert not (n2 + A2 + B2 - m2 > 0), "q_min=0.35 unexpectedly passed"
        # 3. Decision 6 gap=0 tie rejection
        def accept(gap): return gap > 0
        assert not accept(F(0))
        print("UNRESOLVED control: gamma=-0.50 (gap=", n1+A1+B1-m1,
              "), q_min=0.35 (gap=", n2+A2+B2-m2, "), gap=0 all rejected", file=sys.stderr)
        sys.exit(1)
    if sys.argv[1:]:
        sys.exit("usage: python3 -IBS ordered.py [--control]")
    check()
