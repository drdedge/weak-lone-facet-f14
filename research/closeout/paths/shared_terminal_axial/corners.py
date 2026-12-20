"""Exact radius-corner proof. All arithmetic is integer or rational."""
from fractions import Fraction as F
from math import isqrt
import sys

if not __debug__:
    raise RuntimeError("run without -O")

S = 10**7
T = 1000
Y = (-64,-40,-24,-16,-12,-8,-6,-4,-3,-2,-1,0,1,2,3,4,6,8,12,16,24,32,40,48,64)
# X=-8, Y as above. Unit slopes are Y/8. Radii and cosines use scale S.


def ceil(a,b):
    assert b > 0
    return -((-a)//b)


def sin_lo(d):
    return isqrt(S*S-d*d)


def reach(k, dot, L):
    # dot is in units S, L bounds S*length, L-1 is a lower bound.
    if k == 2:
        return ceil(L+dot,2)
    low = {3:5000000,4:7071068,5:8090170}[k]
    high = S
    den = L if dot < 0 else L-1
    rhs = dot*S**k
    while high-low > 1:
        m = (low+high)//2
        b = m*m
        if k == 3:
            t = m*(4*b-3*S*S)
        elif k == 4:
            t = 8*b*(b-S*S)+S**4
        else:
            t = m*(16*b*b-20*b*S*S+5*S**4)
        if t*den >= rhs:
            high = m
        else:
            low = m
    return ceil(L*high**k,S**k)


def length(x,y):
    return isqrt((x*x+y*y)*S*S)+1


def tip(k,d,lo,hi):
    # Transverse component in [lo,hi], axial component >= d.
    def call(x,y,pre=0):
        assert x < 0
        return reach(k-pre,d*x+(hi if y >= 0 else lo)*y,length(x,y))
    return call


def profile(a,b):
    return [(ceil(7*(length(-8,y)-8*S),10),a(-8,y,1),b(-8,y,1),
             a(-8,y),b(-8,y)) for y in Y]


def clamp(rows,p,q):
    return [(max(e*S,l*p,r*q),a*p,b*q) for e,l,r,a,b in rows]


def tangent(rows,t):
    # h_i = max(row)/S^2 for the unnormalised ray (-8,Y_i).
    # L_i = -F(ray_i) = 8-t*Y_i. Omit triangles crossing the sign line.
    h = [F(max(r),S*S) for r in rows]
    L = [8-t*y for y in Y]
    N = F(0)
    c = [F(0)]*len(h)
    for i in range(len(h)-1):
        if min(L[i:i+2]) < 0:
            continue
        a,b = 1/h[i],1/h[i+1]
        m,n = a*L[i],b*L[i+1]
        d = 8*(Y[i+1]-Y[i])*a*b
        N += d*(m*m+m*n+n*n)
        c[i] += d*a*(3*m*m+2*m*n+n*n)
        c[i+1] += d*b*(m*m+2*m*n+3*n*n)
    w = [int(v*T) for v in c]
    return N+sum(i*j for i,j in zip(w,h))/T,w


def saving(arm,rows,weights,fn,r):
    items=[]
    budget=0
    for y,row,w in zip(Y,rows,weights):
        b = max(row[0],row[3-arm])
        if w and row[arm]>b:
            items.append((y,w,b))
            budget += w*(row[arm]-b)
    extra=0
    for i in range(len(items)):
        x=y=z=0
        for slope,w,b in items[i:]:
            x -= 8*w
            y += w*slope
            z += w*b
            extra=max(extra,r*fn(x,y)-z)
    return max(0,budget-extra)


def cell(a,b,ps,qs,m8,t=F(0)):
    rows = profile(a,b)
    fixed,w = tangent(clamp(rows,max(ps),max(qs)),t)
    gaps=[]
    for p in ps:
        for q in qs:
            r = clamp(rows,p,q)
            cost = sum(weight*max(row) for weight,row in zip(w,r))
            base = fixed-F(cost,T*S*S)-m8(p,q)
            if base <= 0:
                base += F(saving(1,r,w,a,p)+saving(2,r,w,b,q),T*S*S)
            gaps.append(base)
    return min(gaps)


C = isqrt(9*S*S//10)


def middle(u,U,v,V,p,P,factor=8):
    a = tip(3,u,C*sin_lo(U)//S,sin_lo(u)+1)
    b = tip(5,v,-sin_lo(v)-1,-(C*sin_lo(V)//S))

    def width(i,j,r):
        return max(F(4*S*S-3*r*d,r*sin_lo(d)) for d in (i,j))

    def m8(r,s):
        return F(factor*S,C)*(width(u,U,r)+width(v,V,s))

    return cell(a,b,(p,P),(2*(S+v)//5,ceil(S+V,2)),m8)


def high(v,V,t):
    # Plane e,b. No positive-side A cut is needed.
    a = tip(3,93*S//100,-sin_lo(93*S//100)-1,0)
    b = tip(5,v,sin_lo(V),sin_lo(v)+1)

    def m8(r,s):
        D = sin_lo(V)
        assert D>t*V
        return 8*(1+t*F(S*S-s*v,s*D))**4/(t*(1-t*F(V,D)))

    return cell(a,b,(S,),(2*(S+v)//5,ceil(S+V,2)),m8,t)


def check():
    assert C*C*10 <= 9*S*S
    assert 2*7071068**2 > S*S and (4*8090170-S)**2 > 5*S*S
    unit = S//100
    gaps = []
    for i in range(65,93,5):
        u,U = i*unit,min(i+5,93)*unit
        for j in range(10,80,2):
            v,V = j*unit,(j+2)*unit
            for p,P in ((50*(S+u)//143,77*unit),(77*unit,ceil(3*S+U,4))):
                assert p<P
                gaps.append(middle(u,U,v,V,p,P))
    assert len(gaps)==420 and min(gaps)>F(7,100)
    print("PASS middle: 420 boxes, 1680 radius corners, gap > .07")
    high_gaps = []
    tilts = (20,25,25,25,30,30,25,25,25,20,20,20,25,25)
    assert len(tilts)==14
    for i,t in enumerate(tilts):
        v = (10+5*i)*unit
        high_gaps.append(high(v,v+5*unit,F(t,100)))
    assert min(high_gaps)>2
    print("PASS high: 14 boxes, 28 radius endpoints, gap > 2")


def cap(d):
    # Valid for -0.45 <= d <= .6; return an upper bound scaled by S.
    c = 7926*S//10000
    num = (2*S+c)*(d*c+(sin_lo(d)+1)*(sin_lo(c)+1))
    return ceil(num,3*S*S)


def low(u,U,v,V,p,P):
    a=tip(3,u,sin_lo(u),sin_lo(U)+1)
    b=tip(5,v,-sin_lo(v)-1,-(4*sin_lo(V)//5))

    def m8(r,s):
        k=F(12998,10000)
        wa=F(sin_lo(U)+1,S)
        top=(wa*S+k*U)/r
        assert top>=k
        right=4*top-3*k
        left=max(F(4*S*S-3*s*d,s*sin_lo(d)) for d in (v,V))*F(5,4)
        return 8*(left+right)

    return cell(a,b,(p,P),(2*(S+v)//5,ceil(S+V,2)),m8)


def check_low():
    unit=S//100
    c=F(7926,10000)
    assert c*c > F(12998,10000)**2*(1-c*c)
    assert 2*(1+c)*F(3,5)*F(61,100) < (2*c+2*c*c-1)*F(4,5)
    assert F(61,100)**2 > 1-c*c
    assert (2+c)*c/3 > F(50,143)
    assert cap(-45*unit)*143 < 50*(S-45*unit)
    results=[]
    for start,end,du,dv in [(-45,-15,5,5),(-15,0,3,2)]:
        for i in range(start,end,du):
            u,U=i*unit,(i+du)*unit
            p,P=50*(S+u)//143,cap(U)
            assert p < P
            cuts=[p,P] if du==5 else [p,(p+P)//2,P]
            for l,h in zip(cuts,cuts[1:]):
                for j in range(10,80,dv):
                    results.append(low(u,U,j*unit,(j+dv)*unit,l,h))
    assert len(results)==434 and min(results)>F(7,1000)
    print("PASS low: 434 boxes, 1736 radius corners, gap > .007")


if __name__ == "__main__":
    if sys.argv[1:] == ["--control"]:
        unit = S//100
        box = (65*unit,70*unit,10*unit,12*unit,50*(S+65*unit)//143,77*unit)
        assert middle(*box) > 0
        gap = middle(*box,factor=30)
        if gap <= 0:
            print("UNRESOLVED 30M", box, "gap =", gap, file=sys.stderr)
            sys.exit(1)
        raise RuntimeError("unexpected control pass")
    if sys.argv[1:] == ["--control-geom"]:
        unit = S//100
        box = (65*unit,70*unit,10*unit,12*unit,50*(S+65*unit)//143,77*unit)
        assert middle(*box) > 0
        # 1. Lowered p_min (0.20(1+u))
        box_p = (65*unit,70*unit,10*unit,12*unit,20*(S+65*unit)//100,77*unit)
        gp = middle(*box_p)
        assert gp <= 0, f"lowered p_min unexpectedly passed: {gp}"
        # 2. Decision 6 strict > tie rejection
        def accept(g): return g > 0
        assert not accept(F(0))
        print("UNRESOLVED geom: p_min=0.20(1+u) gap =", gp, "gap=0 rejected", file=sys.stderr)
        sys.exit(1)
    if sys.argv[1:]:
        sys.exit("usage: python3 -IBS corners.py [--control|--control-geom]")
    check()
    check_low()
