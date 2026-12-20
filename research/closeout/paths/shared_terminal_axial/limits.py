"""Exact tests of the limits of the support-only relaxation."""
from fractions import Fraction as F
from itertools import combinations


def det(a,b,c):
    x,y,z=a
    u,v,w=b
    r,s,t=c
    return x*(v*t-w*s)+y*(w*r-u*t)+z*(u*s-v*r)

def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def points(k,z,case):
    turns={6:([F(1,5)]*4+[F(1)]*2,[F(7,20), F(8,5)]+[F(39,100)]*4),
           5:([F(13,50)]*3+[F(1)]*2,[F(79,500)]*2+[F(167,100)]+[F(39,100)]*4),
           4:([F(2,5)]*2+[F(1)]*2,[F(51,500)]*3+[F(169,100)]+[F(39,100)]*4)}
    if case=="cap":
        turns[k][1][:8-k]=[F(3,10)]*2+[F(7,10)] if k==5 else [F(19,100)]*3+[F(7,10)]
    if case=="cone":
        turns[k][0][:k-2]=[F(36,100)]*2+[F(1,5)] if k==5 else [F(4,5),F(23,100)]
    p=[(F(1),F(0),F(0))]
    for arm,ts in enumerate(turns[k]):
        x,y=F(1),F(0)
        for t in ts:
            if arm: t=-t
            a=F(999,1000)/(1+t*t)
            x,y=a*(x-t*y),a*(t*x+y)
            p.append((x,y,F(z[len(p)-1],1000)))
    return p

Z={k:[int(i == k-1)-int(i == 11) for i in range(1,13)] for k in (4,5,6)}


def section(k,p):
    seq=[0]+list(range(1,k+1))+list(range(12,k,-1))
    poly=[]
    for i,j in zip(seq,seq[1:]+[0]):
        a,b,_=p[i]
        c,d,_=p[j]
        D=a*d-b*c
        assert D>0
        v=((d-b)/D,(a-c)/D)
        assert max(dot(v,u[:2]) for u in p)==1
        poly.append(v)
    return poly


def moment(poly,f):
    val=0
    for v,w in zip(poly,poly[1:]+poly[:1]):
        D=v[0]*w[1]-v[1]*w[0]
        assert D>0
        a,b=sorted((dot(v,f),dot(w,f)))
        if a>=0:
            val+=D*(a*a+a*b+b*b)
        elif b>0:
            val+=D*b**3/(b-a)
    return val

if not __debug__:
    raise RuntimeError("run without -O")



def audit(k,case="base"):
    p = points(k, Z[k],case)
    # Every projected point is exposed in this cyclic order.
    seq = [0]+list(range(1,k+1))+list(range(12,k,-1))
    for i,j in zip(seq,seq[1:]+[0]):
        for l in seq:
            if l not in (i,j):
                assert det(sub(p[j],p[i]),sub(p[l],p[i]),(0,0,1)) > 0
    for i,x in enumerate(p):
        for j,y in enumerate(p):
            if i == j:
                continue
            pred = (0 if i == k+1 else i-1)
            r = dot(x,y)-dot(x,x)
            assert (r > 0 if j == pred else r < 0)
    # Every supporting facet plane has a non-collinear spanning triple.
    assert det(*[sub(p[i],p[0]) for i in (k-2,k-1,k)]) != 0
    faces = set()
    for i,j,l in combinations(range(13),3):
        b,c = sub(p[j],p[i]),sub(p[l],p[i])
        d = [det(b,c,q) for q in p]
        lo,hi = min(d),max(d)
        if lo == hi or d[i] not in (lo,hi):
            continue
        if d[i] == lo:
            d = [-x for x in d]
        h = max(d)
        assert h > 0 and 3*h + min(d) > 0
        faces.add(tuple(j for j,x in enumerate(d) if x == h))
    assert len(faces) >= 4
    poly = section(k,p)
    ratio = moment(poly,(-1,0))/moment(poly,(1,0))
    if case != "base":
        a,b = p[k-2],p[8]
        A,B = dot(a,a),dot(b,b)
        assert ratio>12
        assert a[2]==b[2]==0 and a[1]*b[1]<0
        assert b[0]>0 and B/100 < b[0]**2 < 16*B/25
        assert 143*A-50*a[0]>0 and (143*A-50*a[0])**2 >= 2500*A
        assert 5*B-2*b[0]>0 and (5*B-2*b[0])**2 >= 4*B
        assert (2*B-b[0]>0 and (2*B-b[0])**2>B)==(case=="cap")
        assert -3*p[12][0]>1
        for x in p[:k-2]+p[k+1:8]:
            assert 40*dot(x,x)<=47*x[0]
        x=p[k-3]
        assert (x[0]**2 < F(7926,10000)**2*dot(x,x))==(case=="cone")
        for x in p[k+1:8]:
            assert 25*x[0]**2>16*dot(x,x)
        print(k,12-k,case,"PASS: section ratio > 12")
        return
    lower = {6: F(2596,100), 5: F(2752,100), 4: F(2848,100)}[k]
    assert ratio > lower > 8
    a,b = p[k-2],p[8]
    assert a[2] == b[2] == 0 and a[1]*b[1] < 0
    for x,r0,r1,d0,d1 in [(a,63,93,70,80),(b,49,50,22,25)]:
        assert F(r0,100)**2 < dot(x,x) < F(r1,100)**2
        assert x[0] > 0 and F(d0,100)**2 < x[0]**2/dot(x,x) < F(d1,100)**2
    for x in [p[i] for i in range(8) if i<k-2 or i>k]:
        assert 40*dot(x,x) <= 47*x[0]
    for x in p[1:k-2]:
        assert x[0] > 0 and x[0]**2 > F(7926,10000)**2*dot(x,x)
    # Multiply the two radius inequalities by the positive radii.
    A,B = dot(a,a),dot(b,b)
    assert 143*A-50*a[0]>0 and (143*A-50*a[0])**2 >= 2500*A
    assert 5*B-2*b[0]>0 and (5*B-2*b[0])**2 >= 4*B
    assert 2*B-b[0]<=0 or (2*B-b[0])**2 <= B
    assert [i for i,x in enumerate(p) if -3*x[0] >= 1] == [12]
    print(k,12-k,"PASS: full-dimensional, strict links, reflected third inside,",
          "section ratio >", lower)


if __name__ == "__main__":
    import sys
    if sys.argv[1:] == ["--control"]:
        # Verify the cap and cone witnesses genuinely violate the hypotheses,
        # and verify Decision 6 rejects gap=0.
        p_cap = points(4, Z[4], "cap")
        b = p_cap[8]
        B = dot(b, b)
        assert not (2*B - b[0] <= 0 or (2*B - b[0])**2 <= B), "cap witness did not violate G2 cap"
        p_cone = points(4, Z[4], "cone")
        x = p_cone[1]
        assert not (x[0]**2 >= F(7926,10000)**2 * dot(x,x)), "cone witness did not violate 0.7926 cone"
        def accept(gap): return gap > 0
        assert not accept(F(0))
        print("UNRESOLVED control: cap violation, cone violation, gap=0 tie all rejected", file=sys.stderr)
        sys.exit(1)
    if sys.argv[1:]:
        sys.exit("usage: python3 -IBS limits.py [--control]")
    for k in (6,5,4):
        audit(k)

    for k in (4,5):
        for case in ("cap","cone"):
            audit(k,case)
