"""Coverage interfaces and rational ray checks for the 5+6 proofs."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from runpy import run_path
from itertools import product

P=16384
here=Path(__file__).resolve().parent
outer=here.parent/'central'
general=run_path(str(here.parent/'general'/'verify.py'))
check=general["require"]
T=general["T"]

def fringe():
    stream=iter((outer/'proof6.txt').read_text().rstrip('\n'))
    counts=[0]*4
    def descend(a,b):
        v=ord(next(stream,' '))-50
        if v==-4:
            w=[(y-x)*k for x,y,k in zip(a,b,(2,2,1,1,2),strict=True)]
            j=w.index(max(w))
            half=(a[j]+b[j])//2
            check(a[j]<half<b[j])
            descend(a,b[:j]+(half,)+b[j+1:])
            descend(a[:j]+(half,)+a[j+1:],b)
        elif v==-2:
            counts[0]+=1
            counts[1]+=int(b[4]>6250)
            check(max(b[:2])<=14336 and max(b[2:])<=7168)
            check(all(b[j]+b[j+2]<=18432 for j in (0,1)))
        elif v==-1:
            check(max(a[0]+a[2],a[1]+a[3])>=2*P)
            counts[2]+=1
        else:
            check(v>=0)
            counts[3]+=1
    descend((3072,3072,0,0,0),(2*P,2*P,2*P,2*P,P))
    check(next(stream,None) is None)
    check(counts==[2865,229,70,16643])
    print('retained, upper subset, impossible, delegated probes',counts)

def budgets():
    rows=run_path(str(outer/'ranges.py'))['slices']
    end=0
    pairs=0
    for l,h,d,s,b,N in rows:
        check(end==l<h<=6250 and (h<=1600 or l>=1600))
        for out5,out6 in product((0,1),repeat=2):
            if h<=1600 and not(out5 or out6):
                continue
            short=10**6-b if out5 else s
            long=10**6-s if out6 else b
            check(short+long<=10**6,l,h,out5,out6)
            pairs+=1
        # Check actual integer rays in reversed order.
        rays=run_path(str(outer/'ring.py'))['rays']
        for a,c in zip(rays(5,N,d),reversed(rays(6,N,d)),strict=True):
            z,x,r,t,y,B=a
            check(c==(z,-x,r,t,y,B))
        end=h
    check(end==6250)
    print('paired budgets',pairs,'reversed fans',len(rows))

def trig(t):
    return (1-t*t)/(1+t*t),2*t/(1+t*t)

def geometry():
    target=Q(5750,P)
    for A,m,H,n in general['BANDS']:
        a,b=Q(A,10000),Q(n,m)
        check(a<=target)
        target=(a+b)/(1-a*b)
        check(0<target<=Q(3,4))
    check(target>=Q(11500,P) and Q(19,100)>=Q(3100,P) and Q(1,10)>=Q(1600,P))
    print('last inclination tangent',target)
    count=0
    common=None
    for j in range(11):
        d=12*j
        c,s=trig(Q(j,100))
        C,D=general['trig'](j,100)
        data=general['balance'](5,6,(250,220),15,825,80,2,435,d)
        if common is None:common=data[:-1]
        check(common==data[:-1] and all(v>=0 for v in data[2]))
        for (z,x,h),B in zip(data[1],data[3],strict=True):
            check(0<=h<=T and abs(z)<=T and abs(x)<=T and z*d%1000==0)
            check(z%4==0)
            r2=z*z+x*x+(z//4)**2
            check(B>0 and 4*B>=z and (4*B-z)**3>=27*B*r2)
            y=z*d//1000
            R2=z*z+x*x+y*y
            for sign in (-1,1):
                exact=c*x*sign+s*y
                projected=(x*sign*C+y*D)//T
                for A,m,H,n in general['BANDS']:
                    a,b=trig(Q(A,10000))
                    ca,sa=general['trig'](A,10000)
                    v=(ca*z+sa*projected)//T+16
                    w=isqrt(R2)+1
                    check(abs(v)<w)
                    t=isqrt(w*w-v*v)+1
                    Z=a*z+b*exact
                    # Compare v/sqrt(v*v+t*t) to Z/sqrt(R2) by sign.
                    check(v>=Z)
                    if Z>=0:
                        check(v*v*R2>=Z*Z*(v*v+t*t))
                    check(v*v+t*t>=R2 and (m*m-n*n)*t>=2*n*m*v)
                    count+=1
    print('synthetic rays with exact angle and length checks',count)

def ids():
    lib=run_path(str(here.parents[1]/"twelve-cleanroom"/"independent_audit.py"))
    found=[]
    for n in (12,13):
        for tid,t in enumerate(lib['ordered'](n)):
            words=lib['chains'](t)
            for a in (u for u in words if len(u)==5):
                for b in (u for u in words if len(u)==6 and u[0]!=a[0]):
                    if all(len(p)<=2 or p[-1] in a+b for p in words):
                        found.append((n,tid))
    check(found==[(12,2923),(13,2923),(13,7481),(13,7653)])
    print('5+6 plus free depth two',found)

if __name__=='__main__':
    fringe()
    budgets()
    geometry()
    ids()
