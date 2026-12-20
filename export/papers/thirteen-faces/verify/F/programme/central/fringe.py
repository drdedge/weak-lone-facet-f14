"""Exhaustive support and section probes for high inclinations."""
from functools import lru_cache
from pathlib import Path
from math import isqrt
import runpy

base = runpy.run_path(str(Path(__file__).resolve().parents[2]/'twelve-cleanroom/verify_twelve.py'))
P,T,F,ceil,tangent,angle,high,orientation,mesh,sector = [base[x] for x in
    'P T F ceil tangent angle high orientation mesh sector'.split()]

def check(ok,*args):
    if not ok:
        raise ArithmeticError(args)

def envelope(k, n, g, G, r, a, b, e, z, w):
    cap = ceil(n * F(k, -g, r), T)
    if k > 2 and n and g < r:
        j = min(4096, max(-4095, (-g - G) * 2048 // r))
        X, Y = tangent(k, j)
        beta = max(1, (X * r - Y * g) // (2 * n))
        H = X * r + high(a, b, beta*T - Y*z, -Y*w) + ceil(beta*T*e[0], e[2])
        cap = min(cap, ceil(H * H, 8 * beta * T * T))
    return cap

@lru_cache(30000)
def arm(k, box, q, side, probe):
    l,u,p,v=box
    a,b,e,f=map(angle,box)
    n=(ceil(a[0]*T,a[2])+ceil(e[0]*T,e[2])+1)//2
    m=max(0,(b[0]*T//b[2]+f[0]*T//f[2])//2)
    N,h,d,ref=probe
    A,B=orientation(q,ref,side)
    out=[]
    for z,x,y,r,t,_ in mesh(N,h,d,2):
        w=-high(A,B,-x*side,-y)
        W=high(A,B,x*side,y)
        g=max(-r,-high(a,b,-z,-w))
        G=min(r,high(a,b,z,W))
        parent=(z-high((1,0,1),f,-g,isqrt(r*r-g*g)+1))//2
        anchor=min(g*n,g*m)//T
        if g>0 and m:
            anchor=max(anchor,min((z*c+w*s)*(c*f[2]+den*f[0])//(2*den**2*f[2]) for c,s,den in (a,b)))
        cap=envelope(k,n,g,G,r,a,b,e,z,w)
        if N:
            out.append((cap,anchor,parent))
        else:
            prev=envelope(k-1,n,g,G,r,a,b,e,z,w)
            prev2=ceil(n*F(k-2,-g,r),T)
            out.append((max(z,anchor,parent),cap,prev,prev2))
    return out

def probe_pair(a,b,q,L,probe):
    N,h,d,ref=probe
    rays=mesh(N,h,d,2)
    A=arm(L-1,a,q,1,probe)
    B=arm(10-L,b,q,-1,probe)
    if not N:
        f=rays[0][-1]
        u,*x=A[0]
        v,*y=B[0]
        return max(u,v)>sum(sorted([*x,*y,f,f,f],reverse=True)[:3])
    old=None
    total=0
    for (z,x,y,r,t,f),(u,g,p),(v,j,o) in zip(rays,A,B,strict=True):
        bound=max(f,u,v,1)
        lower=(z,g,p,j,o,-z//3)
        if old:
            s,w,prev=old
            cost=min((sector(s*65536,t*65536,l,k) for l,k in zip(prev,lower) if l>0 and k>0),default=None)
            if cost is None:
                return False
            total+=sector(s*65536,t*65536,w,bound)-8*(cost+1)
        old=t,bound,lower
    return total>0

def central(a,b,q,L):
    return (q[1]<=7168 and max(a[1],b[1])<=14336 and max(a[3],b[3])<=7168 and
            max(a[1]+a[3],b[1]+b[3])<=18432)
def menu(level,q,L):
    d=min(16,(q[0]+q[1])//1280)
    h=2+3*(L-6)
    yield from ((0,i,j,0) for i,j in ((0,0),(0,12),(6,7),(-6,7),(10,0),(-10,0),(0,22),(8,14),(-8,14)))
    yield (10,6,0,1)
    yield (10,-6,0,-1)
    yield (11,h,d,0)
    yield (12,0,d,0)
    if level>=11:
        yield from ((12,i,0,1 if i>0 else -1) for i in (3,-3,11,-11,17,-17))
        yield from ((14,i,d//2,0) for i in (0,h,-3,h+4))
    if level>=18:
        yield from ((20,i,d0,0) for i in (0,h,-3,h+4) for d0 in (d//2,d,0))
