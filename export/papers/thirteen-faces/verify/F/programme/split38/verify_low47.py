from pathlib import Path
import runpy
from functools import cache
v=runpy.run_path(str(Path(__file__).with_name("verify.py")))
T,P,check,ceil,F,angle,high,rays,sector,shared,isqrt,restricted,split=(
    v[name] for name in
    'T P check ceil F angle high rays sector shared isqrt restricted split'.split()
)
tangent=v['core']['tangent']
@cache
def lowray(z,x,r,maxU):
    # Bin N=(1+sqrt(1+8z))/4, where z is the short axial coordinate.
    # F2 gives the actual radius <= N, including all actual radii below 1/4.
    if x<0:return F(5,-z*T,r)
    b=F(3,-z*T,r)
    for i in range(51,201):
        n=i*T//200
        low=n-T//200
        c=low*(2*low-T)//T if low>=T//4 else -T//8
        h=n*(2*n-T)//T
        u=min(maxU*T//100,isqrt(n*n-(c*c if c>0 else h*h if h<0 else 0))+1)
        score=-min(z*c,z*h)+x*u
        b=max(b,F(3,score,ceil(n*r,T)))
    return min(b,F(5,-z*T,r))
@cache
def mesh(N,H,U):
    rr=rays(N,H)
    return rr,[lowray(z,x,r,U) for z,x,r,t in rr]

def probe(box,h):
    N=24
    rr,B=mesh(N,h,28)
    (l,u),(p,v)=box
    a,b=angle(l),angle(u)
    e,f=angle(p),angle(v)
    n=ceil(T*(a[0]*e[2]+e[0]*a[2]),2*a[2]*e[2])
    if n<(58 if u>=8192 else 72)*T//100:return True
    m=max(0,T*(b[0]*f[2]+f[0]*b[2])//(2*b[2]*f[2]))
    caps=[];prior=[];pos=0;last=None
    for z,x,r,t in rr:
        Z=T*z
        w=x*T
        g=max(-r,-high(a,b,-Z,-w))
        G=min(r,high(a,b,Z,w))
        pa=(Z-high((1,0,1),f,-g,isqrt(r*r-g*g)+1))//2
        an=min(g*n,g*m)//T
        if g>0 and m:
            an=max(an,min(
                ((Z*c+w*s)*(c*f[2]+d*f[0]))//(2*d*d*f[2]) for c,s,d in (a,b)
            ))
        if last:
            t0,z0,p0,a0=last
            cost=min((sector(t0,t,x0,x1)+1 for x0,x1 in [(z0,Z),(p0,pa),(a0,an)] if min(x0,x1)>0),default=None)
            if cost is None:return False
            pos+=cost
        last=t,Z,pa,an
        for k,arr in ((6,caps),(5,prior)):
            cap=ceil(n*F(k,-g,r),T)
            j=min(4096,max(-4095,(-g-G)*2048//r))
            X,Y=tangent(k,j)
            beta=max(1,(X*r-Y*g)//(2*n))
            H=X*r+high(a,b,beta*T-Y*Z,-Y*w)+ceil(beta*T*e[0],e[2])
            arr.append(min(cap,ceil(H*H,8*beta*T*T)))
    return shared(rr,B,caps,prior,8*pos)

def run():
    stack=[((4096,2*P),(0,2*P))]
    leaves=0
    while stack:
        box=stack.pop()
        if probe(box,4) or probe(box,5) or probe(box,3):
            leaves+=1
        else:
            stack.extend(split(box,(4,2)))
    return leaves

if __name__=='__main__':
    print('U <= .28',run())
