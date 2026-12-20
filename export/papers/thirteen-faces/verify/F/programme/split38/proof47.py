"""Separate short and long gauge for 4+7."""
from pathlib import Path
import runpy
from functools import lru_cache
import sys
v=runpy.run_path(str(Path(__file__).with_name("verify.py")))
T,P,check,ceil,F,angle,high,rays,sector,shared,isqrt,restricted,split=(
    v[name] for name in
    'T P check ceil F angle high rays sector shared isqrt restricted split'.split()
)
tangent=v['core']['tangent']
def setup(h,d,q,num=30,bridge=False):
    global N,H,D,RR,B,A,Q,BRIDGE
    BRIDGE=bridge
    N,H,D=num,h,d
    RR=[(z,x,isqrt(T*T*(z*z+x*x+D*D*t*t))+1,t) for z,x,_,t in rays(N,H)]
    B=[max(F(5 if x<0 else 3,-T*z,r),340*r//1000,
        (430*16*t+60*16*l)*T//1000,(430*x-130*z)*T//1000)
        for l,(z,x,r,t) in enumerate(RR,-N)]
    A=sum(sector(RR[i][3],RR[i+1][3],B[i],B[i+1])+1 for i in range(2*N))
    Q=ceil(A*q,1000)

def cap(k,n,a,b,e,g,G,w,z,r):
    if not n or g>=r:return 0
    cap=ceil(n*F(k,-g,r),T)
    j=min(4096,max(-4095,(-g-G)*2048//r))
    X,Y=tangent(k,j)
    beta=max(1,(X*r-Y*g)//(2*n))
    h=X*r+high(a,b,beta*T-Y*z,-Y*w)+ceil(beta*T*e[0],e[2])
    return min(cap,ceil(h*h,8*beta*T*T))

def prepare(box,k):
    sign=1 if k==3 else -1
    (l,u),(p,v),(y,Y)=box
    if l+p>=2*P:return None
    a,b=angle(l),angle(u)
    e,f=angle(p),angle(v)
    n=ceil(T*(a[0]*e[2]+e[0]*a[2]),2*a[2]*e[2])
    m=max(0,T*(b[0]*f[2]+f[0]*b[2])//(2*b[2]*f[2]))
    check(n>0)
    if k==6 and 100*n<(58 if BRIDGE else 80 if H>=3 and u<=5000 else 72)*T:return None
    if k==3 and 100*Y*n*high(a,b,0,T)<28*P*T*T:return None
    pos=0
    last=None
    data=[]
    for i,(z,x,r,t) in enumerate(RR):
        Z=T*z
        W=-x*T*sign
        tilt=0 if k==6 else D*t*T
        w=min(W*y+tilt*isqrt(P*P-y*y),W*Y+tilt*isqrt(P*P-Y*Y))//P
        g=max(-r,-high(a,b,-Z,-w))
        if (i<=N if k==3 else i>=N):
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
        if k==3 and x<0:
            data.append((B[i],B[i],B[i],r,0,0))
            continue
        G=min(r,high(a,b,Z,ceil(max(W*y,W*Y)+tilt*P,P)))
        lo=max(-T,min((-G*T)//r,(-G*T)//(r-1)))
        hi=min(T,max(ceil(-g*T,r),ceil(-g*T,r-1)))
        c=cap(k,n,a,b,e,g,G,w,Z,r)
        prev=cap(k-1,n,a,b,e,g,G,w,Z,r)
        earlier=ceil(n*F(k-2,-g,r),T)
        data.append((c,prev,earlier,r,lo,hi))
    return k,n,data,8*pos+(Q if k==3 else A-Q)

def test(info,L=0,U=0):
    k,n,data,target=info
    caps=[];prior=[]
    for i,(c,p,earlier,r,lo,hi) in enumerate(data):
        if (L or U) and not (k==3 and RR[i][1]<0):
            if c>B[i]:
                c=min(c,ceil(n*restricted(k,k-2,lo,hi,r,L,U),T))
            if p>B[i]:
                p=max(earlier,min(p,ceil(n*restricted(k-1,k-2,lo,hi,r,L,U),T)))
        caps.append(c)
        prior.append(p)
    return shared(RR,B,caps,prior,target)

def conditional(info):
    k=info[0]
    pivot=3900 if k==3 else 3080
    top=8400 if k==3 else 4260
    stack=[(0,pivot),(pivot,0)]
    while stack:
        a,b=stack.pop()
        if test(info,a,b):continue
        if not b:
            if a>=top:return False
            m=top
        elif b-a>36:
            m=(a+b)//2
        else:return False
        stack.extend([(a,m),(m,b)])
    return True

def run(k,low,start=0,end=P,upper=2*P):
    stack=[((low,upper),(0,2*P),(start,end) if k==3 else (P,P))]
    counts=[0,0,0]
    while stack:
        box=stack.pop()
        info=prepare(box,k)
        if info is None:
            counts[0]+=1
        elif info and test(info):
            counts[1]+=1
        elif info and k==6 and box[0][1]-box[0][0]<=100 and conditional(info):
            counts[2]+=1
        else:
            stack.extend(split(box,(4,2,3)))
            continue
    print("factors",k,"domain",low,upper,start,end,"leaves",sum(counts),counts,flush=True)


def main():
    low = runpy.run_path(str(Path(__file__).with_name('verify_low47.py')))
    print('U <= .28',low['run'](),flush=True)
    for h,d,q in ((2,0,556),(2,1,560),(3,1,596)):
        setup(h,d,q)
        print('fan',h,d,q,'baseline',A,'short target',Q,'long target',A-Q,flush=True)
        if (h,d)==(2,0):
            run(3,0,15872,P)
        elif (h,d)==(2,1):
            run(3,0,12600,15872,14500)
        else:
            run(3,14500,12600,15872)
            run(3,0,0,12600)
        run(6,4096)
        setup(h,d,q,bridge=True)
        run(6,8192)


if __name__=='__main__':
    try:
        main()
    except (KeyError,IndexError,TypeError,ValueError,OSError,RecursionError) as exc:
        raise ArithmeticError('invalid 4+7 replay') from exc
