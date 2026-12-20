"""Two-arm clipped section replay on the central boxes of fringe.py."""
from pathlib import Path
from math import isqrt
import runpy

f=runpy.run_path(str(Path(__file__).with_name('fringe.py')))
base=f['base']
P,T,F,ceil,angle,high,sector,shared,check = [base[x] for x in
    'P T F ceil angle high sector shared check'.split()]
envelope=f['envelope']

def rays(H,N,d):
    side=1 if H==6 else -1
    rr=[]
    for j in range(-N,N+1):
        t=N-abs(j)
        z=(1000*t-side*15*j)*(T//1000)
        x=j*T
        y=d*z//1000
        r=isqrt(z*z+x*x+y*y)+1
        B=max(F(3,-z,r),ceil(r*36,100),(430*t+side*25*j)*(T//1000))
        rr.append((z,x,r,t,y,B))
    return rr

def test(H,box,q,rr,budget):
    k=H-1
    N=len(rr)//2
    a,b,e,f=map(angle,box)
    n=(ceil(a[0]*T,a[2])+ceil(e[0]*T,e[2])+1)//2
    m=max(0,(b[0]*T//b[2]+f[0]*T//f[2])//2)
    A,D=map(angle,q)
    last=None
    pos=neg=0
    caps=[];outside=[];prior=[]
    parent=anchor=None
    for j,(z,x,r,t,y,B) in enumerate(rr):
        w=-high(A,D,-x,-y)
        W=high(A,D,x,y)
        g=max(-r,-high(a,b,-z,-w))
        G=min(r,high(a,b,z,W))
        if j>=N:
            parent=(z-high((1,0,1),f,-g,isqrt(r*r-g*g)+1))//2
            anchor=min(g*n,g*m)//T
            if g>0 and m:
                anchor=max(anchor,min((z*c+w*s)*(c*f[2]+den*f[0])//(2*den**2*f[2]) for c,s,den in (a,b)))
        if last:
            t0,Z,h,o,old=last
            neg+=sector(t0,t,old,B)+1
            if j>N:
                cost=min((sector(t0,t,p0,p1) for p0,p1 in ((Z,z),(h,parent),(o,anchor)) if p0>0 and p1>0),default=None)
                if cost is None:return False
                pos+=cost+1
        last=t,z,parent,anchor,B
        caps.append(envelope(k,n,g,G,r,a,b,e,z,w))
        prior.append(max(1,envelope(k-1,n,g,G,r,a,b,e,z,w)))
        outside.append(B)
    return shared(rr,outside,caps,prior,ceil(neg*(1000000-budget),1000000)+8*pos)

def search(H,q,d,budget,border,N,cut=(5000,11800,3500),minsize=16):
    rr=rays(H,N,d)
    stack=[(3072,14336,0,7168)]
    cnt=0
    while stack:
        a,b,p,v=stack.pop()
        b,v=min(b,18432-p),min(v,18432-a)
        if a>b or p>v:continue
        low,high,delta=cut
        outer=b<=low or a>=high or p>=delta
        if not outer and (a<low or b>high or v>delta):
            if a<low: stack.extend(((a,low,p,v),(low,b,p,v)))
            elif b>high: stack.extend(((a,high,p,v),(high,b,p,v)))
            else: stack.extend(((a,b,p,delta),(a,b,delta,v)))
            continue
        box=a,b,p,v
        goal=border if outer else budget
        if test(H,box,q,rr,goal):
            cnt+=1
            continue
        check(max(b-a,v-p)>minsize,'incomplete',q,H,box,cnt)
        if (b-a)*2>=v-p:
            m=(a+b)//2
            stack.extend(((a,m,p,v),(m,b,p,v)))
        else:
            m=(p+v)//2
            stack.extend(((a,b,p,m),(a,b,m,v)))
    return cnt
