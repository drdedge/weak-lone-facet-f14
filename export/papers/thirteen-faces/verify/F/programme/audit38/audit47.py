"""Independent regional 4+7 audit."""
from runpy import run_path
from pathlib import Path
from math import isqrt
from functools import cache

m=run_path(str(Path(__file__).with_name('audit.py')))
S,K,check,up,circle,sup,env,price,partial,halve,second=[
    m[name] for name in 'S K check up circle sup env price partial halve second'.split()]
pencil=m['LIB']['pencil']

@cache
def fan(h,d,low):
    n=24 if low else 30
    rays=[]
    base=[]
    for z,x,t,oldnorm in m['LIB']['directions'](n,h):
        r=isqrt(S**2*(z*z+x*x+d*d*t*t))+1
        j=len(rays)-n
        rays.append((z,x,t,r))
        if low:
            b=env(5,-z*S,r)
            if x>=0:
                allowance=env(3,-z*S,r)
                for a in range(50,200):
                    lo,hi=S*a//200,S*(a+1)//200
                    c,C=lo*(2*lo-S)//S,up(hi*(2*hi-S),S)
                    dist=max(0,c,-C)
                    u=min(28*S//100,isqrt(hi*hi-dist*dist)+1)
                    allowance=max(allowance,env(3,x*u-min(c*z,C*z),up(hi*r,S)))
                b=min(b,allowance)
            check(b>=env(3,-z*S,r))
        else:
            b=max(env(5 if x<0 else 3,-z*S,r),34*r//100,
                  (43*t+6*j)*16*S//100,(43*x-13*z)*S//100)
        base.append(b)
    times=[t for z,x,t,r in rays]
    return rays,base,times

def cost(t,y):
    return [price(t[i],t[i+1],y[i],y[i+1]) for i in range(len(t)-1)]

def saves(t,b,c,goal):
    # Early exit variant of the balanced slope comparison.
    n=len(t)//2
    p=list(map(max,b,c))
    initial=cost(t,p)
    need=goal-sum(initial)
    if need<0:
        return True
    def saving(i,step,missing):
        j=i+step
        slope=step*(t[i]*c[j]-t[j]*c[i])
        intercept=step*((j-n)*c[i]-(i-n)*c[j])
        val=0
        last=p[i]
        while 0<=j<=2*n:
            z=max(b[j],min(c[j],up(t[j]*intercept+(j-n)*slope,n)))
            if z<p[j] or last<p[j-step]:
                val+=price(t[j-step],t[j],last,z)-initial[min(j-step,j)]
                if val>missing:
                    return val
            last=z
            j+=step
        return val
    stack=[(1,2*n-1,0,0)]
    while stack:
        l,r,a,budget=stack.pop()
        if a+budget>need:continue
        if l==r:return False
        q=(l+r)//2
        stack.append((l,q,a,saving(q,1,need-a)))
        stack.append((q+1,r,saving(q+1,-1,need-budget),budget))
    return True

def cap(n,r,g,G,W,X,a,b,M):
    slope=max(-4095,min(4096,-2048*(g+G)//r))
    A,B=pencil(n,slope)
    lam=max(1,(A*r-B*g)//(2*M))
    num=A*r+sup(a,lam*S-B*W,-B*X)+up(lam*S*b[0],b[2])
    check(num>=0 and g<r)
    return min(up(M*env(n,-g,r),S),up(num*num,8*lam*S*S))

def evaluate(box,kind,h,d,share,bridge=False):
    low=kind==0
    k=3 if kind==3 else 6
    l,u,e,f,y,Y=box
    if l+e>=2*K:
        return 0
    ab=circle(l),circle(u)
    c,s,w=ab[0]
    C,_,W=ab[1]
    a,b=circle(e),circle(f)
    M=up(S*(c*a[2]+w*a[0]),2*w*a[2])
    r0=max(0,S*(C*b[2]+W*b[0])//(2*W*b[2]))
    check(M>0)
    if k==3:
        if M*Y*sup(ab,0,S)*100<28*K*S*S:
            return 0
    elif M<(58 if bridge or low and u>=8192 else 80 if h==3 and u<=5000 and not low else 72)*S//100:
        return 0
    rays,B,t=fan(h,d,low)
    N=len(rays)//2
    if low:
        goal=0
    else:
        baseline=sum(cost(t,B))+2*N
        z=up(baseline*share,1000)
        goal=z if k==3 else baseline-z
    previous=None
    data=[]
    for i,(z,x,time,r) in enumerate(rays):
        Z=S*z
        if k==3:
            X=min(d*time*isqrt(K*K-v*v)-x*v for v in (y,Y))*S//K
            Xbar=up(S*(max(-x*y,-x*Y)+d*time*K),K)
        else:
            X=Xbar=S*x
        g=max(-r,-sup(ab,-Z,-X))
        if low or (i<=N if k==3 else i>=N):
            first=(Z-sup((circle(0),b),-g,isqrt(r*r-g*g)+1))//2
            anchor=g*(M if g<0 else r0)//S
            if r0 and g>0:
                anchor=max(anchor,min(second((Z,X),v,b) for v in ab))
            this=(first,anchor,Z)
            if previous:
                values=[price(t[i-1],time,L,R) for L,R in zip(previous,this,strict=True) if min(L,R)>0]
                if not values:return -1
                goal+=8*(1+min(values))
            previous=this
        if k==3 and x<0:
            data.append((B[i],B[i],0,0,0,r))
            continue
        G=min(r,sup(ab,Z,Xbar))
        lo=max(-S,-G*S//(r-(G>0)))
        hi=min(S,up(-g*S,r-(g<0)))
        terminal=cap(k,r,g,G,Z,X,ab,a,M)
        prior=cap(k-1,r,g,G,Z,X,ab,a,M)
        early=up(M*env(k-2,-g,r),S)
        data.append((terminal,prior,early,lo,hi,r))
    if saves(t,[max(v,row[1]) for v,row in zip(B,data,strict=True)],[row[0] for row in data],goal):
        return 1
    if kind!=6 or u-l>100:
        return -1
    pending=[(0,3080),(3080,None)]
    while pending:
        left,right=pending.pop()
        earlier=[]
        end=[]
        for base,(c,p,e,lo,hi,r) in zip(B,data,strict=True):
            if p>base:
                p=max(e,min(p,up(M*partial(k-1,k-2,lo,hi,r,left,right),S)))
            if c>base:
                c=min(c,up(M*partial(k,k-2,lo,hi,r,left,right),S))
            earlier.append(max(base,p))
            end.append(c)
        if saves(t,earlier,end,goal):continue
        if right is None:
            if left>=4260:return -1
            mid=4260
        else:
            if right-left<=36:return -1
            mid=(left+right)//2
        pending.extend(((left,mid),(mid,right)))
    return 2

def run(kind,h,d,share,low,top,y=K,Y=K):
    stack=[(low,top,0,2*K,y,Y)]
    counts=[0,0,0]
    while stack:
        box=stack.pop()
        value=-1
        for tilt in ([4,5,3] if kind==0 else [h]):
            value=evaluate(box,kind,tilt,d,share,low==8192)
            if value>=0:
                counts[value]+=1
                break
        if value<0:
            lengths=[(b-a)*w for a,b,w in zip(box[::2],box[1::2],(4,2,3),strict=True)]
            stack.extend(halve(box,lengths.index(max(lengths))))
    print(kind,h,d,share,low,top,y,Y,counts,sum(counts),flush=True)

if __name__=='__main__':
    run(0,0,0,0,4096,2*K)
    for h,d,q in ((2,0,556),(2,1,560),(3,1,596)):
        for low in (4096,8192):
            run(6,h,d,q,low,2*K)
        if d==0:
            run(3,h,d,q,0,2*K,15872,K)
        elif h==2:
            run(3,h,d,q,0,14500,12600,15872)
        else:
            run(3,h,d,q,14500,2*K,12600,15872)
            run(3,h,d,q,0,2*K,0,12600)
