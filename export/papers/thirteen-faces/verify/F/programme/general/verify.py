"""Isolated planar walk calculations, outward integer rounding."""
from math import isqrt
from functools import cache

T = 64*10**9

def ceil(a,b):
    return -((-a)//b)

def trig(i,m):
    D=m*m+i*i
    return (m*m-i*i)*T//D, 2*i*m*T//D

@cache
def nodes(m):
    grid=[trig(i,m) for i in range(m+1)]
    return grid+[(-c,s) for c,s in grid[-2::-1]]

def trial(k,turn):
    # reference profile, arbitrary
    turns=([turn]*k if type(turn) is int else turn)
    z,x=T,0
    rows=[]
    for turn in turns:
        c,s=trig(turn,1000)
        z,x=(z*c-x*s)*c//T**2,(x*c+z*s)*c//T**2
        rows.append((z,x))
    return rows

def bellman(rays,m,k,r0,H,start):
    # rays = Z,T,B,weight
    grid=nodes(m)
    M=len(grid)
    axes=[(m*m-i*i,2*i*m) for i in range(m+1)]
    axes=axes+[(-c,s) for c,s in axes[-2::-1]]
    # per angle list of costs sorted by index at which ray exits
    table=[]
    for a,(c,s) in enumerate(grid):
        costs=[]
        for z,x,b,w in rays:
            if x*axes[a][0]-z*axes[a][1] < 0:
                continue
            lo,hi=a,M
            while hi>lo+1:
                j=(hi+lo)//2
                u,v=axes[j]
                if x*u-z*v>=0:
                    lo=j
                else:
                    hi=j
            d=ceil(z*c+x*s+abs(z)+x,T)
            if d*r0>b*T:
                costs.append((lo,d,b,w))
        costs.sort()
        table.append(costs)
    nmin=min(b*T*H//(r0*(isqrt(z*z+x*x)+5)) for z,x,b,w in rays)
    # Compute bounds on all radius indices reachable by chord interpolation.
    reachable=[[H if a<=start else 0 for a in range(M)]]
    links=[]
    for a,(c,s) in enumerate(grid):
        nxt=[]
        for j in range(a+1,M):
            u,v=grid[j]
            dot=min(T,ceil(c*u+s*v+4*T,T))
            if dot<=0:
                break
            nxt.append((j,dot))
        links.append(nxt)
    for _ in range(k):
        upper=[0]*M
        for a,i in enumerate(reachable[-1]):
            if i>nmin:
                for j,dot in links[a]:
                    upper[j]=max(upper[j],ceil(i*dot,T))
        reachable.append(upper)
    # Bellman grid nodes at r = i r0/H
    prev=None
    for steps in range(k+1):
        cur=[]
        for a,(c,s) in enumerate(grid):
            costs=table[a]
            out=[0]*(H+1)
            top=reachable[k-steps][a]
            if top<=nmin:
                cur.append(out)
                continue
            nexts=[(j,dot,prev[j]) for j,dot in links[a]] if steps else []
            for i in range(nmin+1,top+1):
                curr=0
                best=0
                f=0
                for j,dot,vec in nexts:
                    if i*dot<=nmin*T:
                        break
                    while f<len(costs) and costs[f][0]<j:
                        _,d,b,w=costs[f]
                        curr+=max(0,d*r0*i-b*T*H)*w
                        f+=1
                    u,v=divmod(i*dot,T)
                    gain=vec[u]+(ceil(v*(vec[u+1]-vec[u]),T) if v else 0)
                    best=max(best,curr+gain)
                while f<len(costs):
                    _,d,b,w=costs[f]
                    curr+=max(0,d*r0*i-b*T*H)*w
                    f+=1
                out[i]=max(best,curr)
            cur.append(out)
        prev=cur
    return prev

def balance(p,q,turns,tilt,ratio,N=64,free=2,floor=0,d=0,slope=0,ceiling=250):
    tg=trial(q,turns[1])+[(z,-x) for z,x in trial(p,turns[0])]
    def limit(z,x,r):
        if free==1:
            return ceil(r+z,2)
        l=ceil(3*r+z+4*(isqrt(r*(r+z)//2)+1),8)
        if free==3:
            return l
        # F3 max over F2 after one step. Cubic test on c, 4c^3-3c=z/r.
        lo,hi=T//2,T
        while hi-lo>1:
            mid=(hi+lo)//2
            if r*(4*mid**3-3*mid*T*T)>=z*T**3:
                hi=mid
            else:
                lo=mid
        return ceil(r*hi**3,T**3)

    def W(j):
        if T%(N*1000*1000): raise ArithmeticError("inexact mesh")
        x=j*T//N
        h=T-abs(x)
        z=-h-x*tilt//1000
        return z,x,h

    data=[W(j) for j in range(-N,N+1)]
    weights=[0]*len(data)
    base=[]
    ax=0
    for i,(z,x,h) in enumerate(data):
        r=isqrt(z*z+x*x+(z*ceiling//1000)**2)+1
        C=max((z*a+x*b)//T for a,b in tg)
        base.append(max(C*ratio//1000,(h*floor+x*slope)//1000,limit(z,x,r)))
        if i:
            a,b=data[i-1][2],h
            y,w=data[i-1][:2]
            c=max(((y+z)*u+(w+x)*v)//(2*T) for u,v in tg)
            if c<=0:
                raise ArithmeticError('nonpositive tangent')
            ax+=5*(a*a+a*b+b*b)*T**3//(3*N*c**4)
            weights[i-1]+=ceil((3*a*a+2*a*b+b*b)*T**4,3*N*c**5)
            weights[i]+=ceil((a*a+2*a*b+3*b*b)*T**4,3*N*c**5)
    total=ax*T-sum(w*b for w,b in zip(weights,base))
    return total, data, weights, base, d

def arm(inputs, k, sign, A, end, D, step, B, m,H,L=0,width=0):
    total,data,weights,base,d=inputs
    N=len(data)//2
    ca,sa=trig(A,10000)
    cq,sq=trig(B,10000)
    cl,sl=trig(L,10000)
    R=ceil(T+ca+1,2)
    rays=[]
    hq=ceil(2*width*T,10000)
    X=0
    Q=0
    for (z,x,h),b,w in zip(data,base,weights):
        x*=sign
        r=isqrt(z*z+x*x+(z*d//1000)**2)+1
        y=z*d//1000
        transverse=(max(x*cl,x*cq)+max(y*sl,y*sq))//T
        v=(ca*z+sa*transverse)//T+16
        y=isqrt(max(0,r*r-v*v))+1
        if abs(v)>=r:
            raise ArithmeticError('degenerate probe')
        if w<0: raise ArithmeticError("negative weight")
        rays.append((v,y,b,w))
        Q+=w*(isqrt(z*z+x*x+(z//4)**2)+2+2*abs(z))
        X+=w*(isqrt(v*v+y*y)+1)
    dp=bellman(rays,m,k-2,R,H,end)
    dh=ceil(2*T,m)
    dd=ceil(2*T*step,10000)
    if min(y*nodes(m)[end][0]-v*nodes(m)[end][1] for v,y,b,w in rays)<10*T:
        raise ArithmeticError('ray before angle')
    error=ceil(X*((k-2)*4*dh*dh+5*dh*dh+dd*dd),16*T*T)+ceil(Q*hq*hq,8*T*T)
    @cache
    def sample(i,j):
        c,s=nodes(m)[i]
        z=(ca*c-sa*s)//T
        x=(ca*s+sa*c)//T
        cd,sd=trig(j,10000)
        if z<10 or x<10 or cd<10:
            raise ArithmeticError('range')
        n=(z+cd)//2
        nmax=min(R,n+10)
        u,v=divmod(nmax*H,R)
        row=dp[i]
        cost=row[u]+(ceil(v*(row[u+1]-row[u]),R) if v else 0)
        costs=ceil(cost,T*H)
        scores=[]
        for l in range(N+1):
            a,b,_=data[N-sign*l]
            a=-a
            b=-b*sign
            y=a*d//1000
            r=isqrt(a*a+b*b+y*y)+1
            w=(b*cq+min(y*sl,y*sq))//T
            Z=(z*a+x*w)//T-24
            if Z<0:
                raise ArithmeticError('parent hypothesis')
            Y=isqrt(max(0,r*r-Z*Z))+1
            adj=ceil((isqrt(a*a+b*b+(a//4)**2)+2+2*abs(a))*hq*hq,8*T*T)
            anchor=-adj+max(0,n-10)*Z//T-ceil(r*(5*dh*dh+dd*dd),16*T*T)
            parent=-ceil(adj,2)+(a+(Z*cd-Y*(sd+1))//T)//2-ceil(r*(dh*dh+dd*dd),16*T*T)
            scores.append((a,anchor,parent))
        forms=[]
        for l in range(N):
            a=N-l
            b=a-1
            forms.append(tuple(ceil(8*T**5*((a*y)**2+a*b*x*y+(b*x)**2),3*N**3*(x*y)**3)
                           if min(x,y)>0 else None for x,y in zip(scores[l],scores[l+1])))
        return costs,forms
    return sample,error

def combine(calls,end,D,step):
    worst=None
    allvals=[]
    for i in range(end):
        peak=None
        for j in range(0,D,step):
            corners=[sample(a,b) for sample,error in calls for a in (i,i+1) for b in (j,j+step)]
            costs=[u for u,v in corners]
            for h in zip(*(s for c,s in corners)):
                forms=[(sum(row),row) for row in zip(*h) if None not in row]
                if not forms:
                    raise ArithmeticError('no witness')
                costs=[u+T*v for u,v in zip(costs,min(forms)[1])]
            v=max(costs)+max(error for sample,error in calls)
            peak=max(peak or (v,j),(v,j))
        worst=max(worst or (peak[0],i,peak[1]),(peak[0],i,peak[1]))
        allvals.append(peak[0]//T)
    return ceil(worst[0],T),worst[1:],allvals

# Parameters in the cleanroom chart. All endpoints here lie in its
# first quadrant, so the parameter is the tangent of half the angle.
from fractions import Fraction

def require(ok, *details):
    if not ok:
        raise ArithmeticError(details)

BANDS = ((3500,112,32,9), (4400,160,56,33))

def check_domain():
    target = Fraction(5750,16384)
    intervals=[]
    for A,m,H,end in BANDS:
        a=Fraction(A,10000)
        b=Fraction(end,m)
        require(0<=a<=target and 0<b<1 and H>=1,'gap',a,b,target)
        target=(a+b)/(1-a*b)
        require(target<=Fraction(3,4),'angle outside quarter',target)
        intervals.append((a,target))
    require(target>=Fraction(11500,16384),'upper angle',target)
    require(Fraction(19,100)>=Fraction(3100,16384),'delta endpoint')
    require(Fraction(1,10)>=Fraction(1600,16384),'azimuth endpoint')
    print('half-angle tangents',intervals)

def replay():
    check_domain()
    previous=None
    totals=[]
    margins=[]
    for j in range(11):
        q=100*j
        d=12*j
        require(0<=d<=250 and 0<=q<=1000,'probe bounds',q,d)
        # Arc length is at least 2 times the change in half-angle tangent
        # divided by 1+t_max^2. Shear is interpolated linearly in radians.
        if j:
            require(Fraction(12,1000)<=Fraction(2*100,10000)/(1+Fraction(q,10000)**2),'shear slope')
        inputs=balance(5,6,(250,220),15,825,80,2,435,d)
        totals.append(inputs[:-1])
        require(totals[-1]==totals[0],'common fan')
        current=[]
        for k,sign in ((5,-1),(6,1)):
            for A,m,H,end in BANDS:
                current.append(arm(inputs,k,sign,A,end,1900,100,q,m,H,q,100))
        if previous is not None:
            costs=[combine((a,b),band[-1],1900,100)[0]
                   for a,b,band in zip(previous,current,BANDS*2,strict=True)]
            budget=inputs[0]//T
            margin=budget-max(costs[:2])-max(costs[2:])
            require(margin>0,'unproved slice',j,margin)
            print('slice',q-100,q,'budget',budget,'arm costs',*costs,'margin',margin,flush=True)
            margins.append(margin)
        previous=current
    require(len(margins)==10,'slices')
    print('5+6 central with free depth two. Minimum scaled margin',min(margins),'scale',T)

if __name__=='__main__':
    replay()
