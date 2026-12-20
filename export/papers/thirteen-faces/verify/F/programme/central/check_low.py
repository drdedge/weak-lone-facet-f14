"""Independent long-arm audit for the 4+7 low-angle branch."""
from pathlib import Path
from math import isqrt
from functools import cache
import runpy

core = runpy.run_path(str(Path(__file__).resolve().parents[2] /
                          'twelve-cleanroom' / 'independent_audit.py'))
(S, K, circle, sup, F, up, require, price, directions, inverse, minimize) = (
    core[k] for k in ('S K circle sup envelope up require price directions '
                      'inverse minimize').split()
)
N=30

def sum_price(ts,scores):
    return sum(price(t,u,x,y) for t,u,x,y in zip(ts,ts[1:],scores,scores[1:]))

@cache
def grid(h,twist=0,tilt=2,short=554):
    rays=[(z,x,t,isqrt(S*S*(z*z+x*x+twist*twist*t*t))+1) for z,x,t,r in directions(N,h or tilt)]
    baseline=[]
    for i,(z,x,t,r) in enumerate(rays):
        whole=F(5,-z*S,r)
        free=F(3,-z*S,r)
        if not h:
            # Common allowance for negative-side separation.
            cost=max(whole if x<0 else free,17*r//50,
                     (43*16*t+6*16*(i-N))*S//100,(43*x-13*z)*S//100)
        elif x<0:
            cost=whole
        else:
            # Root-normalized axial coordinate a = n(2n-1).
            # Here n is a radius ceiling, not the actual norm.
            restricted=free
            for j in range(50,200):
                l,u=j*S//200,(j+1)*S//200
                a,b=l*(2*l-S)//S,u*(2*u-S)//S
                d=max(a,-b,0)
                transverse=min(47*S//100,isqrt(u*u-d*d)+1)
                score=x*transverse-min(a*z,b*z)
                restricted=max(restricted,F(3,score,up(r*u,S)))
            cost=min(restricted,whole)
        baseline.append(cost)
    ts=[t for z,x,t,r in rays]
    total=sum_price(ts,baseline)+2*N
    debt=0 if h else total-up(total*short,1000)
    # Keep debt computed on the original fan. Strictly interior negative-x
    # knots permit an unconditional upper cap exploiting U >= 0.47.
    if not h and tilt == 3:
        for idx,(z,x,t,r) in enumerate(rays[:-1]):
            if max(x,rays[idx+1][1])>=0:
                continue
            values=[F(3,-z*S,r)]
            for j in range(50,200):
                L,R=j*S//200,(j+1)*S//200
                a,b=L*(2*L-S)//S,R*(2*R-S)//S
                reach=R*R-max(a,-b,0)**2
                if 10000*reach<47**2*S**2:
                    continue
                dot=x*(47*S//100)-min(a*z,b*z)
                values.append(F(3,dot,up(R*r,S)))
            baseline[idx]=min(baseline[idx],max(values))
    return rays,ts,baseline,debt

def geometry(i,box):
    l,h,lo,hi=box
    poles=(circle(l),circle(h))
    (a,b,c),(d,e,f)=poles
    C,A=d*S//f,up(a*S,c)
    sine=(min(b*S//c,e*S//f),sup(poles,0,S))
    turn=4096 if i==3 else 4200
    u,v,w=circle(turn)
    if l>turn:
        hi=min(hi,max(0,up(S*(a*u+b*v),w*c)))
        if i==3 and l>=2*turn:
            hi=min(hi,max(0,up(S*(a*u+b*v)*(w+u),2*w*w*c)))
    floor=[0]*i
    floor[-1]=lo*u//w
    hi=min(hi,F(i,A,S))
    if A<0:
        for t in [12,8,6,4,2,1]:
            r=isqrt(S*(S*(16+t*t)+8*t*A))+1
            hi=min(hi,up(F(i,t*S+4*A,r)-floor[-1]*t,4))
    k=8-i
    if hi<lo:
        return None
    upper=sorted([S*F(j,-S,S) for j in (4,4,5)]+[hi*F(j,-C,S) for j in (k-2,k-1,k)])
    reach=F(k,-C,S)
    if sum(upper[-3:])<S**2 or reach*hi*100<32*S*S:
        return None
    lo=max(lo,32*S*S//(100*reach))
    if lo>hi:
        return None
    axial=A*(lo if A<0 else hi)
    floor[1]=lo*lo//S
    balls=[[] for j in range(i)]
    for a,b,c,terms in inverse(i):
        slack=a*S*S+b*axial+max(c*hi*hi,c*lo*lo)
        if slack<0:
            return None
        for j,(u,v,t) in enumerate(terms,1):
            width=3+isqrt((slack*t)//1)
            if u+width+v*axial//S**2<floor[j]:
                return None
            balls[j].append((u,v,width))
    u,v,w=circle(turn)
    require(2*u>=w and 0<=turn<=K)
    z,x,d=circle(max(l,min(h,turn)))
    den=z*u+x*v
    if den<=0:
        return None
    floor[-1]=max(floor[-1],lo*u*d//den)
    if floor[-1]>S:
        return None
    if i==3 and A>=0 and 2*lo>S:
        L,H=lo,S
        for _ in range(16):
            R=(L+H)//2
            # A floor at R is used only on the increasing branch.
            p=R if 4*R<=3*S or R*(4*R-3*S)**2<=S*A*A else L
            z=max(floor[2],p*(2*p-S)//S)
            if z>R or (S*z>A*lo and S*lo>A*z and
                       (S*lo-A*z)**2>(R*R-z*z)*(S*S-A*A)):
                L=R
            else:
                H=R
        floor[2]=max(floor[2],L*(2*L-S)//S)
    upper=up(S*v*(w+u),2*w*w) if i==3 else up(S*v,w)
    xlo=max(0,(S*lo-max(A*S,A*floor[-1]))//max(1,sine[1]))
    if xlo>upper:
        return None
    yhi=isqrt(upper**2-xlo**2)+1
    return poles,A,sine,lo,hi,floor,balls,yhi

def probes(i,geo,h,twist=0,tilt=2,short=554):
    poles,A,sine,lo,hi,floor,balls,yhi=geo
    rays,ts,allowance,debt=grid(h,twist,tilt,short)
    k=8-i
    data=[]
    prev=None
    for index,(z,x,t,r) in enumerate(rays):
        floor_dot=max(-r,-sup(poles,-S*z,-S*x))
        anchor=floor_dot*(hi if floor_dot<0 else lo)//S
        scores=[z*S,anchor,-z*S//3]
        exterior=allowance[index]
        for j in range(1,i):
            hgt=floor[j]
            val=min(hgt*z,S*z)-S*abs(x)
            if x>=0 and sine[0]:
                k0=i-j
                vals=[]
                for s in sine:
                    a,b=z*s-x*A,x*S
                    direct=min(a*S,a*hgt)+b*(k0*lo-(k0-1)*S)
                    if a>=0:
                        direct=max(direct,minimize(j,k0,a,b,lo,True))
                    vals.append(direct//s)
                val=max(val,min(vals))
            val=max([val-(yhi if j==i-1 else S)*twist*t]+[p*z+(q*anchor-R*r)//S for p,q,R in balls[j]])
            scores.append(val)
            if j>=2:
                exterior=max(exterior,min(F(j+2,-z*S,r),F(2,-val,r)))
        if index and (h or index>N):
            prices=[price(ts[index-1],t,a,b) for a,b in zip(prev,scores) if min(a,b)>0]
            if not prices:
                return None
            debt+=8*(1+min(prices))
        prev=scores
        data.append((exterior,F(k,-floor_dot,r),F(k-1,-floor_dot,r)))
    return ts,hi,debt,data

def single(ts,base,end,debt):
    full=list(map(max,base,end))
    paid=[0]
    for i in range(2*N):
        paid.append(paid[-1]+price(ts[i],ts[i+1],full[i],full[i+1]))
    if paid[-1]>debt:
        return True
    def side(i,step):
        j=i+step
        det=ts[i]*(j-N)-ts[j]*(i-N)
        require(det==step*N)
        A=((j-N)*end[i]-(i-N)*end[j])*step
        B=(ts[i]*end[j]-ts[j]*end[i])*step
        prev=full[i]
        partial=0
        while 0<=j<=2*N:
            y=max(base[j],min(end[j],up(A*ts[j]+B*(j-N),N)))
            partial+=price(ts[j-step],ts[j],prev,y)
            prev=y
            j+=step
        return partial
    # The two running bounds charge disjoint exterior sectors.
    stack=[(1,2*N-1,paid[1],paid[-1]-paid[-2])]
    while stack:
        l,r,x,y=stack.pop()
        if x+y+paid[r]-paid[l]>debt:
            continue
        if l==r:
            return False
        m=(l+r)//2
        stack.extend(((l,m,x,side(m,1)),(m+1,r,side(m+1,-1),y)))
    return True

def test(data):
    ts,hi,debt,rays=data
    base=[max(outer,up(hi*second,S)) for outer,_,second in rays]
    tail=[up(hi*top,S) for _,top,_ in rays]
    return single(ts,base,tail,debt)

def prove(i,direct,twist=0,tilt=2,short=554):
    require(i in (3,4) and not (direct and twist))
    stack=[(4200 if i==3 else 0,2*K,32*S//100,S)]
    stats=[0,0]
    while stack:
        box=stack.pop()
        x,y,a,b=box
        geo=geometry(i,box)
        if geo is None:
            stats[0]+=1
            continue
        for h in ((6,4,8,10,12,14,3,16) if direct else (0,)):
            data=probes(i,geo,h,twist,tilt,short)
            if data and test(data):
                stats[1]+=1
                break
        else:
            if (y-x)*S>(b-a)*K:
                t=(x+y)//2
                require(x<t<y,'unresolved',i,direct,box,stats)
                stack.extend(((x,t,a,b),(t,y,a,b)))
            else:
                t=(a+b)//2
                require(a<t<b,'unresolved',i,direct,box,stats)
                stack.extend(((x,y,a,t),(x,y,t,b)))
    print('low long',i,'projected 47' if direct else ('shared',twist,tilt,short),stats,flush=True)

if __name__=='__main__':
    for i in (4,3):
        prove(i,False,1,3,596)
        prove(i,True)
        prove(i,False,0,2,556)
        prove(i,False,1,2,560)
