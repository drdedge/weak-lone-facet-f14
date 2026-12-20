"""Exact section tests on the 3+8 split. Uses corrected #171 bounds."""
from pathlib import Path
from functools import cache, lru_cache
from math import isqrt
import runpy

base_dir = Path(__file__).resolve().parents[2] / 'twelve-cleanroom'
core = runpy.run_path(str(base_dir / 'verify_twelve.py'))
T,P,check,ceil,F,angle,high,rays,sector,shared = (
    core[name] for name in
    'T P check ceil F angle high rays sector shared'.split()
)
N,H=28,4
RR=rays(N,H)
def baseline(z,x,r,t):
    return max(F(4 if x<0 else 3,-T*z,r),
               (445*x-130*z)*T//1000,(r*30+99)//100,
               ((425*t*16+120*(x-H*t))*T+999)//1000)
B=[baseline(*row) for row in RR]
A=sum(sector(RR[i][3],RR[i+1][3],B[i],B[i+1])+1 for i in range(2*N))
TARGET=ceil(A*788,1000)
def short(box, target=TARGET, unique=True):
    (l,u),(p,v),(y,Y)=box
    if l+p>=2*P:
        return True
    a,b=angle(l),angle(u)
    e,f=angle(p),angle(v)
    n=ceil(T*(a[0]*e[2]+e[0]*a[2]),2*a[2]*e[2])
    m=max(0,T*(b[0]*f[2]+f[0]*b[2])//(2*b[2]*f[2]))
    check(n>0)
    caps=[]
    pos=neg=0
    last=None
    for i,(z,x,r,t) in enumerate(RR):
        Z=T*z
        w=(-x*T*(Y if x>=0 else y))//P
        g=max(-r,-high(a,b,-Z,-w))
        if i<=N:
            pa=(Z-high((1,0,1),f,-g,isqrt(r*r-g*g)+1))//2
            an=min(g*n,g*m)//T
            if g>0 and m:
                an=max(an,min(
                    ((Z*c+w*s)*(c*f[2]+d*f[0]))//(2*d*d*f[2]) for c,s,d in (a,b)
                ))
            if last:
                t0,z0,p0,a0,U=last
                cost=sector(t0,t,z0,Z)
                if pa>0 and p0>0:
                    cost=min(cost,sector(t0,t,p0,pa))
                if an>0 and a0>0:
                    cost=min(cost,sector(t0,t,a0,an))
                pos+=cost+1
        cap=F(4,-Z,r)
        if x>=0:
            cap=min(cap,ceil(n*(r-g),2*T))
            # (cos(theta)+cos(delta))*(r-g)/4
            beta=max(1,(r-g)*T//(2*n))
            h=T*r+high(a,b,beta-T*Z,-T*w)+ceil(beta*e[0],e[2])
            cap=min(cap,ceil(h*h,16*beta*T))
        caps.append(cap)
        V=max(B[i],cap)
        if last:
            neg+=sector(t0 if i<=N else RR[i-1][3],t,last[4],V)
        last=t,Z,pa,an,V
    if neg>target+8*pos:
        return True
    return unique and shared(RR,B,caps,B,target+8*pos)

def split(box,weights):
    j=max(range(len(box)),key=lambda i:(box[i][1]-box[i][0])*weights[i])
    l,r=box[j]
    m=(l+r)//2
    check(l<m<r,'unsplit',box)
    return tuple(box[:j]+(p,)+box[j+1:] for p in [(l,m),(m,r)])

def short_proof(target=TARGET, unique=True):
    stack=[((0,2*P),(0,2*P),(-P,P))]
    leaves=0
    while stack:
        box=stack.pop()
        if short(box,target,unique):
            leaves+=1
        else:
            stack.extend(split(box,(4,2,3)))
    return leaves


CUT=[k*T//100 for k in (0,10,42,55,70,100)]

@cache
def multiple(idx,j):
    c,s,d=angle(idx)
    a,b=1,0
    for i in range(j):
        a,b=c*a-s*b,c*b+s*a
        check(b>=0)
    return a,b,d**j,c**j

@lru_cache(160000)
def restricted(k,j,lo,hi,r,L,U):
    # cos(gamma) in [lo,hi]/T. alpha/j in chart indices L through U.
    idx=None
    if L>0:
        c,s,d,w=multiple(L,k)
        if c*T<=lo*d:
            idx=L
    if U>0:
        c,s,d,w=multiple(U,k)
        if c*T>=hi*d:
            idx=U
    if idx is None:
        return r
    c,s,d,w=multiple(idx,j)
    dot=high((hi,isqrt(T*T-hi*hi)+1,T),(lo,isqrt(T*T-lo*lo)+1,T),c*T,s*T)
    # For interval endpoints given with rounded sine, directly consider alignment.
    if lo*d<=T*c<=hi*d:
        dot=T*d
    score=ceil(dot*r,d*T)
    return ceil(w*F(k-j,score,r),d)

def long_prepare(i,box,extra,threshold=TARGET):
    l,u,m,M=box
    a,b=angle(l),angle(u)
    c=ceil(T*a[0],a[2])
    C=T*b[0]//b[2]
    tail=9-i
    M=min(M,F(i,c,T))
    if C>0:
        M=min(M,ceil(CUT[i]*T,C))
    if c<0:
        for q in (1,2,4,6,8,12):
            r=isqrt((16+q*q)*T*T+8*q*T*c)+1
            M=min(M,ceil(F(i,4*c+q*T,r)-q*CUT[i-1],4))
    m=max(m,T*T//(3*F(tail,-C,T)))
    if M<m:
        return None
    Z=min(T*CUT[i],max(m*c,M*c))
    rows=[[] for _ in range(i)]
    for (x,y,d),tab in core['grids'](i):
        E=x*T*T+y*Z+d*(M if d>0 else m)**2
        if E<0:
            return None
        for j,(A0,B0,k) in enumerate(tab,1):
            R=isqrt(int(E*k))+3
            if (A0+R-CUT[j])*T*T+B0*Z<0:
                return None
            rows[j].append((A0,B0,R))
    s=min(a[1]*T//a[2],b[1]*T//b[2])
    S=high(a,b,0,T)
    lower=CUT[i-1]
    if i==3 and c>=0 and m>T//2:
        left,right=m,T
        for _ in range(16):
            mid=(left+right)//2
            rising=mid<=3*T//4 or c*c*T>=mid*(4*mid-3*T)**2
            p=mid if rising else left
            z0=max(lower,p*(2*p-T)//T)
            if (z0>mid or z0*T>m*c and m*T>z0*c and
                (z0*z0+m*m)*T*T-2*z0*m*c*T>mid*mid*(T*T-c*c)):
                left=mid
            else:
                right=mid
        lower=max(lower,left*(2*left-T)//T)
    data=[]
    pos=0
    last=None
    for idx,(z,x,r,t) in enumerate(RR):
        f=max(-r,-high(a,b,-z*T,-x*T))
        v=min(m*f,M*f)//T
        L=[T*z,v,-T*z//3]
        out=B[idx]
        for j in range(1,i):
            floor=max(lower if j==i-1 else CUT[j],m*m//T if j==1 else 0)
            w=min(floor*z,T*z)-T*abs(x)
            if x>=0 and s>0:
                G=x*T
                aa=z*s-x*c
                bb=z*S-x*c
                d=(i-j)*m-(i-j-1)*T
                w=max(w,min((min(aa*floor,aa*T)+G*d)//s,(min(bb*floor,bb*T)+G*d)//S))
                if min(aa,bb)>=0:
                    w=max(w,min(core['corner'](z,x,aa,G,m,j,i-j)//s,
                                core['corner'](z,x,bb,G,m,j,i-j)//S))
            for A0,B0,R in rows[j]:
                w=max(w,A0*z+(B0*v-R*r)//T)
            L.append(w)
            if j>=2:
                length=int(extra)
                out=max(out,min(F(j+length+1,-z*T,r),F(length+1,-w,r)))
        if idx>N:
            t0,L0=last
            cost=min((sector(t0,t,h,g) for h,g in zip(L0,L) if h>0 and g>0),default=None)
            if cost is None:
                return False
            pos+=cost+1
        last=t,L
        g=high(a,b,z*T,x*T)
        lo=max(-T,min((-g*T)//r,(-g*T)//(r-1)))
        hi=min(T,max(ceil(-f*T,r),ceil(-f*T,r-1)))
        data.append((r,lo,hi,out,F(tail,-f,r),F(tail-1,-f,r),F(tail-2,-f,r)))
    return M,tail,A-threshold+8*pos,data

def long_pass(info,L=0,U=0,offset=2):
    M,k,target,data=info
    caps=[];outside=[];prior=[]
    for r,lo,hi,out,cap,prev,earlier in data:
        if L or U:
            cap=min(cap,restricted(k,k-offset,lo,hi,r,L,U))
            prev=max(earlier,min(prev,restricted(k-1,k-offset,lo,hi,r,L,U)))
        outside.append(out)
        caps.append(ceil(M*cap,T))
        prior.append(ceil(M*prev,T))
    return shared(RR,outside,caps,prior,target)

def conditional(info,offset=2):
    stack=[(0,2800),(2800,0)]
    while stack:
        a,b=stack.pop()
        if long_pass(info,a,b,offset):
            continue
        if not b:
            if a>=3500:return False
            m=3500
        elif b-a>50:
            m=(a+b)//2
        else:return False
        stack.extend([(a,m),(m,b)])
    return True

def replay(i):
    import json
    check(2<=i<=5)
    path=Path(__file__).with_name(f'stream-{i}-1.json')
    stream=json.loads(path.read_text(),parse_float=core['bad'],parse_constant=core['bad'])
    check(type(stream) is list)
    D=[3,0]+[1]*(i-2)+[8-i]
    stack=[((0,2*P),(T//3,T))]
    counts=[0]*4
    for tag in stream:
        check(stack,'trailing',i,tag)
        rect=stack.pop()
        box=rect[0]+rect[1]
        if type(tag) is list:
            check(len(tag)==3 and all(type(x) is int for x in tag),tag)
            check(core['test'](i,CUT,D,2,box,tag) is not None,i,box,tag)
            counts[3]+=1
            continue
        check(type(tag) is int and tag in (-1,0,1,2),tag)
        if tag==-1:
            stack.extend(split(rect,(T,P)))
        elif tag==0:
            check(core['test'](i,CUT,D,2,box,0)==0,i,box)
            counts[0]+=1
        else:
            check(i in (2,3))
            info=long_prepare(i,box,True)
            check(info is None or info and (long_pass(info) if tag==1 else conditional(info)), i,box,tag)
            counts[tag]+=1
    check(not stack,'incomplete',i)
    return counts

def check_ids():
    parents=[-1,0,1,2,0,4,5,6,7,8,9,10]
    def tree(pp,v=0):
        children=(tree(pp,i) for i,p in enumerate(pp) if p==v)
        return tuple(sorted(children,key=lambda t:(core['size'](t),t)))
    check(core['trees'](12)[2551]==tree(parents))
    table=core['trees'](13)
    ids=[table.index(tree(parents+[i])) for i in range(12)]
    check(ids==[2551,6843,6961,7077,6426,6530,6569,6586,6592,6595,6596,6597])
    return ids

def main():
    ids=check_ids()
    check(A==929540057115 and TARGET==732477565007,A,TARGET)
    print('A',A,'target',TARGET,'short leaves',short_proof(),flush=True)
    for i in (5,4,3,2):
        counts=replay(i)
        print('crossing',i,'leaves',sum(counts),'algebra, plain, conditioned, legacy',counts,flush=True)
    print('Excluded F12',2551)
    print('Excluded F13',sorted(ids[i] for i in (0,1,4,5,6,7,8)))
    print('Outside this main certificate F13',sorted(ids[i] for i in (2,3,9,10,11)))


if __name__=='__main__':
    try:
        main()
    except (KeyError,IndexError,TypeError,ValueError,OSError,RecursionError) as exc:
        raise ArithmeticError('invalid 3+8 certificate') from exc
