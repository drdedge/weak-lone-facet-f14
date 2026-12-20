"""Independent audit of the split38 extension certificates."""
import json
from functools import cache
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "split38"
LIB = run_path(str(HERE.parents[1]/"twelve-cleanroom"/"independent_audit.py"))
S, K, check, up, circle, sup, env, price, gain = [
    LIB[k] for k in ("S","K","require","up","circle","sup","envelope","price","shared_gain")
]
N=28
fan=LIB["directions"](N,4)
times=[r[2] for r in fan]
base=[max(env(3+(x<0),-z*S,r), S*(445*x-130*z)//1000,
          up(3*r,10),up(S*(425*t+120*(j-N))*16,1000))
      for j,(z,x,t,r) in enumerate(fan)]
cuts=[v*S//100 for v in (0,10,42,55,70,100)]

def negative(x):
    return sum(price(times[j],times[j+1],x[j],x[j+1]) for j in range(N*2))

def charge(wit,start):
    total=0
    for j in range(start,start+N):
        costs=[price(times[j],times[j+1],x,y)
               for x,y in zip(wit[j],wit[j+1],strict=True) if min(x,y)>0]
        check(costs,j,wit)
        total+=min(costs)+1
    return 8*total

def enough(other,last,goal):
    need=goal-negative(list(map(max,other,last)))
    return need<0 or gain(times,other,last)>need

allowance=negative(base)+2*N
quota=up(197*allowance,250)

def second(w,n,d):
    a,b,c=n
    x,_,h=d
    return (w[0]*a+w[1]*b)*(a*h+x*c)//(2*c*c*h)

def short(box,unique):
    i,I,j,J,l,L=box
    if i+j>=2*K:
        return True
    ab=circle(i),circle(I)
    low,high=circle(j),circle(J)
    a,_,b=ab[0]
    c,_,d=low
    M=up((a*d+c*b)*S,2*b*d)
    a,_,b=ab[1]
    c,_,d=high
    m=max(0,(a*d+c*b)*S//(2*b*d))
    check(M>0)
    witness=[]
    terminal=[]
    for z,x,t,r in fan:
        Z=S*z
        X=min(-x*l,-x*L)*S//K
        g=max(-r,-sup(ab,-Z,-X))
        if len(witness)<=N:
            h=sup((circle(0),high),-g,isqrt((r-g)*(r+g))+1)
            v=(m if g>=0 else M)*g//S
            if m>0 and g>0:
                v=max(v,min(second((Z,X),a,high) for a in ab))
            witness.append((Z,(Z-h)//2,v))
        bound=env(4,-Z,r)
        if x>=0:
            scale=max(1,S*(r-g)//(2*M))
            num=r*S+sup(ab,scale-Z*S,-X*S)+up(scale*low[0],low[2])
            check(num>=0)
            bound=min(bound,up((r-g)*M,2*S),up(num*num,16*S*scale))
        terminal.append(bound)
    if not unique:
        return negative(list(map(max,base,terminal)))>up(785*allowance,1000)+charge(witness,0)
    return enough(base,terminal,quota+charge(witness,0))

def halve(box,i):
    p=2*i
    m=(box[p]+box[p+1])//2
    check(box[p]<m<box[p+1],box)
    return box[:p+1]+(m,)+box[p+2:],box[:p]+(m,)+box[p+1:]

def short_count(unique,box=(0,2*K,0,2*K,-K,K)):
    if short(box,unique):
        return 1
    size=[d*(b-a) for d,a,b in zip((4,2,3),box[::2],box[1::2],strict=True)]
    return sum(short_count(unique,child) for child in halve(box,size.index(max(size))))

@cache
def multiple(endpoint,n):
    # U and V are the real and imaginary parts of the nth power.
    x,y,d=circle(endpoint)
    check(0<=endpoint<=4260 and x>0)
    U,V=1,0
    for _ in range(n):
        V,U=y*U+x*V,x*U-y*V
        check(V>=0,endpoint,n)
    check(U*U+V*V==d**(2*n))
    return U,V,d**n,x**n

def partial(turns,j,lo,hi,r,left,right):
    # An extremum can lie inside only if [left,right] intersects gamma/turns.
    a,_,b,_=multiple(left,turns)
    if a*S<=lo*b:
        fixed=left
    elif right is not None:
        a,_,b,_=multiple(right,turns)
        if a*S<hi*b:
            return r
        fixed=right
    else:
        return r
    a,b,d,h=multiple(fixed,j)
    check(b>=0 and h>0)
    value=r
    if not lo*d<=a*S<=hi*d:
        # c*cos(gamma)+s*sin(gamma) is concave in cos(gamma).
        value=max(up((a*x+b*(isqrt(S*S-x*x)+1))*r,S*d) for x in (lo,hi))
    return up(h*env(turns-j,value,r),d)

def parent_floor(c,m):
    a,b=m,S
    for _ in range(16):
        mid=(a+b)//2
        q=mid
        if 4*q>3*S and q*(4*q-3*S)**2>c*c*S:
            q=a
        z=max(cuts[2],q*(2*q-S)//S)
        reject=(z>mid or (z*S>c*m and m*S>c*z and
            (m*S-c*z)**2>(mid*mid-z*z)*(S*S-c*c)))
        if reject:
            a=mid
        else:
            b=mid
    return max(cuts[2],a*(2*a-S)//S)

def long_data(i,box,variant):
    l,h,m,M=box
    angles=circle(l),circle(h)
    (a,b,d),(A,B,D)=angles
    c,C=up(a*S,d),A*S//D
    sine=(min(b*S//d,B*S//D),sup(angles,0,S))
    n=9-i
    M=min(M,env(i,c,S))
    if C>0:
        M=min(M,up(cuts[i]*S,C))
    if c<0:
        for t in (1,2,4,6,8,12):
            norm=1+isqrt((16+t**2)*S**2+8*S*t*c)
            M=min(M,up(env(i,4*c+t*S,norm)-cuts[i-1]*t,4))
    m=max(m,S*S//(3*env(n,-C,S)))
    if m>M:
        return None
    axial=min(cuts[i]*S,c*(m if c<0 else M))
    balls=[[] for j in range(i)]
    for aa,bb,cc,coeff in LIB["inverse"](i):
        upper=aa*S*S+bb*axial+max(cc*m*m,cc*M*M)
        if upper<0:
            return None
        for k,(o,p,f) in enumerate(coeff,1):
            R=isqrt((upper*f)//1)+3
            if o+R+p*axial//(S*S)<cuts[k]:
                return None
            balls[k].append((o,p,R))
    floor=cuts[:i]
    floor[1]=max(floor[1],m*m//S)
    if i==3 and c>=0 and 2*m>S:
        floor[2]=parent_floor(c,m)
    witness=[]
    sub=[]
    for z,x,t,r in fan:
        f=max(-r,-sup(angles,-z*S,-x*S))
        g=sup(angles,z*S,x*S)
        score=f*(M if f<0 else m)//S
        ray=[z*S,-z*S//3,score]
        common=base[len(witness)]
        for j in range(1,i):
            w=min(z*S,z*floor[j])-abs(x)*S
            for a,p,R in balls[j]:
                w=max(w,a*z+(p*score-R*r)//S)
            if x>=0 and sine[0]:
                k=i-j
                w=max(w,min(((z*y-x*c)*q+x*S*(k*m-(k-1)*S))//y
                            for y in sine for q in (floor[j],S)))
                if min(z*sine[0],z*sine[1])>=x*c:
                    w=max(w,min(LIB["minimize"](j,k,z*y-x*c,x*S,m,False)//y
                                for y in sine))
            ray.append(w)
            if j>=2 and variant==1:
                common=max(common,min(env(j+2,-z*S,r),env(2,-w,r)))
        witness.append(ray)
        lo=max(-S,-g*S//(r-(g>0)))
        hi=min(S,up(-f*S,r-(f<0)))
        check(-S<=lo<=hi<=S)
        sub.append((r,lo,hi,common,env(n,-f,r),env(n-1,-f,r),env(n-2,-f,r)))
    target=allowance-(up(785*allowance,1000) if variant==2 else quota)+charge(witness,N)
    return n,M,sub,target

def test_box(data,conditioning=None):
    n,M,sub,goal=data
    common=[]
    end=[]
    for r,lo,hi,other,last,prior,earlier in sub:
        if conditioning:
            j,left,right=conditioning
            p=partial(n-1,j,lo,hi,r,left,right)
            q=partial(n,j,lo,hi,r,left,right)
            prior=max(earlier,min(prior,p))
            last=min(last,q)
        common.append(max(other,up(prior*M,S)))
        end.append(up(last*M,S))
    return enough(common,end,goal)

def conditioned(data,j,left,right):
    if test_box(data,(j,left,right)):
        return 1
    if right is None:
        check(left==2800,left,right)
        mid=3500
    else:
        check(right-left>50,left,right)
        mid=(left+right)//2
    return conditioned(data,j,left,mid)+conditioned(data,j,mid,right)

def reject(value):
    raise ArithmeticError(value)

def verify(i,variant):
    file=DATA/f"stream-{i}-{variant}.json"
    stream=json.loads(file.read_text(),parse_float=reject,parse_constant=reject)
    check(type(stream) is list)
    profile=[3,0]+[int(variant==1)]*(i-2)+[8-i]
    count=1 if variant==2 else 2
    tags=iter(stream)
    totals=[0]*5
    def visit(box):
        tag=next(tags,None)
        if type(tag) is list:
            check(len(tag)==3 and all(type(x) is int for x in tag))
            LIB['verify_box'](box,cuts,profile,count,tag)
            totals[3]+=1
            return
        check(type(tag) is int and tag in (-1,0,1,2),i,box,tag)
        if tag==-1:
            axis=int((box[3]-box[2])*K>(box[1]-box[0])*S)
            low,high=halve(box,axis)
            visit(high)
            visit(low)
            return
        totals[tag]+=1
        if tag==0:
            LIB['verify_box'](box,cuts,profile,count,tag)
            return
        check(i<=3)
        data=long_data(i,box,variant)
        if data is None:
            return
        if tag==1:
            check(test_box(data),box)
        else:
            j=9-i-(3 if variant==9 else 2)
            totals[4]+=conditioned(data,j,0,2800)+conditioned(data,j,2800,None)
    visit((0,2*K,S//3,S))
    check(len(stream)==2*sum(totals[:4])-1)
    print('variant',variant,'crossing',i,'tags + conditioned subboxes',totals,flush=True)

def extensions():
    print('short quota',up(785*allowance,1000),'without terminal sharing',short_count(False),flush=True)
    for i in range(5,1,-1):
        verify(i,2)
    for i in (3,2):
        verify(i,9)

def main_group():
    check(allowance==929540057115 and quota==732477565007)
    print('allowance',allowance,'short quota',quota,flush=True)
    print('short leaves',short_count(True),flush=True)
    for i in range(5,1,-1):
        verify(i,1)

def templates():
    found={}
    for n in (12,13):
        for tid,t in enumerate(LIB["ordered"](n)):
            words=LIB["chains"](t)
            for a in (p for p in words if len(p)==3):
                for b in (p for p in words if len(p)==8 and p[0]!=a[0]):
                    positions=(0,)+a+b
                    extra=[p for v,p in enumerate(words) if v not in positions]
                    if n==12:
                        check(not extra and tid==2551)
                        parent=-1
                    else:
                        check(len(extra)==1)
                        path=extra[0]
                        parent=positions.index(path[-2] if len(path)>1 else 0)
                    check(found.setdefault(parent,tid)==tid)
                    if parent in (3,10,11):
                        continue
                    for i in range(2,6):
                        variant=2 if parent==2 else (9 if parent==9 and i<4 else 1)
                        slots=LIB["tags"](b[:i],words)
                        D=[3,0]+[int(variant==1)]*(i-2)+[8-i]
                        check(LIB["admits"](D,1 if variant==2 else 2,slots),tid,i)
                        for prefix,depth in slots:
                            if depth>=4 and prefix<i:
                                check(depth==prefix+1 and 3*cuts[prefix]>S)
                        if i<=3:
                            for v,p in enumerate(words):
                                if v in positions or len(p)<=2:
                                    continue
                                if p[:2]==a[:2] and len(p)==3:
                                    check(variant==2)
                                elif p[:i]!=b[:i]:
                                    check(i==3 and variant==1 and len(p)==3 and p[:2]==b[:2])
                                elif len(p)>6:
                                    check(variant==9 and p[:6]==b[:6] and len(p)==7)
    check(sorted(found)==list(range(-1,12)))
    print('F12',found[-1],'F13 by parent',[found[p] for p in range(12)])
    print('F13 main',sorted(found[p] for p in (0,1,4,5,6,7,8)))
    print('F13 additional',[found[p] for p in (2,9)])
    print('F13 no claim',[found[p] for p in (3,10,11)])

if __name__=='__main__':
    import sys
    try:
        routes={'main':main_group,'extensions':extensions,'templates':templates}
        check(len(sys.argv)==2 and sys.argv[1] in routes)
        routes[sys.argv[1]]()
    except (IndexError,KeyError,TypeError,ValueError,OSError,RecursionError) as error:
        raise ArithmeticError('invalid audit input') from error
