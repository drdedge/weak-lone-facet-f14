"""Cross-check arm projections and sector inequalities with the second cleanroom reader."""
from functools import cache
from math import isqrt
from pathlib import Path
import runpy

here = Path(__file__).resolve().parent
api = runpy.run_path(str(here.parents[1] / 'twelve-cleanroom' / 'independent_audit.py'))
S, up, require, envelope, price, shared_gain, project, original = (
    api[k] for k in 'S up require envelope price shared_gain project fork_grid'.split()
)

@cache
def fan(N,h,d,kind):
    if kind==2:
        return original(N,h,d,kind)
    require(kind==42 and abs(h)==15 and 0<=d<=1000 and S%10**6==0)
    rows=[]
    for x in range(-N,N+1):
        t=N-abs(x)
        z=t*S-x*h*S//1000
        y=z*d//1000
        r=isqrt(z*z+y*y+(x*S)**2)+1
        baseline=max(envelope(3,-z,r),up(9*r,25),43*t*S//100+x*h*S//600)
        rows.append((z,x*S,y,r,t,baseline))
    return rows

project.__wrapped__.__globals__['fork_grid']=fan

def check_probe(box,probe):
    a,b,c,e,q=box
    N,h,d,ref=probe
    if N:
        api['evaluate_pair'](box,probe,(5,4),2)
        return
    z,x,y,r,t,f=fan(N,h,d,2)[0]
    values=[f]*3
    lower=z
    for th,delta,sgn,k in ((a,c,1,5),(b,e,-1,4)):
        for j in (k,k-1,k-2):
            (u,g,h),=project(th,delta,q,probe,sgn,j,2)
            values.append(u)
            lower=max(lower,g,h)
    require(sum(sorted(values)[-3:])<lower)

def fringe():
    config=runpy.run_path(str(here/'fringe.py'))
    upper=runpy.run_path(str(here/'upper.py'))
    stack=[(((3072,32768),)*2+((0,32768),)*2+((0,16384),),0)]
    data=iter(ord(x)-50 for x in (here/'proof6.txt').read_text().strip())
    count=0
    while stack:
        box,depth=stack.pop()
        a,b,c,d,q=box
        if depth<0:
            for probe in upper['menu']():
                try:
                    check_probe(box,probe)
                except ArithmeticError:
                    continue
                break
            else:
                probe=None
            if probe is not None:
                count+=1
                continue
            index=-4
        else:
            index=next(data,None)
            require(index is not None)
            if index==-2:
                require(max(a[1],b[1])<=14336 and max(c[1],d[1],q[1])<=7168)
                require(a[1]+c[1]<=18432 and b[1]+d[1]<=18432)
                if q[1]>6250:
                    stack.append((box[:4]+((max(6250,q[0]),q[1]),),-1))
                continue
            if index==-1:
                require(max(a[0]+c[0],b[0]+d[0])>=32768)
                continue
            if index>=0:
                menu=list(config['menu'](depth,q,6))
                require(index<len(menu))
                check_probe(box,menu[index])
                count+=1
                continue
        require(index==-4)
        i=max(range(5),key=lambda i:(box[i][1]-box[i][0])*(1 if i in (2,3) else 2))
        l,u=box[i]
        m=(l+u)//2
        require(l<m<u)
        for pair in [(m,u),(l,m)]:
            stack.append((box[:i]+(pair,)+box[i+1:],depth+1 if depth>=0 else -1))
    require(next(data,None) is None)
    print('verified fringe probe leaves',count,flush=True)

def cost(ts,ys):
    return sum(price(t,u,v,w) for t,u,v,w in zip(ts,ts[1:],ys,ys[1:]))

def ring_case(th,delta,q,probe,k,budget):
    N,h,d,ref=probe
    grid=fan(N,h,d,42)
    top=project(th,delta,q,probe,1,k,42)
    prior=project(th,delta,q,probe,1,k-1,42)
    ts=[r[4] for r in grid]
    B=[r[5] for r in grid]
    caps=[r[0] for r in top]
    base=[max(x,r[0]) for x,r in zip(B,prior)]
    bound=cost(ts,list(map(max,base,caps)))
    upper=0
    scores=[(grid[i][0],*top[i][1:]) for i in range(N,2*N+1)]
    for i,(left,right) in enumerate(zip(scores,scores[1:])):
        choices=[price(N-i,N-i-1,x,y) for x,y in zip(left,right) if min(x,y)>0]
        if not choices:
            return False
        upper+=1+min(choices)
    need=(10**6-budget)*(cost(ts,B)+2*N)
    if (bound-8*upper)*10**6>need:
        return True
    return (bound+shared_gain(ts,base,caps)-8*upper)*10**6>need

def ring():
    choices=runpy.run_path(str(here/'ranges.py'))['slices']
    end=0
    total=0
    for l,r,d,s,b,N in choices:
        require(end==l<r<=6250 and 0<d<1000 and N>=2)
        require((r<=1600 and s+b>=10**6) or s+b==10**6)
        q=l,r
        counts=[]
        for k,h,cost,opp in ((4,-15,s,b),(5,15,b,s)):
            # Cover three exterior rectangles and the closed interior.
            count=0
            probe=N,h,d,0
            stack=[(3072,5750,0,7168,10**6-opp),
                   (11500,14336,0,7168,10**6-opp),
                   (5750,11500,3100,7168,10**6-opp),
                   (5750,11500,0,3100,cost)]
            while stack:
                a,u,p,v,limit=stack.pop()
                if a+p>18432:
                    continue
                u,v=min(u,18432-p),min(v,18432-a)
                if ring_case((a,u),(p,v),q,probe,k,limit):
                    count+=1
                    continue
                if 2*(u-a)>=v-p and u-a>=2:
                    m=(a+u)//2
                    stack.extend(((a,m,p,v,limit),(m,u,p,v,limit)))
                else:
                    m=(p+v)//2
                    require(p<m<v,q,a,u,p,v,k)
                    stack.extend(((a,u,p,m,limit),(a,u,m,v,limit)))
            counts.append(count)
        total+=sum(counts)
        print('independent ring',q,counts,flush=True)
        end=r
    require(end==6250)
    print('verified ring leaves',total)
if __name__=='__main__':
    fringe()
    ring()
