"""Independent stack replay of angular pair covers via the private audit reader."""
from functools import lru_cache
from pathlib import Path
import json,runpy,sys
here=Path(__file__).resolve().parent
A=runpy.run_path(str(here.parents[1]/'twelve-cleanroom/independent_audit.py'))
P,S,up,circle,sup,envelope,project,price,grid,shared,require=[A[k] for k in 'K S up circle sup envelope project price fork_grid shared_gain require'.split()]

@lru_cache(20000)
def clipped(X,D,Q,tag,k,L):
    n,h,d,axis=tag
    if axis==1:az=((1,0,1),)*2
    elif axis==-1:
        az=tuple((a*a-b*b,2*a*b,c*c) for a,b,c in map(circle,Q))
    else:
        az=tuple(map(circle,Q))
    incl=tuple(map(circle,X))
    C=project(X,D,Q,tag,1,k,2)
    ans=[]
    for (z,x,y,r,_,_),(top,w,p) in zip(grid(n,h,d,2),C,strict=True):
        bound=envelope(k,sup(incl,-z,sup(az,-x,-y)),r)
        ans.append((min(top,up(L*bound,100)),w,p))
    return ans


def leaf(box,tag,limit,extra=False):
    X,Y,D,E,Q=box
    n,h,d,axis,arc=tag
    probe=n,h,d,axis
    require(all(type(i) is int for i in tag) and 0<=n<=64 and abs(h)<=64 and abs(d)<=64 and abs(axis)<=1 and arc in (0,1))
    rays=grid(n,h,d,2)
    a=clipped(X,D,Q,probe,6,limit)
    b=project(Y,E,Q,probe,-1,3,2)
    if n==0:
        z,_,_,_,_,f=rays[0]
        u,w,p=a[0]
        v,g,o=b[0]
        top=[f]*3+[u,v]+[clipped(X,D,Q,probe,k,limit)[0][0] for k in (4,5)]+[project(Y,E,Q,probe,-1,k,2)[0][0] for k in ((2,2) if extra else (1,2))]
        require(sum(sorted(top,reverse=True)[:3])<max(z,w,p,g,o))
        return
    data=[]
    scale=256 if arc else 1
    for (z,x,y,r,t,f),(u,w,p),(v,g,o) in zip(rays,a,b,strict=True):
        data.append((t if arc else t*65536,up(max(f,u,v,1),scale),[i//scale for i in (z,w,p,g,o,-z//3)]))
    delta=0
    for (t,m,W),(s,l,L) in zip(data,data[1:]):
        costs=[price(t,s,c,e) for c,e in zip(W,L) if min(c,e)>0]
        require(costs)
        delta+=price(t,s,m,l)-8*(1+min(costs))
    if arc and delta<=0:
        ac=clipped(X,D,Q,probe,5,limit)
        bc=project(Y,E,Q,probe,-1,2,2)
        for C,R,other in ((a,ac,b),(b,bc,a)):
            base=[up(max(1,m[-1],min(x[0],y[0]),z[0]),256) for m,x,y,z in zip(rays,C,R,other,strict=True)]
            delta+=shared([d[0] for d in data],base,[up(x[0],256) for x in C])
        delta-=len(data)
    require(delta>0,box,tag,delta)


def replay(index,stream=None,extra=False):
    lo,hi,L=[(4096,5600,68),(5600,32768,58),(4096,8192,72),(8192,32768,72),(4096,32768,72),(4096,5000,80)][index]
    options,text=json.loads((here/f'range{index}.json').read_bytes()) if stream is None else stream
    stack=[((lo,hi),(0,2*P),(0,2*P),(0,2*P),(0,P))]
    total=0
    for ch in text:
        require(stack)
        box=stack.pop()
        if ch=='#':
            j=max(range(5),key=lambda i:(box[i][1]-box[i][0])*(5,5,2,2,4)[i])
            a,b=box[j];c=(a+b)//2
            require(a<c<b)
            stack.extend(box[:j]+(half,)+box[j+1:] for half in ((c,b),(a,c)))
            continue
        total+=1
        if ch=='!':
            x,y,d,e,q=box
            a,_,b=circle(x[1])
            c,_,f=circle(d[1])
            require(x[0]+d[0]>=2*P or y[0]+e[0]>=2*P or 50*(a*f+c*b)>L*b*f)
        else:
            i=ord(ch)-60
            require(0<=i<len(options))
            leaf(box,options[i],L,extra)
    require(not stack)
    print('audit',lo,hi,L,'leaves',total,flush=True)


if __name__=='__main__':
    for i in sys.argv[1:]:
        replay(int(i))
