"""Small long-arm norm on the 7+4 split, exact search and replay."""
from pathlib import Path
from functools import lru_cache
from math import isqrt
import json
import runpy
import sys

here=Path(__file__).resolve().parent
V=runpy.run_path(str(here.parents[1]/'twelve-cleanroom/verify_twelve.py'))
T,P,F,angle,high,orientation,mesh,sector,ceil,arm,shared,check=[V[k] for k in 'T P F angle high orientation mesh sector ceil arm shared check'.split()]


@lru_cache(20000)
def long(a,q,probe,limit,k):
    n=T*limit//100
    A,B=orientation(q,probe[-1],1)
    lo,hi=map(angle,a[:2])
    out=[]
    for (z,x,y,r,t,f),(c,g,p) in zip(mesh(*probe[:3],2),arm(k,a,q,1,probe),strict=True):
        w=-high(A,B,-x,-y)
        u=high(lo,hi,-z,-w)
        out.append((min(c,ceil(n*F(k,u,r),T)),g,p))
    return out


def impossible(a,b):
    if b[0]+b[2]>=2*P or a[0]+a[2]>=2*P:
        return True
    return False


def prove(a,b,q,limit,tag,extra=False):
    N,h,d,ref,arc=tag
    probe=N,h,d,ref
    rays=mesh(N,h,d,2)
    A=long(a,q,probe,limit,6)
    B=arm(3,b,q,-1,probe)
    if not N:
        z,x,y,r,t,f=rays[0]
        u,g,p=A[0]
        v,k,o=B[0]
        scores=[f,f,f,u,v]
        scores.extend(long(a,q,probe,limit,i)[0][0] for i in (5,4))
        scores.extend(arm(i,b,q,-1,probe)[0][0] for i in ((2,2) if extra else (2,1)))
        return max(z,g,p,k,o)>sum(sorted(scores)[-3:])
    if not arc:
        previous=None
        total=0
        for (z,x,y,r,t,f),(u,g,p),(v,k,o) in zip(rays,A,B,strict=True):
            top=max(f,u,v,1)
            L=(z,g,p,k,o,-z//3)
            if previous:
                t0,v0,L0=previous
                cost=min((sector(t0*65536,t*65536,m,n) for m,n in zip(L0,L) if min(m,n)>0),default=None)
                if cost is None:return False
                total+=sector(t0*65536,t*65536,v0,top)-8*(1+cost)
            previous=t,top,L
        return total>0
    previous=None
    pos=neg=0
    rr=[];sa=[];sb=[];ac=[];bc=[];ap=[];bp=[]
    AA=long(a,q,probe,limit,5)
    BB=arm(2,b,q,-1,probe)
    for (z,x,y,r,t,f),(u,g,p),(v,k,o),(a0,_,_),(b0,_,_) in zip(rays,A,B,AA,BB,strict=True):
        L=[s//256 for s in (z,g,p,k,o,-z//3)]
        f,u,v,a0,b0=[ceil(s,256) for s in (f,u,v,a0,b0)]
        sa.append(max(f,v,1));sb.append(max(f,u,1))
        ac.append(u);bc.append(v);ap.append(max(min(u,a0),1));bp.append(max(min(v,b0),1))
        top=max(f,u,v,1)
        rr.append((z,x,r,t))
        if previous:
            t0,v0,L0=previous
            cost=min((sector(t0,t,m,n) for m,n in zip(L0,L) if min(m,n)>0),default=None)
            if cost is None:return False
            pos+=cost+1
            neg+=sector(t0,t,v0,top)
        previous=t,top,L
    if neg>8*pos:return True
    if 13*neg<80*pos:return False
    gain=shared(rr,sb,bc,bp,neg,True)
    return shared(rr,sa,ac,ap,8*pos-gain+len(rr))


def menu(depth,q):
    for h,d in [(0,0),(0,7),(5,0),(-5,0),(0,16),(4,6),(-4,6),(9,0),(-9,0)]:
        yield 0,h,d,0,0
    d=sum(q)*7//P
    for h,r in [(4,1),(-4,-1),(-7,-1),(7,1),(3,-1),(-2,1)]:
        yield 12,h,0,r,0
    for h,j in [(0,0),(-2,d),(3,d),(0,d),(5,0),(-5,0)]:
        yield 12,h,j,0,0
    if depth>=16:
        for h,r in [(2,-1),(-2,-1),(0,-1),(-4,-1),(2,1),(5,1),(-2,1),(6,1)]:
            yield 16,h,0,r,1
    if depth>=24:
        for h in (0,2,-2,4,-4,6,-6):
            for j in (0,d//2,d):
                yield 20,h,j,0,1
    if depth>=34:
        for h in (0,1,-1,2,-2,3,-3,4,-4,5,-5,7,-7,9,-9):
            for r in (-1,1):
                yield 26,h,0,r,1


def run(index,stream=None,extra=False):
    lo,hi,limit=[(4096,5600,68),(5600,2*P,58),(4096,8192,72),(8192,2*P,72),(4096,2*P,72),(4096,5000,80)][index]
    tags={};code=[]
    if stream is not None:
        options,data=stream
        it=iter(data)
        for N,h,d,ref,arc in options:
            check(all(type(v) is int for v in (N,h,d,ref,arc)) and 0<=N<=64 and abs(h)<=64 and abs(d)<=64 and ref in (-1,0,1) and arc in (0,1))
    def visit(box,depth):
        x,y,a0,b0,q=box
        a,b=x+a0,y+b0
        U,W=map(angle,(x[1],a0[1]))
        bad=impossible(a,b) or 100*(U[0]*W[2]+U[2]*W[0])>2*limit*U[2]*W[2]
        if stream is not None:
            c=next(it,None)
            check(c is not None)
            code.append(c)
            if c=='!':
                check(bad,box)
                return
            if c!='#':
                j=ord(c)-60
                check(0<=j<len(options) and prove(a,b,q,limit,options[j],extra),box)
                return
        else:
            if bad:
                code.append('!')
                return
            for tag in menu(depth,q):
                if prove(a,b,q,limit,tag,extra):
                    code.append(chr(60+tags.setdefault(tag,len(tags))))
                    return
            if depth>=44:
                print('failed',box,len(code),flush=True)
                raise ArithmeticError(box)
            code.append('#')
        if len(code)%5000==0:
            print('progress',index,len(code),box,flush=True)
        j=max(range(5),key=lambda i:(box[i][1]-box[i][0])*(5,5,2,2,4)[i])
        l,r=box[j]; m=(l+r)//2
        check(l<m<r)
        for half in ((l,m),(m,r)):
            visit(box[:j]+(half,)+box[j+1:],depth+1)
    visit(((lo,hi),(0,2*P),(0,2*P),(0,2*P),(0,P)),0)
    if stream is not None: check(next(it,None) is None)
    print(index,lo,hi,limit,'leaves',(len(code)+1)//2,flush=True)
    return list(tags),''.join(code)


if __name__=='__main__':
    for arg in sys.argv[1:]:
        index=int(arg[-1])
        path=here/('range'+str(index)+'.json')
        if arg.startswith('v'):
            run(index,json.loads(path.read_bytes()))
        else:
            path.write_text(json.dumps(run(index))+'\n')
