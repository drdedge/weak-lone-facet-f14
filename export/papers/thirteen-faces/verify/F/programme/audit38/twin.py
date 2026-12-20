"""T6596 two unrestricted depth-eight children at a common parent."""
from pathlib import Path
from runpy import run_path
import json
import sys

here=Path(__file__).resolve().parent
lib=run_path(str(here/'audit.py'))
S,K,check,up,circle,sup,fan,multiple,negative,partial,long_data,cuts,halve=[
    lib[k] for k in ("S","K","check","up","circle","sup","fan","multiple","negative",
                     "partial","long_data","cuts","halve")
]
old=lib['LIB']['verify_box']

def twin_data(i,box):
    data=long_data(i,box,10)
    if data is None:
        return None
    n,M,sub,goal=data
    angles=circle(box[0]),circle(box[1])
    side=[]
    for z,x,t,r in fan:
        # x' = -z sin g + x cos g. Determine its definite sign.
        side.append(1 if sup(angles,-x,z)<=0 else -1 if sup(angles,x,-z)<=0 else 0)
    return n,M,sub,goal,side

def feasible(data,left,right,sign):
    n,M,sub,goal,side=data
    j=n-2
    A,_,D,U=multiple(left,j)
    c=up(S*A,D)
    if right is None:
        C=-S
    else:
        a,_,d,_=multiple(right,j)
        C=a*S//d
    caps=[]
    for (r,lo,hi,other,last,prior,earlier),s in zip(sub,side,strict=True):
        cap=min(last,partial(n,j,lo,hi,r,left,right))
        if sign!=0 and sign==s:
            v=max(C*lo,C*hi,c*lo,c*hi)
            cap=min(cap,up(U*r*(S*S+v),2*S*S*D))
        caps.append(max(other,up(max(earlier,cap)*M,S)))
    return negative(caps)>goal

def partition(data,left,right,sign):
    if feasible(data,left,right,sign):
        return True
    if right is None:
        if left>=3500:
            return False
        mid=3500
    else:
        if right-left<=1:
            return False
        mid=(left+right)//2
    return partition(data,left,mid,sign) and partition(data,mid,right,sign)

def grouped(i,box,mode):
    data=twin_data(i,box)
    if data is None:return True
    n,M,sub,goal,side=data
    if negative([max(other,up(M*last,S)) for r,lo,hi,other,last,prior,earlier in sub])>goal:
        return True
    if mode==1:
        return False
    return all(partition(data,0,2800,s) and partition(data,2800,None,s)
               for s in ((0,) if mode==2 else (1,-1)))

def profile(i):
    return [3]+[0]*(i-1)+[8-i]

def two_marks(i,box):
    n=9-i
    c,_,d=circle(box[1])
    dot=up(-S*c,d)
    cap=lambda m:max(S*S//4,box[3]*lib["env"](m,dot,S))
    return 2*cap(n)+cap(n-1)<S*S

def conventional(i,box,tag):
    old(box,cuts,profile(i),0,tag)

def generate(i):
    nodes=[]
    counts=[0]*5
    def go(box):
        w=box[1]-box[0]
        if two_marks(i,box):
            nodes.append(4)
            counts[0]+=1
            return
        probes=[0]
        if i>=4 or box[0]<7500 or box[2]<60*S//100 or i==2 and box[0]>12000:
            probes+=[[14,7,0],[14,13,0]] if i>=4 else [[12,6,0],[18,5,0]]
            if w<1024:
                probes+=[[24,h,0] for h in (6,5,7,4,9,12)]
            if w<=32:
                probes+=[[48,h,0] for h in (6,5,7,4,9,12)]
        for tag in probes:
            try:
                conventional(i,box,tag)
            except ArithmeticError:
                continue
            nodes.append(tag)
            counts[4 if tag else 0]+=1
            return
        if w<=1024:
            mode=3 if w<=128 else 1
            if grouped(i,box,mode):
                counts[mode]+=1
                nodes.append(mode)
                return
        check(w>1,'unresolved',i,box,counts)
        nodes.append(-1)
        axis=int((box[3]-box[2])*K>w*S)
        low,high=halve(box,axis)
        go(high)
        go(low)
    go((0,2*K,S//3,S))
    print(i,counts,flush=True)
    (here/f'twin-{i}.json').write_text(json.dumps(nodes,separators=(',',':'))+'\n')

if __name__=='__main__':
    for idx in sys.argv[1:]:
        generate(int(idx))
