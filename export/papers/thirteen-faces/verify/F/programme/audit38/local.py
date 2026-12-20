"""Certified regions of T6596 only. Requires the main short-arm replay."""
from pathlib import Path
from runpy import run_path
import json

here=Path(__file__).resolve().parent
save=run_path(str(here/'save.py'))['tangent_save']
twin=run_path(str(here/'twin.py'))
lib=twin['lib']
S,K,check,up,circle,fan,multiple,negative,partial,long_data,cuts,halve=[
    lib[k] for k in ("S","K","check","up","circle","fan","multiple","negative",
                     "partial","long_data","cuts","halve")
]
def full_crossing(i):
    check(i in (4,5))
    entries=json.loads((here/f'twin-{i}.json').read_text(),
                       parse_float=lib["reject"],parse_constant=lib["reject"])
    check(type(entries) is list)
    stack=[(0,2*K,S//3,S)]
    counts=[0]*6
    for tag in entries:
        check(stack,tag)
        box=stack.pop()
        if type(tag) is list:
            check(len(tag)==3 and all(type(x) is int for x in tag) and tag[2]==0)
            twin["conventional"](i,box,tag)
            counts[5]+=1
            continue
        check(type(tag) is int and tag in (-1,0,1,3,4))
        if tag==-1:
            low,high=halve(box,int((box[3]-box[2])*K>(box[1]-box[0])*S))
            stack.extend((low,high))
        else:
            if tag==4:
                check(twin['two_marks'](i,box))
            elif tag==0:
                twin['conventional'](i,box,0)
            else:
                check(twin['grouped'](i,box,tag),i,box)
            counts[tag]+=1
    check(not stack)
    print('T6596 crossing',i,'tags 0,1,2,3,4,list',counts,flush=True)

def bound(data,left,right):
    n,M,sub,goal=data
    j=n-2
    other=[]
    last=[]
    for r,lo,hi,v,c,p,e in sub:
        q=min(c,partial(n,j,lo,hi,r,left,right))
        early=max(e,min(p,partial(n-1,j,lo,hi,r,left,right)))
        last.append(up(M*q,S))
        other.append(max(v,up(M*early,S)))
    raw=negative(list(map(max,other,last)))-goal
    if right is None or raw>0:
        return raw,0
    _,_,d,h=multiple(right,j)
    return raw,save(fan,S,other,last,M*h//d)

def verify(box):
    data=long_data(3,box,10)
    check(data is not None)
    leaves=used=0
    def rec(left,right):
        nonlocal leaves,used
        gap,extra=bound(data,left,right)
        if gap+extra>0:
            leaves+=1
            used+=int(gap<=0)
            return
        if right is None:
            check(left<3500,box,left)
            mid=3500
        else:
            check(right-left>1,box,left,right,gap,extra)
            mid=(left+right)//2
        rec(left,mid)
        rec(mid,right)
    rec(0,2800)
    rec(2800,None)
    print('T6596 crossing 3',box,'angular leaves',leaves,'using sibling gain',used,flush=True)

if __name__=='__main__':
    B,t=lib['base'],lib['times']
    slopes=[t[i]*B[i+1]-t[i+1]*B[i] for i in range(len(B)-1)]
    check(slopes==sorted(slopes))
    for i in (5,4):
        full_crossing(i)
    for lo in range(12064,12160,8):
        for m in range(74760000,74840000,20000):
            verify((lo,lo+8,m,m+20000))
