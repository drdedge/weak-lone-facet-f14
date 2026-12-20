"""z48interp: pointwise check of the k-interpolation argument for the Z43 moments.
For 24 arms (3 plans x 2 parities x 2 long + 2 short) compare the kernel's interpolated
moments (z48.prepare, interp=True) with a rigorous UPPER value of the true moment at every
slope k (heights rounded up, no shift, ceiling division: z48.MODE['upper']).  Concavity in k
says interpolated <= true <= upper.  Negative control: replacing each intermediate value by the
next knot's value must exceed the upper value somewhere on every arm.
Usage (from /tmp): python -BEs -I z48interp.py LF48DIR PROOF_DATA_ZIP
"""
import sys, time, json
sys.path.insert(0, sys.argv[1])
import z48, lib57
from fractions import Fraction as F
import numpy as np
z48.L48.open_zip(sys.argv[2])
res=[];neg=[]
for (z,high,lo,hi,spec) in [(0,1,0,25,[[3,4200,13,700,490,1120,1009,10],[8,2,26,2]]),(0,-1,0,25,[[4,3300,13],[8,2,26,2]]),(40,9,0,8,[[3,4200,13,310,550,1070,1010,15],[5,2,4,2]])]:
    n,v,mask,sx,sy,st,stride,*geom=z48.panels(spec)[0]
    T=F(232 if high not in (0,-1) else 225,100)
    W=[z48.generate(F(v,1000),s,mask,T,n,tuple(geom) if geom else None) for s in (0,1)]
    for p in (0,1):
        Ls,Ss=z48.keys(z,p)
        l,r=z48.knots(1,high)
        for arm,(a,b) in [(Ls[3],(l,r)),(Ls[17],(l,r)),(Ss[5],(0,16)),(Ss[26],(0,16))]:
            f=z48.integers(arm,high,lo,hi)
            c1,o1,_=z48.prepare(f,a,b,W,sx,sy,st,stride,True)
            z48.MODE["upper"]=True; c2,o2,_=z48.prepare(f,a,b,W,sx,sy,st,stride,False); z48.MODE["upper"]=False
            o3=o1.copy()
            ids=list(range(a,b,stride))+[b]
            for u,w in zip(ids,ids[1:]):
                for j in range(u+1,w): o3[j]=o1[w]       # negative control: step up to the next knot
            dn=(o2-o3)[a:b+1]
            neg.append(int(dn.min()))
            d=(o2-o1)[a:b+1]
            res.append((z,high,p,arm[0],int(d.min()),int(d.max()),int((d<0).sum())))
            print(res[-1],flush=True)
print('NEG control (next-knot value) exceeds upper on every arm:',all(x<0 for x in neg),neg)
print('ALL interp <= upper:',all(x[4]>=0 for x in res))
