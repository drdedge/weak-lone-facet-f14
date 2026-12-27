# Runs the pinned reader's terminal() (not part of the deliverable checks) and dumps its fee table.
import sys, json
sys.path.insert(0, sys.argv[1])
import tilted as t
rows=[tuple(map(int,l.split())) for l in open(sys.argv[1]+'/tilted.txt')]
out=[]
for idx in list(range(0,267,9))+[266]:
    i,j,l,h,tt,m,H,gm,n,init,shrink,mode=rows[idx]
    if mode!=1: continue
    T=t.T; tau=tt*T//1000
    I,J=i*1000,j*1000
    c,C,s,S=t.a.limits(I,J)
    A=t.a.cap(3,C); h=min(h,t.up(A*1000,T))
    if h<=l: continue
    L,U=l*T//1000,h*T//1000
    out.append(dict(row=idx,i=I,j=J,L=L,U=U,tau=tau,m=m,gm=gm,f=t.terminal(I,J,L,U,tau,m,gm)))
json.dump(out,open(sys.argv[2],'w'))
print(len(out),'bands dumped')
