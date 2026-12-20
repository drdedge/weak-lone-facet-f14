"""Exact replay for selected outer angle boxes."""
import runpy
from pathlib import Path
from collections import Counter

f=runpy.run_path(str(Path(__file__).with_name('fringe.py')))
P,check,central,menu,probe_pair = [f[x] for x in ('P','check','central','menu','probe_pair')]

def visit(L,limit=36):
    root=((3072,2*P),(3072 if L==6 else 2048,2*P),(0,2*P),(0,2*P),(0,P))
    file=Path(__file__).with_name('proof%d.txt'%L)
    stream=iter(ord(x)-50 for x in file.read_text().removesuffix('\n'))
    stats=Counter()
    def walk(box,depth):
        A,B,U,V,q=box
        a,b=A+U,B+V
        v=next(stream,None)
        check(v is not None,'short stream')
        probes=list(menu(depth,q,L))
        if v==-4:
            check(depth<limit,'uncovered',box)
            j=max(range(5),key=lambda i:(box[i][1]-box[i][0])*(4,4,2,2,4)[i])
            l,u=box[j]
            m=(l+u)//2
            check(l<m<u)
            for r in ((l,m),(m,u)):
                walk((*box[:j],r,*box[j+1:]),depth+1)
        elif v==-2:
            check(central(a,b,q,L),'central',box)
            stats['central']+=1
        elif v==-1:
            check(a[0]+a[2]>=2*P or b[0]+b[2]>=2*P)
            stats['infeasible']+=1
        else:
            check(0<=v<len(probes))
            check(probe_pair(a,b,q,L,probes[v]),'probe',box,v)
            stats['fan' if probes[v][0] else 'support']+=1
    walk(root,0)
    check(next(stream,None) is None,'trailing stream')
    print('arm lengths',L,11-L,'verified',dict(stats),'total',sum(stats.values()))

def ids():
    core=f['base']
    parents=(-1,0,1,2,3,4,0,6,7,8,9,10)
    def form(v,pp):
        children=(form(i,pp) for i,a in enumerate(pp) if a==v)
        return tuple(sorted(children,key=lambda w:(core['size'](w),w)))
    check(core['trees'](12)[2923]==form(0,parents))
    for j,target in ((0,2923),(1,7653),(6,7481)):
        check(core['trees'](13)[target]==form(0,parents+(j,)))
    print('scope F12 2923 and F13 2923, 7653, 7481')

def complete():
    ids()
    visit(6)
    runpy.run_path(str(Path(__file__).with_name('upper.py')))['upper'](6250,32)
    ranges=runpy.run_path(str(Path(__file__).with_name('ranges.py')))
    end=total=0
    for l,h,d,s,b,N in ranges['slices']:
        check(end==l<h<=6250 and 0<=d<=1000 and N>1)
        check(s+b==1000000 if l>=1600 else h<=1600 and s+b>=1000000)
        counts=[]
        for H,t,v in [(5,s,1000000-b),(6,b,1000000-s)]:
            cnt=ranges['f']['search'](H,(l,h),d,t,v,N,(5750,11500,3100),2)
            counts.append(cnt)
        total+=sum(counts)
        end=h
        print('azimuth',l,h,'fan',N,d,'arm leaves',*counts,flush=True)
    check(end==6250)
    print('ring leaves',total)
    print('open domain q < 1600, both inclination indices in (5750,11500), both delta indices < 3100')

if __name__=='__main__':
    complete()
