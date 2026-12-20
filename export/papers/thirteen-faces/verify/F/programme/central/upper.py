from pathlib import Path
import runpy

f=runpy.run_path(str(Path(__file__).with_name('fringe.py')))
check=f['check']
def inner():
    stream=iter(ord(x)-50 for x in Path(__file__).with_name('proof6.txt').read_text().strip())
    stack=[((3072,32768),(3072,32768),(0,32768),(0,32768),(0,16384))]
    while stack:
        box=stack.pop()
        tag=next(stream)
        if tag==-4:
            j=max(range(5),key=lambda i:(box[i][1]-box[i][0])*(4,4,2,2,4)[i])
            l,u=box[j]
            m=(l+u)//2
            for r in ((m,u),(l,m)):
                stack.append((*box[:j],r,*box[j+1:]))
        if tag==-2:yield box
    check(next(stream,None) is None)

def menu():
    yield from ((0,h,d,0) for h,d in [(0,13),(0,18),(4,14),(4,20),(-3,14),(7,9)])
    yield from ((10,h,0,1) for h in (8,5,12,3,16))
    yield from ((10,h,0,-1) for h in (-8,-4,-12))
    yield from ((12,h,d,0) for h,d in [(0,7),(3,6),(-2,8),(5,5),(0,11),(2,11)])
def upper(lo,lim):
    stack=[(*box[:4],(max(lo,box[-1][0]),box[-1][1])) for box in inner() if box[-1][1]>lo]
    print(len(stack),'initial',flush=True)
    n=0
    while stack:
        box=stack.pop()
        A,B,U,V,q=box
        a,b=A+U,B+V
        if any(f['probe_pair'](a,b,q,6,j) for j in menu()):
            n+=1
            continue
        j=max(range(5),key=lambda i:(box[i][1]-box[i][0])*(4,4,2,2,4)[i])
        l,u=box[j]
        check(u-l>=lim,'uncovered',box,n)
        m=(l+u)//2
        for r in ((l,m),(m,u)):
            stack.append((*box[:j],r,*box[j+1:]))
    print('upper',lo,n)
if __name__=='__main__':upper(6250,32)
