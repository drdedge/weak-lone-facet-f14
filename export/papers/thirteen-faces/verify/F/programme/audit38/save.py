from math import isqrt
def tangent_save(fan,S,base,terminal,length,multiplicity=2):
    G=10**8
    peak=list(map(max,base,terminal))
    w=[0]*len(peak)
    def g(t,u,x,y):
        a,b=t*y,u*x
        return S**6*G*(3*a*a+2*a*b+b*b)//(x**4*y**3)
    for i in range(len(w)-1):
        t,u=fan[i][2],fan[i+1][2]
        x,y=peak[i],peak[i+1]
        w[i]+=g(t,u,x,y)
        w[i+1]+=g(u,t,y,x)
    D=[0]
    for x,y,c in zip(peak,base,w):
        D.append(D[-1]+c*(x-y))
    lo,hi=0,len(w)
    while lo<hi and D[lo+1]==0:lo+=1
    while lo<hi and D[hi]==D[hi-1]:hi-=1
    def plan(order):
        dp=[0]
        z=x=r=0
        prefix=[(0,0,0)]
        for i in order:
            a,b,_,u=fan[i]
            z+=w[i]*a
            x+=w[i]*b
            r+=w[i]*(u-1)
            prefix.append((z,x,r))
        for i,j in enumerate(order,1):
            z,x,r=prefix[i]
            score=dp[-1]+2*S*(D[j+1]-D[j])
            for k in range(i-1,-1,-1):
                a,b,c=prefix[k]
                cost=length*(r-c-1-isqrt(S*S*((z-a)**2+(x-b)**2)))
                score=min(score,cost+2*S*(D[lo+k] if order.step==1 else D[hi]-D[hi-k]))
            dp.append(score)
        return dp
    left=plan(range(lo,hi))
    if multiplicity==1:return left[-1]//(2*S*G)
    right=plan(range(hi-1,lo-1,-1))
    return min(a+b for a,b in zip(left,right[::-1]))//(2*S*G)
