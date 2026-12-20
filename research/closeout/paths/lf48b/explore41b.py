import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m41, time
M=m41.M41(); N=m41.N41()
U=10**6
def tryit(name,x,margs,nt,lim=200000):
    t=time.time(); ok,r=M.verify(x,*margs[:4],min(margs[4],lim)); okn,good,o=N.test(x+nt,lim)
    print(name,'M',ok,r[:4],'N',okn,good,o[:4],round(time.time()-t,1),flush=True)
x=m41.zbound(200,1165,0); x[4]=-76000; x[9]=U
tryit('a51 gamma [-1,1]',x,(6,3,666666,100,1000000),[2,3])
x=m41.zbound(895,1165,0); x[4]=-76000
tryit('a51 bL to .895',x,(6,3,666666,100,1000000),[2,3])
x=m41.zbound(200,1165,0); x[4]=-U
tryit('a51 uS from -1',x,(6,3,666666,100,1000000),[2,3])
