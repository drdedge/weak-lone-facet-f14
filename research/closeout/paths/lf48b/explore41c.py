import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m41, time
M=m41.M41(); N=m41.N41()
def tryit(name,x,margs,nt,lim=300000):
    t=time.time(); ok,r=M.verify(x,*margs[:4],lim); print(name,'M',ok,r[:4],round(time.time()-t,1),flush=True)
    okn,good,o=N.test(x+nt,lim); print(name,'N',okn,good,o[:4],round(time.time()-t,1),flush=True)
x=m41.zbound(400,1000,0); x[4]=-76000
tryit('a51 form, h=400 k=1.000',x,(6,3,666666,100),[2,3])
x=m41.zbound(895,1000,0); x[4]=-76000
tryit('a51 form, h=895 k=1.000',x,(6,3,666666,100),[2,3])
