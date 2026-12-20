import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m41, time
M=m41.M41(); N=m41.N41()
def tryit(name,x,margs,nt):
    t=time.time(); ok,r=M.verify(x,*margs); okn,good,o=N.test(x+nt)
    print(name,'M',ok,r[:4],'N',okn,good,o[:4],round(time.time()-t,1),flush=True)
x=m41.zbound(200,1165,0); x[4]=-76000; x[0]=0
tryit('a51 uL from 0',x,(6,3,666666,100,1000000),[2,3])
x=m41.zbound(200,1165,0); x[4]=-76000; x[9]=-500000
tryit('a51 gamma to -.5',x,(6,3,666666,100,1000000),[2,3])
x=m41.zbound(200,1000,0); x[4]=-76000
tryit('a51 k from 1.000',x,(6,3,666666,100,1000000),[2,3])
