from pathlib import Path
import numpy as np
import time,sys
from concurrent.futures import ThreadPoolExecutor
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here.parent/('density_'+k))for k in ['replica','steady_shift']]
from core import table,q,ct,gcc
from quad import quadrature
import shift
class Ex:
    def __init__(self,src='narrow.c'):
        self.tab=table(0)
        self.shift=shift.table()
        self.quad=quadrature()
        self.d,self.clean=gcc(here/src)
        self.d.cost.restype=None
        self.d.cost.argtypes=[ct.c_void_p]*3+[ct.c_int,ct.c_void_p]*2+[ct.c_void_p]
    def run(self,x,f):
        x=np.ascontiguousarray(x,'<f8')
        f=np.ascontiguousarray(f,'<f8')
        a=np.empty((len(x),len(f),3))
        assert x.shape==(len(x),123)and f.shape==(len(f),getattr(self,'width',4))
        self.d.cost(self.tab,self.shift,self.quad,len(x),x.ctypes.data,len(f),f.ctypes.data,a.ctypes.data)
        return a
def scan(k,rows=1024):
    z=np.random.default_rng([11222831,k]).normal(size=(rows,123))/np.sqrt(q)
    z[:,0]=0.
    return z
def pilot(d,n,L=160,C=16,tau=.03125):
    steps=[0,.125,.25,.5,.75,1,1.25,1.5,2,2.5,3,3.5,4,5,6,8]
    f=[[L,np.log(C)-1e-12,tau,r]for r in steps]
    from math import erfc,sqrt
    t=time.time()
    with ThreadPoolExecutor(14)as exe:
        u=np.vstack(list(exe.map(lambda i:d.run(scan(i),f),range(n))))
    print('time',time.time()-t,len(u),flush=True)
    for i in range(3):
        loc=u[:,0,i].argmax()
        print('peak',loc//1024,loc%1024,flush=True)
        print('arm',i,'L',L,'C',C,tau,flush=True)
        bill=0
        for j,x in enumerate(steps):
            a=u[:,j,i]
            if j:bill+=.5*erfc((5.+steps[j-1])/sqrt(2))*a.max()
            print(x,*(f'{t:.4g}'for t in [a.mean(),a.max(),np.quantile(a,.999),bill]),flush=True)
if __name__=='__main__':
    d=Ex()
    try:pilot(d,int(sys.argv[1]),*map(float,sys.argv[2:]))
    finally:d.clean()
