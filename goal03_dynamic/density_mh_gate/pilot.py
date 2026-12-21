"""Static C interface with a separate design-only demo. Independent auxiliary Gaussian centers, no physical paths."""
import ctypes as ct
from concurrent.futures import ThreadPoolExecutor
import sys,time
import numpy as np
from space import Q,data,gcc

W=np.array([.46,.07,.12,.09,.155,.005,.10])
GRID=np.array([.12,.14,.16,.17,.18,.19,.2,.21,.22,.23,.24,.25,.26,.27,.28,.29,.30,.32,.34,.36,.38,.40,.43,.46,.5,.55,.60,.65,.7,.8,.9,1,1.1,1.25,1.5,1.75,2,2.25,2.5,3,4,5,6,8,10,12,16,24,32,48,64,90])
class Gate:
    def __init__(self,threads=14):
        self.lib,self.close=gcc('price.c')
        pp=data()
        assert len(pp)==self.lib.plan_size()
        self.plan=ct.create_string_buffer(pp)
        self.threads=threads
        p=ct.c_void_p
        self.lib.eval_batch.argtypes=[p,ct.c_int,p,p,*([ct.c_double]*4),p,ct.c_int,p,p]
        self.lib.eval_batch.restype=ct.c_int
        self.lib.thin.argtypes=[p,ct.c_int,p,p,p]
        self.lib.thin.restype=None
    def cut(self,x,marks):
        assert x.shape==(len(x),123) and marks.shape==(len(x),)
        x=np.ascontiguousarray(x,dtype='d')
        marks=np.ascontiguousarray(marks,dtype='d')
        out=np.full(len(x),np.nan)
        def job(seg):
            i=int(seg[0])
            self.lib.thin(ct.addressof(self.plan),len(seg),x[i:].ctypes.data,marks[i:].ctypes.data,out[i:].ctypes.data)
        with ThreadPoolExecutor(self.threads) as pool:
            list(pool.map(job,np.array_split(np.arange(len(x)),min(len(x),self.threads))))
        assert np.isfinite(out).all()
        return out
    def run(self,x,kappa=5.,cr=10.,sw=.25,rho=24.,grid=GRID,weights=W,high=False):
        assert x.shape==(len(x),123) and len(x)>0
        x=np.ascontiguousarray(x,dtype='d')
        weights=np.ascontiguousarray(weights,dtype='d')
        grid=np.ascontiguousarray(grid,dtype='d')
        assert weights.shape==(7,) and len(grid.shape)==1 and np.all(np.diff(grid)>0)
        d=np.zeros((len(x),12))
        ix=np.full((len(x),2),-1,np.int32)
        def job(seg):
            j=int(seg[0])
            assert self.lib.eval_batch(ct.addressof(self.plan),len(seg),x[j:].ctypes.data,weights.ctypes.data,
                   kappa,cr,sw,rho,grid.ctypes.data,(-1 if high else 1)*len(grid),d[j:].ctypes.data,ix[j:].ctypes.data)
        with ThreadPoolExecutor(self.threads) as pool:
            list(pool.map(job,np.array_split(np.arange(len(x)),min(len(x),self.threads))))
        assert np.isfinite(d).all() and (ix<len(grid)).all() and (ix>=-1).all()
        return d,ix

def demo(size=4096,threads=14):
    x=np.random.default_rng(92840126768947).standard_normal((size,123))/np.sqrt(Q+.6)
    g=Gate(threads)
    print('count',size,threads,flush=True)
    try:
        for k in [5,0,2]:
            t=time.perf_counter()
            d,ix=g.run(x,k)
            v=np.where((ix<0).any(1),100.,GRID[ix.max(1)])
            w=d[:,0]
            print(k,round(time.perf_counter()-t,3),np.quantile(v,[.5,.9,.99,.999,1.]),flush=True)
            print('guards',d.min(0),'tail',d[np.argsort(v)[-4:],:6])
            for tau in (.17,.2,.25,.3):
                y=w*np.maximum(0.,v-tau)**2
                price=tau*.000532472+.001885874*np.sqrt(y.sum()/w.sum())+.0000129238
                base=np.sqrt(price+.000170488*(1+1/k)) if k else np.sqrt(price)+np.sqrt(.000170488)
                print(tau,price,(base+.002383359)**2,np.quantile(y,[.99,.999,1.]),flush=True)
    finally:g.close()
if __name__=='__main__':
    assert __debug__
    demo(*map(int,sys.argv[1:]))
