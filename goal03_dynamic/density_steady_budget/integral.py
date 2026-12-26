from pathlib import Path
import sys,time,hashlib,json,zlib,os
import numpy as np
from concurrent.futures import ThreadPoolExecutor
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here.parent/('density_'+k)) for k in ['replica','steady_shift']]
from core import table,ct,gcc,q,angles
import shift
TAG=237573969524441380132601847349101631645
CONFIG=np.asarray([[240,40,.03125,.0234375],[240,40,.03125,0.],[200,24,.03125,.0390625],
                   [300,48,.03125,.03125],[260,32,.015625,.03125]],dtype='<f8')
class Engine:
    def __init__(self):
        self.tab=table()
        self.s=shift.table()
        self.d,self.clean=gcc(here/'point.c')
        v=ct.c_void_p;i=ct.c_int
        for name in ['bounded','shifted']:
            f=getattr(self.d,name)
            f.argtypes=[v,v,i,v]+([i,v]if name=='bounded'else [])+[v]
            f.restype=None
    def run(self,z):
        assert z.dtype==np.float64 and z.flags.c_contiguous and z.shape==(len(z),123)
        out=np.empty((len(z),len(CONFIG),3))
        self.d.bounded(self.tab,self.s,len(z),z.ctypes.data,len(CONFIG),CONFIG.ctypes.data,out.ctypes.data)
        assert np.all(np.isfinite(out))and out.min()>=-64.and np.all(out<=CONFIG[None,:,0,None]*CONFIG[None,:,1,None])
        return out
    def one(self,pair):
        t,b=pair
        z=np.random.default_rng([TAG,t,b]).standard_normal((8192,123))/np.sqrt(q)
        if t==0:
            cam=list(angles())[0][0]
            z[:,cam]=np.repeat(z[::64,cam],64,axis=0)
            out=np.empty(128)
            self.d.shifted(self.tab,self.s,128,z.ctypes.data,out.ctypes.data)
            assert np.all(np.isfinite(out))and out.min()>=0. and out.max()<=42
            return np.floor(out*2**24).astype('<u4').tobytes()
        assert t==1
        v=self.run(z)
        C=CONFIG[:,0]*CONFIG[:,1]
        scale=(.96/C)[None,:,None]
        # -log(1-t v), upper in units 2^-42.
        h=-np.log1p(-v*scale)
        assert np.all(np.isfinite(h))and h.max()<4 and h.min()>-1
        g=np.ceil((h+1e-13)*2**42).astype('<i8')
        lo=np.floor(v*2**17).astype('<i8')
        stats=np.stack([g.sum(axis=0),lo.sum(axis=0),lo.max(axis=0),lo.min(axis=0),
                         (v>=C[None,:,None]).sum(axis=0)],axis=0)
        return stats.astype('<i8').tobytes()
def diagnostic():
    d=Engine()
    t=time.time()
    def test(k):
        z=np.random.default_rng([1916765,k]).normal(size=(4096,123))/np.sqrt(q)
        return d.run(z)
    with ThreadPoolExecutor(14)as exe:arr=np.vstack(list(exe.map(test,range(32))))
    print(time.time()-t)
    print('mean',arr.mean(0),'sd',arr.std(0),'max',arr.max(0),'min',arr.min(0))
    d.clean()
if __name__=='__main__':diagnostic()
