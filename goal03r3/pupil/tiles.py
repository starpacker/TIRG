"""Batch-static quadrature, GPU jet with a CPU fallback and independent CPU reductions."""
from burden import *
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import shared_memory,get_context
from collections import deque
from hashlib import sha256
import atexit
ROOT=Path(tempfile.gettempdir())/'pupil_tube_1216'
tile=64
block=1<<14
seed=11950239898624842766390
shapes=[(tile,248),(tile,248),(tile,55,19),(tile,276,43),(tile,123)]
length=sum(int(np.prod(p)) for p in shapes)
def slot(s,i):
    v=np.ndarray((length,),dtype=complex,buffer=s.buf,offset=16*i*length)
    start=0
    out=[]
    for p in shapes:
        u=start+np.prod(p)
        out.append(v[start:u].reshape(p))
        start=u
    return out
def init(name):
    global shm,env
    shm=shared_memory.SharedMemory(name=name)
    atexit.register(shm.close)
    env=Pupil()
t,a0=grid().T
scale=t/np.maximum(a0,.01)
# Actual certified displacement t paired with a= t / scale (binary64 inputs).
def worker(i):
    start=time.perf_counter()
    x,g,*raw=slot(shm,i)
    co=coeffs(env,x,g,raw)
    mid=time.perf_counter()
    y=bound(co,scale,t)
    assert np.all(np.isfinite(y)) and np.min(y)>=0
    return y*(1+1e-6)+np.array([.0001,.0001,.001])[None,:,None],mid-start,time.perf_counter()-mid
class Stream:
    def __init__(self,cpu,gpu):
        if gpu:
            from accelerate.direct import Pupil as Device
        else:Device=Pupil
        self.env=Device()
        assert self.env.n==276
        self.nslot=cpu+2
        self.shm=shared_memory.SharedMemory(create=True,size=16*length*self.nslot)
        self.pool=ProcessPoolExecutor(cpu,mp_context=get_context('spawn'),initializer=init,initargs=(self.shm.name,))
    def close(self):
        self.pool.shutdown(wait=True)
        self.shm.close()
        self.shm.unlink()
    def run(self,rng,nt):
        q=deque()
        for k in range(nt):
            if len(q)==self.nslot:yield q.popleft().result()
            i=k%self.nslot
            x,g,*dest=slot(self.shm,i)
            x[:],g[:]=draw(rng,tile,True)
            for d,v in zip(dest,self.env.jet(x,g)):d[:]=v
            q.append(self.pool.submit(worker,i))
        while q:yield q.popleft().result()
    def trial(self):
        for r,nt in enumerate((8,48,48)):
            rng=np.random.default_rng(67343682+7*r)
            tic=time.perf_counter()
            out=list(self.run(rng,nt))
            print('pilot n,ms,coeff,bound',nt*tile,(time.perf_counter()-tic)*1e3/(nt*tile),*(np.mean([z[1:] for z in out],axis=0)*1e3/tile),flush=True)
            if r==0:
                rng=np.random.default_rng(67343682)
                base=Pupil()
                u=bound(coeffs(base,*draw(rng,tile,True)),scale,t)
                assert np.max(u-out[0][0])<0
                print('max relative CPU deviation',np.max(abs(out[0][0]-u*(1+1e-6)-np.array([.0001,.0001,.001])[None,:,None])/(.00001+u)),flush=True)
    def part(self,j):
        path=ROOT/('part_%03d.npz'%j)
        if path.exists():
            with np.load(path) as f:assert f['j']==j and f['top'].shape==(128,3,len(t))
            return
        h0=sha256()
        top=np.zeros((128,3,len(t)))
        idx=np.full(top.shape,-1,np.int32)
        buf=[]
        rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([seed,j])))
        tic=time.perf_counter()
        for k,(v,_,_) in enumerate(self.run(rng,block//tile)):
            h0.update(np.ascontiguousarray(v))
            buf.append(v)
            if len(buf)==16:
                w=np.concatenate([top,*buf])
                rows=np.arange((k+1-16)*tile,(k+1)*tile,dtype=np.int32)
                vi=np.concatenate((idx,np.broadcast_to(rows[:,None,None],w[128:].shape)))
                sel=np.argpartition(w,-128,axis=0)[-128:]
                top=np.take_along_axis(w,sel,axis=0)
                idx=np.take_along_axis(vi,sel,axis=0)
                buf=[]
        assert not buf and idx.min()>=0
        order=np.argsort(top,axis=0)
        temp=path.with_suffix('.tmp.npz')
        np.savez_compressed(temp,j=j,top=np.take_along_axis(top,order,axis=0),idx=np.take_along_axis(idx,order,axis=0),sha=h0.hexdigest())
        temp.replace(path)
        print(j,round(time.perf_counter()-tic,3),time.strftime('%H:%M:%S'),flush=True)
def merge(last):
    top=np.zeros((128,3,len(t)))
    idx=np.full(top.shape,-1,np.int64)
    digest=[]
    for j in range(last):
        with np.load(ROOT/('part_%03d.npz'%j)) as ar:
            assert ar['j']==j
            digest.append(str(ar['sha']))
            w=np.concatenate((top,ar['top']))
            z=np.concatenate((idx,ar['idx']+j*block))
            q=np.argsort(w,axis=0)[-128:]
            top,idx=[np.take_along_axis(v,q,axis=0) for v in (w,z)]
    np.savez_compressed(here/('tails_%d.npz'%last),top=top,idx=idx,sha=digest,t=t,scale=scale,ranks=ranks)
def main():
    mode=sys.argv[1]
    if mode=='merge':return merge(int(sys.argv[2]))
    m=Stream(int(sys.argv[2]),int(sys.argv[3]))
    try:
        if mode=='pilot':m.trial()
        if mode=='formal':
            ROOT.mkdir(exist_ok=True)
            for j in range(int(sys.argv[4])):
                m.part(j)
                if j in (255,511):merge(j+1)
    finally:m.close()
if __name__=='__main__':main()
