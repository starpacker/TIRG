"""Pilot timing using only the original deterministic development seed."""
import gpujet as g
import time
import numpy as np
class Timed:
    def __init__(self,fn):
        self.fn=fn
        self.a=g.cp.cuda.Event()
        self.b=g.cp.cuda.Event()
    def __call__(self,*a,**k):
        self.a.record()
        self.fn(*a,**k)
        self.b.record()
    def timing(self):
        return g.cp.cuda.get_elapsed_time(self.a,self.b)
def copies(dev,m=9):
    inp=np.ascontiguousarray(dev.input)
    dst=np.empty_like(dev.dest)
    pinned=g.cp.cuda.alloc_pinned_memory(dst.nbytes)
    pin=np.frombuffer(pinned,dtype=complex,count=dst.size).reshape(dst.shape)
    keep=np.empty_like(dst.T,order='C')
    def tr():
        g.cp.cuda.Stream.null.synchronize()
        return time.perf_counter()
    vals=[]
    for _ in range(m):
        ts=[tr()]
        dev.data.set(inp)
        ts.append(tr())
        dev.out.get(out=dst)
        ts.append(tr())
        dev.out.get(out=pin)
        ts.append(tr())
        x=dst.T.copy()
        ts.append(tr())
        np.copyto(keep,dst.T)
        ts.append(tr())
        cpugpu=g.cp.ascontiguousarray(dev.out.T)
        ts.append(tr())
        cpugpu.get(out=keep)
        ts.append(tr())
        vals.append(np.diff(ts)*1e3)
        time.sleep(.05)
    print('copy costs: input, output, output_pinned, transpose, preallocated_transpose, gpu_transpose, transposed_D2H')
    print('median',np.round(np.median(vals,axis=0),3))
    print('avg',np.round(np.mean(vals[1:],axis=0),3))
def check(m=5):
    env=g.Pupil()
    dev=env.gpu
    for key,fn in dev.K.items():
        dev.K[key]=Timed(fn)
    rng=np.random.default_rng(15746815)
    copies(dev)
    group=[]
    for k in range(m+1):
        x,v=g.tilt.draw(rng,32,True)
        tic=time.perf_counter()
        dev.jet(x,v)
        stop=time.perf_counter()
        times=[(stop-tic)*1e3]+[d.timing() for d in dev.K.values()]
        group.append(times)
        time.sleep(.08)
    print('ms/tile total and kernels')
    print(['total',*dev.K])
    print('first',np.round(group[0],4))
    print('median',np.round(np.median(group[1:],axis=0),4))
    print('mean',np.round(np.mean(group[1:],axis=0),4))
if __name__=='__main__':check()

