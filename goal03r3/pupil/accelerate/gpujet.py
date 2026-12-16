"""Optional single-process CUDA backend for pupil.Pupil.jet(x,dx).
All computations use double precision, preserving polynomial operation order.
"""
import os,sys,time
from pathlib import Path
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
import numpy as np
here=Path(__file__).resolve().parent
for p in (here.parent,here.parents[2]/'research051'):
    sys.path.insert(0,str(p))
import tilt
from device import cp

def make_program():
    source='\n'.join((here/f).read_text('utf-8-sig') for f in ('jets.cu','mom.cu'))
    opt=('--std=c++17','--fmad=false','--prec-div=true','--prec-sqrt=true')
    m=cp.RawModule(code=source,options=opt)
    return {f:m.get_function(f) for f in 'xs gx ys hy jj pairs orbit moments'.split()}

class Jet:
    def __init__(self,env):
        self.env=env
        self.K=make_program()
        self.alloc=cp.cuda.MemoryPool()
        f,s,a,tab,ll,pair,cuts,orbit=env.info
        tab=tab.reshape(-1,5)
        order=np.argsort(tab[:,2],kind='stable')
        rows=tab[order][:,[0,1,3,4]]
        ptr=np.r_[0,np.bincount(tab[:,2],minlength=925).cumsum()]
        use=rows[:,2]>=0
        assert len(ptr)==926 and len(rows)==7626 and len(np.unique(rows[use,2]))==123
        assert np.max(ll)<925 and np.min(ll)>=0
        assert np.array_equal(np.unique(tab[:,[2,3]],axis=0)[:,0],np.unique(tab[:,2]))
        assert np.max(pair)<=123 and np.min(pair)>=0 and len(orbit)==cuts[-1]
        assert np.max(orbit)<env.p and np.min(orbit)>=0 and len(cuts)==env.n+1
        assert a.dtype==np.float64
        self.input=np.zeros((248,2,32),complex)
        self.dest=np.empty((55*19+123+env.n*43,32),complex)
        with cp.cuda.using_allocator(self.alloc.malloc):
            self.info=[cp.asarray(np.ascontiguousarray(z,np.int32)) for z in
                (f,s,ll,pair,cuts,orbit,ptr,rows,np.flatnonzero(f==9))]
            self.a=cp.asarray(np.ascontiguousarray(a))
            self.data=cp.empty_like(self.input)
            self.out=cp.empty_like(self.dest)
            self.val=self.out[:55*19+123]
            self.pol=self.out[55*19+123:]
            lengths=[925*3,124*3,123*4,123*4,124*4,123*4,124*4,123*4,925*7,925*7,123*10,123*10,96]
            lengths.extend(env.p*k for k in [3,7,7,6])
            self.buf=[cp.zeros((k,32),dtype=cp.complex128) for k in lengths]
    def tile(self,x,v):
        n=len(x)
        self.input[:,0,:n]=x.T
        self.input[:,1,:n]=v.T
        self.data.set(self.input)
        vec,ak=self.data,self.a
        f,sh,ll,pair,cuts,ix,ptr,tab,sel=self.info
        sq,F,G,D,m,p,y,cx,ys,ds,H,cy,J,xx,yy,mm,ff=self.buf
        npair,nrow=self.env.p,self.env.n
        def launch(name,rows,*args):
            self.K[name](((rows+3)//4,),(128,),args)
        launch('xs',925,vec,tab,ptr,sq,F)
        launch('gx',124,vec,sq,F,ll,f,ak,G,D,m,p,y,cx)
        launch('ys',925,vec,y,tab,ptr,ys,ds)
        launch('hy',123,y,ys,ll,f,H,cy)
        launch('jj',96,vec,y,H,ys,ds,ll,sel,J)
        launch('pairs',npair,vec,y,m,F,ak,pair,np.int32(npair),xx,yy,mm,ff)
        launch('orbit',4*nrow,xx,yy,mm,ff,ix,cuts,np.int32(nrow),self.pol)
        launch('moments',1045,vec,y,p,D,F,G,H,J,cx,cy,f,sel,sh,self.val)
        self.out.get(out=self.dest)
        return self.dest[:,:n].T.copy()
    def jet(self,x,dx):
        assert x.shape==dx.shape and x.ndim==2 and x.shape[1]==248 and len(x)>0
        assert x.dtype==dx.dtype==np.complex128
        n=len(x)
        if n<=32:out=self.tile(x,dx)
        else:out=np.vstack([self.tile(x[i:i+32],dx[i:i+32]) for i in range(0,n,32)])
        return (out[:,:55*19].reshape(n,55,19),out[:,55*19+123:].reshape(n,self.env.n,43),
                out[:,55*19:55*19+123])

class Pupil(tilt.Pupil):
    def __init__(self,keep=210):
        super().__init__(keep)
        self.gpu=Jet(self)
    def jet(self,x,dx=None):
        return super().jet(x,dx) if dx is None else self.gpu.jet(x,dx)
def bench(count=2):
    start=time.perf_counter()
    env=Pupil()
    gpu=env.gpu
    print('ready',time.perf_counter()-start,'MiB',gpu.alloc.total_bytes()/2**20,flush=True)
    print('code',[(key,val.attributes['num_regs'],val.attributes['local_size_bytes']) for key,val in gpu.K.items()],flush=True)
    rng=np.random.default_rng(15746815)
    times=[]
    for j in range(count+1):
        x,v=tilt.draw(rng,32,'real' if j==0 else True)
        t=time.perf_counter()
        test=env.jet(x,v)
        t2=time.perf_counter()
        ref=tilt.Pupil.jet(env,x,v)
        t3=time.perf_counter()
        err=[np.max(np.abs(a-b)) for a,b in zip(test,ref)]
        print('step',j,'GPU CPU ms/node',(t2-t)*1e3/32,(t3-t2)*1e3/32,'max abs',err,'different',[np.count_nonzero(a!=b) for a,b in zip(test,ref)],flush=True)
        if max(err)>1e-10:
            for a,b in zip(test,ref):
                ix=np.unravel_index(np.abs(a-b).argmax(),a.shape)
                print('slot',ix,a[ix],b[ix],flush=True)
            raise ValueError('difference outside pilot scale')
        if j:times.append((t2-t,t3-t2))
    if times:print('median GPU CPU ms/node',np.median(times,axis=0)*1e3/32)
if __name__=='__main__':bench(*map(int,sys.argv[1:]))

