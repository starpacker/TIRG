"""Optional double-precision CUDA implementation of the joint cost."""
from ether import *
import time
sys.path.insert(0,str(root.parents[2]/'research051'))
from device import cp

def program():
    opt=('--std=c++17','--fmad=false','--prec-div=true','--prec-sqrt=true')
    mod=cp.RawModule(code=(root/'profile.cu').read_text('utf-8-sig'),options=opt)
    return {name:mod.get_function(name) for name in 'square gradient inflate gate pol price'.split()}

class Device:
    def __init__(self,size=512):
        self.K=program()
        self.groups=size//32
        assert self.groups*32==size
        def code(w):return (w+6)@np.array([169,13,1])
        i,j=np.triu_indices(123)
        pairs=code(wave[i]+wave[j])
        pos=np.argsort(pairs,kind='stable')
        ids,m=np.unique(pairs,return_inverse=True)
        assert len(ids)==829 and (ids+ids[::-1]==2196).all()
        c=code(wave)
        f=np.searchsorted(c,pairs)
        f=np.where(c[np.minimum(f,122)]==pairs,f,-1)
        tab=np.column_stack((i,j,f,K[i]+K[j]-K[f]))[pos]
        assert np.array_equal(np.unique(f[(m<=414)&(f>=0)]),np.arange(62))
        ptr=np.r_[0,np.bincount(m).cumsum()]
        diff=code(wave[:62,None]-wave)
        ll=np.searchsorted(ids,diff)
        assert np.array_equal(ids[ll],diff)
        double=np.full(2197,-1)
        double[code(2*wave[K==45])]=np.flatnonzero(K==45)
        links=np.vstack((ll,double[diff]))
        i,j,k,C,L,z,D,Q=tables()
        self.n=np.int32(len(i))
        trip=np.column_stack((i,j,k,i))
        self.info=[cp.asarray(np.ascontiguousarray(u,np.int32)) for u in (K,tab,ptr,links,trip)]
        self.const=[cp.asarray(np.ascontiguousarray(u,float)) for u in (C.T,D.T,Q,L,z)]
        self.mem=[cp.empty((self.groups,w,32),complex) for w in (123,123,123,829,829,62,62,62,62,62,62,62,62)]
        self.real=[cp.empty((self.groups,w,32),float) for w in (3,8,17,len(i))]

    def __call__(self,field,probe):
        assert field.shape==probe.shape==(self.groups*32,123)
        def launch(name,n,*args):
            self.K[name](((int(n)+3)//4,self.groups),(128,),args)
        x,v,y,sq,sl,f,g,fx,fg,a,b,ay,by=self.mem
        scale,cost,den,poly=self.real
        k,tab,ptr,ll,trip=self.info
        for a0,b0 in ((field,x),(probe,v)):
            b0.set(np.ascontiguousarray(a0.reshape(self.groups,32,123).transpose(0,2,1)))
        launch('square',415,x,k,tab,ptr,sq,sl,f,g)
        launch('gradient',62,x,k,ll,sq,sl,a,b)
        launch('inflate',1,x,v,k,a,f,g,y,scale)
        launch('square',415,y,k,tab,ptr,sq,sl,fx,fg)
        launch('gradient',62,y,k,ll,sq,sl,ay,by)
        launch('gate',1,x,y,k,a,b,ay,by,f,g,scale,cost)
        launch('pol',self.n,x,trip,self.n,poly)
        launch('price',17,x,poly,self.n,*self.const,den)
        def flatten(m):return m.get().transpose(0,2,1).reshape(-1,m.shape[1])
        d=flatten(den)
        return flatten(cost)[:,:6],(d[:,:16],d[:,16])

def check(n=512):
    env=Device(n)
    rng=np.random.default_rng(81736371)
    for sc in (1.,1.5,3.):
        x,y=pair(rng,n)
        x*=sc
        a,(d,f)=env(x,y)
        b=checkdirect(x,y)
        p,t=trials(x)
        print('maximum discrepancies gate data, trial, projected',sc,abs(a-b).max(0),abs(d-p).max(),abs(f-t).max(),flush=True)
        for u,v in ((a,b),(p,d),(t,f)):np.testing.assert_allclose(u,v,atol=1e-9,rtol=1e-10)
    for _ in range(2):
        r=[]
        for j in range(50):
            t=time.perf_counter()
            x,y=pair(rng,n)
            w=time.perf_counter()
            env(x,y)
            r.append([w-t,time.perf_counter()-w])
        print('micros, rng and GPU',1e6*np.mean(r,0)/n,flush=True)
if __name__=='__main__':check(*map(int,sys.argv[1:]))
