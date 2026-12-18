"""Accelerated quadrature using the frozen CUDA field projection, without noise inflation.
NVRTC is used for the same order of operations as the archived kernel.
"""
from nodes import *
import importlib.util
spec=importlib.util.spec_from_file_location('tirg_cuda',base/'research051/device.py')
mod=importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)
original=sys.modules.get('device')
sys.modules['device']=mod
import device_profile as legacy
from device_profile import cp
if original is not None:sys.modules['device']=original
def program():
    path=base/'goal03r3/visible/profile/profile.cu'
    text=path.read_text('utf-8-sig')
    assert text.count('double scale=j==61?1.1:1.0001;')==1
    src=text.replace('double scale=j==61?1.1:1.0001;','double scale=1.;')
    assert src.count('(u*q+m).sq()-(v*q+k).sq()')==1
    src=src.replace('(u*q+m).sq()-(v*q+k).sq()', '(u*q+m).sq()-(v*q+k).sq()-m.sq()+k.sq()')
    mod=cp.RawModule(code=src,options=('--std=c++17','--fmad=false','--prec-div=true','--prec-sqrt=true'))
    return {name:mod.get_function(name) for name in 'square gradient inflate gate pol price'.split()}

class Panel(legacy.Device):
    def __init__(self,size=4096):
        orig=legacy.program
        legacy.program=program
        try:super().__init__(size)
        finally:legacy.program=orig
        self.v=cp.asarray(V[None,:,None])
    def launch(self,name,n,*args):
        self.K[name](((int(n)+3)//4,self.groups),(128,),args)
    def upload(self,field,x):
        assert field.shape==(self.groups*32,123)
        x.set(np.ascontiguousarray(field.reshape(self.groups,32,123).transpose(0,2,1)))
    def flatten(self,m):return m.get().transpose(0,2,1).reshape(-1,m.shape[1])
    def __call__(self,field,probe):
        x,v,y,sq,sl,f,g,fx,fg,a,b,ay,by=self.mem
        scale,cost,den,poly=self.real
        k,tab,ptr,ll,trip=self.info
        self.upload(field,x)
        self.upload(probe,v)
        def moments(u,F,G,A,B):
            self.launch('square',415,u,k,tab,ptr,sq,sl,F,G)
            self.launch('gradient',62,u,k,ll,sq,sl,A,B)
        def both(s):
            moments(x,f,g,a,b)
            if s:self.launch('inflate',1,x,v,k,a,f,g,y,scale)
            moments(y,fx,fg,ay,by)
            self.launch('gate',1,x,y,k,a,b,ay,by,f,g,scale,cost)
        both(True)
        self.launch('pol',self.n,x,trip,self.n,poly)
        self.launch('price',17,x,poly,self.n,*self.const,den)
        c=cost.copy()
        x*=self.v
        y*=self.v
        both(False)
        c[:,6]=cost[:,5]
        return self.flatten(c)[:,[0,4,5,6]],self.flatten(den)[:,:16]
def check(n):
    rng=np.random.default_rng(85324071)
    panel=Panel(n)
    fn=prepare()
    try:
        for scale in [1,1.5,2.8]:
            x,z=ether.pair(rng,n)
            a,t=panel(scale*x,z)
            u=fn[2](scale*x[:64],z[:64,None])[:,0]
            w,_=ether.trials(x[:64]*scale)
            print('CUDA, C, NumPy max discrepancy',scale,abs(a[:64]-u).max(0),abs(t[:64]-w).max(),flush=True)
            assert abs(a[:64]-u).max()<1e-9 and abs(t[:64]-w).max()<1e-9
    finally:fn[0]()
    for i in range(2):
        tic=time.time()
        values=[]
        for j in range(24):
            x,z=ether.pair(rng,n)
            (lw,A,B,C),t=(lambda q:(q[0].T,q[1]))(panel(x,z))
            v=np.clip(t.mean(1),0,9)
            g=ether.gate(A,(B+C)/2,.0025,.1,.000065)
            values.append(np.stack((v*g,g*g,v*g+1.7*g*g),1)*(16*np.exp(lw)[:,None]))
        y=np.vstack(values)
        print('gate quadrature, n, microseconds, mean normalized, sd, max',n,(time.time()-tic)*1e6/len(y),y.mean(0)/.627,y.std(0),y.max(0),flush=True)
if __name__=='__main__':check(int(sys.argv[1]) if len(sys.argv)>1 else 4096)
