"""Two-direction correction to the all-high-frequency shifted inverse."""
import json,sys,ctypes as ct,os,subprocess,tempfile
from pathlib import Path
import numpy as np
from fractions import Fraction as F
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_outer'))
import signed as s
read=s.read
X=10**18
T=10**13
Q=2**40
alpha=F(read('density_adjoint4/bound')['alpha'])
def trial():
    A=read('density_union/answer')
    V=read('density_spectrum/answer')
    return np.asarray([read('density_adjoint4/answer'),[i+j+k for i,j,k in zip(A,*V)]],dtype=np.int64).T
def penalty(i):
    n,j=divmod(i,1024)
    lam=n*1487+j*4500
    assert lam>72000
    return 1+F(lam-72000,lam)/alpha
def run(space):
    assert json.loads((space/'head.json').read_bytes())==s.meta
    with tempfile.TemporaryDirectory(prefix='tirg-boost-')as tmp:
        path=Path(tmp)
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.getenv('CC','cc')]
        lib=path/('proj.dll'if os.name=='nt'else'proj.so')
        subprocess.run(cc+['-fPIC','-O3','-shared',str(here/'project.c'),'-o',str(lib)],cwd=path,check=True)
        api=ct.CDLL(str(lib))
        try:
            v=np.ascontiguousarray(trial()//(X//T));q=np.array(s.q,dtype=np.int64)
            tau=np.zeros(131072,dtype=np.int64)
            for i in range(1,64):
                for j in range(9*i+1):
                    if i*1487+j*4500>72000:tau[i*1024+j]=(1<<24)//penalty(i*1024+j)
            p=ct.c_void_p;k=ct.c_int
            api.start.argtypes=[p,p,p]
            api.push.argtypes=[p,k]
            api.finish.argtypes=[p,p]
            api.finish.restype=ct.c_uint64
            assert api.start(q.ctypes.data,v.ctypes.data,tau.ctypes.data)==0
            size=norm=0
            for j in range(128):
                buf=(space/f'p{j}').read_bytes()
                code=api.push(buf,len(buf)//32);assert code==0,code
                z=np.frombuffer(buf,'<i8')[3::4]
                size+=len(z)
                lo=z%(1<<22);hi=z//(1<<22)
                assert len(lo)<(1<<19)and np.max(np.abs(hi))<1<<22
                norm+=int(lo@lo)+(int(lo@hi)<<23)+(int(hi@hi)<<44)
            assert size==s.meta['entries'] and norm==s.meta['norm2']
            w=ct.create_string_buffer(7959*32)
            m=ct.create_string_buffer(131072*48)
            n=api.finish(w,m)
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
    def extract(v):
        return [int.from_bytes(v[i:i+16],'little',signed=True)for i in range(0,len(v),16)]
    ws=extract(w.raw)
    entries={}
    raw=m.raw
    for i in range(131072):
        y=raw[48*i:48*i+48]
        if any(y):entries[i]=extract(y)
    return dict(slots=int(n),vectors=[ws[::2],ws[1::2]],bins=[[i,*v]for i,v in entries.items()])
def float_test(space,table,fit):
    w=np.asarray(table['vectors'],dtype=object).T
    c=np.asarray(w/(T*Q),dtype=float)
    X0=trial()/X
    N=np.array([sum(float(penalty(a[0]))*a[1+i]for a in table['bins'])/T**2 for i in range(3)])
    N=N[[0,1,1,2]].reshape(2,2)
    ys=s.propose(space,[[a*(s.P//T)for a in x]for x in table['vectors']])if fit else read('density_adjoint_boost/proposal')
    z=np.array(ys).T/X
    B=N+c.T@z
    A=c.T@X0
    trial_mat=np.linalg.solve(B,A)
    print('penalty',N,'\\nmixed',A,'\\ntrial',trial_mat,'\\ncredit',A.T@trial_mat,flush=True)
    return ys,[[round(float(v)*10**12)for v in row]for row in trial_mat]
if __name__=='__main__':
    space=Path(sys.argv[1])
    data=run(space)
    if '--store'in sys.argv:
        ys,step=float_test(space,data,True)
        for name,item in [('columns',data),('proposal',ys),('weights',step)]:
            with (here/f'{name}.json').open('x',encoding='ascii')as f:json.dump(item,f,separators=(',',':'));f.write('\n')
    else:assert data==read('density_adjoint_boost/columns')
