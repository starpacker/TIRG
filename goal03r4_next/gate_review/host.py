"""CPU-only cross-replay of a fixed GPU block. No CUDA device, trajectory or flag."""
from pathlib import Path
import ast,hashlib,json,re,sys,os,ctypes as ct,tempfile,subprocess
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np
here=Path(__file__).resolve().parent
src=here.parent/'gauge'
root=here.parents[1]
profile=root/'goal03r3/visible/profile'
sys.path.insert(0,str(src))
import fullgate as gate
from nodes import K,V,wave,ether,prepare
def classbody(f,c,m):
    body=ast.parse(f.read_text('utf-8-sig')).body
    cls=next(k for k in body if isinstance(k,ast.ClassDef) and k.name==c)
    fn=next(k for k in cls.body if isinstance(k,ast.FunctionDef) and k.name==m)
    return ast.unparse(fn)
def source():
    dev=(src/'device.py').read_text('utf-8-sig')
    prog=next(k for k in ast.parse(dev).body if isinstance(k,ast.FunctionDef) and k.name=='program')
    text=(profile/'profile.cu').read_text('utf-8-sig')
    patched=text
    for k in prog.body:
        if isinstance(k,ast.Assign) and isinstance(k.value,ast.Call) and k.targets[0].id=='src':
            frm,to=map(ast.literal_eval,k.value.args)
            assert patched.count(frm)==1
            patched=patched.replace(frm,to)
    a='(u*q+l).sq()-(v*q+h).sq()'
    b='(u*q+m).sq()-(v*q+k).sq()-m.sq()+k.sq()'
    assert patched.count(a)==1 and patched.count(b)==1 and patched.count('double scale=1.;')==1
    assert len(patched.splitlines())==len(text.splitlines())
    lines=[j for j,(u,v) in enumerate(zip(text.splitlines(),patched.splitlines()),1) if u!=v]
    assert lines==[72,92]
    print('changed CUDA input lines and patched input SHA256',lines,hashlib.sha256(patched.encode()).hexdigest())
    return patched
def build(text,tmp):
    # Invoke each original kernel at every in-range (warp, lane, slice).
    h=r'''
struct int4 {int x,y,z,w;};
inline int min(int a,int b){return a<b?a:b;}
inline double sqrt(double u){return __builtin_sqrt(u);}
inline double fmax(double a,double b){return a<b?b:a;}
#define DEV inline
#define KERN inline
#define BEGIN(N) if(i>=N)return
'''
    p=h+text[text.index('struct alignas'):]
    names=[]
    for m in re.finditer(r'KERN void (\w+)\(([^)]*)\)',text):
        name,args=m.groups()
        names.append(name)
        decl='KERN void '+name+'('
        p=p.replace(decl,decl+'int i,int t,int p,')
        ref=[]
        for j,a in enumerate(args.split(',')):
            t=re.match(r'(.+?)\w+$',a.strip()).group(1).strip()
            ref.append(f'({t})arg[{j}]' if t!='int' else f'*(int*)arg[{j}]')
        p+='''\nextern "C" __attribute__((visibility("default"))) void host_'''+name+'''(int width,int groups,void **arg) {
            for(int p=0;p<groups;++p)
            for(int i=0;i<width;++i)
            for(int t=0;t<32;++t) '''+name+'(i,t,p,'+','.join(ref)+');\n}\n'
    assert len(names)==6
    cc=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    command=[str(cc),'cc','-nostdlib++'] if cc.exists() else [os.environ.get('CXX','c++')]
    cpp=tmp/'panel.cpp';cpp.write_text(p,encoding='utf-8')
    dll=tmp/('panel.dll' if os.name=='nt' else 'panel.so')
    subprocess.run([*command,'-O3','-std=c++17','-fno-fast-math','-ffp-contract=off','-fPIC',
        '-fno-exceptions','-fno-rtti','-shared',str(cpp),'-o',str(dll)],check=True)
    return ct.CDLL(str(dll))
class Host:
    # Only table/allocation initialisation and the order of kernels come from Python.
    # No import of either CUDA module. Keep all memory on host.
    def upload(self,a,x):
        assert a.shape==(32*self.groups,123)
        x[:]=a.reshape(self.groups,32,123).transpose(0,2,1)
    def flatten(self,c):return c.transpose(0,2,1).reshape(-1,c.shape[1])
    def launch(self,name,width,*args):
        data=[np.asarray(a) for a in args]
        assert all(x.flags.c_contiguous for x in data)
        fun=getattr(self.lib,'host_'+name)
        fun.restype=None
        fun(ct.c_int(width),ct.c_int(self.groups),(ct.c_void_p*len(data))(*(a.ctypes.data for a in data)))
def panel(n,lib):
    a=classbody(profile/'device_profile.py','Device','__init__')
    b=classbody(src/'device.py','Panel','__call__')
    ns=dict(cp=np,np=np,wave=wave,K=K,tables=ether.tables,program=lambda:None)
    exec(a+'\n'+b,ns)
    Host.__init__=ns['__init__']
    Host.__call__=ns['__call__']
    p=Host(n);p.lib=lib;p.v=V[None,:,None]
    return p
def verify(lib):
    fn=prepare()
    try:
        cpu=panel(64,lib)
        rng=np.random.default_rng(85324071)
        for h in (1.,1.5,2.8):
            x,z=ether.pair(rng,64)
            a,t=cpu(h*x,z)
            alt=fn[2](h*x,z[:,None])[:,0]
            w,_=ether.trials(h*x)
            print('host, C, NumPy max discrepancies',h,np.abs(a-alt).max(),np.abs(t-w).max())
            assert np.abs(a-alt).max()<1e-9 and np.abs(t-w).max()<1e-9
    finally:fn[0]()
def replay(lib,j):
    row=gate.block(j,panel(4096,lib))
    print('host block',row,flush=True)
    if (src/'fullgate.jsonl').exists():
        ref=json.loads((src/'fullgate.jsonl').read_text().splitlines()[j])
    elif j==0:
        # Fixed block SHA from the completed first shard while remaining blocks run.
        ref=dict(j=0,total=-2788115642145,over=0,sha256='f159fc1eea5e7eee2c2a738bceb3a30ddf7348c21b8c4aeff9b33a0fc1849d43')
    else:raise FileNotFoundError(src/'fullgate.jsonl')
    assert all(row[k]==ref[k] for k in ('j','total','sha256','over'))
    print('identical integer total and SHA-256')
if __name__=='__main__':
    assert __debug__
    with tempfile.TemporaryDirectory(prefix='tirg_cpu_emu_',ignore_cleanup_errors=True) as path:
        lib=build(source(),Path(path))
        try:
            verify(lib)
            for n in sys.argv[1:]:replay(lib,int(n))
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(lib._handle)
