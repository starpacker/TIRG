"""Six-vertex Gaussian upper. One perfect matching per multigraph."""
from pairing import *
from math import prod,isqrt
import ctypes as ct,struct
def solve(c,s,a):
    data=json.loads((here/(tag(c,s)+'.json')).read_bytes())
    basis=[0]*343
    den=10**9
    a.run.argtypes=[ct.c_void_p]*2
    a.run.restype=ct.c_uint64
    for i,j,k,v in data:
        z=-((-v*fac(i)*fac(j)*den)//10**32)
        assert 0<z<=10**10
        basis[49*i+7*j+k]=z
        basis[49*j+7*i+k]=z
    buf=ct.create_string_buffer(19*16)
    n=a.run(struct.pack('<343Q',*basis),buf)
    assert n==22393101,n
    vals=[F(int.from_bytes(buf.raw[16*i:16*i+16],'little')*64,den**3)for i in range(19)]
    gamma12=sum(vals)
    g6=F()
    for i in range(7):
        for j in range(7):
            for k in range(7):
                if max(i+j,i+k,j+k)>6:continue
                u,v,w=i+j,i+k,j+k
                # C(w,w,0)=norm(w)^4, ceil the square root after grid
                p=F(basis[49*u+7*v+i],den)*M.ur(F(basis[49*w+7*w],den))
                g6+=p*8/(fac(i)*fac(j)*fac(k))
    e=F('.4251917227372341')
    price=g6+e*M.ur(gamma12)
    return dict(vertices=n,by_edges=[M.out(v)for v in vals],gamma6=M.out(g6),gamma12=M.out(gamma12),mu6=M.out(price))
from contextlib import contextmanager
import os,tempfile,subprocess
@contextmanager
def native(source='graph.c'):
    with tempfile.TemporaryDirectory(prefix='tirg-graph6-')as td:
        z=Path(td).parent/'tirg22zig/ziglang/zig.exe'
        cc=[str(z),'cc']if z.exists()else[os.getenv('CC','cc')]
        so=Path(td)/('p.dll' if os.name=='nt'else'p.so')
        subprocess.run(cc+['-fPIC','-O3','-shared',str(here/source),'-o',str(so)],cwd=td,check=True)
        api=ct.CDLL(str(so))
        try:yield api
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
def allcost(cams):
    tables={}
    with native()as a:
        for c in cams:
            for s in (1,-1):
                d=solve(c,s,a)
                print(c,s,{k:z for k,z in d.items()if k!='by_edges'},flush=True)
                tables[tag(c,s)]=d
    return tables
if __name__=='__main__':
    c=sys.argv[1]
    data=allcost(c)
    p=here/'checked.json'
    if p.is_file():
        old=json.loads(p.read_bytes())
        assert all(old[k]==v for k,v in data.items())
    elif '--save'in sys.argv:
        assert c=='AB'
        with p.open('x')as f:json.dump(data,f,indent=1);f.write('\n')
