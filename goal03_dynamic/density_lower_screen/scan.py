"""Count all nonzero drift/contact placements, and a squared path diagnostic (not a bound)."""
from pathlib import Path
import ctypes as ct,json,subprocess,os,tempfile,sys
from contextlib import contextmanager
from itertools import combinations
from collections import Counter
from math import prod
import numpy as np
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'density_next'))
import modes4 as z
modes=tuple(sorted(z.modes))
ranks=np.array([(j-1)*2974+(k-10)*9000 for j in range(4)for k in range(38)])
arr=np.asarray(modes,np.int32)
def output(name,d):
    p=home/(name+'.json')
    if '--store'in sys.argv:
        with p.open('x',encoding='ascii')as f:json.dump(d,f,indent=1);f.write('\n')
    else:assert json.loads(p.read_bytes())==d
@contextmanager
def library():
    with tempfile.TemporaryDirectory(prefix='tirg-low-')as work:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
        lib=Path(work)/('count.dll'if os.name=='nt'else'count.so')
        subprocess.run(cc+['-O3','-shared','-fPIC',str(home/'count.c'),'-o',str(lib)],cwd=work,check=True)
        api=ct.CDLL(str(lib))
        api.setup.argtypes=[ct.c_void_p]
        api.measure.argtypes=[ct.c_int,ct.c_void_p,ct.c_void_p]
        nt=api.setup(arr.ctypes.data)
        assert nt>0,nt
        print(nt,'unordered drift vertices',flush=True)
        try:yield api.measure
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
def visit(f,n,G,second):
    assert sum(map(len,G))<=3 and len(G)==n+1
    x=np.zeros((n+1,5),np.uint8)
    for i,t in enumerate(G):
        x[i,0]=int(i in (0,second,n))
        x[i,1]=len(t)
        x[i,2:2+len(t)]=[modes.index(h)for h in t]
    b=np.zeros(152**2 if n==2 else 1,dtype=[('count','<u8',7),('f','<f8',7)])
    rc=f(n,x.ctypes.data,b.ctypes.data)
    assert rc==0,rc
    return b
def total(n):
    # Group placement patterns that receive their first active roots simultaneously.
    a=Counter();v=Counter()
    part=z.partitions(n)
    with library()as f:
        for j in range(1,n):
            off=0
            for g,raw in part.items():
                if not g[0]:continue
                b=visit(f,n,g,j)
                w=b['count'].sum(axis=0)
                a.update({(j,t):int(x)*len(raw)for t,x in enumerate(w)if x})
                off+=len(raw)
            print('done contacts',n-2,j,off,flush=True)
    d={str(j):[a[j,t]for t in range(7)]for j in range(1,n)}
    d['all']=[sum(a[j,t]for j in range(1,n))for t in range(7)]
    print(d)
    output('count'+str(n-2),d)
if __name__=='__main__':total(int(sys.argv[1]))
