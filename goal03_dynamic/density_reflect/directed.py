"""Oriented full rank pilot. No contact terms, no numerical error budget."""
import numpy as np,sys,ctypes as ct,os,subprocess,json,tempfile
from pathlib import Path
from hashlib import sha256
from math import sqrt
from contextlib import contextmanager
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_lag_sum'))
from joint import f,sym,q,idx
@contextmanager
def library():
    with tempfile.TemporaryDirectory(prefix='tirg-directed-')as wd:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
        dest=Path(wd)/('p.dll'if os.name=='nt'else'p.so')
        subprocess.run(cc+['-O3','-shared','-fPIC',str(here/'directed.c'),'-o',str(dest)],cwd=wd,check=True)
        a=ct.CDLL(str(dest))
        p=ct.c_void_p;j=ct.c_int
        a.init.argtypes=[p,p,p]
        a.collect.argtypes=[p,j,j,j]
        a.stats5.argtypes=[j,p,j]
        a.cleanup5.restype=None
        codes=(f.ix.astype('i4')@np.array([1,64,4096],'i4')).astype('i4')
        qs=(q//2).astype('i4')
        assert not a.init(*[v.ctypes.data for v in (codes,qs,sym)])
        try:yield a
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(a._handle)
def pilot(work,m,a,raw=False):
    box=here.parent/'density_insert'
    goal=json.loads((box/'energy.json').read_bytes())['averaged'][m]
    assert not a.begin()
    for i in f.root:
        label=f.abc[i]
        chain='actual'if m<=5 else 'small'
        path=work/(label+chain)
        if chain=='actual':
            ref=json.loads((box/f'actual_{label}.json').read_bytes())
            assert sha256(path.read_bytes()).hexdigest()==ref['sha256']
        v=np.memmap(path,dtype='u8,f8',mode='r')
        n=a.collect(v.ctypes.data,len(v),m,idx[i])
        assert n>0,n
    out=np.zeros(20)
    u=a.stats5(m,out.ctypes.data,not raw)
    assert u>0,u
    a.cleanup5()
    assert abs(out[0]-out[1])<1e-9
    if m<=5:assert abs(sqrt(out[0])-goal)<1e-9
    neg={str(i):sqrt(out[10+i])for i in range(max(1,m-3),m+1)}
    neg[str(m+1)]=sqrt(out[4])+sqrt(out[6])
    neg[str(m+2)]=sqrt(out[2])
    neg[str(m+3)]=sqrt(out[3])
    t=dict(complete=n,aggregates=u,original=sqrt(out[0]),projection=sqrt(out[5]),
        constant=out[10],linear=sqrt(out[4]),pair=sqrt(out[6]),negative=neg)
    print(m,t,flush=True)
    return t
def run(work,ms):
    with library()as a:return {str(m):pilot(work,m,a,'--raw'in sys.argv)for m in ms}
if __name__=='__main__':
    ms=tuple(int(x)for x in sys.argv[2:]if x.isdigit())or (3,4,5)
    data=run(Path(sys.argv[1]),ms)
    path=here/('directed'+'-'.join(map(str,ms))+('_raw'if '--raw'in sys.argv else '')+'.json')
    if '--store'in sys.argv:
        with path.open('x',encoding='ascii')as fo:json.dump(data,fo,indent=1);fo.write('\n')
    elif path.exists():
        old=json.loads(path.read_bytes())
        for k,d in data.items():
            assert old[k]['complete']==d['complete']
            for n,x in d['negative'].items():np.testing.assert_allclose(x,old[k]['negative'][n],rtol=1e-9,atol=1e-12)
