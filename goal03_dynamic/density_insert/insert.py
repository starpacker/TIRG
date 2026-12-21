"""Pilot cost after normal ordering the lag-weighted unread early legs across D."""
import sys
from pathlib import Path
here_insert=Path(__file__).resolve().parent
sys.path.insert(0,str(here_insert.parent/'density_lag_sum'))
from joint import *
import os
from hashlib import sha256
@contextmanager
def setup(i,name="insert"):
    with tempfile.TemporaryDirectory(prefix='tirg-insert-') as wd:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
        dest=Path(wd)/('p.dll'if os.name=='nt'else'p.so')
        subprocess.run(cc+['-O3','-shared','-fPIC',str(here_insert/(name+'.c')),'-o',str(dest)],cwd=wd,check=True)
        dll=ct.CDLL(str(dest))
        p=ct.c_void_p;j=ct.c_int
        dll.init.argtypes=[p,p,p]
        dll.newroot.argtypes=[j,p,j]
        dll.insert.argtypes=[p,j,p,j,p]
        dll.display.argtypes=[p,p,ct.c_char_p]
        codes=(f.ix.astype('i4')@np.array([1,64,4096],'i4')).astype('i4')
        qs=(q//2).astype('i4')
        assert not dll.init(*[v.ctypes.data for v in (codes,qs,sym)])
        group=sym[list(f.stab((i,)))]
        assert not dll.newroot(idx[i],group.ctypes.data,len(group))
        try:yield dll
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(dll._handle)
def merged(i,E,src,params,N):
    root=base/code(E)
    vals=[(p,b,tuple(r))for p,b,r in json.loads((root/'vals.json').read_bytes())]
    table,nu=assign(E,src,vals,N)
    cols=np.zeros((len(params),1<<(len(E)-1),len(vals)))
    for (T,p,early),a in table.items():
        for j,(k,t)in enumerate(early):
            if k!=i:continue
            for m in range(cols.shape[1]):
                w=moment(p,early,j,m,np.array(params),p+N.u)
                cols[:,m]+=(w*N.w)@a
    return cols,nu
def insert(api,rootkey,E,cols,nu,ell):
    dest,note=paths(E)
    root=base/code(E)
    info=json.loads(note.read_bytes())
    rest=list(E);rest.remove(rootkey)
    extra=bytes(idx[k]for k in rest)
    count=0
    col=cols[ell]
    for j in range(info['parts']):
        data=np.fromfile(root/(str(j)+'.raw'),dtype=rawrow)
        words=data['i']>>20
        start=np.r_[0,np.flatnonzero(words[:-1]!=words[1:])+1]
        ind=data['i']%2**20
        w,units=scaled(E,words[start],np.ones(len(start)))
        amps=np.stack([np.add.reduceat(data['v']*t[ind],start)for t in col],axis=1)
        amps*=units[:,None]
        assert amps.flags.c_contiguous
        n=api.insert(w.ctypes.data,len(w),extra,len(extra),amps.ctypes.data)
        assert n>=0,(n,j)
        count+=len(w)
    assert count==sum(info['words'])
    print(code(E),count,n,flush=True,file=sys.stderr)
    return n
def profile(symbol,params,out=None):
    i=next(i for i in f.root if f.abc[i]==symbol)
    N=f.Nodes(10)
    stages={E:merged(i,E,src,params,N) for E,src in groups().items()if i in E}
    r={}
    for j,p in enumerate(params):
        with setup(i)as api:
            for E,v in stages.items():n=insert(api,i,E,*v,j)
            s=np.zeros((8,4));t=np.zeros(8,dtype='u8')
            name=os.fsencode(out/(symbol+str(p)))if out else None
            assert n==api.display(s.ctypes.data,t.ctypes.data,name)
            r[str(p)]=dict(orbits=t.tolist(),squared=s.tolist(),norm=np.sqrt(s.sum(axis=0)).tolist())
    return r
if __name__=='__main__':
    syms=sys.argv[1];params=list(map(int,sys.argv[2:]))
    print(json.dumps({x:profile(x,params)for x in syms},indent=1))
