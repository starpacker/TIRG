"""Signed overlap of the extra stationary direction with the old cone."""
from lagaction import *
sys.path.insert(0,str(here.parent/'density_phase_current'))
import bounds as b
from bounds import s,bl,sq,fixed,freq,integers,Q,X
assert __debug__ and b.G==G
def collect(dest,lag,space,z,solution=None):
    assert s.meta==json.loads((space/'head.json').read_bytes())
    tables={n:np.memmap(dest/f'rank{n}.bin',mode='r',dtype=dtype)for n in range(3,11)}
    stats={}
    with native()as a:
        i=ct.c_int;p=ct.c_void_p
        a.fold.argtypes=[i,p,i,p,p,i,p]
        a.gridrow.argtypes=[i,p,i,p]
        a.project.argtypes=[i,p,p,p,p,p,p]
        factors=np.zeros((11,100),dtype='i8')
        for n,t in tables.items():
            for j in range(0,n*9+1,2):factors[n,j]=fixed(n,j)
            # Ensure no artificial feasibility from an overflow of the orbital squares.
            hist=ct.create_string_buffer(16*5*(n*9+1))
            rc=a.gridrow(n,t.ctypes.data,len(t),hist)
            assert not rc,rc
            if n in (7,8):
                pos=i(0);sha=hashlib.sha256()
                with (lag/f'rows{n}.bin').open('rb')as f:
                    for block in iter(lambda:f.read(72*65536),b''):
                        sha.update(block)
                        rc=a.fold(n,t.ctypes.data,len(t),hist,block,len(block)//72,ct.byref(pos))
                        assert not rc,rc
                assert sha.hexdigest()==z['stats'][str(n)]['sha256'] and pos.value==len(t)
            v=integers(hist)
            stats[str(n)]=[[j//5,*v[j:j+5]]for j in range(0,len(v),5)if v[j+2]]
            assert all(not j%2 for j,*_ in stats[str(n)])
        print('cross ready',file=sys.stderr,flush=True)
        tab=(p*11)(None,None,None,*(v.ctypes.data for v in tables.values()))
        length=(i*11)(0,0,0,*map(len,tables.values()))
        out=ct.create_string_buffer(16*7959)
        check=ct.create_string_buffer(16*11)
        count=0
        for j in range(128):
            blob=(space/f'p{j}').read_bytes()
            assert len(blob)%32==0
            count+=len(blob)//32
            rc=a.project(len(blob)//32,blob,tab,length,factors.ctypes.data,out,check)
            assert not rc,rc
        rhs=integers(out);hits=integers(check)
        assert hits[0]==s.meta['norm2'] and count==s.meta['entries']
    print('band',hits,file=sys.stderr,flush=True)
    low=json.loads(subprocess.check_output([sys.executable,'-B','-X','utf8',str(here/'prefix.py'),str(dest)]))
    del tables,t
    if solution is None:
        solution=s.propose(space,[[(i*s.P)//G for i in rhs]])[0]
    product=s.exact_mv(space,[solution])[0]
    return dict(stats=stats,prefix=low,hits=hits[3:],rhs=rhs,inverse=solution,product=product)
if __name__=='__main__':
    dest,lag,space=map(Path,sys.argv[1:4])
    z=read('density_phase_lag/grids')
    path=dest/'overlap.json.gz'
    ref=json.loads(gzip.decompress(path.read_bytes()))if path.exists()else None
    d=collect(dest,lag,space,z,ref['inverse']if ref else None)
    if ref:assert ref==d
    else:
        with path.open('xb')as f:f.write(gzip.compress(json.dumps(d,separators=(',',':')).encode(),mtime=0))
    print(d['prefix'])
