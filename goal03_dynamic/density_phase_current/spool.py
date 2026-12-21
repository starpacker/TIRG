"""External sorted orbit stream of H^(-1/2) coordinates; also check against the old trial."""
from graph import *
def produce(dest,n):
    with library('joined')as a:
        G=Graph(a)
        g=G.vec({bytes.fromhex(t):round(x*1e12)/1e12 for t,_,x in json.loads((project.parent/'density_adjoint4/g.json').read_bytes())})
        p=dest/f'rows{n}.bin'
        a.startjoin.argtypes=[ct.c_void_p,ct.c_char_p]
        assert not a.startjoin(g.ctypes.data,os.fsencode(p))
        ref=json.loads((project/f'rank{n}.json').read_bytes())
        with np.load(dest/'solution.npz')as src:
            x=np.stack([src[k]for k in ref['names']],axis=1)
        assert x.flags.c_contiguous
        a.inspectrows.argtypes=[ct.c_int]+[ct.c_void_p]*3
        V=np.zeros((n*9+1,6,6))
        stat=np.zeros(2,'i8')
        rc=a.inspectrows(n,x.ctypes.data,V.ctypes.data,stat.ctypes.data)
        assert not a.endjoin()
        assert rc==0 and stat.tolist()==ref['counts']and p.stat().st_size==72*stat[0]
        V+=np.tril(V,-1).transpose(0,2,1)
        np.testing.assert_allclose(V,np.array(ref['layers']),atol=1e-12,rtol=1e-9)
        gram=np.zeros((7,7))
        with p.open('rb')as f:
            while b:=f.read(72*65536):
                v=np.frombuffer(b,'d').reshape(-1,9)[:,2:]
                gram+=v.T@v
        old=json.loads((project.parent/'density_adjoint4/summary.json').read_bytes())['rows'][str(n)]['negative2']
        np.testing.assert_allclose(gram[0,0],old,rtol=1e-8)
        np.testing.assert_allclose(gram[1:,1:],np.array(ref['gram']),rtol=1e-8)
        return dict(rank=n,gram=gram.tolist(),reference=old,rows=stat.tolist())
if __name__=='__main__':print(json.dumps(produce(Path(sys.argv[1]),int(sys.argv[2])),indent=1))
