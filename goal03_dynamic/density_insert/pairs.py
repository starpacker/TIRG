"""Overlaps of the two pair-creation streams before final symmetrization."""
from pure import *
def paired(symbol,dest):
    ii,paths,count=info(symbol,dest)
    lag=rule()
    out=np.zeros((10,11,91,3));stats=np.zeros(7,'u8')
    with setup(ii,'pairs')as api,tempfile.TemporaryDirectory(prefix='tirg-born-')as tmp:
        api.coupled.argtypes=[ct.c_void_p]*5
        files=(ct.c_char_p*64)(*(os.fsencode(Path(tmp)/str(j))for j in range(64)))
        n=api.coupled(paths,lag.ctypes.data,out.ctypes.data,stats.ctypes.data,files)
        assert n==count,n
    assert not out[:,:,1::2].any()
    v=out.sum(axis=(1,2))
    ref=json.loads((here_insert/f'pure_{symbol}.json').read_bytes())
    target=np.zeros_like(out[:,:,:,0])
    for b,m,j,k,a in ref['bins']:
        if b==2 and m<=7:target[m,j,k]=a
    np.testing.assert_allclose(target,out[:,:,:,0],rtol=1e-8,atol=1e-12)
    return dict(norm=np.sqrt(v).tolist(),stats=stats.tolist(),
        bins=[[int(m),int(j),int(k),out[m,j,k,2]]for m,j,k in zip(*np.nonzero(out[:,:,:,2]))])
if __name__=='__main__':print(json.dumps(paired(sys.argv[1],Path(sys.argv[2])),separators=(',',':')))
