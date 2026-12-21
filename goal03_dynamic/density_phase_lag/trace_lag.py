"""Signed high-rank transfer into the same metric as the stationary derivative."""
from static_lag import *
def run(dest,n):
    with gr.library('../density_phase_lag/transfer7')as a:
        M=Graph(a)
        g=M.vec({bytes.fromhex(t):round(x*1e12)/1e12 for t,_,x in json.loads((here.parent/'density_adjoint4/g.json').read_bytes())})
        p=dest/f'rows{n}.bin'
        a.startjoin.argtypes=[ct.c_void_p,ct.c_char_p]
        assert not a.startjoin(g.ctypes.data,gr.os.fsencode(p))
        x=np.zeros((M.n,6))
        x[:,1]=np.load(dest/'lag_x.npy')
        assert abs(x).max()<30000
        with np.load(dest/'lag.npz')as src:
            mask=(src['keys']>>56)==n
            keys=src['keys'][mask];v=src['grid'][mask]
        assert keys.flags.c_contiguous and v.flags.c_contiguous
        a.addinit.argtypes=[ct.c_int,ct.c_void_p,ct.c_void_p]
        a.addinit(len(keys),keys.ctypes.data,v.ctypes.data)
        a.inspectrows.argtypes=[ct.c_int]+[ct.c_void_p]*3
        V=np.zeros((n*9+1,6,6));stat=np.zeros(2,'i8')
        rc=a.inspectrows(n,x.ctypes.data,V.ctypes.data,stat.ctypes.data)
        assert not a.endjoin()
        assert rc==0 and a.left()==0 and stat[0]=={7:2361188,8:31142228}[n]and p.stat().st_size==stat[0]*72
        return dict(rank=n,norm=float(np.sqrt(V[:,1,1].sum())),counts=stat.tolist(),added=len(keys))
if __name__=='__main__':print(json.dumps(run(Path(sys.argv[1]),int(sys.argv[2])),indent=1))
