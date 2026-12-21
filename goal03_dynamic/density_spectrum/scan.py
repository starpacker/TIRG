"""Keep exact output rates instead of weighting the signed contraction in advance."""
import sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_signed'))
from stream import *
here=Path(__file__).resolve().parent
def collect(w,level,start):
    old=g.folder8
    g.folder8=here
    try:api=g.library(w,'hist')
    finally:g.folder8=old
    try:
        a,b=(filtered(w,n,level)for n in (7,8))
        api.readbins.argtypes=[ct.c_void_p]
        for f in range(start,8):
            v=run_shards(w,a,b,level,f,api)
            ref=json.loads((here.parent/'density_signed'/f'shard{level}_{f}.json').read_bytes())
            assert v['entries']==ref['entries']
            z=np.zeros((4,91))
            assert not api.readbins(z.ctypes.data)
            t=np.array(ref['values'])[:,0].sum(axis=(0,2))
            v0=(z/(2.974*np.array([[10,9,9,9]]).T+np.arange(91)*9)).sum(axis=1)
            assert np.allclose(v0,t,atol=1e-8,rtol=0) and not z[:,1::2].any()
            with (w/f'spec{level}_{f}.json').open('xb')as p:
                p.write((json.dumps(z[:,::2].tolist(),separators=(',',':'))+'\n').encode())
            print('held',f,v0,flush=True)
    finally:close(api)
if __name__=='__main__':collect(Path(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]))
