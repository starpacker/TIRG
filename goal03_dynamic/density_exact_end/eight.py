"""Enumerate the entire marked rank-eight residual and return a frequency table."""
import sys,os,json
from pathlib import Path
here8=Path(__file__).resolve().parent
sys.path.insert(0,str(here8.parent/'density_full_mark'))
from norm import *
def run(src,dest):
    assert g.digest(src)==json.loads((base/'gradient.json').read_bytes())['sha256']
    basis=src.parent/'b8'
    with tempfile.TemporaryDirectory(prefix='tirg-r8-')as tmp:
        old=g.folder8;g.folder8=here8
        try:api=g.library(Path(tmp),'eight')
        finally:g.folder8=old
        try:
            api.all8.argtypes=[ct.c_char_p]*3+[ct.c_void_p]*2
            z=np.zeros((2,73))
            stats=np.zeros(6,'u8')
            rc=api.all8(os.fsencode(src),os.fsencode(basis),os.fsencode(dest),stats.ctypes.data,z.ctypes.data)
            assert rc==0,rc
            np.testing.assert_allclose(z[1]*(8*2.974+9*np.arange(73)),z[0],rtol=1e-8)
            return dict(source=g.digest(src),basis=g.digest(basis),sha256=g.digest(dest),visits=stats.tolist(),bins=z.tolist(),
                        l2=np.sqrt(z[0].sum()),negative=np.sqrt(z[1].sum()))
        finally:close(api)
if __name__=='__main__':print(json.dumps(run(*map(Path,sys.argv[1:3])),indent=1))
