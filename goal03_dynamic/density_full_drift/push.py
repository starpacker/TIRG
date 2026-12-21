"""Apply the marked generator in all invariant orbits up to rank seven."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_full_mark'))
from norm import *
from contextlib import contextmanager
import os
pair=np.dtype([('tag','u8'),('live','f8'),('full','f8'),('update','f8')])
field=np.dtype([('tag','u8'),('a','f8'),('b','8f8'),('z','f8')])
@contextmanager
def library(name='drive'):
    with tempfile.TemporaryDirectory(prefix='tirg-drift-')as tmp:
        saved=g.folder8;g.folder8=here
        try:api=g.library(Path(tmp),name)
        finally:g.folder8=saved
        try:
            p=ct.c_void_p;i=ct.c_int
            api.start.argtypes=[ct.c_char_p,i,i,p]
            api.update.argtypes=[p,i]
            api.export_table.argtypes=[p,i]
            yield api
        finally:close(api)
def export(api,n):
    data=np.empty(n,dtype=pair)
    assert api.export_table(data.ctypes.data,n)==0
    return data
def run(path,dest):
    src=json.loads((base/'gradient.json').read_bytes())
    assert g.digest(path)==src['sha256']
    with library()as api:
        stats=np.zeros((9,9),dtype='u8')
        n=api.start(os.fsencode(path),0,7,stats.ctypes.data)
        assert n>0,n
        rows=export(api,n)
        with dest.open('xb')as f:rows.tofile(f)
        return dict(source=src['sha256'],sha256=g.digest(dest),size=n,
            rows=np.bincount((rows['tag']>>56).astype(int)).tolist(),visits=stats.tolist())
if __name__=='__main__':print(json.dumps(run(*map(Path,sys.argv[1:3])),indent=1))
