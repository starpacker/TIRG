"""Generate integer amplitudes of all covered rows. The band directory is read only."""
from pathlib import Path
import sys
local=Path(__file__).resolve().parent
sys.path.insert(0,str(local.parent/'density_signed'))
from pilot import *
from hashlib import sha256
def api_start(w,level):
    old=g.folder8
    g.folder8=local
    try:api=g.library(w,'inward')
    finally:g.folder8=old
    api.ingest.argtypes=[ct.c_char_p,ct.c_int,ct.c_int]
    api.evaluate.argtypes=[ct.c_void_p,ct.c_int,ct.c_void_p]
    for h in (7,8):
        ref=json.loads((dir8/('selection7.json'if h==7 else'selection.json')).read_bytes())
        name=w/f'signed{h}'
        assert digest(name)==ref['sha256']
        n=api.ingest(os.fsencode(name),h,level)
        assert n==sum(ref['counts'][:level+1]),n
    return api
def bandrows(w,i):
    t=np.fromfile(w/f'p{i}',dtype=np.dtype('V16,<i8,<i8'))
    u=t['f0'].copy().view('u1').reshape(-1,16)
    n=(u[:,1:]!=0).sum(axis=1)+u[:,0]
    return t[(n==9)|(n==10)]
def build(w,band,level):
    api=api_start(w,level)
    try:
        t=sha256()
        counts=np.zeros(4,dtype=np.int64)
        with (w/f'intersect{level}').open('xb')as f:
            for i in range(128):
                rows=bandrows(band,i)
                code=np.unique(rows['f0']).tobytes()
                out=ct.create_string_buffer(2*len(code))
                rc=api.evaluate(code,len(code)//16,out)
                assert rc==0,(i,rc)
                z=out.raw
                for d in (code,z):t.update(d);f.write(d)
                nonzero=(np.frombuffer(z,'<u8').reshape(-1,4)[:,:2]!=0).any(axis=1)
                counts+=[len(rows),len(code)//16,int(nonzero.sum()),int(nonzero.sum()>0)]
                if not i%16:print(i,counts,file=sys.stderr,flush=True)
        return dict(sha256=t.hexdigest(),counts=counts.tolist(),level=level)
    finally:close(api)
if __name__=='__main__':print(json.dumps(build(Path(sys.argv[1]),Path(sys.argv[2]),18),indent=1))
