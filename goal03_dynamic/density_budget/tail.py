"""Charge all ninth and tenth ranks after the third eighth-order iterate."""
from pathlib import Path
import sys
src=Path(__file__).resolve().parent
sys.path.insert(0,str(src.parent/'density_rise_check'))
import bound as b
import numpy as np,struct,hashlib,json,tempfile,os,contextlib
def joined(work,n):
    assert n==8
    raw=(work/'source8').read_bytes()
    assert hashlib.sha256(raw).hexdigest()==b.read('density_middle/sources')[2]['sha256']
    old={h:b.val(x)for h,x in struct.iter_unpack('<8s16s',raw)}
    assert len(old)==1840026
    del raw
    state=hashlib.sha256()
    count=0
    with (work/'candidate8_3').open('rb')as f:
        while block:=f.read(16384*24):
            state.update(block)
            H=np.frombuffer(block,np.uint8).reshape(-1,24)[:,:8].copy()
            rate=(4500*b.K[H]+1487).sum(axis=1).tolist()
            A=[abs(old.pop(h,0)+500*b.val(x)//a)+3 for (h,x),a in zip(struct.iter_unpack('<8s16s',block),rate,strict=True)]
            count+=len(H)
            if count%4194304==0:print('crossed',count,file=sys.stderr,flush=True)
            yield H,A
    assert not old and count==31142228
    assert state.hexdigest()==b.read('density_oct/action3')['sha256']
def full(work):
    b.chunks=joined
    result={'7_9':b.read('density_rise_check/bound')['7_9']}
    with tempfile.TemporaryDirectory(prefix='tirg-fullrise-')as t:
        lib=b.init2(Path(t))
        try:
            B,D=b.collect2(lib,work,8)
            for r in (2,3):result[f'8_{7+r}']=b.charge(B,D,8,r)
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(lib._handle)
    return result
if __name__=='__main__':
    with contextlib.redirect_stdout(sys.stderr):ans=full(Path(sys.argv[1]))
    print(json.dumps(ans,indent=1))
