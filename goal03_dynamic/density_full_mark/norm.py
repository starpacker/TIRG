"""Screen the cost of applying the last Wick drift at all zero-mode powers."""
from pathlib import Path
import sys
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'density_oct'))
import generate as g
from generate import c,tempfile,json,hashlib,ct,close
import numpy as np
from itertools import permutations
letters={'a':(1,0,0),'d':(-1,-1,0),'c':(1,2,0)}
def setup(api,word):
    src=[c.id0[letters[x]]for x in word]
    action=[t[:123]for t in c.trans if all(t[x]==x for x in src)]
    rc=api.configure(b''.join(action),len(action),-sum(c.w[x]for x in src))
    assert not rc,rc
def readmark(api,word,bits):
    dest=Path(tempfile.gettempdir())/'tirg-pre-d3'
    ref=json.loads((dest/(word+'.done.json')).read_bytes())
    buf=(dest/(word+'.bin')).read_bytes()
    assert hashlib.sha256(buf).hexdigest()==ref['sha256']
    setup(api,word)
    sums=np.zeros((10,4));stat=np.zeros((10,4),np.uint64)
    rc=api.calculate(buf,len(buf)//16,bits,sums.ctypes.data,stat.ctypes.data)
    assert not rc,rc
    assert np.allclose(sums[:8,1],ref['sq'],atol=1e-9,rtol=1e-8)
    assert (sums>=0).all()
    vals=np.sqrt(sums[:,[0,2,3]])
    price=np.linalg.norm(vals.sum(axis=1))
    return dict(source=ref['sha256'],rows=stat.tolist(),square=sums.tolist(),
        per_order=vals.tolist(),pilot=price)
def perform(words,bits):
    with tempfile.TemporaryDirectory(prefix='tirg-visit-')as w:
        save=g.folder8
        g.folder8=base
        try:api=g.library(Path(w),'kernel')
        finally:g.folder8=save
        try:
            p=ct.c_void_p;i=ct.c_int
            api.configure.argtypes=[p,i,i]
            api.calculate.argtypes=[p,i,i,p,p]
            return {x:readmark(api,x,bits)for x in words}
        finally:close(api)
if __name__=='__main__':print(json.dumps(perform(sys.argv[2:],int(sys.argv[1])),indent=1))
