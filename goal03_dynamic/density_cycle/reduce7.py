"""Second seventh-rank correction driven by the eighth-rank back transfer."""
from pathlib import Path
import sys
cwd=Path(__file__).resolve().parent
sys.path.insert(0,str(cwd.parent/'density_oct'))
from generate import *
def merge(w,expected):
    import numpy as np
    f=w/'back7_3'
    assert digest(f)==json.loads((folder8/'back7.json').read_bytes())['price']['sha256']
    assert digest(w/'aug7')==expected
    p=f.read_bytes()
    a=(w/'aug7').read_bytes()
    assert len(a)==len(p)==2361188*40
    x=np.frombuffer(p,dtype='<u8')[0::5]
    y=np.frombuffer(a,dtype='<u8')[0::5]
    indices=np.argsort(y)
    lhs=np.argsort(x)
    assert np.all(x[lhs]==y[indices]) and np.all(np.diff(y[indices])>0)
    z=np.empty_like(lhs)
    z[lhs]=indices
    second=np.frombuffer(a,dtype='V40')[z].tobytes()
    buf=bytearray()
    for (H,u,e,j),(h,v,b,k)in zip(row7.iter_unpack(p),row7.iter_unpack(second),strict=True):
        assert h==H
        c0=int.from_bytes(u,'little',signed=True)+int.from_bytes(v,'little',signed=True)
        buf.extend(row7.pack(H,c0.to_bytes(16,'little',signed=True),e+b,j+k))
    return bytes(buf)
def execute(w,expected,steps):
    raw=merge(w,expected)
    api=load(w)
    try:contexts,k,y=call(api,raw,steps)
    finally:close(api)
    with (w/'ans7b').open('xb')as fp:fp.write(y)
    def blocks():
        for i in range(0,len(raw),2000000):
            buf=bytearray()
            for (H,*_),(v,r,e)in zip(row7.iter_unpack(raw[i:i+2000000]),pair.iter_unpack(y[i:i+2000000]),strict=True):
                buf.extend(row7.pack(H,r,e,1))
            yield bytes(buf)
    return dict(steps=steps,aug7=expected,merged=hashlib.sha256(raw).hexdigest(),
                sha256=hashlib.sha256(y).hexdigest(),contexts=contexts,edges=k,residual=evaluate(blocks()))
if __name__=='__main__':print(json.dumps(execute(Path(sys.argv[1]),sys.argv[2],4),indent=1))
