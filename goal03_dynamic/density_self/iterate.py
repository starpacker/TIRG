"""Poisson correction on the complete sixth-rank block. Do not discard other ranks."""
from pathlib import Path
import sys
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'density_middle'))
from run6 import *
def forcing():
    raw=gzip.decompress((here/'rows.gz').read_bytes())
    assert hashlib.sha256(raw).hexdigest()==json.loads((here/'checked.json').read_bytes())['sha256']
    out={H:(int.from_bytes(z,'little',signed=True),e)for H,z,e,b in fmt.iter_unpack(raw)}
    assert len(out)==164771
    return out
def image(api,X):
    buf=bytearray()
    for H,z in X.items():
        if z:
            assert len(H)==6
            t=z*500//c.rate(H)
            buf.extend(record.pack(H,t.to_bytes(16,'little',signed=True)))
    y=emit(api,bytes(buf),6)
    return y
def test(G,img,X):
    return {H:(G.get(H,(0,0))[0]+img.get(H,(0,0))[0]-X.get(H,0),
               G.get(H,(0,0))[1]+img.get(H,(0,0))[1],1)for H in G.keys()|img.keys()|X.keys()}
def fit(G,api):
    X={k:z for k,(z,e)in G.items()}
    for i in range(9):
        err=test(G,image(api,X),X)
        print('iteration',i+1,len(X),max(abs(z)for z,e,j in err.values()),file=sys.stderr,flush=True)
        if i==8:break
        for H,(z,e,j) in err.items():X[H]=X.get(H,0)+(z*4)//5
    raw=b''.join(record.pack(H,z.to_bytes(16,'little',signed=True))for H,z in sorted(X.items())if z)
    with (base/'trial.gz').open('xb')as fp:fp.write(gzip.compress(raw,compresslevel=6,mtime=0))
def trial():
    data=gzip.decompress((base/'trial.gz').read_bytes())
    X={H[:6]:int.from_bytes(z,'little',signed=True)for H,z in record.iter_unpack(data)}
    assert len(X)*24==len(data) and all(c.canon(H)==H and c.mom(H)==c.zero for H in X)
    return X
def run():
    G=forcing()
    with tempfile.TemporaryDirectory(prefix='tirg-sixfix-')as d:
        api=compile_at(Path(d))
        try:
            init(api)
            if '--propose' in sys.argv:fit(G,api)
            X=trial()
            R=test(G,image(api,X),X)
            api.release6()
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
    assert all(c.canon(H)==H and c.mom(H)==c.zero for H in R)
    raw=b''.join(fmt.pack(k,z.to_bytes(16,'little',signed=True),e,b)for k,(z,e,b)in sorted(R.items()))
    if '--store' in sys.argv:
        with (base/'residual.gz').open('xb')as fp:fp.write(gzip.compress(raw,compresslevel=6,mtime=0))
    else:assert raw==gzip.decompress((base/'residual.gz').read_bytes())
    mixed={k:[z,0,1]for k,z in X.items()}
    for H,l,r in source(6):
        v=mixed.setdefault(H,[0,0,1])
        a0=10**6*S
        v[0]+=l*a0//a.P
        v[1]+=-( (-r*a0)//a.P)-l*a0//a.P
    return dict(unit='1e-6',trial=len(X),residual=price(R),corrected_source=price(mixed),
                other_ranks_unpriced=True,full_sign=None)
if __name__=='__main__':print(json.dumps(run(),indent=1))
