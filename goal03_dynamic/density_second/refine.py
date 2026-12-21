"""A second sixth-rank correction and its exact projected residual."""
from pathlib import Path
import sys
stage=Path(__file__).resolve().parent
sys.path.insert(0,str(stage.parent/'density_pair7'))
from return6 import *
def recover():
    buf=gzip.decompress((stage/'trial.gz').read_bytes())
    v={h[:6]:int.from_bytes(z,'little',signed=True)for h,z in record.iter_unpack(buf)}
    assert len(v)*24==len(buf) and all(c.canon(h)==h and c.mom(h)==c.zero for h in v)
    return v
def step(work,propose):
    raw=(work/'back6').read_bytes()
    assert hashlib.sha256(raw).hexdigest()==json.loads((folder/'back.json').read_bytes())['sha256']
    G={h:(int.from_bytes(z,'little',signed=True),e)for h,z,e,b in fmt.iter_unpack(raw)}
    api=compile_at(work)
    try:
        init(api)
        if propose:
            X={H:z for H,(z,e)in G.items()}
            for i in range(6):
                r=test(G,image(api,X),X)
                for H,(z,e,j) in r.items():X[H]=X.get(H,0)+z*4//5
            buf=b''.join(record.pack(H,z.to_bytes(16,'little',signed=True))for H,z in sorted(X.items())if z)
            with (stage/'trial.gz').open('xb')as f:f.write(gzip.compress(buf,compresslevel=6,mtime=0))
        X=recover()
        r=test(G,image(api,X),X)
        api.release6()
    finally:
        if os.name=='nt':
            import _ctypes
            _ctypes.FreeLibrary(api._handle)
    E=F(json.loads((folder.parent/'density_high/summary.json').read_bytes())['bands']['144']['energy'])
    result=price(r)
    return dict(unit='1e-6',trial=len(X),residual=result,physical=root(E*F(result['negative'])**2),other_orders_open=True)
if __name__=='__main__':print(json.dumps(step(Path(sys.argv[1]),'--propose'in sys.argv),indent=1))
