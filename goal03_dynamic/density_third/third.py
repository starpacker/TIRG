"""Four damped updates on the third isolated sixth-rank source."""
from pathlib import Path
import sys
third=Path(__file__).resolve().parent
sys.path.insert(0,str(third.parent/'density_seven'))
from prop import *
assert __debug__ and S==10**18 and base==third.parent/'density_self'
def toint(x):return int.from_bytes(x,'little',signed=True)
def digest(raw):return hashlib.sha256(raw).hexdigest()
def close(api):
    if os.name=='nt':
        import _ctypes
        _ctypes.FreeLibrary(api._handle)
def receipt(name,T):
    p=third/(name+'.json')
    obj=json.loads(json.dumps(T))
    if '--write'in sys.argv:
        with p.open('x',encoding='ascii')as f:json.dump(obj,f,indent=1);f.write('\n')
    else:assert json.loads(p.read_bytes())==obj
    print(json.dumps(obj,indent=1),flush=True)
def compressed(name,raw):
    p=third/(name+'.gz')
    if '--write'in sys.argv:
        with p.open('xb')as f:f.write(gzip.compress(raw,compresslevel=6,mtime=0))
    else:assert gzip.decompress(p.read_bytes())==raw
    return digest(raw)
def read_trial():
    raw=gzip.decompress((third/'trial.gz').read_bytes())
    X={h[:6]:toint(z)for h,z in record.iter_unpack(raw)}
    assert len(raw)==len(X)*24 and all(h==c.canon(h) and c.mom(h)==c.zero for h in X)
    if (third/'checked.json').exists():
        assert digest(raw)==json.loads((third/'checked.json').read_bytes())['trial_sha256']
    return X
def sourceG():
    d=third.parent/'density_eight_six'
    raw=gzip.decompress((d/'rows.gz').read_bytes())
    meta=json.loads((d/'checked.json').read_bytes())
    assert digest(raw)==meta['sha256'] and meta['scale']==S
    assert meta['source']['sha256']==json.loads((third.parent/'density_oct/action3.json').read_bytes())['sha256']
    G={H:(toint(x),e)for H,x,e,k in fmt.iter_unpack(raw)}
    assert len(G)==165966 and len(raw)==40*len(G) and all(e==1 for x,e in G.values())
    return G,meta['sha256']
def run():
    G,h=sourceG()
    X={H:v[0]for H,v in G.items()}
    with tempfile.TemporaryDirectory(prefix='tirg-third-')as z:
        api=compile_at(Path(z))
        try:
            init(api)
            for j in range(4):
                R=test(G,image(api,X),X)
                assert R.keys()==X.keys()
                for H,(x,e,n)in R.items():X[H]+=4*x//5
                print('update',j+1,flush=True,file=sys.stderr)
                del R
            raw=b''.join(record.pack(H,x.to_bytes(16,'little',signed=True))for H,x in sorted(X.items())if x)
            hh=compressed('trial',raw)
            print('frozen',hh,flush=True,file=sys.stderr)
            del raw,X
            X=read_trial()
            R=test(G,image(api,X),X)
            api.release6()
        finally:close(api)
    assert R.keys()==G.keys()
    buf=b''.join(fmt.pack(H,x.to_bytes(16,'little',signed=True),e,k)for H,(x,e,k)in sorted(R.items()))
    sha=compressed('residual',buf)
    E=F(json.loads((third.parent/'density_high/summary.json').read_bytes())['bands']['144']['energy'])
    out=price(R)
    return dict(unit='1e-6',source_sha256=h,iterations=4,trial=len(X),trial_sha256=hh,residual_sha256=sha,
                residual=out,physical=root(E*F(out['negative'])**2),other_orders_open=True)
if __name__=='__main__':receipt('checked',run())
