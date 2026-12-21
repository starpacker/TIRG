"""Stand-alone sixth to seventh lift. Only the requested aug7 is written in --work."""
from third import *
def generate(w):
    X=read_trial()
    t=b''.join(record.pack(H,(v*500//c.rate(H)).to_bytes(16,'little',signed=True))for H,v in X.items())
    del X
    with tempfile.TemporaryDirectory(prefix='tirg-third7-')as d:
        api=load7(Path(d))
        try:
            start(api)
            n=put(api,t,6)
            assert n==2361188
            sha=hashlib.sha256()
            if '--export'in sys.argv:
                with (w/'aug7').open('xb')as f:
                    for raw in emit7(api,n):
                        f.write(raw);sha.update(raw)
            else:
                with (w/'aug7').open('rb')as f:
                    for raw in emit7(api,n):
                        assert raw==f.read(len(raw));sha.update(raw)
                    assert not f.read(1)
        finally:api.done7();close(api)
    print('aug7',n,sha.hexdigest(),flush=True)
    return sha.hexdigest()
def blocks(w):
    with (w/'aug7').open('rb')as f:
        while raw:=f.read(40*50000):yield raw
def process(w):
    sha=generate(w)
    T=evaluate(blocks(w))
    assert T['sha256']==sha
    E=F(json.loads((third.parent/'density_high/summary.json').read_bytes())['bands']['144']['energy'])
    T['physical']=root(E*F(T['negative'])**2)
    return T
if __name__=='__main__':receipt('rise',process(Path(sys.argv[1])))
