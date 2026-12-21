"""A second price by direct, exhaustive incoming enumeration. No physical sampling."""
from pathlib import Path
import sys,gzip
local=Path(__file__).resolve().parent
sys.path.insert(0,str(local.parent/'density_oct'))
import generate as g
from generate import *
from math import isqrt
def build(w):
    trial=lambda name:{bytes.fromhex(h):x for h,x in json.loads(gzip.decompress((local/(name+'.gz')).read_bytes()))if len(h)>=8}
    a,b=map(trial,['curvature','combined'])
    assert a.keys()==b.keys() and len(a)==782+10745
    def val(x):return x.to_bytes(16,'little',signed=True)
    z=b''.join(h.ljust(7,b'\0')+bytes([len(h)])+val(v)+val(b[h])for h,v in a.items())
    old=g.folder8;g.folder8=local
    try:api=g.library(w,'high')
    finally:g.folder8=old
    stats=(ct.c_uint64*8)()
    api.run.argtypes=[ct.c_char_p,ct.c_void_p,ct.c_int,ct.c_void_p]
    try:rc=api.run(output(w,'rows'),z,len(a),stats)
    finally:close(api)
    assert rc==0,rc
    print(list(stats),file=sys.stderr,flush=True)
    return list(stats)
def sums(w,stats):
    assert stats[::4]==json.loads((local/'count.json').read_bytes())['orbits']
    assert stats[1::4]==json.loads((local/'count.json').read_bytes())['oriented']
    rows=w/'rows'
    record=struct.Struct('<7sB16s16s')
    U=10**50
    tab=[]
    with rows.open('rb')as f:
        for n,head in [(6,stats[:4]),(7,stats[4:])]:
            u=v=0
            for key,o,x,y in record.iter_unpack(f.read(40*head[0])):
                H=key[:n]
                m=c.mul(H)*o*500**(n+1)*U
                d=c.rate(H)*prod(c.q[i]for i in H)*(72000*10**28)**2
                u+=-(int.from_bytes(x,'little',signed=True)**2*(-m)//d)
                v+=-(int.from_bytes(y,'little',signed=True)**2*(-m)//d)
            tab.append(dict(n=n,counts=head,square=[u,v]))
        assert not f.read(1)
    return dict(sha256=digest(rows),scale=U,results=tab)
if __name__=='__main__':
    with tempfile.TemporaryDirectory(prefix='tirg-curv-')as w:
        d=Path(w)
        print(json.dumps(sums(d,build(d)),indent=1))
