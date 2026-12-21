"""Put the stationary affine source on every chosen positive row, separately from F."""
from pathlib import Path
import sys,gzip,json
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'density_extra_freq'))
from project import r,raw1,T,ct,F,eta,b
from math import prod,isqrt
from hashlib import sha256
Y=10**17
def words(w):
    data=(w/'words.bin').read_bytes()
    assert sha256(data).hexdigest()=='29d74b32713157fc5f74024f1475d4eb8016c527912a2775651907006ffe4218'
    i=0
    while i<len(data):
        n=data[i]
        yield data[i+1:i+n+1];i+=n+1
    assert i==len(data)
    rows=json.loads(gzip.decompress((w/'A.json.gz').read_bytes()))
    yield from (bytes.fromhex(row[0])for row in rows)
def run(w):
    c=r.c
    h,g,l,a,wt=r.low()
    pt=r.read('density_hist_radius/357')
    v,j,t,s=[F(x,10**12)for x in pt['point']]
    tab={u:(x,y,o,k)for u,x,y,o,k in zip(h,l,a,raw1(),wt,strict=True)}
    out=[]
    with r.native('witness.c')as api:
        r.setup(api,h,g,r.small(h,l,a,wt)[0])
        api.probe.argtypes=[ct.c_void_p,ct.c_int]
        api.probe.restype=ct.c_int64
        for H in words(w):
            p=c.rate(H)-72000
            n=len(H)
            assert p>0
            if n<=5:
                x,y,one,k=tab[H]
                base=(1+t)*x+t*(2*(1-eta)*F(p+72000,500)-2*b)*y+s*one
                num=isqrt((base**2*Y**2*500/(p*k))//1)
                z=num if base>=0 else -num
                e=1
            elif n<=8:
                val=api.probe(H,n)
                unit=(1+t)**2*Y**2*500**(n+1)*c.orbit(H)
                den=p*c.mul(H)*prod(c.q[i]for i in H)*T*T
                num=isqrt((unit*val**2/den)//1)
                z=num if val>=0 else -num
                e=2+isqrt((unit*200**2/den)//1)
            else:z=e=0
            assert max(abs(z),e)<2**62
            out.append((p,z,e))
    import numpy as np
    path=w/'affine.bin'
    v=np.array(out,dtype='<i8')
    print(v.shape,v.max(0),sha256(v.tobytes()).hexdigest())
    if path.is_file():assert path.read_bytes()==v.tobytes()
    else:
        with path.open('xb')as f:f.write(v.tobytes())
if __name__=='__main__':run(Path(sys.argv[1]))
