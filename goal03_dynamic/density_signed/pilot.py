"""Native signed transfer products. Numerical screening only."""
from select8 import *
from math import comb
import numpy as np
def fold(api,x,y):
    f0=ct.c_void_p
    api.runfold.argtypes=[f0,ct.c_int,f0,ct.c_int,ct.c_int,ct.c_uint64,f0,f0]
    sums=np.zeros((2,4,4))
    counts=[]
    for f in (3,4,5,6,7):
        a=x if f<7 else b''
        b=y if f>3 else b''
        m,n=len(a)//16,len(b)//16
        cap=1+comb(7,f)*(7-f)*m+comb(8,f)*(8-f)*n
        assert cap<=38000000,(f,m,n,cap)
        z=np.zeros_like(sums)
        report=np.zeros(18,dtype=np.uint64)
        rc=api.runfold(a,m,b,n,f,cap,z.ctypes.data,report.ctypes.data)
        assert not rc,(f,rc)
        sums+=z
        counts.append(report.tolist())
        print('held',f,report[-2:],file=sys.stderr,flush=True)
    a=sums[0].sum(axis=1)
    return dict(rows=[len(x)//16,len(y)//16],counts=counts,values=sums[0].tolist(),
        absolute=sums[1].tolist(),ten=a[0]**.5,nine=(a[1]+2*a[2]+a[3])**.5)
def test(api):
    p=c.id0[(1,0,0)];a=c.id0[(0,1,0)];d=c.id0[(-1,-1,0)]
    b=[p,a,d,122-p,122-a,122-d]
    def source(n):
        H=[[61]*n,[p,122-p]+[61]*(n-2),[p,a,d]+[61]*(n-3),b+[61]*(n-6)]
        return b''.join(struct.pack('<8sd',c.canon(bytes(h)),(i*3-5)/(i+1))for i,h in enumerate(H))
    t=fold(api,source(7),source(8))
    exact=json.loads((dir8/'exact.json').read_bytes())
    for j,k in enumerate(('10_3_3','9_3_3','9_3_2','9_2_2')):
        u=[float(F(x))for x in exact[k]['by_shared']]
        v=t['values'][j]
        assert all(abs(x-y)<1e-12*max(1e-20,abs(x),t['absolute'][j][i]) for i,(x,y) in enumerate(zip(u,v))),(k,u,v)
    return t
def filtered(w,order,cut):
    path=w/f'signed{order}'
    assert digest(path)==json.loads((dir8/('selection.json'if order==8 else'selection7.json')).read_bytes())['sha256']
    out=bytearray()
    with path.open('rb')as f:
        while buf:=f.read(32*65536):
            t=np.frombuffer(buf,'u1').reshape(-1,32)
            used=t[t[:,15]<=cut].tobytes()
            for h,z in struct.iter_unpack('<8s8x16s',used):
                out.extend(struct.pack('<8sd',h,int.from_bytes(z,'little',signed=True)/S))
    return bytes(out)
def run(w,level):
    api=loadlocal(w,'gram')
    try:
        t=test(api)
        if level<0:return t
        return fold(api,*(filtered(w,n,level)for n in (7,8)))
    finally:close(api)
if __name__=='__main__':print(json.dumps(run(Path(sys.argv[1]),int(sys.argv[2])),indent=1))
