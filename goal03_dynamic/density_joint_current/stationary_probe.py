"""Finite-frequency stationarity probe, positive-frequency high part."""
from spectral import *
import gzip
PICKS={(6,16):78,(7,14):88,(7,16):72,(8,14):75}
def build(picks=PICKS):
    started=perf_counter()
    src={};z={};lift=Counter();out=Counter()
    for (n,k),frac in picks.items():
        vec,data=vector(n,k)
        vec={h:round(F(v*frac,100)) for h,v in vec.items()}
        src.update(data)
        z.update(vec)
        for m,val in upper(vec,n).items():lift[m]+=val
        out.update(apply(vec))
        print(n,k,'probes',len(vec),'outputs',len(out),'seconds',round(perf_counter()-started,1),flush=True)
    rz=sum(x*weight(h)*src[h][0]for h,x in z.items())/GRID
    lowpart={h.hex():str(x)for h,x in out.items()if len(h)<=5 and x}
    # Independent stationary transpose identity, using only the projected output.
    rz2=sum(F(x*g[h]*500**len(h),c.B*GRID*ce.T*prod(c.q[i]for i in h))
            for h,x in out.items()if len(h)<=4)
    assert rz==rz2
    sum2=Counter();ip=Counter()
    den=c.B*GRID
    for h,x in out.items():
        n=len(h)
        if n<6 or not x:continue
        lam=eig(h);k=K(h)
        v=F(x,den)
        sum2[n,k]+=weight(h)*v*v/lam
        if h in src:
            for j,(k0,ell)in enumerate(((p.k0,p.ell0),(p.k1,p.ell1))):
                ip[n,k,j]+=weight(h)*v*src[h][j]/(2*((k0+ell)*lam-144*k0))
    high=[[n,k,str(s),*([str(ip[n,k,j])for j in range(2)]if(n,k)in picks else [])]for(n,k),s in sorted(sum2.items())]
    return dict(high=high,low=lowpart,raising={str(m):str(x)for m,x in lift.items()},Rz=str(rz),picks=[[n,k,a]for(n,k),a in picks.items()])
path=here/'probe.json.gz'
def load():
    return json.loads(gzip.decompress(path.read_bytes()))
if __name__=='__main__':
    val=build()
    if '--write'in sys.argv:
        with path.open('xb')as f:f.write(gzip.compress(json.dumps(val,separators=(',',':')).encode('ascii'),mtime=0))
    assert load()==val
    print('Rz',float(F(val['Rz'])),'raising',[(k,float(F(v)))for k,v in val['raising'].items()])
