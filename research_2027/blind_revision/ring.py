"""Independent-column or separated-block null. Never join end and start words."""
from sources import get_ring,save
import test3 as m
import numpy as np,math
KS=list(range(1,401))
PHASES=16
CUT=math.log(2*len(KS)*PHASES/.01)+1e-6

def pool(b,ks):
    n,p=b.shape
    z=m.pack(b.T.ravel())
    base=((1<<(n*p))-1)//((1<<n)-1)
    best=old=None
    for k in ks:
        if 2*k+1>=n:continue
        sub=base*((1<<(n-2*k))-1)
        masks=[sub]
        for x in (z,z>>k,z>>(2*k)):masks=[u for r in masks for u in (r&~x,r&x)]
        w=[r.bit_count() for r in masks]
        assert sum(w)==p*(n-2*k)
        both=base*((1<<(n-2*k-1))-1)&(z>>k)&(z>>(k+1))
        e=z>>(2*k+1)
        a,c=(both&z&e).bit_count(),(both&(z^e)).bit_count()
        B=(a,c,both.bit_count()-a-c)
        T=(w[7],w[3]+w[6],w[2])
        if best and min(m.sup(T,k),m.sup(B,k+1))+1e-6<best['score'] and min(m.fixed(T,k),m.fixed(B,k+1))<=old['legacy']:continue
        v=m.row(n,k,w,B)
        if not v:continue
        v['score']=min(v['Tlog'],v['Blog'])
        if best is None or v['score']>best['score']:best=v
        if old is None or v['legacy']>old['legacy']:old=v
    return dict(best=best,legacy_best=old)

def main():
    path,h=get_ring()
    a=np.loadtxt(path,skiprows=1,ndmin=2)
    assert np.isfinite(a).all() and a.shape[1]>1
    t=a[:,-1]
    assert np.all(np.diff(t)>0)
    rows=[pool(m.mask(a[:,:-1]/(2*np.pi)+j/PHASES),KS) for j in range(PHASES)]
    x=max((v['best']['score'] for v in rows if v['best']),default=None)
    y=max((v['legacy_best']['legacy'] for v in rows if v['legacy_best']),default=None)
    ans=dict(sha256=h,n=len(t),columns=a.shape[1]-1,dt=[float(u) for u in (min(np.diff(t)),np.mean(np.diff(t)),max(np.diff(t)))],cut=CUT,
             score=x,legacy=y,passed=x is not None and x>=CUT,rows=rows)
    save('ring.json',ans)
    print({k:v for k,v in ans.items() if k!='rows'})

if __name__=='__main__':main()
