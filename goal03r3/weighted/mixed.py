"""Single static integration of the clipped terminal trial against the bridge."""
from pathlib import Path
import sys,time
from hashlib import sha256
from fractions import Fraction as F
here=Path(__file__).resolve().parent
for d in ('weakdual','bridge'):sys.path.insert(0,str(here.parent/d))
import batch as b
import lensweak as weak
np=b.np
N=2**18
seed=101002543788719106877
def density(x):
    # Only the sixteen required times, dense real contiguous products.
    i,j,k,C,Lin,z,D,Q=weak.tables()
    p=np.s_[:16]
    u=np.ascontiguousarray((x[:,i]*x[:,j]*x[:,k]).real)@C[:,p]+x[:,61,None].real*Lin[p]
    d=(abs(x)**2-1/Q)@D[:,p]
    z=z[p]
    u2=u**2
    return np.stack((.5*(u2-z)+(u2*u2-6*z*u2+3*z*z)/24+d,u*(1-z/2)+u2*u/6),1)
def sample(rng,n,fn):
    x=b.aux(rng,n)/np.sqrt(b.q)
    Ux,_,_,G,_,F,_=fn(x,x)
    B0,B1,d=b.metric(x,None,G,F)
    z=b.aux(rng,n)
    u,v=rng.normal(size=(2,n))*np.sqrt(d)
    y=(1-b.h*b.q)*x+np.sqrt(2*b.h)*(z+u[:,None]*B0+v[:,None]*B1)
    raw=fn(x,y)
    p=b.leg(x,y,raw)[0]
    # p[:,0] is field-odd, p[:,1] field-even. The .0026 is inside R.
    w=np.exp(.5*b.norm(x)-Ux)
    e,o=density(x).transpose(1,0,2)[:,:,::-1]
    wp=np.clip(1+e+o,-8,8)
    wm=np.clip(1+e-o,-8,8)
    ae,ao=[a.reshape(n,4,4).mean(1) for a in ((wp+wm)/2,(wp-wm)/2)]
    y=-w*(ae*p[:,1]+ao*p[:,0]).mean(1)
    return y,abs(raw[2]),w,-w*p[:,1].mean(1)
def run(j,fn,formal):
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([seed if formal else 49231166,j])))
    x,margin,w,plain=[np.concatenate(t) for t in zip(*(sample(rng,128,fn) for k in range(64)))]
    clipped=np.minimum(1.2,x+2e-9+abs(x)*1e-7)
    bad=margin<2.e-9
    clipped[bad]=1.2
    a=np.log1p(-.8*clipped)
    assert len(x)==8192 and np.all(abs(a)<10)
    sums=np.floor((a-2.e-12)*2**44).astype(np.int64)
    return dict(j=j,sha=sha256(sums.tobytes()).hexdigest(),total=sums.sum(),bad=bad.sum(),minimum=margin.min(),avg=x.mean(),ms=x@x/len(x),unweighted=plain.mean(),w=w.mean(),mx=x.max(),mn=x.min())
def check(pack,formal):
    n=N if formal else 8192
    assert np.array_equal(pack['j'],np.arange(n//8192))
    z=sum(map(int,pack['total']))
    v=(9-F(z,2**44))/(n*F(4,5))
    print('n,min margin,guards',n,min(pack['minimum']),sum(pack['bad']))
    print('mean, unweighted, w',*[pack[k].mean() for k in ('avg','unweighted','w')])
    print('raw RMS,max,min',np.sqrt(pack['ms'].mean()),pack['mx'].max(),pack['mn'].min())
    print('log sum,upper',z,float(v))
    return v
if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='check':
        with np.load(here/'mean.npz') as ar:check(ar,True)
    else:
        assert mode in ('formal','pilot')
        meta,fn=b.force.prepare()
        formal=mode=='formal'
        if not formal:
            x=b.aux(np.random.default_rng(4690218),128)/np.sqrt(b.q)
            print('density max deviation',np.max(abs(density(x)-weak.density(x)[:,:,:16])))
        now=time.perf_counter()
        rows=[run(i,fn,formal) for i in range(N//8192 if formal else 1)]
        print('sec',time.perf_counter()-now)
        d={k:np.array([r[k] for r in rows]) for k in rows[0]}
        if formal:np.savez_compressed(here/'mean.npz',**d)
        check(d,formal)
