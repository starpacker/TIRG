"""Independent scalar pairs from the analytic Gaussian law. No dynamics are stepped."""
import numpy as np
from pooled import estimate

allocation={3:[.08,.04,.55,.33],7:[.08,.03,.01,.53,.32,.03]}
h=2.7
sigma=.4
target=2*1.7*.9**2/.7
sizes=(30000,120000,480000)
trials=100

def parameters(n):
    k=2*np.pi*np.arange(n)/n
    eig=1.1+.3*(2-2*np.cos(k))
    var=(1/eig).mean()+sigma**2
    # Average conjugate frequencies with identical relaxation rates.
    return var,[(eig[l],2 if l else 1,k[l]) for l in range(n//2+1)]

def draw(n,N,rng):
    strata={}
    var,modes=parameters(n)
    q=len(allocation[n])//2
    for idx,frac in enumerate(allocation[n]):
        count=round(frac*N)
        r=idx%q
        dyn=idx>=q
        t=rng.uniform(0,h,count) if dyn else np.zeros(count)
        angle=(2*rng.integers(0,2,count)-1)*np.pi/6
        cross=sum(mult*np.cos(k*r)/(n*eig)*np.exp(-.7*eig*t)*np.cos(.9*eig*t-angle)
                  for eig,mult,k in modes)
        y=rng.normal(size=count)*np.sqrt(var)
        z=y*cross/var+rng.normal(size=count)*np.sqrt(var-cross**2/var)
        strata[dyn,(r,)]=np.column_stack((t,y,z))
    assert sum(len(x) for x in strata.values())==N
    return strata

def experiment(n,N,rep=trials):
    rng=np.random.Generator(np.random.PCG64(np.random.SeedSequence([20270101,n,N])))
    a=[]
    invalid=0
    for _ in range(rep):
        data=draw(n,N,rng)
        try:
            out=estimate(data,1,n,h,sigma)
            s=out['entropy_density_raw']
            assert np.isfinite(s)
        except (np.linalg.LinAlgError,ValueError):
            s=0.
            invalid+=1
        a.append(s)
    err=np.array(a)/target-1
    return invalid,err

if __name__=='__main__':
    print("ring records trials fallback rel_bias rel_sd rel_rmse median_abs_rel within_10pct")
    for N in sizes:
        for n in sorted(allocation):
            failures,e=experiment(n,N)
            print(n,N,len(e),failures,*(f"{a:.5f}" for a in
                [e.mean(),e.std(ddof=1),np.sqrt((e**2).mean()),np.median(abs(e)),(abs(e)<=.1).mean()]),
                  flush=True)
