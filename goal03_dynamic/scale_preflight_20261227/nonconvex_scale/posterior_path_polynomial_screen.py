"""True passive likelihood on conditional stationary OU bridges, feasibility only.
No active physical calls, no source adjustment, no exact continuum-integration claims."""
from passive_camera_density_jensen import *
from scipy.special import gammaln
T=.016;dt=.0005;times=np.linspace(0,T,round(T/dt)+1);frames=np.arange(5)*.004
def ou_path(rng,n,J,c=None):
    X=np.empty((len(times),n,N),complex);X[0]=realnoise(rng,n,N)/np.sqrt(J.q)
    e=np.exp(-J.q*dt);s=np.sqrt(-np.expm1(-2*J.q*dt)/J.q)
    for i in range(1,len(times)):X[i]=e*X[i-1]+s*realnoise(rng,n,N)
    if c is None:return X
    # exact conditional Gaussian bridge correction on this grid (Matheron).
    ix=np.round(frames/dt).astype(int);raw=X[ix][:,:,camera].transpose(1,2,0)
    noise=(rng.normal(size=raw.shape)+1j*rng.normal(size=raw.shape))/np.sqrt(2)
    raw+=noise*np.sqrt(noises)[None,:,None]
    for k,i in enumerate(camera):
        cross=np.exp(-J.q[i]*np.abs(times[:,None]-frames[None,:]))/J.q[i]
        X[:,:,i]+=(cross@J.Sin[k]@(c[:,k,:]-raw[:,k,:]).T)
        X[:,:,N-1-i]=X[:,:,i].conj()
    return X
def scoreJ(X,J):
    F,KF=M.field(np.stack([X,J.q*X]));norm=np.sum(abs(X)**2,axis=-1)
    H=(J.m-1)*norm/2-(F**4).mean(axis=(-3,-2,-1))/24
    C=(J.m-1)*X-M.modes(F**3)/6
    W=-(J.m-1)*N/2+N*norm/4+(J.q*X.conj()*C).real.sum(axis=-1)/2-(abs(C)**2).sum(axis=-1)/4
    return H,W
def batch(rng,n,J,c=None):
    Y=ou_path(rng,n,J,c)
    H,W=scoreJ(Y.reshape(-1,N),J);H=H.reshape(len(times),n);W=W.reshape(len(times),n)
    return (H[0]+H[-1])/2+np.trapz(W,dx=dt,axis=0)
def stable(x):
    return dict(mean=float(x.mean()),sd=float(x.std()),quantiles=np.quantile(x,[0,.001,.01,.05,.5,.95,.99,.999,1]).tolist())
def run():
    rng=np.random.default_rng(202612270645);rows=[]
    for m in [1.75,2.974]:
        J=Jensen(m);L=[];n=1536
        for j in range(n//16):L.extend(batch(rng,16,J))
        L=np.array(L);center=float(np.median(L));Y=np.exp(L-center);ess=Y.mean()**2/(Y*Y).mean()
        # algebraic exponential expansion screen; no population guarantee, held vs center median.
        X=L-center;Ps=[];p=np.ones_like(X);term=p.copy()
        for k in range(1,13):
            term*=X/k;p+=term
            if k in [1,2,3,4,6,8,10,12]:Ps.append(dict(deg=k,absolute_L2=float(np.mean((p-Y)**2)**.5),relative_L2=float(np.mean((p-Y)**2)**.5/np.mean(Y*Y)**.5),max_abs=float(np.max(abs(p-Y)))))
        # fixed conditional reference observations, same exact actual noisy camera covariance.
        C=(rng.normal(size=(16,3,5))+1j*rng.normal(size=(16,3,5)))/np.sqrt(2);C=np.einsum('kij,bkj->bki',J.L,C)
        conditional=[]
        for c in C:
            l=batch(rng,128,J,np.repeat(c[None],128,axis=0));e=np.exp(l-l.max())
            conditional.append(dict(J_mean=float(l.mean()),J_sd=float(l.std()),J_min=float(l.min()),J_max=float(l.max()),ess=float(e.mean()**2/(e*e).mean())))
        rows.append(dict(m=m,n=n,log_weight=stable(L),center=center,ess=ess,relative_R_L2=float(1/np.sqrt(ess)),exp_polynomial=Ps,conditional=conditional))
        print(m,rows[-1],flush=True)
    Path(__file__).with_suffix('.json').write_text(json.dumps(dict(scope='exact Gaussian grid posterior, actual passive likelihood evaluated by finite grid trapezoid; diagnostics only; no active/physical samples',seed=202612270645,dt=dt,rows=rows),indent=2)+'\n')
if __name__=='__main__':run()
