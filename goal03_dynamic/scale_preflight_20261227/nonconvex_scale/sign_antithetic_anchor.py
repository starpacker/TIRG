"""Diagnostic for Gaussian-mixture upper via common reversible OU anchor.
Actual active ±g with h_ext=0, OU only reference. Finite-burn fixed-step, no physical KL."""
from trapezoid_kernel import *
def run(seed=202612270593,n=20,h=.004,burn=2.,sample=2.):
    P=TrapChain(h=h);M=TrapChain(h=h);M.model.g=-M.model.g;M.model.b=-M.model.b
    rng=np.random.default_rng(seed);start=time.time();U=realnoise(rng,n,P.N)/np.sqrt(P.q);X=U.copy();Y=U.copy();X[:,P.model.i0]+=P.model.b[0];Y[:,P.model.i0]-=P.model.b[0]
    ix=[P.model.idx[k]for k in [(1,0,0),(1,1,0),(1,2,0)]];sig=np.sqrt(np.array([.0007476619160650642,.00043839161449976796,.0002236587457687685]))
    movies=[]
    for j in range(round((burn+sample)/h)):
        z=realnoise(rng,n,P.N)
        X=P.solve(P.mean(X)+P.c*z);Y=M.solve(M.mean(Y)+M.c*z);U=P.a*U+P.c*z
        if j>=round(burn/h):movies.append(np.stack([X[:,ix],Y[:,ix],U[:,ix]],axis=1))
        if (j+1)%round(1/h)==0:print(seed,(j+1)*h,time.time()-start,flush=True)
    A=np.array(movies)
    # whiten proper complex noise as two real coords, Var per real = sigma²/2
    e=(A[:,:,0]+A[:,:,1])/2-A[:,:,2];d=(A[:,:,0]-A[:,:,1])/2
    e2=2*np.sum(abs(e/sig)**2,axis=-1);d2=2*np.sum(abs(d/sig)**2,axis=-1)
    # physical frame .004, 5-frame norm squared; average per independent chain
    E=sum(e2[i:len(e2)-4+i]for i in range(5));D=sum(d2[i:len(d2)-4+i]for i in range(5))
    out=dict(scope='finite-burn active antithetic ±g and reversible OU reference; diagnostic coupling shifts in detector-noise metric; no stationary/continuum or KL bound',seed=seed,n=n,h=h,burn=burn,sample=sample,even_movie_norm2_quantiles=np.quantile(E,[0,.05,.25,.5,.75,.95,1]).tolist(),odd_movie_norm2_quantiles=np.quantile(D,[0,.05,.25,.5,.75,.95,1]).tolist(),even_movie_norm2_mean=float(E.mean()),odd_movie_norm2_mean=float(D.mean()),even_per_chain=E.mean(0).tolist(),odd_per_chain=D.mean(0).tolist(),elapsed=time.time()-start)
    (here/'sign_antithetic_anchor.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(here/f'sign_anchor_{seed}.npz',e2=e2,d2=d2)
    print(json.dumps(out),flush=True)
if __name__=='__main__':run()
