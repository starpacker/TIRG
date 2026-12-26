"""Independent widened active mass scan with alternate initial wells and actual mean-balance diagnostics."""
from active_calibration import *
def run2(seed,R,rs,n=4,h=.004,burn=6.,sample=10.):
    rng=np.random.default_rng(seed);M=Model(R,rs,n);start=time.time();X=M.initial(rng)
    # common draw but two negative initial well centers for a mixing screen.
    X[:,n//2:,M.i0]-=2*M.b[:,None]
    film=[];mom=[];stride=3
    for j in range(round((burn+sample)/h)):
        X=M.step(X,realnoise(rng,n,M.N),h)
        assert np.isfinite(X).all() and np.max(np.linalg.norm(X,axis=-1))<25
        if j>=round(burn/h) and (j-round(burn/h))%stride==0:
            film.append(X[...,np.r_[M.i0,np.flatnonzero(M.K==9)]].copy())
            F=M.field(X)
            mom.append(np.stack([X[...,M.i0].real,np.sum(abs(X)**2,axis=-1),np.sum(M.K*abs(X)**2,axis=-1),np.mean(F**3,axis=(-3,-2,-1))],axis=-1))
        if (j+1)%1000==0:print(R,seed,j+1,time.time()-start,flush=True)
    film=np.array(film);mom=np.array(mom);res=summary(film,h*stride)
    for i,(r,rr) in enumerate(zip(rs,res)):
        v=mom[:,i];b0,xx,kx,x3=v.mean(axis=(0,1));centerthird=x3-3*b0*xx+2*b0**3
        m0=r+M.u*xx/2;lhs=m0*b0-M.u*b0**3/3+M.u*centerthird/6;rhs=M.g*kx
        rr.update(actual_development_mean=b0,mean_square=xx,gradient_square=kx,third_central=centerthird,mean_jacobian_mass=m0,mean_balance_lhs=lhs,mean_balance_rhs=rhs,mean_balance_residual=lhs-rhs,chain_zero_means=v[...,0].mean(0).tolist(),chain_zero_variances=v[...,0].var(0).tolist())
    out=dict(scope='widened development active h=0 scan, mixed positive/negative starting means; finite burn, explicit exponential Euler, no invariant/continuum claim',R=R,κ=M.kap,N=M.N,rs=rs,g_eff=M.g,u_eff=M.u,h=h,burn=burn,sample=sample,chains=n,hartree_b=M.b.tolist(),hartree_m=M.m.tolist(),rows=res,seed=seed,elapsed=time.time()-start)
    np.savez_compressed(here/f'active_wide_{seed}.npz',film=film,mom=mom);print([(r['xi_over_L'],r['tau_first_shell'],r['mean_balance_residual'],r['chain_zero_means'])for r in res],flush=True);return out
if __name__=='__main__':
    out=run2(202612270563,4,[-6.,-4.,-2.5,-1.5,-.5,1.5],4,.004,6.,10.)
    (here/'active_wide.json').write_text(json.dumps(out,indent=2)+'\n')
