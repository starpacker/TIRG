"""Population checks and Neyman allocation for exactly soluble harmonic rings."""
import numpy as np
from check_pair import harmonic
from pooled import groups, obs, pooled_moments, solve

def design(n,h,b=.9,verbose=True,allocation=None):
    raw,w=harmonic(n,1.1,.3,.7,b,h,.4,angle30=True,raw_only=True)
    t,i,j,c,y,z=raw.T
    dist=abs((i+(i==2)*(n-3))-(j+(j==2)*(n-3)))
    dist=np.minimum(dist,n-dist)
    coeff=groups(1,n)
    strata={}
    weights={}
    for dyn in [False,True]:
        for tag in coeff:
            key=dyn,tag
            mask=(dist==tag[0])&((t>0)==dyn)
            strata[key]=raw[mask][:,[0,4,5]]
            weights[key]=w[mask]/w[mask].sum()
    G,M=pooled_moments(strata,1,n,h,.4,weights)
    coef=solve(G,M,1,h)
    truth=2*1.7*b*b/.7
    assert abs(coef["entropy_density_raw"]-truth)<1.e-8
    def answer(z):
        return solve(z[:6],z[6:].reshape(4,6),1,h)["entropy_density_raw"]
    x=np.r_[G,M.ravel()]
    def gradient(eps):
        return np.array([(answer(x+r*eps)-answer(x-r*eps))/(2*eps) for r in np.eye(len(x))])
    g=gradient(2.e-6)
    np.testing.assert_allclose(g,gradient(1.e-6),rtol=1.e-5,atol=1.e-6)
    sigs=[]
    for key,a in strata.items():
        dyn,tag=key
        t,y,z=a.T
        T=obs(y,z,coeff[tag],.4)
        psi=(np.column_stack([(t/h)[:,None]**r*T for r in range(4)])@g[6:]
             if dyn else T@g[:6])
        mu=weights[key]@psi
        sigs.append(np.sqrt(weights[key]@((psi-mu)**2)))
    sigs=np.array(sigs)
    opt=sigs/sigs.sum()
    if allocation is None:
        allocation=np.full_like(opt,1/len(opt))
    allocation=np.asarray(allocation)
    assert np.isclose(sum(allocation),1.) and np.all(allocation>0)
    tau=np.sqrt((sigs**2/allocation).sum())
    if verbose:
        print(f"n={n} window={h:.2f} sd={tau:.2f} n10={(tau/(.1*truth))**2:.0f} "
              f"optimal_sd={sigs.sum():.2f} n10_opt={(sigs.sum()/(.1*truth))**2:.0f} "
              + " ".join(f"{v:.4f}" for v in opt))
    return tau,opt

if __name__=="__main__":
    for d in (1,2,3):
        for R in (3,4,7):
            T=groups(d,R)
            np.testing.assert_array_equal(sum(T.values()),np.outer([1,0,1],[1,0,1]))
            assert all(np.allclose(C,C.T) for C in T.values())
    for n in (3,7):
        for h in (.45,.9,1.8,2.7,3.6):
            design(n,h)
        design(n,.45,b=-.9,verbose=False)
    print("PASS: displacement classes, full inversion and sample allocation")
