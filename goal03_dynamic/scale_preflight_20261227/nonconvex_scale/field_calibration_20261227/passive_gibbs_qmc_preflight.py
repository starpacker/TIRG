"""Deterministic/scrambled quasi-Monte-Carlo quadrature of known passive Gibbs density.
No physical simulation, no acquired observations or time order; no active target data."""
from static_drift_moment_diagnostic import *
from scipy.stats import qmc
from scipy.special import ndtri
from scipy.special import logsumexp
HERE=Path(__file__).parent
ROOTS=(202612281701,202612281702)
def proposal(M,power,root,m=None,H0=0.):
    m=float(M.m[0])if m is None else m
    v=qmc.Sobol(M.N,scramble=True,seed=root).random_base2(power)
    r=ndtri(np.clip(v,1e-15,1-1e-15));z=np.empty_like(r,dtype=complex);n=M.i0
    z[:,n]=r[:,n];z[:,n+1:]=(r[:,n+1:]+1j*r[:,n-1::-1])/np.sqrt(2);z[:,:n]=z[:,n+1:][:,::-1].conj()
    X=z/np.sqrt(M.K+m)
    # remove known Gaussian quadratic weight; H0 field optionally included exactly, default zero parity reference.
    lw=[]
    for i in range(0,len(X),32):
        Y=X[i:i+32];F=M.field(Y)
        lw.append(.5*(m-float(M.rs[0]))*np.sum(abs(Y)**2,axis=1)-M.u*np.mean(F**4,axis=(-3,-2,-1))/24+H0*Y[:,n].real)
    return X,np.concatenate(lw),m
def summary(M,X,lw):
    w=np.exp(lw-logsumexp(lw));ess=1/(w@w)
    s0=np.dot(abs(X[:,M.i0])**2,w);s1=np.dot(np.mean(abs(X[:,M.K==9])**2,axis=1),w)
    return dict(ESS=float(ess),max_weight=float(w.max()),logZrel=float(logsumexp(lw)-np.log(len(w))),S0=float(s0),S1=float(s1),xi_over_L=float(np.sqrt(max(s0/s1-1,0))/(2*np.pi)))
def main():
 for R in PARAM:
    M=FieldStrang(R,PARAM[R][0],0.,H).model
    rows=[]
    for root in ROOTS:
        X,lw,m=proposal(M,12,root);v={str(2**p):summary(M,X[:2**p],lw[:2**p])for p in (9,10,11,12)}
        rows.append(dict(seed=root,m=m,levels=v))
        print(R,root,'ESS',[(n,round(q['ESS'],1),round(q['xi_over_L'],4))for n,q in v.items()],flush=True)
    (HERE/f'R{R}_passive_qmc_preflight.json').write_text(json.dumps(dict(R=R,scope='known Gibbs integral scrambled Sobol quadrature, zero-H even reference with actual calibrated r,u; no physical trajectory/acquisition; not actual active xi, no rigorous integration error',rows=rows),indent=2)+'\n')
if __name__=='__main__':main()
