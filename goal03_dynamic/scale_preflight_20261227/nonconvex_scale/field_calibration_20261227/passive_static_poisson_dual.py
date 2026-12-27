"""Static-only passive Poisson cross-response development from existing R4 iid fields.
No new sampling or time-arrow. Empirical residuals NOT strict physical L2 bounds.
"""
from field_static_preflight import *
from scipy.linalg import lstsq
import json
from pathlib import Path
def dot(x,y):return np.sum((x.conj()*y).real,axis=-1)
def features(M,X,r,c):
    K=M.K;u=M.u;i0=M.i0;F,KF=M.field(np.stack([X,X*K]));b=M.modes(F*KF)-.5*K*M.modes(F*F);q=b.copy();q[:,i0]-=c
    B=-(K+r)*X-u*M.modes(F**3)/6
    z=X[:,i0].real;Y=X.copy();Y[:,i0]=0;U,V=M.field(np.stack([Y,K*Y]))
    # tuple val, L, dir_q, gradient
    def pak(v,g,lap):return (v,lap+dot(g,B),dot(g,q),g)
    def mul(A,D):
        v,L,d,g=A;w,Q,e,h=D
        return (v*w,v*Q+w*L+2*dot(g,h),v*e+w*d,v[:,None]*h+w[:,None]*g)
    zpow=[]
    for p in [1,3,5]:
        g=np.zeros_like(X);g[:,i0]=p*z**(p-1);zpow.append(pak(z**p,g,p*(p-1)*z**(p-2) if p>1 else z*0))
    E=[]
    for k in np.unique(K[K>0]):
        g=2*X*(K==k);E.append(pak(dot(g,X)/2,g,2*np.count_nonzero(K==k)+z*0))
    cols=list(zpow)
    for Z in zpow[:2]:cols.extend(mul(Z,e)for e in E)
    for i,e in enumerate(E):
        for d in E[i:]:cols.append(mul(zpow[0],mul(e,d)))
    for p in range(4):
        f=U**(3-p)*V**p;g=np.zeros_like(X)
        if p<3:g+=(3-p)*M.modes(U**(2-p)*V**p)
        if p>0:g+=p*K*M.modes(U**(3-p)*V**(p-1))
        g[:,i0]=0;cols.append(pak(f.mean(axis=(-3,-2,-1)),g,z*0))
    vv,ll,qq=[np.stack([x[k]for x in cols],axis=1)for k in range(3)]
    return vv,ll,qq,z,-dot(B,q)
def run(path):
    r=-.170406427386246;c=250.7931519592101;R=4;M=FieldModel(R,[(r,0)],1)
    X=np.load(path)['X'];assert len(X)>=2048;X=X[:2048];st=time.time()
    v,L,q,z,d=[np.concatenate(a,axis=0)for a in zip(*(features(M,x,r,c)for x in np.array_split(X,64)))]
    n=1024;norm=np.sqrt(np.mean(L[:n]**2,axis=0));assert np.all(norm>0)
    ps=lstsq(-L[:n]/norm,z[:n],cond=1e-10)[0]/norm
    hs=lstsq(-L[:n]/norm,d[:n],cond=1e-10)[0]/norm
    rz=z[n:]+L[n:]@ps;rd=d[n:]+L[n:]@hs
    first=q[n:]@ps;second=(v[n:]@hs)*rz;est=first+second
    # empirical ONLY: product error heuristic with exact proven gap, because residual norms not enclosed
    gap=1.36869680;heur=np.sqrt(np.mean(rz**2)*np.mean(rd**2))/gap
    out=dict(scope='development/diagnostic split from previously acquired R4 passive Gibbs root823, no independent validation or strict residual norm',
        R=R,r=r,center=c,n_train=n,n_diagnostic=len(est),basis_size=len(ps),dual_point=float(est.mean()),nominal_SE=float(est.std(ddof=1)/np.sqrt(len(est))),first=float(first.mean()),correction=float(second.mean()),
        primal_residual_RMS=float(np.sqrt(np.mean(rz**2))),dual_residual_RMS=float(np.sqrt(np.mean(rd**2))),empirical_residual_product_over_gap=float(heur),Hprime_eff_diagnostic=float(-c-est.mean()/.3622909428265131),elapsed=time.time()-st)
    p=here/'R4_passive_static_poisson_dual_dev';p.with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(p.with_suffix('.npz'),psi=ps,h=hs,first=first,second=second,rz=rz,rd=rd);print(out,flush=True)
if __name__=='__main__':
    import sys;run(sys.argv[1])
