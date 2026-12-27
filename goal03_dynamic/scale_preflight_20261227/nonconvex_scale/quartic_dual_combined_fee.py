"""Combined two-stage dual source gradient and residual metric fee.
Frozen dyadic Galerkin coefficients, exact interval first Poisson conversion.
Final strict fee requires sparse and whitening audit receipts."""
from certify_quartic_dual_sparse import *
from scipy.sparse import vstack
from math import sqrt
def run10():
    t=time.time();ws,A,rot,L=run();W=A@L;Z=np.load(here/'quartic_dual_galerkin_correction.npz');coef=Z['coef'];sel=[tuple(int(k)for k in w[:r])for w,r in zip(Z['words'],Z['rank'])]
    cache={};index={};rates=[];J=[];err=0;entries=0
    def canonical(w):
        if w in cache:return cache[w]
        words={tuple(sorted(g[list(w)]))for g in rot};a=min(words);val=(a,len(words))
        for z in words:cache[z]=val
        return val
    def pos(w):
        if w not in index:index[w]=len(index);rates.append(float(sum(qnew[k]for k in w)))
        return index[w]
    # J maps old orbit coefficients to new normed dual potential basis; exact outward per entry.
    K={};E={}
    for j,w in enumerate(ws):
        P=defaultdict(lambda:(0,0));norm=I(1/sum(qold[k]for k in w))
        for u,v in conv(w):
            a,m=canonical(u);r=mul(mul(v,norm),wt(u,m));P[a]=add(P[a],r)
        for u,r in P.items():
            i=pos(u);c=float(F(r[0]+r[1],2*D));K[i,j]=c;v=I(F(c));e=max(abs(r[0]-v[1]),abs(r[1]-v[0]));err+=e*e;entries+=1
    S=np.array([pos(w)for w in sel])
    J=np.zeros((len(index),len(ws)))
    for (i,j),v in K.items():J[i,j]=v
    # Rate sqrt is a dyadic approximation to exact rational sqrt; conservative norm bound later.
    grad=J.copy();grad[S]+=coef;G=np.sqrt(np.array(rates))[:,None]*grad
    U=G@W;hs=np.linalg.norm(U);op=np.linalg.svd(U,compute_uv=False)[0]
    # Two dual residual metric compute directly (no Gram cancellation).
    T=load_npz(here/'quartic_joint_dual_orbit_sparse.npz');P=load_npz(here/'quartic_dual_galerkin_D.npz');Ntot=P.shape[0];C=coef@W
    rr=0.;base=0.;corr=0.
    for j in range(0,Ntot,2048):
        v=P[j:j+2048]@C;z=np.zeros_like(v)
        if j<T.shape[0]:
            z0=T[j:min(j+2048,T.shape[0])]@W;z[:len(z0)]=z0
        rr+=np.linalg.norm(z-v)**2;base+=np.linalg.norm(z)**2;corr+=np.linalg.norm(v)**2
    # Norm arithmetic allowances: sparse coefficient audits + tensor products.
    out=dict(scope='two-stage dual combined source and residual; numerical values before complete outward fee',J_rows=len(index),J_entries=entries,J_error_frobenius_upper=float(F(isqrt(err)+1,D)),max_rate=float(max(rates)),grad_HS=float(hs),grad_op=float(op),residual_HS=float(sqrt(rr)),base_HS=float(sqrt(base)),correction_HS=float(sqrt(corr)),R1_source_fee_using_HS=float(.508*sqrt(3.116814)*hs),epsilon_residual_fee_using_HS=float(.508*sqrt(3.116814)*sqrt(rr)),combined_HS_fee_candidate=float(.508*sqrt(3.116814)*(hs+sqrt(rr))),A_frob=float(np.linalg.norm(A)),L_frob=float(np.linalg.norm(L)),W_frob=float(np.linalg.norm(W)),coef_frob=float(np.linalg.norm(coef)),coefW_frob=float(np.linalg.norm(C)),T_frob=float(np.linalg.norm(T.data)),D_frob=float(np.linalg.norm(P.data)),J_frob=float(np.linalg.norm(J)),G_frob=float(np.linalg.norm(G)),elapsed=time.time()-t)
    (here/'quartic_dual_combined_fee.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run10()
