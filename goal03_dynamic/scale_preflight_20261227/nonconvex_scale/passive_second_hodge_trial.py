"""Approximate centered second weak-score potential from exact skew decomposition.
Actual independent original passive Gibbs fields. No physical KL claim."""
from passive_mehler_potential import *
from scipy.linalg import eigh
from pathlib import Path
def F1v(Q,X,v,extra=0):
    out=np.zeros_like(X)
    for p in [3,5]:
        n=(p*int(K.max()/9)+2)//2+extra;beta=p*Q.m/9-1
        nodes,weights=roots_jacobi(n,0,beta);u=(nodes+1)/2;w=weights*2**(-beta-1)/9
        for ui,wi in zip(u,w):out+=wi*Q.deriv_poly(X,v,ui,p)
    return out
Q=Potential(3.5);c=41.2
def make2(X):
    b,B,DB,Bz,F=calc_b(X);h0,dh0=Q.h0(X);h1,dh1=Q.h1(X)
    hc=h0+h1+c*Bz;gc=dh0+dh1+c*DB;a=b-dh0-dh1
    R1=-F1v(Q,X,Q.C(X));gF=Q.sk.act(X,gc)+F1v(Q,X,gc)
    Rell=-gF+hc[:,None]*R1
    j=hc[:,None]*a
    _,_,odd,even=features(X);hval,G,L=even
    # Skew fields F0_m multiplied by low-degree odd potentials; div_mu(PF)=P div_mu F+F grad P.
    z=X[:,i0].real;ps=[z,z**3,hc];gs=[np.zeros_like(X),np.zeros_like(X),gc];gs[0][:,i0]=1;gs[1][:,i0]=3*z*z
    for k in [9,18,45,81]:
        mask=K==k;g=2*z[:,None]*X*mask;v=np.sum(abs(X[:,mask])**2,axis=1);g[:,i0]+=v;ps.append(z*v);gs.append(g)
    ps=np.array(ps).T;gs=np.stack(gs,axis=1)
    F=[]
    for sk in SK:
        dmu=sk.act(X,B)+sk.div
        F.append(ps[:,:,None]*dmu[:,None,:]+sk.act(X,gs))
    R=np.concatenate(F,axis=1)
    # direct scalar Poisson source; contains first trial error, not true target
    s=dot(a,gc)
    return j,Rell,even,R,s,hc,R1,gc,a
def collect(rng,n):
    X,p=sample(rng,n);rows=[make2(x)for x in np.array_split(X,(n+31)//32)]
    out=[]
    for i in range(len(rows[0])):
        if i==2:out.append(tuple(np.concatenate([r[i][j]for r in rows])for j in range(3)))
        else:out.append(np.concatenate([r[i]for r in rows]))
    return out,p
def coef(G,y):
    g=G.transpose(1,0,2).reshape(G.shape[1],-1);M=(g.conj()@g.T).real;v=(g.conj()@y.reshape(-1)).real;sc=np.sqrt(np.diag(M));H=M/sc[:,None]/sc
    la,V=eigh(H);take=la>1e-10*la[-1];co=V[:,take]@((V[:,take].T@(v/sc))/la[take]);return co/sc,int(take.sum())
def run(seed=202612270621,n=384,held=384):
    t=time.time();rng=np.random.default_rng(seed)
    T,p=collect(rng,n);Y,q=collect(rng,held);j,R,even,F,s,hc,R1,gc,a=T;G=even[1]
    configs=[]
    from physical_weak_score_galerkin import fit as scalarfit; x,r=scalarfit(even[2],s);configs.append(('scalar_Poisson_LS',x,None,r))
    x,r=coef(G,j);configs.append(('direct_current_projection',x,None,r))
    x,r=coef(G,R);configs.append(('skew_reduced_projection',x,None,r))
    x,r=coef(np.concatenate([G,F],axis=1),R);configs.append(('skew_reduced_joint',x[:G.shape[1]],x[G.shape[1]:],r))
    j,R,even,F,s,hc,R1,gc,a=Y;out=[]
    for name,x,fc,rank in configs:
        ell,de,L=apply(even,x);rvec=R-de if fc is None else R-de-np.einsum('bfi,f->bi',F,fc)
        out.append(dict(name=name,rank=int(rank),ell_coef=x.tolist(),skew_coef=fc.tolist()if fc is not None else None,residual_vector=stats(np.linalg.norm(rvec,axis=1)),scalar_trial_residual=stats(s-L),grad_ell=stats(np.linalg.norm(de,axis=1)),current_after_grad=stats(np.linalg.norm(j-de,axis=1))))
    result=dict(scope='physical original passive Gibbs independent fields; centered second potential approximation and exact skew reduction, empirical residuals only',seed=seed,n_train=n,n_held=held,proposals=[p,q],reference_mass=Q.m,c=c,raw_current=stats(np.linalg.norm(j,axis=1)),skew_reduced_current=stats(np.linalg.norm(R,axis=1)),first_residual=stats(np.linalg.norm(R1,axis=1)),h_centered=stats(hc),a=stats(np.linalg.norm(a,axis=1)),rows=out,elapsed=time.time()-t)
    (here/'passive_second_hodge_trial.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({**result,'rows':[{k:v for k,v in row.items()if not k.endswith('coef')}for row in out]},indent=2),flush=True)
if __name__=='__main__':run()
