"""Compact gradient/skew correction of the exact first Hodge residual R1.
Independent actual passive Gibbs fields; no active data, no certified moment."""
from passive_hodge_trial import *
from passive_mehler_potential import Potential,calc_b
from passive_second_hodge_trial import F1v
from passive_second_residual_fit import regfit
Q=Potential(3.5)
def collect3(rng,n):
    X,p=sample(rng,n);rows=[]
    for x in np.array_split(X,(n+31)//32):
        b,B,odd,F,ga,pcount=make(x)
        h,dh,L=odd;R=-F1v(Q,x,Q.C(x));h0,g0=Q.h0(x);h1,g1=Q.h1(x)
        delta=Q.R0(x)-g1-R # exact δ_mu F1
        z=x[:,i0].real
        # extend the existing gradient library by generic odd*even scalar products.
        V=np.sum(abs(x)**2,axis=1);v1=np.sum(abs(x[:,K==9])**2,axis=1);gV=2*x;gv1=2*x*(K==9)
        factors=[(z*z,2*z[:,None]*np.eye(N)[i0]),(V,gV),(v1,gv1)]
        A=[dh]
        # include cubic/reused OU directions and all odd value features; cut rank via normalized Gram.
        for v,g in factors:
            A.append(dh*v[:,None,None]+h[:,:,None]*g[:,None,:])
        G=np.concatenate(A,axis=1)
        # Existing F0 polynomial skew-divergence basis plus F1 constant and three
        # exact polynomial envelope scalar multipliers; F1 action remains exact finite quadrature.
        S=[F,delta[:,None,:]]
        for v,g in factors:S.append((v[:,None]*delta+F1v(Q,x,g))[:,None,:])
        S=np.concatenate(S,axis=1)
        rows.append((X[:0],R,G,S))
        print('batch',len(rows),'train size',n,flush=True)
    return [np.concatenate([r[i]for r in rows])for i in [1,2,3]],p
def run(seed=202612270651,n=192,held=192):
    rng=np.random.default_rng(seed);t=time.time();(R,G,S),p=collect3(rng,n);(r,g,s),q=collect3(rng,held)
    rows=[]
    for name,X,Y in [('gradient',G,g),('gradient_skew',np.concatenate([G,S],axis=1),np.concatenate([g,s],axis=1))]:
        for cut in [1e-4,1e-6,1e-8]:
            c,rank=regfit(X,R,cut);tr=np.linalg.norm(R-np.einsum('bfi,f->bi',X,c),axis=1)
            err=np.linalg.norm(r-np.einsum('bfi,f->bi',Y,c),axis=1)
            rows.append(dict(name=name,cut=cut,rank=rank,train=stats(tr),held=stats(err),coeff=c.tolist()))
            print(name,cut,rank,stats(err),flush=True)
    out=dict(scope='third compact exact gradient/skew representation, actual independent Gibbs numerical held residual only',seed=seed,n_train=n,n_held=held,proposals=[p,q],base_R1=stats(np.linalg.norm(r,axis=1)),gradient_features=G.shape[1],skew_features=S.shape[1],rows=rows,elapsed=time.time()-t)
    (here/'passive_third_hodge_compact.json').write_text(json.dumps(out,indent=2)+'\n');print({**out,'rows':[{k:v for k,v in x.items()if k!='coeff'}for x in rows]},flush=True)
if __name__=='__main__':run()
