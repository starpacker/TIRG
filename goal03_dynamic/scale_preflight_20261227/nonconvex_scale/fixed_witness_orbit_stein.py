"""Exact cubic spatial-orbit averaging of stationary static control integrands.
Frozen physical A witness expectation unchanged; no camera augmentation or active acquisition."""
from fixed_witness_static_stein import *
from itertools import permutations,product
def maps():
    idx=[]
    for p in permutations(range(3)):
        for s in product([-1,1],repeat=3):
            idx.append([M.idx[tuple(k[list(p)]*s)]for k in M.keys])
    return np.array(idx,int)
MAP=maps()
def avg(raw):
    out={};seen=set()
    for w in raw:
        if w in seen:continue
        if not w:orbit={()}
        else:orbit={tuple(sorted(v))for v in MAP[:,list(w)].tolist()}
        v=sum(raw.get(u,0.)for u in orbit)/len(orbit);seen.update(orbit)
        if abs(v)>1e-25:
            for u in orbit:out[u]=v
    return out
def static_polys(W):
    P=build2(W);U,CG,psi1=build(W)
    psi=raw_poly(psi1)
    for k,v in W.p.items():psi[k]=psi.get(k,0.)+v
    psi1r=raw_poly(psi1);chi=raw_poly(inv(P[1]));xi=raw_poly(inv(P[2]))
    return dict(psi=avg(psi),psi1=avg(psi1r),chi=avg(chi),xi=avg(xi),constp=float(U.get((),0.)+CG.get((),0.)),const2=float(P[2].get((),0.)))
def direct(X,polys,offset):
    S=SecondLead(3.5,41.2);fit=np.array(json.loads((here/'passive_second_residual_fit.json').read_text())['rows'][0]['coeff'])
    b,B,DB,Bz,F=calc_b(X);h0,d0=S.h0(X);h1,d1=S.h1(X);hc=h0+h1+c*Bz;gc=d0+d1+c*DB
    ell,de,_=S.eval(X,S.C(X));_,_,odd,even=features(X);e2,de2,_=apply(even,fit);ell+=e2;de+=de2
    kc=ell-.25*c*c*np.sum(abs(X)**2,axis=1)+.5*hc*hc-offset;gk=de-.5*c*c*X+hc[:,None]*gc;Cv=Cvec_local(X)
    _,dk=eval_raw(X,polys['psi'],gk);_,pc=eval_raw(X,polys['psi1'],Cv)
    _,dh=eval_raw(X,polys['chi'],gc);_,cc=eval_raw(X,polys['chi'],Cv);_,xc=eval_raw(X,polys['xi'],Cv)
    return np.c_[dk+kc*(polys['constp']+pc),dh+hc*cc,polys['const2']+xc]
def run(seed=202612270636,n=384):
    import time
    t=time.time();W=Duhamel(RefChain(.001));P=static_polys(W);print('orbit polynomial sizes',{k:len(v)for k,v in P.items()if isinstance(v,dict)},time.time()-t,flush=True)
    rng=np.random.default_rng(seed);X,p=sample(rng,n)
    offset=json.loads((here/'fixed_witness_static_stein.json').read_text())['independent_center_offset']
    # independent equivariance audit on two states: scalar/higher derivative invariance after rotation.
    a=direct(X[:2],P,offset);b=direct(X[:2][:,MAP[13]],P,offset)
    equiv=float(np.max(abs(a-b)));assert equiv<1e-10
    rows=[]
    for j,x in enumerate(np.array_split(X,(n+31)//32)):
        rows.append(direct(x,P,offset))
        if j%3==2:print('batch',j+1,time.time()-t,flush=True)
    A=np.concatenate(rows);tot=2*A.sum(1);ref=json.loads((here/'fixed_witness_static_stein.json').read_text())['terms'][-1];out=dict(scope='actual original passive Gibbs independent fields; exact cubic-orbit average of fixed camera expectation with previous static Stein identities, floating diagnostics only',seed=seed,n=n,proposals=p,orbit_size=len(MAP),equivariance_max_error=equiv,poly_sizes={k:len(v)for k,v in P.items()if isinstance(v,dict)},terms=[dict(name=name,mean=float(v.mean()),SE=float(sd(v)/np.sqrt(n)),RMS=float(np.mean(v*v)**.5))for name,v in zip(['k','h','second','combined'],np.c_[A,tot].T)],prior_independent_static_SE=ref['SE'],same_n_SE_ratio=float(ref['SE']/(sd(tot)/np.sqrt(n))),elapsed=time.time()-t)
    (here/'fixed_witness_orbit_stein.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(here/f'fixed_witness_orbit_stein_{seed}.npz',rows=A);print(out,flush=True)
if __name__=='__main__':run()
