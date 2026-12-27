"""Use exact cancellation of stationary h² and centered conservative response in the dual witness.
Static orbit average, diagnostic true passive Gibbs draws; no physical sign cert."""
from fixed_witness_orbit_stein import *
def buildnew(W):
    P=static_polys(W);M0=defaultdict(float,build_active(W))
    for d in W.terms:
        wd=tuple(sorted(map(int,d['ix'][0])));co=d['c4']/rate(wd)
        for v,z in Bact(wd):M0[v]+=co*z
    P['chiM']=avg(raw_poly(inv(M0)))
    # An optional exact radial Stein replacement; evaluate on held but keep unmodified estimator primary.
    rawrad={w:-.5*c*c*len(w)*z for w,z in P['psi'].items()if w}
    wk=raw_to_wick_local(rawrad);P['rad']=rawrad;P['eta']=raw_poly(inv(wk));P['radconst']=float(wk.get((),0.))
    return P
def raw_to_wick_local(raw):
    out=defaultdict(float)
    for w,z in raw.items():
        for u,co in raw_wick(w).items():out[u]+=z*co*(-1)**((len(w)-len(u))//2)
    return out
def direct_new(X,P,offset):
    S=SecondLead(3.5,41.2);fit=np.array(json.loads((here/'passive_second_residual_fit.json').read_text())['rows'][0]['coeff'])
    b,B,DB,Bz,F=calc_b(X);h0,d0=S.h0(X);h1,d1=S.h1(X);hc=h0+h1+c*Bz;gc=d0+d1+c*DB;bc=b+c*DB
    ell,de,_=S.eval(X,S.C(X));_,_,odd,even=features(X);e2,de2,_=apply(even,fit);ell+=e2;de+=de2
    kc=ell-.25*c*c*np.sum(abs(X)**2,axis=1)+.5*hc*hc-offset;Cv=Cvec_local(X)
    _,drad=eval_raw(X,P['psi'],-.5*c*c*X);_,pc=eval_raw(X,P['psi1'],Cv);_,bsp=eval_raw(X,P['psi1'],bc)
    _,dh=eval_raw(X,P['chiM'],gc);_,cc=eval_raw(X,P['chiM'],Cv);_,xc=eval_raw(X,P['xi'],Cv)
    _,rad_corr=eval_raw(X,P['eta'],Cv)
    # exact static representation of Abar2 + Rell·∇ψbar; same dynamic correction as old.
    static=np.c_[drad,dh+hc*(cc+bsp),P['const2']+xc,kc*(P['constp']+pc)]
    oldtotal=2*static.sum(1);alt=oldtotal+2*(P['radconst']+rad_corr-drad)
    return np.c_[static,oldtotal,alt]
def run(seed=202612270636,n=384):
    import time
    t=time.time();W=Duhamel(RefChain(.001));P=buildnew(W);print('built', {k:len(v)for k,v in P.items()if isinstance(v,dict)},time.time()-t,flush=True)
    rng=np.random.default_rng(seed);X,p=sample(rng,n)
    offset=json.loads((here/'fixed_witness_static_stein.json').read_text())['independent_center_offset'];rows=[]
    for j,x in enumerate(np.array_split(X,(n+31)//32)):
        rows.append(direct_new(x,P,offset))
        if j%3==2:print('batch',j+1,time.time()-t,flush=True)
    A=np.concatenate(rows);names=['radial','h_M','u2','k_residual','new_total','new_radial_stein'];out=dict(scope='original physical passive Gibbs static diagnostic, exact cancellation+orbit control, previous dynamic correction unchanged; no strict weak coefficient',seed=seed,n=n,proposals=p,terms=[dict(name=name,mean=float(v.mean()),SE=float(sd(v)/np.sqrt(n)),RMS=float(np.mean(v*v)**.5))for name,v in zip(names,A.T)],elapsed=time.time()-t)
    if seed==202612270636:
        old=2*np.load(here/'fixed_witness_orbit_stein_202612270636.npz')['rows'].sum(1);d=A[:,4]-old;out['paired_old_difference']=float(d.mean());out['paired_old_SE']=float(sd(d)/np.sqrt(n))
    (here/f'fixed_witness_stationary_cancel_stein_{seed}.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(here/f'fixed_witness_stationary_cancel_stein_{seed}.npz',rows=A);print(out,flush=True)
if __name__=='__main__':run()
