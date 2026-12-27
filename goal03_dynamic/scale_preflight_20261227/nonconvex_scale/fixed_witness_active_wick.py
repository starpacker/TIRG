"""Exact original centered active-first conditional Wick response under auxiliary OU.
Reference-only polynomial; physical passive response separately assessed."""
from fixed_witness_wick_resolvent import *
from fixed_witness_targeted_error import raw_grad
from passive_mehler_potential import Potential,calc_b
c=41.2
def build_active(W):
    out=defaultdict(float)
    for ix,pairs,pats in W.noise_terms:
        for t,w,_,_ in pats:
            t=np.array(t)*.004
            for i in range(4):
                ti=t[i];ki=ix[i]
                if ti<=0:continue
                rem=[k for k in range(4)if k!=i]
                # b_c constant term only at zero Fourier mode, camera excludes it.
                assert ki!=i0
                for nsel in range(3):
                    for sel in combinations(rem,nsel):
                        others=[j for j in rem if j not in sel];target=tuple(keys[ki]+sum((keys[ix[j]]for j in sel),np.zeros(3,int)))
                        ext=tuple(ix[j]for j in others);pref=w*factorial(2)/factorial(2-nsel)*np.prod([1/q[ix[j]]for j in sel]);paired=tuple((q[ix[j]],t[j])for j in sel);unpaired=tuple((q[ix[j]],t[j])for j in others)
                        cache={}
                        for wd,m in words(2-nsel,target):
                            Qb=sum(q[j]for j in wd);full=wd+tuple(N-1-ix[j]for j in sel);coef=(sum(K[j]for j in full)-K[ki]-c)/2
                            if Qb not in cache:cache[Qb]=integ(q[ki],ti,paired,unpaired,Qb)
                            out[tuple(sorted(wd+ext))]+=pref*m*coef*cache[Qb]
    return out
def independent(W,X,nq=12):
    # direct Gaussian conditional cross derivative of quadratic b_c(Y_s)
    d=W;nodes,weights=leggauss(nq);out=np.zeros(len(X));cache={}
    for lo,hi in zip(np.arange(4)*.004,np.arange(1,5)*.004):
        these=[p for p in d.pats if p[1][p[3]]>=hi-1e-14]
        for nd,wt in zip(nodes,weights):
            s=(lo+hi)/2+(hi-lo)*nd/2;Y=X*np.exp(-q*s);variance=-np.expm1(-2*q*s)/q;F,KF=M.field(np.stack([Y,K*Y]));b=M.modes(F*KF)-.5*K*M.modes(F*F)-.5*c*M.modes(F*F)
            b[:,i0]+=np.dot(K-c/2,variance)-c
            a0=np.zeros(len(X))
            for ix,t,w,i in these:
                ki=ix[i];rem=[j for j in range(4)if j!=i];res=np.zeros(len(X),complex)
                for k in range(3):
                    for sel in combinations(rem,k):
                        rem2=[j for j in rem if j not in sel]
                        if k==0:der=b[:,ki]
                        elif k==1:
                            l=ix[sel[0]];ii=M.idx.get(tuple(keys[ki]+keys[l]),None)
                            der=(K[l]+K[ii]-K[ki]-c)*Y[:,ii]if ii is not None else 0.
                        else:
                            l,m=[ix[j]for j in sel];der=(K[l]+K[m]-K[ki]-c)*float(np.all(keys[ki]+keys[l]+keys[m]==0))
                        cross=1.
                        for j in sel:
                            lam=q[ix[j]];cross*=(np.exp(-lam*abs(s-t[j]))-np.exp(-lam*(s+t[j])))/lam
                        key=tuple(ix[j]for j in rem2)
                        if key not in cache:cache[key]=W.initial_wick(X,key)
                        res+=der*cross*cache[key]*np.exp(-sum(q[ix[j]]*t[j]for j in rem2))
                a0+=w*np.exp(-q[ki]*(t[i]-s))*res.real
            out+=wt*(hi-lo)/2*a0
    return out
def run(seed=202612270632,n=192):
    rng=np.random.default_rng(seed);X,p=sample(rng,n);W=Duhamel(RefChain(.001));A=build_active(W);ar=raw_poly(A);val,_=eval_raw(X,ar);ref=independent(W,X[:8]);err=np.max(abs(val[:8]-ref));assert err<1e-15
    U,CG,P=build(W);pr=raw_poly(P);_,pg=W.polygrad(X);grad=pg+raw_grad(X,pr)
    b,B,DB,Bz,F=calc_b(X);bc=b+c*DB
    v=dot(bc,grad);target=v+val;out=dict(scope='exact centered active first OU response coefficient and targeted error multiplier, actual physical passive Gibbs fields; physical passive u1g difference unpriced',seed=seed,n=n,proposals=p,wick_coeff=len(A),raw_coeff=len(ar),active_first_RMS=float(np.mean(val*val)**.5),bc_grad_RMS=float(np.mean(v*v)**.5),target_combined_RMS=float(np.mean(target*target)**.5),correlation=float(np.corrcoef(val,v)[0,1]),independent_max_error=float(err))
    (here/'fixed_witness_active_wick.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run()
