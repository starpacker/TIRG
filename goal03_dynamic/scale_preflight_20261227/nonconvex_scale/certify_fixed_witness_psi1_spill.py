"""Exact coefficient intervals for first passive Duhamel resolvent ψ1 and centered active drift spill.
Gaussian comparison true passive moment upper, not physical camera coefficient."""
from certify_fixed_witness_linear_fee import *
import numpy as np
import certify_fixed_witness_linear_fee as core
core.np=np
def make_psi():
    d={};psi={};cl=F(1487,500)-1-sum(1/q for q in Q)/2
    for ix,t,w in frozen_terms():
        e=ex(-sum(Q[j]*tau for j,tau in zip(ix,t)));fac=w/sum(Q[j]for j in ix)
        lo,hi=e if fac>=0 else e[::-1];add(psi,tuple(sorted(ix)),bracket(lo*fac,hi*fac))
        for i,ki in enumerate(ix):
            if t[i]==0:continue
            rem=[j for j in range(4)if j!=i]
            for rank,bc in [(1,cl),(3,-F(1,6))]:
                for k in range(min(rank,3)+1):
                    for sel in combinations(rem,k):
                        rr=[j for j in rem if j not in sel];target=tuple(keys[ki]+sum((keys[ix[j]]for j in sel),np.zeros(3,int)));ext=tuple(ix[j]for j in rr)
                        pref=w*bc*F(factorial(rank),factorial(rank-k));paired=tuple((Q[ix[j]],t[j])for j in sel);unp=tuple((Q[ix[j]],t[j])for j in rr)
                        for j in sel:pref/=Q[ix[j]]
                        for wd,m in words(rank-k,target):
                            fac=pref*m;r=int_exp(Q[ki],t[i],paired,unp,sum(Q[j]for j in wd));lo,hi=r if fac>=0 else r[::-1]
                            add(d,tuple(sorted(wd+ext)),bracket(lo*fac,hi*fac))
    for wd,a in psi.items():
        for i,ki in enumerate(wd):
            rem=wd[:i]+wd[i+1:]
            for rank,bc in [(1,cl),(3,-F(1,6))]:
                for k in range(min(rank,len(rem))+1):
                    for sel in combinations(range(len(rem)),k):
                        other=[j for j in range(len(rem))if j not in sel];target=tuple(keys[ki]+sum((keys[rem[j]]for j in sel),np.zeros(3,int)));ext=tuple(rem[j]for j in other)
                        pref=bc*F(factorial(rank),factorial(rank-k))
                        for j in sel:pref/=Q[rem[j]]
                        for v,m in words(rank-k,target):add(d,tuple(sorted(v+ext)),mul(a,pref*m))
    constant=d.pop((),(0,0))
    return {w:mul(a,1/sum(Q[j]for j in w))for w,a in d.items()},constant
def B_action(P):
    out={};b0=sum((F(int(k))-c/2)/q for k,q in zip(K,Qc))-c
    coeff_cache={}
    for count,(wd,a) in enumerate(P.items()):
        for i,ki in enumerate(wd):
            rem=wd[:i]+wd[i+1:]
            if ki==N//2:add(out,rem,mul(a,b0))
            for k in range(min(2,len(rem))+1):
                for sel in combinations(range(len(rem)),k):
                    other=[j for j in range(len(rem))if j not in sel];target=tuple(keys[ki]+sum((keys[rem[j]]for j in sel),np.zeros(3,int)));ext=tuple(rem[j]for j in other)
                    paired=tuple(rem[j]for j in sel)
                    ky=(ki,paired)
                    terms=coeff_cache.get(ky)
                    if terms is None:
                        pref=F(factorial(2),factorial(2-k))
                        for j in sel:pref/=Qc[rem[j]]
                        terms=[]
                        for v,m in words(2-k,target):
                            full=v+tuple(N-1-rem[j]for j in sel);coef=(sum(int(K[j])for j in full)-int(K[ki])-c)/2
                            terms.append((v,pref*m*coef))
                        coeff_cache[ky]=terms
                    for v,b in terms:add(out,tuple(sorted(v+ext)),mul(a,b))
        if count%2000==1999:print('terms',count+1,len(P),len(out),flush=True)
    return out
def run():
    t=time.time();P,const=make_psi();print('psi',len(P),const,time.time()-t,flush=True);P=convert_poly(P);print('converted',len(P),time.time()-t,flush=True);R=B_action(P);print('B applied',len(R),time.time()-t,flush=True)
    nr=norm(R);no=orbit_norm(R);V=sum(1/q for q in Qc);sup=ex(F(3,2)*(F(7,4)-1)**2-(F(7,4)-1)*V/2+V*V/8)[1];upper=sqrtup(sum(F(x)for x in nr['ranks'].values())*sup)
    out=dict(scope='exact integer coefficient interval and true passive population L2 upper for analytic b_c·∇ψ1 only; physical u_B correction and complete score remain separate',constant_interval_grid=list(const),grid_fraction_bits=65,psi_terms=len(P),spill_terms=len(R),gaussian_residual=nr,density_sup=float(sup),physical_L2_upper=upper,orbit_residual=no,physical_orbit_L2_upper=sqrtup(sum(F(x)for x in no['ranks'].values())*sup),elapsed=time.time()-t)
    (here/'certify_fixed_witness_psi1_spill.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':run()
