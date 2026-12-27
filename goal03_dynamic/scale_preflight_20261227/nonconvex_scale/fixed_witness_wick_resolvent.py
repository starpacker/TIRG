"""Explicit Wick-polynomial first Duhamel and OU resolvent correction for fixed observed camera.
All s integrals piecewise exponential analytic. Floating diagnostics, not true moment certificate."""
from fixed_witness_duhamel import *
from functools import lru_cache
from math import factorial,expm1
from collections import defaultdict,Counter
q=K+mref;keys=np.asarray(M.keys);qsum0=(1/q).sum();cL=mref-1-qsum0/2
@lru_cache(None)
def words(r,target):
    target=np.array(target,dtype=int)
    if r==0:return [((),1)]if np.all(target==0)else []
    if r==1:
        i=M.idx.get(tuple(target),None);return [((i,),1)]if i is not None else []
    out=[]
    if r==2:
        for i,k in enumerate(keys):
            j=M.idx.get(tuple(target-k),None)
            if j is None or j<i:continue
            out.append(((i,j),1 if i==j else 2))
    elif r==3:
        for i,k in enumerate(keys):
            for j in range(i,N):
                l=M.idx.get(tuple(target-k-keys[j]),None)
                if l is None or l<j:continue
                word=(i,j,l);m=6
                for count in Counter(word).values():m//=factorial(count)
                out.append((word,m))
    return out
def integ(qi,ti,paired,unpaired,Qb):
    if ti is None:return 1.
    if ti==0:return 0.
    cuts=[0.,ti]+[t for qq,t in paired if 0<t<ti];cuts=sorted(set(cuts));ans=0.
    fixed=-qi*ti-sum(qq*t for qq,t in unpaired)
    for lo,hi in zip(cuts,cuts[1:]):
        mid=(lo+hi)/2;beta=qi-Qb;const=fixed
        for qq,t in paired:
            if mid<t:beta+=qq;const-=qq*t
            else:beta-=qq;const+=qq*t
        d=hi-lo;fac=d if abs(beta*d)<1e-12 else expm1(beta*d)/beta
        ans+=np.exp(const+beta*lo)*fac
    return ans
def accumulate(out,ix,t,w,i,instant=False):
    ki=ix[i];rem=[j for j in range(len(ix))if j!=i]
    for rb,cb in [(1,cL),(3,-1/6)]:
        for k in range(min(rb,len(rem))+1):
            for sel in combinations(rem,k):
                others=[j for j in rem if j not in sel];target=tuple(keys[ki]+sum((keys[ix[j]]for j in sel),np.zeros(3,int)))
                ext=tuple(ix[j]for j in others);pref=w*cb*factorial(rb)/factorial(rb-k)*np.prod([1/q[ix[j]]for j in sel]);paired=tuple((q[ix[j]],t[j])for j in sel);unpaired=tuple((q[ix[j]],t[j])for j in others)
                cache={}
                for wd,m in words(rb-k,target):
                    Qb=sum(q[j]for j in wd)
                    if Qb not in cache:cache[Qb]=integ(q[ki],None if instant else t[i],paired,unpaired,Qb)
                    out[tuple(sorted(wd+ext))]+=pref*m*cache[Qb]
@lru_cache(None)
def raw_wick(word):
    # recursive remove one chosen coordinate, exact Wick recursion
    if not word:return {():1.}
    i=word[0];rest=word[1:];out=defaultdict(float)
    for raw,c in raw_wick(rest).items():out[tuple(sorted((i,)+raw))]+=c
    for j,k in enumerate(rest):
        if i+k==N-1:
            for raw,c in raw_wick(rest[:j]+rest[j+1:]).items():out[raw]-=c/q[i]
    return dict(out)
def raw_poly(wick):
    out=defaultdict(float)
    for wd,c in wick.items():
        if c:
            for raw,v in raw_wick(wd).items():out[raw]+=c*v
    return {k:v for k,v in out.items()if abs(v)>1e-25}
def eval_raw(X,p,v=None):
    y=np.zeros(len(X));d=np.zeros(len(X))
    # chunk monomial arrays grouped by degree; avoids per-word Python loops
    for n in range(7):
        its=[(w,c)for w,c in p.items()if len(w)==n]
        if not its:continue
        if n==0:y+=its[0][1];continue
        for lo in range(0,len(its),256):
            a=its[lo:lo+256];ix=np.array([w for w,c in a],int);co=np.array([c for w,c in a])
            vals=X[:,ix];prod=np.prod(vals,axis=-1)
            y+=(prod@co).real
            if v is not None:
                for j in range(n):
                    rem=[k for k in range(n)if k!=j];f=np.prod(vals[:,:,rem],axis=-1)if rem else np.ones_like(prod)
                    d+=((v[:,ix[:,j]]*f)@co).real
    return y,d
def build(W):
    u1=defaultdict(float);cg=defaultdict(float);t0=np.zeros(4)
    for ix,pairs,patterns in W.noise_terms:
        for t,w,_,_ in patterns:
            t=np.array(t)*.004
            for i in range(4):
                if t[i]>0:accumulate(u1,ix,t,w,i)
    # ψ0 original frozen rank-four Wick form
    for d in W.terms:
        ix=d['ix'][0];w=d['c4']/q[ix].sum()
        for i in range(4):accumulate(cg,ix,t0,w,i,instant=True)
    #ψ1 solves -Lγ ψ1 = centerγ[u1+C·∇ψ0]; constant cannot invert.
    source=defaultdict(float,u1)
    for k,v in cg.items():source[k]+=v
    psi1={k:v/sum(q[j]for j in k)for k,v in source.items()if k}
    return u1,cg,psi1
def run(seed=202612270628,n=96):
    t=time.time();rng=np.random.default_rng(seed);X,p=sample(rng,n);C=RefChain(.001);W=Duhamel(C)
    u,cg,psi1=build(W);print('built',len(u),len(cg),len(psi1),time.time()-t,flush=True)
    u_raw=raw_poly(u);c_raw=raw_poly(cg);p_raw=raw_poly(psi1);print('raw',len(u_raw),len(c_raw),len(p_raw),time.time()-t,flush=True)
    Cvec=(mref-1)*X-M.modes(M.field(X)**3)/6;u0,_=W.polygrad(X,'u');pv,pg=W.polygrad(X);old=dot(Cvec,pg)
    uu,_=eval_raw(X,u_raw);cc,_=eval_raw(X,c_raw);pp,dpp=eval_raw(X,p_raw,Cvec)
    independent=W.u1(X[:8],nq=12)
    err1=float(np.max(abs(independent-uu[:8])));err2=float(np.max(abs(cc-old)));print("audit",err1,err2,independent[:4],uu[:4],cc[:4],old[:4],flush=True);assert err1<1e-12 and err2<1e-12
    # Gaussian constant source does not disappear from rψ; center in μ by stationarity only.
    const=u.get((),0.)+cg.get((),0.)
    # Evaluate against actual paired pilot same reproducible Gibbs states.
    rng2=np.random.default_rng(202612270626);X2,p2=sample(rng2,128);C2=(mref-1)*X2-M.modes(M.field(X2)**3)/6;uu2,_=eval_raw(X2,u_raw);_,dpp2=eval_raw(X2,p_raw,C2)
    R=np.load(here/'fixed_witness_dual_202612270626.npz');rows=R['rows'];stat=R['static']
    z=[]
    for l in range(2):
        dif=rows[l,:,:,0];r0=dif+stat[:,None];r1=dif-uu2[:,None]+const+dpp2[:,None]
        # rψ1 = u−uγ−u1 + (gamma source constant) + C∇ψ1
        for name,a in [('psi0',r0),('psi1',r1)]:
            k=a[:,0]*a[:,1]
            z.append(dict(level=l,trial=name,cross_mean=float(k.mean()),cross_SE=float(sd(k)/np.sqrt(len(k))),replica_RMS=float(np.mean(a*a)**.5)))
    out=dict(scope='exact observed Wick first Duhamel and OU resolvent coefficient algebra, floating evaluation, recycled independent passive paired pilots not a true residual certificate',seed=seed,n=n,proposals=p,number_wick=[len(u),len(cg),len(psi1)],number_raw=[len(u_raw),len(c_raw),len(p_raw)],gaussian_mean_source=const,u1_RMS=float(np.mean(uu*uu)**.5),Cgrad_psi0_RMS=float(np.mean(cc*cc)**.5),psi1_RMS=float(np.mean(pp*pp)**.5),Cgrad_psi1_RMS=float(np.mean(dpp*dpp)**.5),independent_u1_maxerr=err1,independent_Cgrad_maxerr=err2,paired_replay=z,elapsed=time.time()-t)
    (here/'fixed_witness_wick_resolvent.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
    # compact nonzero coefficients for reproducibility, exact form reconstructible
    def writepoly(p):return [[list(map(int,w)),float(c)] for w,c in p.items()if abs(c)>1e-25]
    (here/'fixed_witness_wick_coefficients.json').write_text(json.dumps(dict(u1=writepoly(u),cg=writepoly(cg),psi1=writepoly(psi1)),separators=(',',':'))+'\n')
if __name__=='__main__':run()
