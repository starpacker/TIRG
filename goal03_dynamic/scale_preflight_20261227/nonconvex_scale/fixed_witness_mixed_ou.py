"""Mixed passive-C/active-B conditional OU coefficient for fixed witness.
Auxiliary deformation only. Huge sparse Wick algebra, no physical response certificate."""
from fixed_witness_ou_second_operator import *
@lru_cache(maxsize=12000)
def Cpass(word):
    out=defaultdict(float)
    for i,ki in enumerate(word):
        rem=word[:i]+word[i+1:]
        for rank,coef in [(1,cL),(3,-1/6)]:
            for n in range(min(rank,len(rem))+1):
                for sel in combinations(range(len(rem)),n):
                    target=tuple(keys[ki]+sum((keys[rem[j]]for j in sel),np.zeros(3,int)));ext=tuple(rem[j]for j in range(len(rem))if j not in sel);pref=coef*factorial(rank)/factorial(rank-n)*np.prod([1/q[rem[j]]for j in sel])
                    for wd,m in words(rank-n,target):out[tuple(sorted(wd+ext))]+=pref*m
    return tuple((w,c)for w,c in out.items()if c)
def propagate_mix(P,dt):
    if dt==0:return P
    out=[defaultdict(float)for _ in range(4)] # zero, B, C, BC
    for l in range(4):
        for w,z in P[l].items():
            if abs(z)<1e-30:continue
            a=rate(w);out[l][w]+=z*np.exp(-a*dt)
            if l==0:
                for v,cv in Bact(w):
                    b=rate(v);out[1][v]+=z*cv*f1(a,b,dt)
                    for u,cu in Cpass(v):out[3][u]+=z*cv*cu*f2(a,b,rate(u),dt)
                for v,cv in Cpass(w):
                    b=rate(v);out[2][v]+=z*cv*f1(a,b,dt)
                    for u,cu in Bact(v):out[3][u]+=z*cv*cu*f2(a,b,rate(u),dt)
            elif l==1:
                for v,cv in Cpass(w):out[3][v]+=z*cv*f1(a,rate(v),dt)
            elif l==2:
                for v,cv in Bact(w):out[3][v]+=z*cv*f1(a,rate(v),dt)
    return out
def multi(P,k):
    out=[]
    for l in range(4):
        Q=defaultdict(float)
        for w,z in P[l].items():
            for v,a in multxpoly(w,k):Q[v]+=z*a
        out.append(Q)
    return out
def mono_mix(times,indices):
    P=[{():1.},defaultdict(float),defaultdict(float),defaultdict(float)];prev=max(times,default=0)
    for t in sorted(set(times),reverse=True):
        P=propagate_mix(P,(prev-t)*.004)
        for i,tt in enumerate(times):
            if tt==t:P=multi(P,int(indices[i]))
        prev=t
    return propagate_mix(P,prev*.004)
def build_mix(W):
    total=[defaultdict(float)for _ in range(4)];mons=defaultdict(float)
    for ix,pairs,patterns in W.noise_terms:
        for t,w,fc,const in patterns:
            mons[(tuple(t),tuple(ix))]+=w
            for v,(i,j,k,l)in zip(fc,pairs):mons[((t[k],t[l]),(ix[k],ix[l]))]-=w*v
            mons[((),())]+=w*const
    for row,((times,indices),weight) in enumerate(mons.items()):
        if abs(weight)<1e-25:continue
        P=mono_mix(times,indices)
        for l in range(4):
            for w,z in P[l].items():total[l][w]+=weight*z
        if row%3==0:print('monomial',row,len(mons),list(map(len,total)),flush=True)
    return total
def eval_wick_chunks(X,P):
    # expand raw in batches; avoid enormous memo from every rank7 word
    y=np.zeros(len(X));D={}
    from fixed_witness_wick_resolvent import raw_poly,raw_wick
    chunk=[];z=0
    for w,c0 in P.items():
        if abs(c0)<1e-25:continue
        chunk.append((w,c0))
        if len(chunk)>=15000:
            Q=raw_poly(dict(chunk));y+=eval_raw(X,Q)[0];chunk=[];raw_wick.cache_clear()
    if chunk:y+=eval_raw(X,raw_poly(dict(chunk)))[0]
    return y
def run(seed=202612270640,n=32):
    import time
    t=time.time();W=Duhamel(RefChain(.001));P=build_mix(W)
    print('built',list(map(len,P)),time.time()-t,flush=True)
    rng=np.random.default_rng(seed);X,p=sample(rng,n);vals=[eval_wick_chunks(X,r)for r in P]
    u=W.polygrad(X,'u')[0];b=eval_raw(X,raw_poly(build_active(W)))[0];c0=eval_raw(X,raw_poly(build(W)[0]))[0]
    checks=[float(np.max(abs(vals[0]-u))),float(np.max(abs(vals[1]-b))),float(np.max(abs(vals[2]-c0)))]
    assert max(checks)<1e-12
    out=dict(scope='mixed reference OU C/B response analytic Wick polynomial; no full physical conditional response or KL',seed=seed,n=n,proposals=p,counts=list(map(len,P)),checks=checks,RMS=[float(np.mean(v*v)**.5)for v in vals],means=[float(np.mean(v))for v in vals],elapsed=time.time()-t)
    (here/'fixed_witness_mixed_ou.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
    # raw response values on fixed earlier physical sample for direct diagnostic, no coefficient archive yet.
    X2,_=sample(np.random.default_rng(202612270631),128);mixed=eval_wick_chunks(X2,P[3]);physical=np.load(here/'fixed_witness_stationary_response_202612270631.npz')['rows'];ref=np.load(here/'replay_fixed_witness_ou_control.npz')['OU']
    rows=[]
    for l in range(2):
        d=physical[l,:,2]-ref[l,:,0];rows.append(dict(level=l,old_RMS=float(np.mean(d*d)**.5),mixed_RMS=float(np.mean(mixed*mixed)**.5),centered_RMS=float(np.mean((d-mixed)**2)**.5)))
    out['physical_tangent_replay']=rows;(here/'fixed_witness_mixed_ou.json').write_text(json.dumps(out,indent=2)+'\n');print(rows,flush=True)
if __name__=='__main__':run()
