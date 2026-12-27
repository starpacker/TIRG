"""Explicit OU first/second active conditional Wick propagator, fixed observed witness.
Reference-only, original physical model unchanged. Floating coefficient evaluation."""
from fixed_witness_active_wick import *
from scipy.special import roots_legendre
from functools import lru_cache
@lru_cache(None)
def rate(w):
    return round(sum(q[i]for i in w),9)
@lru_cache(maxsize=None)
def Bact(word):
    out=defaultdict(float)
    for i,ki in enumerate(word):
        rem=word[:i]+word[i+1:]
        if ki==i0:
            const=np.dot(K-c/2,1/q)-c;out[rem]+=const
        for n in range(min(2,len(rem))+1):
            for sel in combinations(range(len(rem)),n):
                target=tuple(keys[ki]+sum((keys[rem[j]]for j in sel),np.zeros(3,int)))
                ext=tuple(rem[j]for j in range(len(rem))if j not in sel);pref=factorial(2)/factorial(2-n)*np.prod([1/q[rem[j]]for j in sel])
                for wd,m in words(2-n,target):
                    full=wd+tuple(N-1-rem[j]for j in sel);coef=(sum(K[j]for j in full)-K[ki]-c)/2
                    out[tuple(sorted(wd+ext))]+=pref*m*coef
    return tuple((k,v)for k,v in out.items()if v)
@lru_cache(None)
def Cact(word):
    out=defaultdict(float);fac=-c*c/2
    for i,k in enumerate(word):
        rem=word[:i]+word[i+1:];out[word]+=fac
        for j,l in enumerate(rem):
            if k+l==N-1:out[rem[:j]+rem[j+1:]]+=fac/q[k]
    return tuple(out.items())
@lru_cache(None)
def multxpoly(word,k):
    out=defaultdict(float);out[tuple(sorted(word+(k,)))]+=1
    for j,l in enumerate(word):
        if k+l==N-1:out[word[:j]+word[j+1:]]+=1/q[k]
    return tuple(out.items())
@lru_cache(None)
def f1(a,b,dt):
    m=min(a,b);d=abs(a-b);return dt*np.exp(-m*dt)if d<1e-8 else np.exp(-m*dt)*(-np.expm1(-d*dt))/d
nodes,weights=roots_legendre(10)
@lru_cache(None)
def f2(a,b,c0,dt):
    # positive convolution of three exponentials, symmetric; evaluate stable integral 
    a,b,c0=sorted((a,b,c0));s=(1+nodes)*dt/2
    d=abs(b-c0);f=s*np.exp(-min(b,c0)*s)if d<1e-8 else np.exp(-min(b,c0)*s)*(-np.expm1(-d*s))/d
    return float(dt/2*np.dot(weights,np.exp(-a*(dt-s))*f))
def mult(P,k):
    for l in range(3):
        Q=defaultdict(float)
        for w,z in P[l].items():
            for v,a in multxpoly(w,k):Q[v]+=z*a
        P[l]=Q
    return P
def propagate(P,dt):
    if dt==0:return P
    out=[defaultdict(float)for _ in range(3)]
    for l in range(3):
        for w,z in P[l].items():
            if abs(z)<1e-28:continue
            a=rate(w);out[l][w]+=z*np.exp(-a*dt)
            if l<2:
                for v,c0 in Bact(w):
                    b=rate(v);out[l+1][v]+=z*c0*f1(a,b,dt)
                    if l==0:
                        for u,d in Bact(v):
                            f=rate(u);out[2][u]+=z*c0*d*f2(a,b,f,dt)
            if l==0:
                for u,d in Cact(w):out[2][u]+=z*d*f1(a,rate(u),dt)
    return out
def monomial(times,indices):
    P=[{():1.},defaultdict(float),defaultdict(float)]
    prev=max(times,default=0)
    for t in sorted(set(times),reverse=True):
        P=propagate(P,(prev-t)*.004)
        for i,tt in enumerate(times):
            if tt==t:P=mult(P,int(indices[i]))
        prev=t
    P=propagate(P,prev*.004);return P
def build2(W):
    total=[defaultdict(float)for _ in range(3)]
    mons=defaultdict(float)
    for ix,pairs,patterns in W.noise_terms:
        for t,w,fc,const in patterns:
            mons[(tuple(t),tuple(ix))]+=w
            for v,(i,j,k,l)in zip(fc,pairs):mons[((t[k],t[l]),(ix[k],ix[l]))]-=w*v
            mons[((),())]+=w*const
    for row,((times,indices),weight) in enumerate(mons.items()):
        if abs(weight)<1e-25:continue
        P=monomial(times,indices)
        for l in range(3):
            for w,z in P[l].items():total[l][w]+=weight*z
        if row%5==0:print('monomial',row,len(mons),list(map(len,total)),Bact.cache_info(),flush=True)
    return total
def run(seed=202612270633,n=64):
    import time
    st=time.time();W=Duhamel(RefChain(.001));P=build2(W);print('built',list(map(len,P)),time.time()-st,flush=True)
    raw=[raw_poly(p)for p in P];rng=np.random.default_rng(seed);X,p=sample(rng,n)
    vals=[eval_raw(X,r)[0]for r in raw];u,pg=W.polygrad(X,'u');act=eval_raw(X,raw_poly(build_active(W)))[0]
    errs=[float(np.max(abs(vals[0]-u))),float(np.max(abs(vals[1]-act)))];assert max(errs)<1e-12
    out=dict(scope='auxiliary OU conditional first/second stationary-frame response polynomial, fixed observed witness, no physical KL',seed=seed,n=n,proposals=p,wick_counts=list(map(len,P)),raw_counts=list(map(len,raw)),checks=errs,means=[float(np.mean(v))for v in vals],RMS=[float(np.mean(v*v)**.5)for v in vals],elapsed=time.time()-st)
    (here/'fixed_witness_ou_second_operator.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
    # only selected actual pilot rows will be saved; Wick coefficients reconstructed in seconds from source.
    np.savez_compressed(here/'fixed_witness_ou_second_polynomials.npz',**{f'keys{j}':np.array([list(k)+[-1]*(6-len(k))for k in r],np.int16)for j,r in enumerate(raw)},**{f'coef{j}':np.array(list(r.values()))for j,r in enumerate(raw)})
if __name__=='__main__':run()
