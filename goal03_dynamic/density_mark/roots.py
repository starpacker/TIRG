"""Cheap retention diagnostic on the already merged inputs, before D acts."""
from endpoint2 import *
@cache
def channels(S):
    return [Counter(T)for T in {tuple(sorted(z.image(x)[g] for x in z.legs)) for g in S}]
@cache
def kept(H,S):
    obs=Counter(H)
    return max(sum(min(obs[x],n)for x,n in c.items())for c in channels(S))
def mass(P):
    out=np.zeros((6,5))
    rate=out.copy()
    for (i,s,p),G in P.G.items():
        S=stabs(i,s)
        for x,v in G.items():
            a,d=repr0(x,S)
            b=kept(x,S)
            t=nu(x)/d*((v*v)@P.N.w)*np.array([factorial(j)/m**j for j in js])
            out[len(x),b]+=t.sum()
            rate[len(x),b]+=t@(rates(x)/h)**2
    Q=terms(P)[0]
    W=add(first(),Q)
    sta=np.zeros((7,5))
    for H,w in W.items():
        v,d=z.canon(H)
        a=len(H)-H.count(z.zero)
        if H:sta[a,kept(H,tuple(range(48)))]+=nu(H)*w*w/d
    return {k:dict(fraction=(y.sum(axis=0)/y.sum()).tolist(),by_n=(y/y.sum()).tolist())for k,y in
            [('kernel',out),('rate_squared',rate),('static_before_D',sta)]}
if __name__=='__main__':
    N=Nodes(10)
    P=Propagate(N).all(inputs(N))
    print(json.dumps(mass(P),indent=1))
