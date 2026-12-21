"""Second equal-time coefficient. Orbit sums in micro-units before D acts."""
from forward import *
modes=tuple(sorted(z.modes))
idx={x:i for i,x in enumerate(modes)}
def enc(H):return bytes(idx[t]for t in sorted(H))
def full(H,j):return tuple(sorted(H+(z.zero,)*j))
@cache
def tagged(i,U):
    return min((z.image(i)[k],tuple(sorted(z.image(x)[k]for x in U)))for k in range(48))
def terms(P):
    W=Counter()
    S=Counter()
    for i,X in P.end.items():
        for a,v in X.items():
            for j,w in zip((0,2,4),v):
                H=full(a,j)
                W[z.canon(tuple(sorted(H+(i,))))[0]]+=2*q(i)*w
                S[tagged(i,H)]+=w
    return W,S
def first():
    W=Counter()
    for s,u,v in read('density_next/coeff.json'):
        H=tuple(modes[i]for i in bytes.fromhex(s))
        for j,c in zip((0,2,4),coef):
            W[full(H,j)]+=c*(int(u)+int(v))*.5e6/z.grid
    return W
def add(W,R):
    T=W.copy()
    T.update(R)
    return T
def reduced(W,S):
    # μ sum W_H:ξ_H: − μ sum S_iV D_i:ξ_V: =
    # W_empty + μ sum R_iV D_i:ξ_V:.
    R=Counter()
    for H,v in W.items():
        if H:
            val=v/sum(q(i) for i in H)
            for i,n in Counter(H).items():
                u=list(H);u.remove(i)
                R[tagged(i,tuple(u))]+=n*val
    R.subtract(S)
    return R
def center(R):
    lin=m-1-.824**2/2-sum(1/q(k)for k in modes)/2
    bias=-.824-.824**3/6+sum((.02*(q(k)-m)-.412)/q(k)for k in modes)
    y=Counter()
    for (i,H),u in R.items():
        if len(H)>3:continue
        assert z.total((i,)+H)==z.zero
        if not H:c=bias
        elif len(H)==1:c=lin
        elif len(H)==2:c=-.412-.18*z.dot(*H)
        else:c=-1/6.
        y[len(H)]+=u*c*factorial(len(H))/prod(q(k)for k in H)
    return sum(y.values())
def price0(W):
    a=b=0.
    for H,f in W.items():
        if not H:continue
        v,d=z.canon(H)
        assert v==H
        e=f*f*nu(H)/d
        a+=e;b+=e/sum(q(k)for k in H)
    return dict(center=W[()],rms=a**.5,sobolev=b**.5,columns=len(W))
def interface(P):
    E,S=terms(P)
    W=add(first(),E)
    R=reduced(W,S)
    data=dict(secondary=price0(E),combined=price0(W),tagged_S=len(S),tagged_R=len(R),
              explicit_full_center=W[()]-center(S),once_reduced_full_center=W[()]+center(R))
    return data,W,S,R
def columns(W,S,R):
    def t(G):
        return [[idx[k],enc(h).hex(),float(w)]for (k,h),w in sorted(G.items())]
    return dict(W=[[enc(h).hex(),float(w)] for h,w in sorted(W.items())],S=t(S),R=t(R))
if __name__=='__main__':
    N=Nodes(10)
    P=Propagate(N).all(inputs(N))
    print(json.dumps(interface(P)[0],indent=1))
