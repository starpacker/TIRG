"""Anisotropic angular and directed displacement bounds."""
from price import *

def adaptive(mu):
    # d(i,j)=2 x_(i+j)/(x_(i+j)+x_(i-j)), x>0 on the retained support.
    graph={k:[add(i,neg(j)) for i,j in pairs[k] if o not in (i,j)] for k in mu}
    v={k:1 for k in mu}
    for _ in range(40):
        w={k:len(edges)*v[k]+sum(v.get(l,0) for l in edges) for k,edges in graph.items()}
        assert all(t>0 for t in w.values())
        ratio=max(F(w[k],2*v[k]) for k in mu)
        v=w
    return up(ratio)

def diag_g(terms,geom):
    # D(g)=O g H. Gaussian rank 6. Trace cap and variance cap, then angular.
    tr=Counter()
    for j,l,k,_ in terms:
        if k in S:tr[j]+=1/q(k)
    a=max(tr.values())
    lam=geom**2/(m+9)
    @cache
    def price(p):
        return min(geom*volume(p),up(prod((a+2*j*lam)*F(6+2*j,1+2*j) for j in range(p//2)),p))
    return price

@cache
def joint(p,i,r):
    # || |d|^(1-i/p) w^(i/p) ||_r, i=0,...,p. Companion gradient estimates.
    b=F(i*r,p)
    values=[]
    for j in range(1+int(b/2)):
        x=b-2*j
        y=r-b
        t=x/(x+y) if x+y else F(1)
        # (1-z)^(y/2) z^(x/2)
        h=up((1-t)**int(y*p)*t**int(x*p),2*p)
        z=mixed[r][j]
        if j:z=min(z,grad[r][j-1]/9)
        values.append(up(h*z,r))
    return min(values)

def choose(p,i,U,D):
    # || |d|^(1-i/p) w^(i/p) U^(i/p) D^(1-i/p) ||_p
    if i==0:return cov(p,lambda r:S0[r],D)
    if i==p:return cov(p,lambda r:W[r],U)
    candidates=[]
    for r in range(p+2,25,2):
        for a in range(2,49,2):
            left=F(1)-F(p,r)-F(i,a)
            if left<=0:continue
            b=2*ceil((p-i)/(2*left))
            if b>48:continue
            val=joint(p,i,r)**p*U(a)**i*D(b)**(p-i)
            candidates.append(val)
    return up(min(candidates),p)

def cost(key):
    base=read('sensor_row/price.json')[key]
    gram=read('sensor_row/gram.json')[key]
    geom=F(base['geom'])
    terms,mu,a=geometry(key)
    c=adaptive(mu)
    L=variance(mu)
    sig=max(L)
    trace=sum(y*y for y in L)
    @cache
    def U(p):
        if p==2:return up(sum(L)/2)
        return up(prod(range(1,p,2))*trace*sig**(p//2-2)/2,p)
    D=diag_g(terms,geom)
    out={}
    for p in orders:
        z=[choose(p,i,U,D) for i in range(p+1)]
        linear=min(z[0]+z[-1],up(sum(comb(p,i)*t**p for i,t in enumerate(z)),p))
        prices=[F(gram['price'][str(p)]),a*sqrtT[p],linear,geom*mixed_du(0,p),geom*c*W[2*p]**2/2]
        cost=min(sum(prices),F(base['price'][str(p)]['upper']))
        out[p]=dict(upper=show(cost),terms=list(map(show,prices)),angle=list(map(show,z)))
    return dict(conv=show(c),trace2=show(trace),price=out)

def run():return {key:cost(key) for key in ('A','B')}
if __name__=='__main__':print(json.dumps(run(),indent=1))
