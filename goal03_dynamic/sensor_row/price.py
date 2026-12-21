"""M = O DB H. Exact rational upper prices on the two physical camera projections."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'grad_y_ext'))
from sharp import *
orders=range(2,13,2)
def visible(key):
    c=(1,2,0) if key=='A' else (-2,-1,0)
    assert key in ('A','B')
    a=((1,0,0),(1,1,0),c)
    return a+tuple(map(neg,a))

def geometry(key):
    O=visible(key)
    H=[l for l in S if l not in O]
    mu=Counter()
    slope=Counter()
    terms=[]
    for j in O:
        for l in H:
            k=add(j,neg(l))
            assert k!=o
            a=-F(36,100)*sum(t*u for t,u in zip(l,k))-b
            assert a==F(K(k)+K(l)-K(j),50)-b
            mu[k]+=1
            if k in S:slope[k]+=a*a/K(k)
            terms.append((j,l,k,a))
    assert len(H)==117 and o in H and len(terms)==702
    assert all(mu[neg(k)]==v for k,v in mu.items())
    return terms,mu,up(max(slope.values()))

@cache
def quadratic(k):
    return [(grid[u],grid[v],fixed(-F(1,2),q(u)*q(v))) for u,v in pairs[k]]

def gaussian_hs(terms):
    # All 702 complex entries, conserving their repeated momenta.
    co=[Counter() for _ in range(5)]
    count=[0,0,0]
    for _,_,k,a in terms:
        L=fixed(a,q(k)) if k in grid else 0
        if k in grid:
            count[1]+=1
            j=grid[k]
            co[0][()]+=L*L
            co[2][tuple(sorted((j,-j)))]+=L*L
        mat=quadratic(k)
        count[2]+=len(mat)
        for i,l,x in mat:
            co[0][()]+=2*x*x
            co[2][tuple(sorted((i,-i)))]+=4*x*x
            if L:
                co[3][tuple(sorted((-j,i,l)))]+=L*x
                co[3][tuple(sorted((j,-i,-l)))]+=L*x
                if i==j:co[1][(0,)]+=4*L*x
            for p,r,y in mat:
                co[4][tuple(sorted((i,l,-p,-r)))]+=x*y
    coeff=[]
    for deg,row in enumerate(co):
        sq=sum(v*v*prod(fac(s) for s in Counter(w).values()) for w,v in row.items())
        coeff.append(up(F(sq,fac(deg)*scale**4)))
    z=hermite(coeff,6)
    e=hermite([up(x)/scale for x in count],12)
    return {p:up(z[p//2],p)+up(e[p],p) for p in orders},list(map(show,coeff))

def conv_constant(mu):
    z=[]
    for k in mu:
        c=F()
        for i,j in pairs[k]:
            if o in (i,j):continue
            c+=F(1,1+(add(i,neg(j)) not in mu))
        z.append(c)
    return up(max(z))

def variance(mu):
    rows=Counter()
    cols=Counter()
    for k,n in mu.items():
        for x,i in pairs[k]:
            if i==o:continue
            y=F(n)/q(x)
            rows[k]+=y
            cols[i]+=y
    # Complex Fourier representation of a real Gaussian operator.
    assert sum(rows.values())==sum(cols.values())
    return list(rows.values())+list(cols.values())

def price(key):
    geom=up(F('4.152' if key=='A' else '3.898'))
    terms,mu,a=geometry(key)
    reference,wick=gaussian_hs(terms)
    levels=variance(mu)
    c=conv_constant(mu)
    @cache
    def op(p):
        # Hermitian dilation. At p=2 the trace is exact. Higher moments
        # iterate the spectral variance cap. Singular values occur twice.
        tr=sum(levels)*max(levels)**(p//2-1)
        return up(prod(range(1,p,2))*tr/2,p)
    results={}
    for p in orders:
        prices=[reference[p],a*sqrtT[p],cov(p,lambda r:W[r],op),geom*cov(p,lambda r:S0[r],volume),
                geom*mixed_du(0,p),geom*c*W[2*p]**2/2]
        results[p]=dict(upper=show(sum(prices)),terms=list(map(show,prices)))
    return dict(visible=visible(key),support=len(mu),geom=show(geom),slope=show(a),conv=show(c),
                op_variance=show(max(levels)),wick=wick,price=results)

def run():return {key:price(key) for key in ('A','B')}
if __name__=='__main__':print(json.dumps(run(),indent=1))
