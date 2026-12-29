"""Two-jump propagation defect in units of f(h)/(2 c_h)."""
from slope import g,s4
from gram import F,root,rho,GR,gram,jumps,defaultdict,factorial,ymoment,a,b,lru_cache
h=F(1,250)
gap=F('.003274977')
vol=h**3/(6*gap)
j1=F(55)
diff=s4-root(rho,4)*root(F(76**2+125**2+177**2+172**2),4)
j2=s4*66+diff*(122-66)+F(".377")*14
m4=122*root(3*h/8)  # mean square-root duration on a uniform 3-simplex

@lru_cache(None)
def coeff(a,b,k):
    from math import comb
    return comb(a,k)*comb(b,k)*factorial(k)*root(F(factorial(a+b-2*k),factorial(a)*factorial(b)))
def hermite_norm(d,m):
    # Scalar Wick contraction upper bound, d[n] is the squared L2 norm.
    t={0:F(1)}
    y={n:root(v) for n,v in d.items()}
    for _ in range(m):
        z=defaultdict(F)
        for a,x in t.items():
            for b,v in y.items():
                for k in range(min(a,b)+1):z[a+b-2*k]+=x*v*coeff(a,b,k)
        t={a:g.upper(x) for a,x in z.items()}
    return root(rho*sum(x*x for x in t.values()),m)
@lru_cache(None)
def moment(p,q,data):
    d=dict(data)
    if q==1 and p%2==0:return min(hc2(p,q,d),hermite_norm(d,p//2))
    return hc2(p,q,d)
def choose(p,q,d):
    return moment(p,q,tuple(d.items()))

def hc2(p,q,d):
    # gamma square norm in rank n = d[n], p/q >= 2
    return root(rho**q,p)**2*sum(v*F(p-q,q)**n for n,v in d.items())

@lru_cache(None)
def one(arm,j,deriv=False):
    d=defaultdict(F)
    for (l,n,E),v in GR[arm].items():
        if l==j:
            d[n-int(deriv)]+=v[2][1]*((9*E+F(5*n,2)) if deriv else 1)
    return dict(d)
@lru_cache(None)
def two(arm,j,k):
    d=defaultdict(F)
    if k<4:
        t=[0]*7
        t[2+k]=1
        for (l,n,E),v in GR[arm].items():
            if l==j:d[n]+=gram(t,v)
        return dict(d)
    assert k==4
    for i in range(j+1):
        b0=defaultdict(F)
        for (l,n,E),v in GR[arm].items():
            if l==i:b0[n]+=v[2][1]*((9*E+F(5*n,2)-120)/100)**8
        for n,x in b0.items():
            for (l,mode),fee in jumps(n).items():
                if mode==j-i:d[l]+=fee*root(x)
    return {n:x*x for n,x in d.items()}

@lru_cache(None)
def leg(y,r):
    return ymoment(y,r)
def row(arm,j,k,r):
    d=two(arm,j,k)
    if arm==1:
        return root(choose(r,1,d)/24)
    def prod(y):
        return min(leg(y,m*r)**2*choose(m*r,m-1,d) for m in range(2,18))
    return root(prod((b,b))/6+4*prod((a,b))/12)

def single(arm,j,r):
    return sum(row(arm,j,k,r)*(100*h)**k*6/factorial(3+k) for k in range(5))

def pair(active,other,r):
    # Choose which arm to differentiate by moving the derivative
    # if needed. First argument carries the marked insertion or path score.
    x=one(active,other)
    y=one(1-active,0,True)
    return min(root(choose(r*m,1,x)*choose(r*m,m-1,y)) for m in range(2,5))

d0=vol*j2*sum(single(i,0,2) for i in (0,1))
d1=vol*j1*sum(single(i,1,2) for i in (0,1))
d2=vol*j1*m4*sum(single(i,0,4) for i in (0,1))
x0=vol*j2*min(pair(i,0,2)for i in (0,1))
x1=vol*j1*sum(pair(i,1,2)for i in (0,1))
x2=vol*j1*m4*sum(pair(i,0,4)for i in (0,1))
items=[d0,d1,d2,x0,x1,x2]
print('two jumps on one arm (passive, mixed, score)',*[float(x)for x in items[:3]])
print('one per arm (passive, mixed, score)',*[float(x)for x in items[3:]])
print('absolute normalized defect',float(sum(items)))

assert sum(items)<F(".154")
