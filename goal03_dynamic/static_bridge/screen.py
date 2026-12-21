"""Selected Wick coefficients in the centered static polynomial. No trajectories."""
from reduced import *
from itertools import permutations,product
from decimal import Decimal as D,getcontext
getcontext().prec=50

@cache
def orbit(S):
    return tuple(sorted(set(tuple(sorted(tuple(v[i]*x[p[i]] for i in range(3)) for x in S))
                     for p in permutations(range(3)) for v in product((-1,1),repeat=3))))

def target():
    out={(): 'constant',(zero,):'Y'}
    for x in order:
        S=tuple(sorted((x,neg(x))))
        out[S]='pair'+''.join(map(str,sorted(map(abs,x))))
    a,c,d,_=legs
    for n in range(3):
        for T in orbit((total((a,d)),c,d)+(zero,)*n):out[T]='T'+str(n)
    for n in range(5):
        for T in orbit(legs+(zero,)*n):out[T]='H'+str(n)
    return out

@cache
def reverse(T,M):
    if not M:return ((T,F(1)),)
    x=M[-1]
    y=neg(x)
    R=Counter()
    if x in T:
        R.update(dict(reverse(remove(T,(x,)),M[:-1])))
    fac=F(T.count(y)+1)/q[x]
    for S,w in reverse(tuple(sorted(T+(y,))),M[:-1]):R[S]+=w*fac
    return tuple(R.items())

def basis(targets):
    # Last D before either exposure group or before the stationary averaging.
    index=defaultdict(dict)
    def add(key,T):
        R=index[key].setdefault(T,{})
        return R
    for T,label in targets.items():
        add((),T)[(label,())]=F(1)
        for p in groups_cache():
            E,M,_=words(p)
            for X,u in reverse(T,E):
                add((E,),X)[(label,T)]=u
                for S,v in reverse(X,M):
                    C=add((E,M),S)
                    k=(label,T,rate(X))
                    C[k]=C.get(k,F())+u*v
    return index
@cache
def groups_cache():return groups()[0]
@cache
def words(p):
    return tuple(tuple(sorted(k for k,x in zip(legs,p) if x==n)) for n in range(3))
def tree(targets):
    # Fast lookup by the multiset of old surviving legs.
    idx=defaultdict(list)
    for T,W in targets.items():
        seen=set()
        for A,R in splits(T,3):
            if R in seen:continue
            seen.add(R)
            idx[A].append((R,W))
    return idx

def transfer(S,tree):
    out=Counter()
    for i,x in enumerate(S):
        for A,C in splits(S[:i]+S[i+1:],3):
            for R,W in tree.get(A,()):
                if len(C)+len(R)>3:continue
                b=vertex(x,C,R)
                if not b:continue
                rate_out=rate(R)+rate(A)
                for z,f in W.items():out[(z[0],rate_out)+z[2:]]+=b*f
    return out

def decimal(a):return D(a.numerator)/D(a.denominator)
@cache
def fil(R,S):
    # Diagnostic only. 50 decimal digits, with all rates and residues computed exactly.
    w=kernel()
    a=steps(R)
    b=steps(S)
    t=sum(c*a[u]*b[v] for (u,v),c in w.items())
    return t-decimal(coeff(R,1)*coeff(S,1))
@cache
def kernel():return {k:decimal(w/h**2) for k,w in groups()[1].items()}
@cache
def decay(x):return (-decimal(h*x)).exp()
@cache
def steps(R):
    return {i:sum(decimal(f*(h*i)**n)*decay(v*i) for v,n,f in residues(R))-int(len(R)==1)
            for i in range(1,4)}
def data(targets):
    C=groups_cache()
    B={k:tree(r) for k,r in basis(targets).items()}
    pay=Counter()
    stat=Counter()
    z=tuple(sorted(legs))
    pref=sum(decimal(c)*fil(r,t) for (r,t),c in base(C).items())
    for S,v in first(z).items():stat[S]+=decimal(v/rate(z))*pref
    for n,(p,j) in enumerate(C.items()):
        E,M,T=words(p)
        S=tuple(sorted(T+M))
        i,q0=rate(S),rate(T)
        for X,c in first(S).items():
            w=decimal(c*j)
            u=rate(X)
            t=fil((i,u),(q0,))
            for A,g in insert(X,E).items():stat[A]+=w*t*decimal(g)
            for (name,r),f in transfer(X,B[(E,)]).items():
                pay[name]+=w*decimal(f)*fil((i,u,r),(q0,))
        for X,c in first(T).items():
            w=decimal(c*j)
            u=rate(X)
            for (name,r,v),f in transfer(X,B[(E,M)]).items():
                pay[name]+=w*decimal(f)*fil((v,),(q0,u,r))
            for Y,a in insert(X,M).items():
                l=rate(Y)
                t=fil((l,),(q0,u))
                for A,g in insert(Y,E).items():stat[A]+=w*t*decimal(a*g)
                for (name,r),f in transfer(Y,B[(E,)]).items():
                    pay[name]+=w*decimal(a*f)*fil((l,r),(q0,u))
    for X,x in stat.items():
        if not X:continue
        for (name,r),f in transfer(X,B[()]).items():
            pay[name]+=x*decimal(f/rate(X))
    return pay

def run():
    T=target()
    c=data(T)
    assert abs(c['constant']-D('.0000008093515606822851287'))<D('1e-22')
    assert abs(c['H4']-D('.011053037055744982042813'))<D('1e-22')
    rows={}
    for j in sorted(set(T.values())):
        S=tuple(k for k,w in T.items() if w==j)
        assert S and set(S)==set(orbit(S[0]))
        var=decimal(cov(S[0])*mult(S[0]))/len(S)
        rows[j]=dict(raw=f'{c[j]:.24E}',norm=f'{abs(c[j])*var.sqrt():.16E}',
                     size=len(S),variance=f'{var:.20E}')
    return dict(scope='Gaussian projections only, not bounds under the physical law',
                selected_norm=f'{sum(D(v["norm"])**2 for j,v in rows.items() if j!="constant").sqrt():.15E}',
                rows=rows)
if __name__=='__main__':print(json.dumps(run(),indent=1))
