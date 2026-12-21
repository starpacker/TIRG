"""Energy and joint J+kE from a direct scalar expansion of the trial."""
from fields import *
from math import isqrt
from functools import cache
def rates():
    # Work with full integer lattice vectors, pair-by-pair (no decimal rates).
    q=lambda j:m+j
    S=sum(1/q(K(i)) for i in A)
    e0=-beta-beta**3/6-beta*S/2+e*(123-m*S)
    e1=m-1-beta*beta/2-S/2
    pairs=defaultdict(Counter)
    for i,j in product(A,repeat=2):pairs[add(i,j)][(K(i),K(j))]+=1
    mass=Counter()
    mass[(0,)]=1
    for i in A:
        mass[K(i),K(i)]+=1
        for w,v in pairs[minus(i)].items():mass[tuple(sorted(w+(K(i),)))]+=v
    for p,c in pairs.items():
        for w,u in c.items():
            for h,v in pairs[minus(p)].items():mass[tuple(sorted(w+h))]+=u*v
    counts=Counter();S2=Counter()
    for w,n in mass.items():
        d=len(w);counts[d]+=n
        L=sum(map(q,w))
        if d==1:c=e0
        elif d==2:c=e1/2
        elif d==3:c=sum(q(t)*(e*(sum(w)-2*t)-beta)for t in w)/(6*L)
        else:c=F(-1,24)
        v=n*factorial(d)*c*c/prod(map(q,w))
        for j in range(7):S2[d,j]+=v;v*=L
    assert [counts[k]for k in range(1,5)]==[1,123,7009,599011]
    prev=fetch('rates','density_resolve')
    assert all(F(prev[f'0{i}'])==sum(S2[k,i]for k in range(1,5))for i in range(7))
    return S2
basis=[(k,i)for k in range(1,5)for i in range(1 if k==1 else 3)]
@cache
def blocks():
    S=rates()
    X={tuple(map(int,k)):F(v) for k,v in fetch('blocks','density_resolve').items()}
    assert len(X)==756
    for (k,i),(l,j)in product(basis,repeat=2):
        assert X[3,0,i,j,k,l]==X.get((3,1,i,j,k,l),0)+X.get((3,1,j,i,l,k),0)
    return S,X
def trial(w,b,eta):
    assert w[0]==1 and len(w)==21
    S,X=blocks()
    x=dict(zip(basis,w[1:11]));y=dict(zip(basis,w[11:]));z={a:-x[a]/2 for a in basis}
    # p = b + sum m f + sum z (Hh) f + sum y J
    t=Counter({(k,1):F(-1,2) for k in range(1,5)})
    for k,i in basis:t[k,i]+=b*x[k,i];t[k,i+1]+=eta*x[k,i]-y[k,i]
    a=b+sum((z[k,i]+y[k,i])*S[k,i+1]for k,i in basis)
    d=b-sum(x[k,i]*S[k,i+1]for k,i in basis)
    p2=-(a-b)**2
    for (k,i),(l,j)in product(t,repeat=2):
        if k==l:p2+=t[k,i]*t[l,j]*S[k,i+j]
    for (k,i),(l,j)in product(basis,t):
        p2+=2*t[l,j]*(z[k,i]*X[3,0,i,j,k,l]+y[k,i]*X.get((3,1,i,j,k,l),0))
    for (k,i),(l,j)in product(basis,repeat=2):
        if k==l:d+=x[k,i]*x[l,j]*(b*S[k,i+j]+eta*S[k,i+j+1])
        d-=x[k,i]*x[l,j]*X[3,0,i,j,k,l]/2
        p2+=z[k,i]*z[l,j]*X[4,0,i,j,k,l]+2*y[k,i]*z[l,j]*X[4,1,i,j,k,l]
        p2+=y[k,i]*y[l,j]*(X[4,2,i,j,k,l]if i<=j else X[4,2,j,i,l,k])
    assert min(a,d,p2)>0
    return a,d,p2
def cut():
    r=fetch('checked','density_high');s=fetch('exact','density_high')
    assert s['matrix_sha256']==r['gram']['matrix_sha256']
    assert r['factor']['max_row']==s['row_max']<s['limit']==r['factor']['limit']
    assert r['source']['n']==7959
    R=F(r['source']['R']);C=F(r['source']['C'])
    assert R==144 and C==F('1.02')
    return R,C
def root(x):
    n=10**35
    return F(isqrt((n*n*x)//1)+1,n)
def ceiling(x):
    y=-(-10**15*x//1)
    return str(y//10**15)+'.'+str(y%10**15).zfill(15)
def certify(w,b,eta):
    R,C=cut()
    a,d,p2=trial(w,b,eta)
    p=root(p2)
    ell=1-eta-b/R
    assert ell>0 and 0<eta<1
    # Search directly in energy, independently of the quadratic-in-sigma formula.
    def excluded(E):
        r=b*C-ell*E
        if r<0:return True
        return a>root(d*r)+p*root(C-1+E/R)
    low=F();high=b*C/ell
    assert not excluded(low)and excluded(high)
    for i in range(150):
        h=(low+high)/2
        if excluded(h):high=h
        else:low=h
    s=root(C-1+high/R)
    assert p*s<a
    def budget(k):
        # Complete square when concave. p^2 is replaced by the rounded-up
        # square as well since a-p*s remains positive throughout.
        t=(1+k)/(1-eta)
        v0=t*(b-a*a/d)+R*(C-1)
        t1=t*a*p/d
        t2=R-t*(b-p*p/d)
        if t2*s>t1:return v0+t1*t1/t2
        return v0+s*(2*t1-t2*s)
    return dict(b=ceiling(b),eta=ceiling(eta),a=ceiling(a),p=ceiling(p),d=ceiling(d),
        ell=str(ell),sigma=ceiling(s),energy=ceiling(high),budgets={str(k):ceiling(budget(F(k,100)))for k in range(0,51,2)})
def main():
    d=fetch('energy')
    eta=F(fetch('candidate')['lam'])/2
    b=F(d['b'])
    assert 0<=b-(1-eta)*F(fetch('field')['I_upper'])<F(1,10**14)
    checked=certify(list(map(F,fetch('test'))),b,eta)
    assert checked==d
    return checked
if __name__=='__main__':audit_write('score',main())
