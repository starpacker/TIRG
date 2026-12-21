"""All real Fourier modes of D = B+QY, on the same stationary coupling."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb, factorial as fac, lcm, isqrt, ceil
from pathlib import Path
import json
def norm2(k):return sum(x*x for x in k)
def code(k):return k[0]+32*k[1]+1024*k[2]
index={code(k):9*norm2(k) for k in product(range(-3,4),repeat=3) if norm2(k)<=9}
q={k:1487+500*w for k,w in index.items()}
den=lcm(*q.values())
v={k:500*(den//d) for k,d in q.items()}
assert len(index)==123
m=F('2.974')
beta=F('.824')
lin=m-1-beta**2/2-F(sum(v.values()),2*den)
bias=-beta-beta**3/6+sum((F(K,50)-beta/2)*v[k] for k,K in index.items())/den
base=10**24
def root(a,n=2):
    if a==0:return F()
    assert n in (2,4) and a>0
    x=ceil(a*base**n)-1
    y=isqrt(x)
    if n==4:y=isqrt(y)
    return F(y+1,base)
def text(v):
    x=ceil(v*base)
    return f'{x//base}.{x%base:024d}'
def convolution(a,b):
    z=Counter()
    for i,r in a.items():
        for j,t in b.items():z[i+j]+=r*t
    return z
vv=convolution(v,v)
Z={0:{0:1},1:v,2:vv}
def masked(T):return {k:sum(T.get(i-k,0) for i in index) for k in vv}
cut={r:masked(data) for r,data in Z.items()}
def comparison():
    E2=0
    for i,t in v.items():
        for j,u in v.items():
            if i+j in index:
                E2+=(index[i]+index[j]-index[i+j]-F('41.2'))**2*t*u
    return [bias**2, lin**2*sum(v.values())/den,2*F(E2,10000*den**2),
            F(sum(t*cut[2][i] for i,t in v.items()),6*den**3)]
here=Path(__file__).resolve().parent
def read(path):return json.loads((here.parent/(path+'.json')).read_bytes())
mom=read('free_mean/mixed')
def S(p,l):return F(mom[str(p)]['steps'][str(l)]['moment']) if l else F(mom[str(p)]['s'])**p
def T(p,l):return F(mom[str(p)]['steps'][str(l+1)]['gradient'])
def charge(j,rho,t):
    p=4*j
    return (sum(comb(2*j,l)*(rho-1)**l*S(p,l) for l in range(2*j+1))
      +t*rho*sum(comb(2*j-1,l)*(rho-1)**l*T(p,l) for l in range(2*j)))
def bins(j,rho,t,weight=root):
    assert j in (1,2) and rho>=1 and t>=0
    inv={}
    A=Counter()
    B=defaultdict(Counter)
    for I in product(index,repeat=j):
        b=sum(i!=0 for i in I)
        k=sum(index[i] for i in I)
        if (b,k) not in inv:inv[b,k]=ceil(weight(1/(1+t*F(k,j)))*base/rho**b)
        z=inv[b,k]
        a=sum(I)
        A[a]+=z
        if j==1:
            for g in index:
                if a+g in index:
                    y=(5*(k+index[g]-index[a+g])-206)**2*v[g]*z
                    B[0][a]+=y
                    B[1][a+g]+=y
        elif a in index:
            B[0][a]+=(5*(k-index[a])-206)**2*z
    result={}
    if j==1:result[0,0]={i:lin**2*z/base for i,z in A.items()}
    for s,d in B.items():
        result[2-j,s]={k:F(y*comb(2,j)**2,base*500**2*den**(2-j)) for k,y in d.items()}
    r=3-j
    for s in range(r+1):
        if s==r:
            d={k:sum(A.get(k-a,0)*z for a,z in Z[s].items()) for k in index}
        else:
            d=convolution(A,Z[s])
            d={k:z*cut[r-s][k] for k,z in d.items()}
        result[r,s]={k:F(z*comb(3,j)**2,base*36*den**r) for k,z in d.items()}
    return result
def fourth(j,tab,arm):
    aa=Counter()
    for m,n in product(range(4-j),repeat=2):
        for h in range(min(m,n)+1):
            x=tab[m,m-h if arm=='input' else h]
            y=tab[n,n-h if arm=='input' else h]
            d=sum(q*y[k] for k,q in x.items() if k in y)
            aa[m+n-2*h]+=comb(m,h)*comb(n,h)*fac(h)*root(d)
    return sum(fac(k)*a*a for k,a in aa.items())
def price(j,rho,t):
    tab=bins(j,rho,t)
    m={arm:fourth(j,tab,arm) for arm in ('input','output')}
    p=charge(j,rho,t)
    return dict(j=j,rho=str(rho),t=str(t),charge=text(p),
                fourth={k:text(a) for k,a in m.items()},cost=text(root(min(m.values())*p,4)))
def cubic():
    return (root(S(6,0))+2*root(122*S(6,1))+122*root(S(6,2)))/6
def run():
    E=comparison()
    total=root(sum(E))+cubic()
    trial={}
    for j in [1,2]:
        trial[j]=min([price(j,F(a),F(t)) for a,t in [(1,0),(1,1),(1,3),(1,8),(3,0),(3,2),(6,0),(8,0)]],
            key=lambda row:F(row['cost']))
        total+=F(trial[j]['cost'])
    return dict(gamma_rank2=list(map(text,E)),gamma_norm=text(root(sum(E))),trial=trial,
        cubic=text(cubic()),norm=text(total),D2=text(total**2))
if __name__=='__main__':print(json.dumps(run(),indent=1))
