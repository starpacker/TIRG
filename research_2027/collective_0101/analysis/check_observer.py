"""Exact Fourier polynomial and column-rank checks, no dynamics or physical data."""
from itertools import product
from collections import defaultdict
from random import Random

r=10
dot=lambda p,q: sum(i*j for i,j in zip(p,q))
add=lambda p,q: tuple(i+j for i,j in zip(p,q))
sub=lambda p,q: tuple(i-j for i,j in zip(p,q))
neg=lambda p: tuple(-i for i in p)
sphere=sorted(k for k in product(range(-r,r+1),repeat=3) if dot(k,k)<=r*r)
B=[k for k in sphere if dot(k,k)<=1]
BB=sorted(set(add(p,q) for p,q in product(B,repeat=2)))
S=[k for k in sphere if 121*r*r<400*dot(k,k)<169*r*r]
assert (len(B),len(BB))==(7,25)
assert not (set(S)&set(add(p,q) for p,q in product(B,BB)))

# Y=sqrt(3)*z, x=sqrt(3)*u. All cosine-pair amplitudes are exact inputs.
gen=Random(13419)
def paired(points):
    allowed=[k for k in points if k>=neg(k)]
    out={}
    for k in allowed:
        out[k]=out[neg(k)]=gen.choice([1,2,4,-1,-2,-3])
    return out
base=[k for k in sphere if k>neg(k) and k not in B]
z=paired(gen.sample(base,85))
u=paired(B)
def mul(x,y):
    out=defaultdict(int)
    for p,a in x.items():
        for q,b in y.items():
            out[add(p,q)]+=a*b
    return out
def drift(v):
    # -6*r^2*25/sqrt(3) times nonlinear physical drift
    vv=mul(v,v)
    out=defaultdict(int)
    for k in S:
        out[k]=25*r*r*sum(a*vv.get(sub(k,p),0) for p,a in v.items())
        out[k]+=81*sum(a*v.get(sub(k,p),0)*dot(p,sub(k,p)) for p,a in v.items())
    return out

zz,uu=mul(z,z),mul(u,u)
full,base_drift=drift({**z,**u}),drift(z)
rows=[]
for k in S:
    A=[25*r*r*zz.get(sub(k,p),0)+54*dot(p,sub(k,p))*z.get(sub(k,p),0) for p in B]
    C=[25*r*r*z.get(sub(k,p),0) for p in BB]
    assert full[k]-base_drift[k]==3*(sum(a*u[p] for a,p in zip(A,B))+
                                     sum(a*uu[p] for a,p in zip(C,BB)))
    rows.append(A+C)
# Nonzero integer minor witnessed by row reduction after reducing modulo 1009.
# Rank in the complexified Fourier basis implies rank on the paired real form.
pivot={}
for row in rows:
    v=[a%1009 for a in row]
    for i in range(len(v)):
        if v[i]==0:
            continue
        if i not in pivot:
            pivot[i]=[a*pow(v[i],-1,1009)%1009 for a in v]
            break
        v=[(a-v[i]*b)%1009 for a,b in zip(v,pivot[i])]
assert len(pivot)==len(B)+len(BB)
print("PASS: drift on",len(S),"thermal outputs, full column rank",len(pivot),
      "for one algebraic field (7 linear + 25 square coefficients)")
