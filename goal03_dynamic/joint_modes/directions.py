"""A simultaneous angular support for mixed products under the dissipative Stein coupling."""
from fractions import Fraction as F
from pathlib import Path
from functools import cache
from math import prod,ceil
from collections import defaultdict
import json,sys
here=Path(__file__).resolve().parent
for f in ('six_j','strong_angular'):
    sys.path.insert(0,str(here.parent/f))
import angles as A
import cubic_cost as C
assert __debug__ and Path(A.__file__).resolve().parent==here.parent/'strong_angular'
K=(9,18,45)
ranks=tuple(map(int,A.inputs))
R={p:F(A.inputs[str(p)]['s'])**p for p in ranks}
one=10**21
def ru(x):return F(ceil(x*one),one)
def out(x):return f'{ceil(x*one)//one}.{ceil(x*one)%one:021d}'
P=A.power

@cache
def caps(p):
    # alpha+beta k x^j, plus unweighted x powers.
    d=[(F(1),F(),0)]
    for j,row in A.inputs[str(p)]['steps'].items():
        d.append((R[p]/F(row['moment']),F(),int(j)))
        d.append((F(),R[p]/F(row['gradient']),int(j)))
    d.extend((R[p]/F(a),R[p]/F(b),1) for _,_,_,a,b in A.planes[str(p)])
    return tuple(d)
@cache
def orders(n,total):
    if not n:return (2,)
    v={F(p) for p in ranks if p>n or p==n==total}
    if n!=total:
        for k in (2,3,4,5,6,8,10,12,14):
            r=F(k*n,k-1)
            if 2<=r<=14:v.add(r)
    return tuple(sorted(v))

def mix(r):
    p=int(r)//2*2
    return [(j,w) for j,w in [(p,F(p+2-r)/2),(p+2,F(r-p)/2)] if w]

@cache
def pieces(key,r):
    i,*w=key
    n=sum(key)
    if not n:return F(1),{}
    a=F(n)/r
    m=sum(w)
    g=i/(2*a)
    h=m/(2*a)
    u=F(1)
    betas=defaultdict(F)
    for p,t in mix(r):
        e=a*t
        u*=P(R[p],e)
        if h>=1:
            for l,x in enumerate(w):
                if x:
                    betas[p,l,h,g]+=e*x/m
                    u*=P(F(x,m),(h-1)*e*x/m)
        else:
            if h:
                assert m==1
                betas[p,w.index(1),F(1),F()]+=e*h
            betas[p,-1,F(),g/(1-h)]+=e*(1-h)
    assert sum(betas.values())==a and 0<a<=1
    return u,dict(betas)
@cache
def terms(slot,Z):
    ans=[]
    for key,tag in C.tables(slot,Z).items():
        rows=[]
        for r in orders(sum(key),Z+6):
            u,betas=pieces(key,r)
            v=C.term(Z,key,tag,r)
            rows.append((ru(v*u),betas,r))
        ans.append((key,rows))
    return ans

M=160
grid=tuple(F(i*i,M*M) for i in range(M+1))
@cache
def box(h,g):
    z=h/(h+g) if h+g else F()
    vals=[]
    for a,b in zip(grid,grid[1:]):
        t=min(max(z,a),b)
        vals.append(ceil(one*P(t,h)*P(1-t,g)))
    return tuple(vals)

@cache
def cost(p):
    # (c + d*k) x^j, except affine mixed intercept
    def col(k,x):
        return tuple((a+b*k*x if a and b else (a+b*k)*x**j) for a,b,j in caps(p))
    return [col(k,x) for k in K for x in grid[:-1]]

def check(slot,Z,anchor):
    coeff=defaultdict(F)
    constant=F()
    choices=defaultdict(int)
    for key,rows in terms(slot,Z):
        chosen=anchor["r"][''.join(map(str,key))]
        u,betas,r=next(v for v in rows if str(v[2])==chosen)
        th=lambda z:F(anchor["th"][str(z)])
        val=ru(u*prod(P(th(z),a) for z,a in betas.items()))
        constant+=val*(1-sum(betas.values()))
        choices[str(r)]+=1
        for z,a in betas.items():
            coeff[z]+=val*a/th(z)
    fee=constant
    rows={}
    for p in ranks:
        prices=[F(x) for x in anchor['dual'][str(p)]]
        assert len(prices)==len(caps(p)) and min(prices)>=0
        active=[(i,q) for i,q in enumerate(prices) if q]
        values=[0]*(3*M)
        for (q,l,h,g),v in coeff.items():
            if q!=p:continue
            b=box(h,g)
            a=ceil(one*v)
            for j in (range(3) if l<0 else [l]):
                for z,t in enumerate(b):
                    values[j*M+z]+=a*t
        err=max([0]+[F(w,one**2)-sum(v[j]*c for j,c in active) for w,v in zip(values,cost(p),strict=True)])
        fee+=sum(prices)+err
        rows[p]=dict(dual=out(sum(prices)),slack=out(err))
    return dict(upper=out(fee),intercept=out(constant),by_p=rows,orders=dict(choices))
if __name__=='__main__':
    cases=json.loads((here/'anchors.json').read_text())
    print(json.dumps({k:check(int(k[0]),int(k[1:]),a) for k,a in cases.items()},indent=1))
