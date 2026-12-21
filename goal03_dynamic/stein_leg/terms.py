"""Fixed single mode coefficients for Stein tests. All Fourier labels are explicit."""
import os,sys,json
from pathlib import Path
from math import factorial,prod,isqrt,ceil
from fractions import Fraction as F
from collections import Counter
from functools import cache
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]))
from goal03_dynamic.stein_noise_review.verify import (
    S,o,add,neg,K,q,e1,m,b,lin,quad,trunc,scale,pairs,root,gaussian)
from goal03_dynamic.stein_diss.price import one
assert __debug__
sub=lambda a,b:add(a,neg(b))
st=set(S)
orient=list(S)[61:]
n={9:6,18:12,45:24}
reps={9:(1,0,0),18:(-1,-1,0),45:(1,2,0)}
def read(tag):
    return json.loads((here.parent/(tag+'.json')).read_bytes())
def out(x):
    y=ceil(10**15*x)
    return str(y//10**15)+'.'+str(y%10**15).zfill(15)
def pn(x,r):
    return root(x,r) if x else F()
@cache
def moment(bins):
    # Scalar majorant in normalized jumps: numerator unit=1e22.
    return gaussian(bins,14)
def norms(a,err):
    c=[root(x,2) if x else F() for x in a]
    e=[root(F(x),2)/scale if x else F() for x in err]
    base=moment(tuple(c))
    rem=gaussian(e,28)
    return {j:pn(base[j//2],j)+pn(rem[j],j) for j in range(2,29,2)}


def gram(rows):
    # Rows (constant, linear, quadratic). Input legs in each row total t.
    # Multiply row with its conjugate. Re-normalize the resulting ordinary square.
    P=Counter()
    nr=[0,0,0]
    for c,t,linv,terms in rows:
        coeff=Counter()
        if c:nr[0]+=1
        if linv:nr[1]+=1
        if linv:coeff[(t,)]+=linv
        for i,j,x in terms:
            nr[2]+=1
            coeff[tuple(sorted((i,j)))]+=x
            if t==o:c-=x
        if c:coeff[()]=c
        inv=[(tuple(neg(i) for i in key),y) for key,y in coeff.items()]
        for key,x in coeff.items():
            for lab,y in inv:
                P[tuple(sorted(key+lab))]+=x*y
    # If truncation happened to zero, use full slot count for affine coefficients.
    nr[:2]=[123,123]
    import itertools
    poly=P.copy()
    for d in (1,2):
        nx=Counter()
        for k,x in poly.items():
            for i,j in itertools.combinations(range(len(k)),2):
                if neg(k[i])==k[j]:
                    nx[k[:i]+k[i+1:j]+k[j+1:]]+=x
        for k,v in nx.items():
            assert v%d==0
            nx[k]=v//d
        P.update(nx)
        poly=nx
    sq=[0]*5
    for k,x in P.items():
        sq[len(k)]+=x*x*prod(factorial(z) for z in Counter(k).values())
    return norms([F(v,factorial(i)*scale**4) for i,v in enumerate(sq)],nr)


@cache
def entry(a,u):
    r=K(a)
    t=sub(a,u)
    k=K(u)
    l=trunc(lin(r,k,K(t)),q(t)) if t in st else 0
    c=trunc(-e1/q(a)) if a==u else 0
    terms=[(i,j,quad(r,k,K(i),K(j),K(add(u,i)),K(add(u,j)),a==u)) for i,j in pairs[t]]
    return c,t,l,terms
def modes(a):
    return [v for v in S if v not in [a,neg(a),o]]
def deriv(a,v,alpha=0):
    t=sub(a,v); k=K(t)
    scalev=K(v)**alpha if alpha else 1
    scalar=F(k+K(v)-K(a),50)-b
    l=trunc(scalar,q(t)*scalev) if t in st else 0
    terms=[(i,j,trunc(-F(1,2),q(i)*q(j)*scalev)) for i,j in pairs[t]]
    return 0,t,l,terms


def calc(a):
    prices={}
    prices['row']=gram([entry(a,v) for v in S])
    prices['zero']=gram([deriv(a,o)])
    for alpha in [0,1]:
        prices['D'+str(alpha)]=gram([deriv(a,v,alpha) for v in modes(a)])
    return {k:{p:out(z) for p,z in v.items()} for k,v in prices.items()}


def transfer():
    prop=read('stein_op/checked')['order']
    hs=read('stein/signed')['bounds']
    result={}
    for p in range(2,29,2):
        a=hs[str(p)]
        op=min(a['op'],prop[str(p)]['op'],hs['4']['op'] if p==2 else '99')
        result[p]=one(p,a['HS'],op)
    return result


def report():
    return {'transfer':transfer(),'coefficients':{k:calc(a) for k,a in reps.items()}}


if __name__=='__main__':
    print(json.dumps(report(),indent=2))
