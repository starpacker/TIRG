"""Certified directional majorants for the signed static six-zero-mode term."""
import os,sys
from pathlib import Path
from functools import lru_cache
from itertools import product
from fractions import Fraction as F
from math import comb
import json
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]))
from goal03_dynamic.six_static.check import gn,costs,out,orbit,star
from goal03_dynamic.coupling.products import power as positive_power
import numpy as np


def power(x,a):
    return positive_power(x,a,10**26)


def up(x):
    return np.nextafter(x,np.inf)


def upper(x):
    y=float(up(float(x)))
    assert F(y)>=x>=0
    return y


def down(x):
    return np.nextafter(x,-np.inf)


def lower(x):
    y=float(down(float(x)))
    assert 0<=F(y)<=x
    return y


def monomial(name,r):
    v=tuple(map(int,name))
    i,a,b,c=v
    n=sum(v)
    alpha=F(n)/r
    assert 0<alpha<=1 and (n==10 or alpha<1)
    C=comb(6,i)*comb(2,b)*gn(name[1:],i,1-alpha)
    return C,alpha,tuple(t/(2*alpha) for t in v)


@lru_cache(None)
def interval(key):
    L=1<<(key.bit_length()-1)
    return F(key-L,L),F(key-L+1,L)


@lru_cache(None)
def beta(k,h,g):
    a,b=interval(k)
    x=min(b,max(a,h/(h+g))) if h+g else a
    return upper(power(x,h)*power(1-x,g))


def faces(v):
    return ((sum(v[1:]),v[0]),(v[2]+v[3],v[1]),(v[3],v[2]))


def certify(terms,d0,d1,cap):
    # A binary integer k >= 1 codes [k/2^l-1,(k+1)/2^l-1], l=floor(log2 k).
    # The two halves are coded by 2*k,2*k+1. Every box must pass.
    boxes=np.ones((1,3),np.int64)
    levels=0
    total=0
    closed=0
    indices=[sorted(set(legs[d] for _,legs in terms)) for d in range(3)]
    U,V,T=map(lower,(d0,d1,cap))
    while len(boxes):
        assert levels<48
        total+=len(boxes)
        lookup=[]
        ends=[]
        for d in range(3):
            ids,inv=np.unique(boxes[:,d],return_inverse=True)
            ids=list(map(int,ids.tolist()))
            inv=inv.reshape(-1)
            lookup.append({(h,g):np.array([beta(k,h,g) for k in ids])[inv]
                           for h,g in indices[d]})
            ends.append(np.array([[float(y) for y in interval(k)] for k in ids])[inv])
        left=np.array([x[:,0] for x in ends])
        y,v,w=left
        K=down(y*down(9+down(v*down(9+down(27*w)))))
        denom=down(U+down(V*K))
        assert denom.min()>0
        bound=np.zeros(len(boxes))
        for c,legs in terms:
            weight=c
            for d,leg in enumerate(legs):
                weight=up(weight*lookup[d][leg])
            bound=up(bound+weight)
        bad=bound>down(T*denom)
        closed+=len(boxes)-int(bad.sum())
        boxes=boxes[bad]
        if not len(boxes):
            break
        # Splitting priority is a heuristic and is never used for certification.
        right=np.array([x[:,1] for x in ends])[:,bad].T
        length=right-left[:,bad].T
        axis=(length/np.maximum(right,[.001,.2,.3])).argmax(axis=1)
        ids=np.arange(len(boxes))
        boxes[ids,axis]*=2
        spare=boxes.copy()
        spare[ids,axis]+=1
        boxes=np.concatenate((boxes,spare))
        levels+=1
    assert total==2*closed-1
    return dict(depth=levels,boxes=total,accepted_leaves=closed)


def check_block(r,data,names):
    S,B,e=costs(r)
    lam=F(data['lam'])
    cap=F(data['cap'])
    assert 0<lam<1 and set(data['theta'])==set(names)
    d0=lam/S+(1-lam)*e/B
    d1=(1-lam)/B
    base=F()
    terms=[]
    for name in names:
        theta=F(data['theta'][name])
        assert theta>0
        C,a,v=monomial(name,r)
        rate=C*power(theta,a)
        base+=(1-a)*rate
        terms.append((upper(rate*a/theta),faces(v)))
    result=certify(terms,d0,d1,cap)
    result.update(cap=str(cap),intercept=out(base),upper=out(base+cap))
    return result


def report():
    assert __debug__ and orbit()==24
    assert star(1)==24 and star(1,True)==12
    # Six diagonal edges, six ordered pairs with both endpoints shared,
    # 24 ordered pairs with exactly one shared endpoint.
    assert star(2)==6*6*24+(6*6+24*5)*4
    assert star(2,True)==6*6*4+(6*6+24*5)
    data=json.loads((here/'anchors.json').read_text(encoding='utf8'))
    old=json.loads((here.parent/'six_static'/'checked.json').read_text(encoding='utf8'))
    groups={}
    for h in product(range(7),range(2),range(3),range(2)):
        if sum(h):
            key=''.join(map(str,h))
            r=F(old['terms'][key]['r'])
            groups.setdefault(r,[]).append(key)
    assert sum(map(len,groups.values()))==83
    result={}
    for r,names in groups.items():
        if r==2:
            assert names==['0001']
            C,alpha,_=monomial('0001',r)
            _,B,e=costs(r)
            row=dict(upper=out(C*power(B/(45+e),alpha)))
        elif r==6:
            assert all(k[1:]=='000' for k in names)
            S=costs(r)[0]
            total=sum(C*power(S,a) for k in names for C,a,_ in [monomial(k,r)])
            row=dict(upper=out(total))
        else:
            row=check_block(r,data[str(r)],names)
        result[str(r)]=row
    return dict(abs_upper=out(sum(F(x['upper']) for x in result.values())),groups=result)


if __name__=='__main__':
    print(json.dumps(report(),indent=2))
