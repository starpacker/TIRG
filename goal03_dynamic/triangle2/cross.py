"""Fourth traces for mixed Fourier cuts with two or three Wick legs at most.

The polynomial is Q(A') for the energy trial, finite minus origin. All bounds use
the joint displacement inputs and the seven-column Wick coefficient archive.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb,prod,factorial,ceil
from functools import lru_cache
import json
from moments import HERE,coeff,unit,q,K,DEN,budgets,root,shell,size,fmt

assert __debug__
cols=2,3,4,6
ep=tuple(map(F,('.005','.1','.5')))


def cuts(L,R,Z):
    m=len(Z)
    for k in range(m+1):
        for subset in combinations(Z,k):
            for w,group in [(0,R),(1,())]:
                p=shell(group+subset)
                yield w,k,p,comb(m,k)*size(p)


def sums():
    bins=Counter()
    for M,order,*v in coeff['rows']:
        d=len(M)
        if d<3:
            continue
        C=max(abs(sum(v[2*i+j] for i in cols)) for j in (0,1))
        mult=prod(factorial(v) for v in Counter(M).values())
        for j in range(2,d):
            m=d-j
            n=j//2
            base=F(C*C*unit*mult,DEN**2*order*factorial(j)*comb(j,n))
            for ids in combinations(range(d),j):
                I=tuple(M[t] for t in ids)
                Z=tuple(M[t] for t in range(d) if t not in ids)
                # Duplicate choices on repeated labels remain distinct.
                b=ceil(base/prod(q[i] for i in Z))
                for x in combinations(range(j),n):
                    L=tuple(I[i] for i in x)
                    R=tuple(I[i] for i in range(j) if i not in x)
                    g=sum(K[i] for i in L),sum(K[i] for i in R)
                    for w,k,p,div in cuts(L,R,Z):
                        bins[j,m,g,w,k,p]+=(b+div-1)//div
    return bins


@lru_cache(None)
def weight(j,g,eps):
    L=F(g[0],j//2)+eps
    R=F(g[1],j-j//2)+eps
    # The two slot weights together use the 3/2 power of the gradient norm.
    if j==3:
        return root(1/L)/R
    return root(1/(L*R)**3,4)


def rates(blocks):
    out=Counter()
    for (j,m,w,k,p),b in blocks.items():
        out[j,m,w,k]+=size(p)*b*b
    ans={}
    for j in range(2,5):
        for m in range(1,6-j):
            v=0
            for x in range(m+1):
                for y in range(m-x+1):
                    z=m-x-y
                    a=min(out[j,m,0,x],out[j,m,0,m-y],out[j,m,1,z])
                    v+=(comb(m,x)*comb(m-x,y))**2*a
            assert v>0
            ans[j,m]=root(F(v,unit**2),4)
    return ans


def main():
    Z,M=budgets()
    raw=sums()
    choices={j:[] for j in (2,3,4)}
    for eps in ep:
        blocks=Counter()
        for (j,m,g,w,k,p),a in raw.items():
            blocks[j,m,w,k,p]+=ceil(a*weight(j,g,eps))
        norms=rates(blocks)
        def L(p):
            return M[p]+eps*Z[p]
        factors={2:root(L(2)**2*L(4),4),3:root(L(4)**3,4),4:root(L(4)*L(6)**2,4)}
        for j in choices:
            terms=[norms[j,m]*factors[j] for m in range(1,6-j)]
            choices[j].append((sum(terms),eps,terms))
    # Deterministic (m=0) terms are a direct block maximum.
    constant={}
    for M0,order,*v in coeff['rows']:
        j=len(M0)
        if j not in choices:
            continue
        n=j//2
        mult=prod(factorial(v) for v in Counter(M0).values())
        C=max(abs(sum(v[2*i+x] for i in cols)) for x in (0,1))
        for idx in combinations(range(j),n):
            a=tuple(M0[t] for t in idx)
            b=tuple(M0[t] for t in range(j) if t not in idx)
            p=shell(a)
            base=F(mult*C*C,order*DEN**2*factorial(j)*size(p)*comb(j,n))
            for eps in ep:
                u=F(sum(K[x] for x in a),n)+eps
                w=F(sum(K[x] for x in b),j-n)+eps
                key=j,eps,p
                constant[key]=constant.get(key,0)+ceil(unit*base/(u*w))
    prior=json.loads((HERE/'moments.json').read_bytes())['budget']['trial_QA']
    prices=[F(t[0]) for t in prior['by_order']]
    out={}
    for j,entries in choices.items():
        random,e,terms=min(entries)
        costs=[]
        for eps in ep:
            upper=max(v for (a,b,p),v in constant.items() if a==j and b==eps)
            l=j//2*2
            costs.append(root(F(upper,unit)*(M[l]+eps*Z[l])*(M[2*j-l]+eps*Z[2*j-l])))
        cost=random+min(costs)
        prices[j-1]=min(prices[j-1],cost)
        out[j]=dict(random_by_m=[fmt(t,-1) for t in terms],epsilon=str(e),constant=fmt(min(costs),-1),
                    mixed_price=fmt(cost,-1),retained=fmt(prices[j-1],-1))
    return dict(scope='trial_QA only. Static terms of the finite-minus-origin difference.',
                terms=out,absolute_transfer_upper=fmt(sum(prices),-1))


if __name__=='__main__':
    print(json.dumps(main(),indent=2))
