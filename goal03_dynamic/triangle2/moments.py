"""Sensitivity to joint second, fourth, sixth, eighth moment bounds for the displacement.

Uses the joint derivative constraints from weighted/moments.json and t228/checked.json.
"""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache
from math import comb,factorial,prod,ceil
from pathlib import Path
import json,gzip,sys
from weighted import root,shell,size,B,W,unit,row
from static_price import HERE,DEN,ball,K,q,fmt
assert __debug__
epsilons=tuple(map(F,('.005','.05','.2','1','4')))
coeff=json.loads(gzip.decompress((HERE/'coefficients.json.gz').read_bytes()))
assert coeff['modes']==[list(k) for k in ball] and coeff['unit']=='1e-24'
prices=[F(row['shell_prices'].get(str(k),0)) for k in K]


def slots(M):
    """Aggregate the labeled subsets before coefficient processing."""
    d=len(M)
    mult=prod(factorial(v) for v in Counter(M).values())
    for j in range(1,d+1):
        m=d-j
        for ids in combinations(range(d),j):
            I=tuple(M[i] for i in ids)
            L=[M[i] for i in range(d) if i not in ids]
            base=F(mult,factorial(j))/prod(q[i] for i in L)
            if j<=4:
                mean=sum(prices[i] if j==1 else K[i] for i in I)/F(j)
                yield (j,m,mean,None),base
            if (not m and j>=2) or (j==4 and m==1):
                n=j//2
                for x in combinations(range(j),n):
                    T=tuple(I[i] for i in x)
                    R=tuple(I[i] for i in range(j) if i not in x)
                    p=shell(T)
                    u,v=sorted([sum(K[i] for i in T)/F(n),sum(K[i] for i in R)/F(j-n)])
                    yield (j,m,(u,v),p),base/comb(j,n)/size(p)


def cache():
    group={'canonical_QA':(1,2,3,4),'total':(0,1,2,3,4),'trial_QA':(2,3,4,6),
           'trial_total':(2,3,4,5,6),'propagation':(2,3,4)}
    data={name:Counter() for name in group}
    for M,order,*v in coeff['rows']:
        if not M:
            zero=v
            continue
        blocks=defaultdict(F)
        for k,b in slots(M):
            blocks[k]+=b
        for name,cols in group.items():
            cap=max(abs(sum(v[2*i+j] for i in cols)) for j in (0,1))
            power=F(cap*cap*unit,DEN*DEN*order)
            for k,b in blocks.items():
                data[name][k]+=ceil(power*b)
    return {name:(data[name],[F(sum(zero[2*i+j] for i in cols),DEN) for j in (0,1)])
            for name,cols in group.items()}


def estimate(sums,Z,M):
    costs=[[] for _ in range(6)]
    for eps in epsilons:
        def R(p):
            return M[p]+eps*Z[p]
        H=defaultdict(F)
        D=defaultdict(F)
        for (j,m,g,p),entry in sums.items():
            x=F(entry,unit)
            if p is None:
                H[j,m]+=x/(g+eps)
            else:
                y=(g[0]+eps)*(g[1]+eps)
                D[j,m,p]+=x*(root(1/y) if m else 1/y)
        angular={}
        for j in range(2,6):
            b=max(v for (k,m,p),v in D.items() if k==j and not m)
            low=j//2*2
            angular[j,0]=root(b*R(low)*R(j*2-low))
        four=root(3*sum(size(p)*v*v for (j,m,p),v in D.items() if j==4 and m==1),4)
        angular[4,1]=four*root(R(6))*root(Z[4],4)
        # j=1 uses the original sharper J instead of K.
        for j in range(1,5):
            energy=R(2*j) if j>1 else F(row['joint_budget_upper'])+eps*Z[2]
            direct=root(energy*sum(v for (k,m),v in H.items() if k==j))
            costs[j].append((direct,eps,'all_HS'))
            if j>=2:
                separate=angular[j,0]+root(energy*sum(v for (k,m),v in H.items() if k==j and m>0))
                costs[j].append((separate,eps,'block_constant'))
        costs[4].append((angular[4,1]+angular[4,0],eps,'two_blocks'))
        costs[5].append((angular[5,0],eps,'constant'))
    return [min(t) for t in costs[1:]]


def budgets():
    inp=json.loads((HERE.parent/'weighted'/'moments.json').read_bytes())['costs']
    Z,M=[{int(k):F(v) for k,v in inp[name].items()} for name in ('field','gradient')]
    Z[2]=W**2
    M[2]=F('.086788')
    assert M[2]>=F(row['D_nz_second_upper'])
    Z[6]=min(W**6,Z[6])
    Z[8]=min(F('.7532')**8,Z[8])
    return Z,M


def main():
    Z,M=budgets()
    out={'scope':'Joint weighted displacement bounds, finite minus origin, static terms only',
         'field':{p:str(z) for p,z in Z.items()},'gradient':{p:str(z) for p,z in M.items()},'budget':{}}
    for name,(sums,z) in cache().items():
        terms=estimate(sums,Z,M)
        total=sum(x for x,eps,method in terms)
        out['budget'][name]=dict(upper=fmt(total,-1),
            by_order=[[fmt(x,-1),str(eps),method] for x,eps,method in terms],
            interval=[fmt(z[0]-total),fmt(z[1]+total,-1)])
    return out


if __name__=='__main__':
    print(json.dumps(main(),indent=2))
