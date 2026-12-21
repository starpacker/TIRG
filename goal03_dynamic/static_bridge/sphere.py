"""Direct ordinary-power generator and a homogeneous Gram test independent of dual.solve."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import factorial,prod
import json
import stein as st
here=st.here
O=(0,0,0)
N=[i for i in product(range(-3,4),repeat=3) if sum(x*x for x in i)<=9]
def neg(i):return tuple(-x for x in i)
def dot(i,j):return sum(a*b for a,b in zip(i,j))
K={i:9*dot(i,i) for i in N}
Q={i:F('2.974')+K[i] for i in N}
def sort(*v):return tuple(sorted(v))
def lf():
    # Ordinary powers in X-.824. Complex coordinate derivatives pair opposite modes.
    shells={k:[i for i in N if K[i]==k] for k in (9,18)}
    w={9:7,18:8}
    grad={O:Counter({(O,O):3,():-3/Q[O]})}
    for k,L in shells.items():
        a=F(w[k],len(L))
        grad[O][()]-=w[k]/Q[L[0]]
        for i in L:
            grad[O][sort(i,neg(i))]+=a
            grad[i]={sort(O,neg(i)):2*a}
    out=Counter({(O,):F(36)})
    beta=F(103,125)
    for i,E in grad.items():
        drift=Counter({(i,):-1-K[i]-beta**2/2})
        if i==O:drift[()]=-beta-beta**3/6
        for j in N:
            p=tuple(x-y for x,y in zip(i,j))
            if p in Q:drift[sort(j,p)]-=beta/2+F(9,50)*dot(j,p)
            for k in N:
                if k<j:continue
                t=tuple(x-y for x,y in zip(p,k))
                if t<k or t not in Q:continue
                S=(j,k,t)
                drift[S]-=F(1,prod(factorial(b) for b in Counter(S).values()))
        for L,c in E.items():
            for S,v in drift.items():out[sort(*L,*S)]+=c*v
    return out
def moments():
    # Direct Wick contractions. Each partial matching counted by its first vertex.
    acc=Counter()
    def wick(rem,keep,c):
        if not rem:
            acc[keep]+=c
            return
        i=rem[0]
        wick(rem[1:],keep+(i,),c)
        p=neg(i)
        for j in range(1,len(rem)):
            if rem[j]==p:wick(rem[1:j]+rem[j+1:],keep,c/Q[i])
    for M,c in lf().items():wick(M,(),c)
    v=sum(c*c*prod(factorial(b) for b in Counter(S).values())/prod(Q[i] for i in S)
          for S,c in acc.items() if S and c)
    return acc[()],v
def check():
    mean,var=moments()
    a=json.loads((here/'dual.json').read_bytes())
    assert F(a['test_Gaussian_mean'])<=mean<F(a['test_Gaussian_mean'])+F('1e-22')
    assert F(a['test_variance'])-F('1e-22')<var<=F(a['test_variance'])
    assert mean**2>F('.09154')**2*var
    t=json.loads((here/'cert.json').read_bytes())
    delta=F(json.loads((here.parent/'free_mean/account.json').read_bytes())['partial_lower'])
    labels={st.canon(k):s for k,s in st.target().items() if k}
    cols=[st.action(k) for k in labels if len(k)<=6]
    cols.append({k:F(t[s][0]) for k,s in labels.items()})
    assert len(cols)==18 and len(labels)==19
    w={k:st.var(k) for k in labels}
    assert sum(w[k]*(F(t[s][1])-F(t[s][0]))**2 for k,s in labels.items())<F('1e-60')
    d=[y.get((),0) for y in cols[:-1]]+[F(t['constant'][1])+delta+F('1e-30')]
    def dot2(x,y):return sum(a*x.get(k,0)*y.get(k,0) for k,a in w.items())
    # A single strict matrix inequality, no least-squares proposal or center restriction.
    sigma=F('.061864')
    A=[[sigma*sigma*dot2(x,y)-c*f for y,f in zip(cols,d)] for x,c in zip(cols,d)]
    pivots=0
    while A:
        m=A[0][0]
        assert m>0
        A=[
            [x-row[0]*y/m for x,y in zip(row[1:],A[0][1:])] for row in A[1:]]
        pivots+=1
    return dict(mean=str(mean),variance=str(var),pivots=pivots,necessary_below=str(sigma),
                physical_at_least='.09154',sign=None)
if __name__=='__main__':print(json.dumps(check(),indent=1))
