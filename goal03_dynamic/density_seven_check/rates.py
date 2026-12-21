"""Rank seven and eight, exact transfer constants and zero-momentum orbit census."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_middle_check'))
from independent import modes,num,swap,Q,plus,zero,F,up,root,lin,m
from receipt7 import compare
from collections import Counter,defaultdict
from functools import cache
from math import comb
import numpy as np
@cache
def spectra():
    C=Counter()
    for i,q in Q.items():
        for j,r in Q.items():
            v=tuple(sorted(map(abs,plus(i,j))))
            C[v,q,r]+=1
    mult=Counter(tuple(sorted(map(abs,v)))for v in {plus(i,j)for i in modes for j in modes})
    assert sum(mult.values())==829 and sum(C.values())==123**2
    for (v,q,r),n in C.items():
        assert n%mult[v]==0
        C[v,q,r]=n//mult[v]
    return C
def bound(n,theta,L,tilt=True):
    f=F(n-1,2)
    beta=abs(lin)/m
    pairs=defaultdict(lambda:[F(),F(),F()])
    low=F(1000)
    for (v,q,r),count in spectra().items():
        K=9*sum(x*x for x in v)
        d=q+r+theta*(F(n-2,2*(n-1))*(q+r-2*m)-F(K,2))
        assert isinstance(d,F)and d>0
        low=min(low,d)
        a,b,c=pairs[v]
        z=F(count)/(q*r*d)
        a+=z*(root(q*r)if tilt else 1)
        b+=z*(q+r)
        c+=z*(q+r)**2*(root(1/(q*r))if tilt else 1)
        pairs[v]=[a,b,c]
    mx=Counter()
    for a,b,c in pairs.values():
        s2=f*f*a*c
        t=f*b
        h=s2-t*t
        assert h>=0
        s=root(s2)
        rates=dict(norm=s+beta,real=(s-t)/2,imag=root(h)/2,minus_real=(s+t)/2+beta)
        for l in L:
            rates['step_'+str(l)]=(root((2-2*l-l*t)**2+l*l*h)+l*s)/2+l*beta
        for k,val in rates.items():mx[k]=max(mx[k],val)
    mx['inverse']=1/(1-mx['real'])
    return dict(n=n,theta=str(theta),tilted=tilt,min_d=str(low),blocks_up_to_symmetry=len(pairs),
               upper={k:up(x)for k,x in mx.items()})
def classes():
    # Conjugate actions have the same number of fixed multisets.
    G={p[:123]for p in swap}
    inv={p:bytes(p.index(i)for i in range(123))for p in G}
    todo=set(G)
    while todo:
        g=min(todo)
        conj={bytes(h[g[i]] for i in inv[h])for h in G}
        assert conj<=todo
        todo-=conj
        yield g,len(conj)
def fixed(g):
    # A fixed word uses a common multiplicity on every cycle of g.
    # At degree d axial momentum is bounded by 3 min(d,8-d) if the
    # partial configuration is ever to close by degree eight.
    left=set(range(123))
    S=np.zeros((9,25,25,25),np.int64)
    S[0,12,12,12]=1
    while left:
        i=min(left);C=[]
        while i in left:
            C.append(modes[i]);left.remove(i)
            i=g[i]
        d=len(C)
        k=plus(*C)
        for a in range(d,9):
            A=[];B=[]
            R=min(a,8-a)*3
            for t in k:
                low=max(12-R,t);high=min(13+R,25+t)
                if low>=high:break
                A.append(slice(low,high))
                B.append(slice(low-t,high-t))
            if len(A)==3:S[(a,*A)]+=S[(a-d,*B)]
    return S[:,12,12,12]
def run():
    assert comb(130,8)<2**63
    counts=np.zeros(9,dtype=np.int64)
    for g,a in classes():counts+=a*fixed(g)
    assert not any(counts%48)
    counts=(counts//48).tolist()
    assert counts[6]==165966 and counts[7]==2361188
    out=[]
    for n,theta,l0,l1 in [(7,F('1.77'),F('.659'),F('.792')),(8,F('1.79'),F('.607'),F('.766'))]:
        for t,l in [(False,l0),(True,l1)]:
            out.append(bound(n,theta,(l,F('.8')),t))
    return dict(orbit_counts=counts,bounds=out)
if __name__=='__main__':compare(run(),'rates.json')
