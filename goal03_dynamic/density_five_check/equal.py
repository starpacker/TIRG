"""Independent equal-time checks for J5. No draws or trajectory data."""
from pathlib import Path
import sys
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'density_five'))
import collapse as t
from collections import Counter,defaultdict
from fractions import Fraction as F
import numpy as np
import json
from functools import cache
from itertools import product
assert __debug__ and t.here==home.parent/'density_five'
data=json.loads((t.here/'channels.json').read_bytes())
@cache
def q(a):return 2974+9000*sum(v*v for v in a)
def neg(a):return tuple(-v for v in a)
def plus(a,b):return tuple(x+y for x,y in zip(a,b))
Z=(0,0,0)
m=q(Z)
legs=((1,0,0),(1,2,0),(-1,-1,0),(-1,-1,0))
assert t.legs==legs or tuple(t.legs)==legs
Q=tuple(map(q,legs))
@cache
def pairs(a):
    return tuple((p,r,q(p)+q(r)+m-q(a))
                 for p in product(range(-3,4), repeat=3)
                 if m<q(p)<=83974 and m<q(r:=plus(a,neg(p)))<=83974 and p<r)
def entry(k):return ','.join(map(str,k))
def endpoints():
    # Work in the original four slots, before the cubic quotient, on
    # frame x=j+u>0 and on each reverse insertion cell y=l+v.
    n=12
    u,w=np.polynomial.legendre.leggauss(n)
    u=(u+1)/2
    w=w/2
    D=250000
    h=1/250
    rank=np.array([1,3,5])
    cost=defaultdict(float)
    last=defaultdict(float)
    count=Counter()
    for times,c in t.g.weights().items():
        for j in range(max(times)):
            active=[i for i,e in enumerate(times)if e>j]
            x=j+u
            lag=np.array([times[i]-x for i in active]) # active to cut
            plain=-h*float(c)*w*np.exp(-np.array([Q[i]for i in active])@lag/D)
            M=-np.expm1(-lag*5948/D)*(D/5948)
            A=M.sum(axis=0)
            B=(M*M).sum(axis=0)/12+A*A/8
            start=np.exp(-sum(Q[i]*(x-times[i])for i in range(4)if i not in active)/D)
            for pos,a in enumerate(active):
                ds=sorted({d for _,_,d in pairs(legs[a])})
                r=np.array(ds)[:,None]
                def decay(l):return (-D/l)*np.expm1(-lag[pos]*l/D)
                term=(A*decay(r)/4+(decay(r)-decay(r+5948))*D/(3*5948))
                nu=plain*(B+(len(active)+2)*term)
                for d,o in zip(ds,nu@start):last[Q[a],d]+=o
                for l in range(j+1):
                    early=[i for i,v in enumerate(times)if v<=l]
                    RR=sum(Q[i]for i in early)
                    base=sum(Q[i]*(l-times[i])for i in early)
                    end=u if l==j else np.ones(n)
                    # Conditional OU rates for p,r and Y in the original unshifted frame.
                    nu0=rank[None,:]*m+Q[a]+r-m
                    for mark in early:
                        visible=[i for i in range(4) if i not in (mark,a)]
                        for b in [None,*visible]:
                            J=0 if b is None else Q[b]
                            if b is None:cols=list(range(len(ds)))
                            else:
                                cand=[ds.index(d)for p,z,d in pairs(legs[a])if neg(legs[b]) in (p,z)]
                                if not cand:continue
                                assert len(cand)==1
                                cols=cand
                                kind='early' if b in early else ('cut' if b in active else 'middle')
                                count[kind]+=1
                                if legs[mark]==legs[b]:count['repeat_mark']+=1
                                if legs[visible[0]]==legs[visible[1]]:count['repeat_visible']+=1
                            # For opposite pair contraction use the exact covariance
                            # e^{-q_b(x-r_b)} / q_b instead of two mean factors.
                            rate=nu0[cols]-(J if b is not None else 0)
                            init=(base+rate[:,:,None]*(x-l))
                            if b is not None:init=init+J*(x-np.clip(times[b],l,x))
                            for d0 in visible:
                                if d0==b:continue
                                if times[d0]>l:
                                    init=init+Q[d0]*(np.minimum(times[d0],x)-l)
                                    rate=rate+Q[d0]
                            # If b is fixed to y, covariance exp(-q_b (x-y)) still
                            # contributes +q_b to the v rate, but NOT to the slope at l.
                            if b in early:rate=rate+J
                            slope=(rate-RR)[:,:,None]/D
                            dy=slope*end
                            ratio=np.ones_like(dy)
                            np.divide(np.expm1(dy),dy,where=dy!=0,out=ratio)
                            ans=h*np.sum(nu[cols,None,:]*np.exp(-init/D)*ratio*end,axis=-1)
                            for q0,values in zip(cols,ans):
                                for rk,val in zip(rank,values):
                                    cost[Q[a],Q[mark],ds[q0],rk,J]+=val
    def check(name,tbl):
        old=data[name]
        assert {entry(k)for k in tbl}==set(old)
        err=max(abs(1e6*y-float(old[entry(k)][0]))for k,y in tbl.items())
        assert err<3e-8,err
        return len(tbl),float(err)
    return dict(endpoint=check('endpoint',last),propagated=check('propagated',cost),contacts=dict(count))
def compare():
    # Expand the endpoint ordinary product one original position at a
    # time. In the marked term, Wick creation is by 2q X after removal
    # of its derivative contribution. Do NOT contract this marked slot.
    seen=Counter()
    lo=Counter()
    hi=Counter()
    def interval(name,key):return tuple(map(F,data[name][entry(key)]))
    def account(word,tag,s,x):
        H=t.c.enc(word)
        lo[H,tag]+=s*x[0]
        hi[H,tag]+=s*x[1]
    for a in range(3):
        others=[legs[i]for i in range(4)if a!=i]
        for p,r,d in pairs(legs[a]):
            full=[p,r,*others]
            opp=[(i,j)for i in range(2)for j in range(2,5)if full[i]==neg(full[j])]
            assert len({i for i,j in opp})<=1
            seen['pairs']+=1
            seen['double']+=int(len(opp)==2)
            for j,f in [(1,15*F(1000,m)**2),(3,10*F(1000,m)),(5,F(1))]:
                for hit in [None,*opp]:
                    V=[v for i,v in enumerate(full)if hit is None or i not in hit]+[Z]*j
                    coeff=f*(F(1000,q(full[hit[0]]))if hit else 1)
                    for name,key in [('endpoint','C'),('preparation','P')]:
                        account(V,key,coeff,interval(name,(Q[a],d)))
                for mark in range(2,5):
                    ma=full[mark]
                    # S already counts the equal marks and equal surviving contacts.
                    for hit in [None,*[e for e in opp if e[1]!=mark]]:
                        V=[v for i,v in enumerate(full)if hit is None or i not in hit]+[Z]*j
                        b=q(full[hit[0]]) if hit else 0
                        occ=1 if hit is None else sum(y!=mark for x,y in opp)
                        coeff=f*(F(1000,b)if b else 1)/(full[2:].count(ma)*occ)
                        ss=interval('propagated',(Q[a],q(ma),d,j,b))
                        account(V,'C',coeff*F(q(ma),500),ss)
                        account(V,t.c.id0[ma],coeff,ss)
    raw=t.base()
    for H,(E,P,m0)in raw.items():
        for tag,val in {'C':E,'P':P,**m0}.items():
            assert (lo.pop((H,tag)),hi.pop((H,tag)))==val
    assert not lo and not hi
    return dict(terms=len(raw),**seen)
if __name__=='__main__':
    print(json.dumps(dict(positions=compare(),quadrature=endpoints()),indent=1))
