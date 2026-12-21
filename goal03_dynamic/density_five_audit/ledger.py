"""Independent integer recombination and high-precision evaluation of every chosen price."""
from pathlib import Path
import json
from math import prod,lcm,factorial as fac
from decimal import Decimal as D,getcontext
from fractions import Fraction as F
from collections import Counter,defaultdict
from itertools import product
from functools import cache
from heapq import heappush,heappop
assert __debug__
here=Path(__file__).resolve().parent
getcontext().prec=70
def data(y):return json.loads((here.parent/(y+'.json')).read_bytes())
def read(y):return data('density_five/'+y)
legs=((1,0,0),(1,2,0),(-1,-1,0),(-1,-1,0))
zero=(0,0,0)
def q(k):return 2974+9000*sum(x*x for x in k)
Q=tuple(q(k) for k in legs)
m={q(k):k for k in legs}
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def dec(x):return D(x.numerator)/D(x.denominator)
@cache
def eigen():
    # Dijkstra over momentum paths; no separate formula for the sector gap.
    letters=[j for j in product(range(-3,4),repeat=3) if j!=zero and q(j)<=83974]
    best={zero:0};stack=[(0,zero)]
    while stack:
        d,k=heappop(stack)
        if d!=best[k]:continue
        for j in letters:
            e=d+q(j)
            h=add(k,j)
            if e<best.get(h,90000):
                best[h]=e
                heappush(stack,(e,h))
    return best
def piece(row,keys):
    # First propagate exact intervals on the Bernstein coefficients under a
    # common denominator. Pay a one-sided truncation interval for each matrix entry.
    c={1:15*F(1000,2974)**2,3:10*F(1000,2974),5:1}
    A={}
    for key,w,e in keys:
        assert e>0
        k,d,j,b=key
        idx=row['cols'].index(key)
        assert idx not in A
        y=c[j]*F(1_000_000,10**28)*(F(1000,b)if b else 1)
        A[idx]=w,e,y
    den=lcm(*(y.denominator for z,e,y in A.values()))
    coeff={i:([x*int(den*y)for x in z],e*int(den*y))for i,(z,e,y)in A.items()}
    E=defaultdict(lambda:[0]*33)
    for d,i,j,g in row['lower']:
        if i not in A or j not in A:continue
        assert i>=j
        X,a=coeff[i];Y,b=coeff[j]
        h=1 if i==j else 2
        # g <= A_ij*grid <= g+1. Use the larger endpoint over
        # the four corners of the signed coefficient rectangles.
        for l,(x,y)in enumerate(zip(X,Y)):
            corners=((x-a)*(y-b),(x-a)*(y+b),(x+a)*(y-b),(x+a)*(y+b))
            lo,hi=min(corners),max(corners)
            E[d][l]+=h*max(g*lo,g*hi,(g+1)*lo,(g+1)*hi)
    assert all(min(v)>=0 for v in E.values())
    r=D(den**2*row['grid'])
    return {n:[D(x)/r for x in v] for n,v in E.items()}
def factor(label,alpha,l):
    # Traverse from the marked observation towards the terminal polynomial.
    i,early,j=label
    k=m[i];a=alpha
    prod0=D(1);ex=D(0)
    times=sorted({t for b,t in early}|{0,j+1})
    beta=D('0.68261479')
    for t,stop in zip(times,times[1:]):
        block=Counter(b for b,s in early if s==t)
        if block:
            z=sum(block.values())
            assert l%(2*z)==0
            p=l//z
            a-=F(z,l)
            for b,n in block.items():
                for _ in range(n):k=add(k,m[b])
                prod0*=(D(fac(n*p//2))*(D(1000)/b)**(n*p//2))**(D(1)/p)
        assert 0<a<=F(1,2)
        G=dec(a)
        gap=D(eigen()[k])/1000
        rate=2*D('40.497')*G-(4*G*(1-G)-2*G*beta)*gap
        ex+=max(rate,0)*(stop-t)/250
    return prod0*ex.exp(),dec(1/a)
def verify():
    H=read('packet')
    costs=read('dynamic')
    assert len(H['pieces'])==len(costs['pieces'])==84
    assert H['grid']==10**28 and H['degree']==32
    mats={(i,tuple(e)):r for r in read('matrices')for i,e in [r['early']]}
    totals=[[D(0)]*3 for _ in range(3)]
    U=data('density_propagate/checked')['U']
    diff=[];cases=Counter()
    for (key,rows),(k,target)in zip(H['pieces'],costs['pieces']):
        assert key==k
        i,obs,j=key
        T=piece(mats[i,tuple(b for b,t in obs)],rows)
        for r,(upper,(a,l))in enumerate(target):
            a=F(a)
            if r<2:assert a==F(1,2+r*2)
            f,p=factor(key,a,l)
            if r==2:
                s=1/(F(1,2)-a)
                assert s.denominator==1 and s>=6
                f*=D(U[Q.index(i)][str(s)])
            x=sum(sum((p-1)**n*v[i0]for n,v in T.items()).sqrt()for i0 in range(33))*f/33
            diff.append(D(upper)-x)
            assert diff[-1]>=0 and diff[-1]<D('1e-12'),(key,r,upper,x)
            totals[r][Q.index(i)]+=x
            cases[r]+=1
    units=[[D(z)for z in v]for v in costs['units']]
    assert all(0<=x-y<D('1e-10') for a,b in zip(units,totals)for x,y in zip(a,b))
    degree=[6,24,12]
    tau=D(data('local_residual/paired')['norm_upper'])
    out={}
    def dual(norm,weight):return sum(x*x/(n*w)for x,n,w in zip(norm,degree,weight))
    for z in ['base','if144']:
        raw=data('density_multiply/checked')[z]
        Z=1+D(raw['sigma'])**2
        E=D(raw['energy'])
        M=D(raw['weighted'])
        weights=[D(4000*(x-2974))/x**2 for x in Q[:3]]
        A,T,U=units
        u=min(E*dual(A,[1]*3),M*dual(A,weights)).sqrt()
        v=dual(T,[1]*3).sqrt()*tau*Z.sqrt().sqrt()
        w=sum(U)*Z.sqrt()
        out[z]=[str(x)[:18]for x in (u,v,w,u+v+w)]
    return dict(checks=len(diff),max_gap=str(max(diff))[:28]+'e'+str(max(diff).adjusted()),units='1e-6',values=out)
if __name__=='__main__':print(json.dumps(verify(),indent=1))
