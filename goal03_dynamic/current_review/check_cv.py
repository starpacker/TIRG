"""Check control increments by normal-ordering ordinary drift products.
Oriented Gram traces use distinct ordered words. No new integration or samples."""
from pathlib import Path
import json,sys
from collections import Counter
from fractions import Fraction as F
from math import factorial,ceil,isqrt
from itertools import permutations,combinations
from functools import lru_cache
assert __debug__
base=Path(__file__).resolve().parent.parent
cv=base/'current_cv'
sys.path.insert(0,str(base/'hodge_review'))
import check as a
from check import K,q,ix,ball,neg,b,word,fmt,mult
# Load by filename so mixed.check can coexist with hodge_review.check.
del sys.modules['check']
sys.path.pop(0)
sys.path.insert(0,str(cv))
import control
def read(p):return json.loads(p.read_bytes())
trials=read(cv/'weighted.json')
sensor=read(base/'hodge'/'sensor.json')
budget=read(base/'weighted'/'moments.json')['costs']
shift=read(cv/'shift.json')
scale=10**42

def canon(M):
    return min(word(p[i] for i in M) for p in a.rot)
def update(M,out,raw):
    """All disjoint ordinary->Wick pairings of an orbit sum, without recursion."""
    out[M]+=raw
    for i,j in combinations(range(len(M)),2):
        if M[i]!=neg[M[j]]:continue
        L=tuple(v for k,v in enumerate(M) if k not in (i,j))
        out[canon(L)]+=raw/q[M[i]]
        if len(L)==2 and L[0]==neg[L[1]]:
            out[()]+=raw/(2*q[M[i]]*q[L[0]])
def drift(L):
    n=len(L)
    if n==0:return -b-b**3/6
    if n==1:return -1-K[L[0]]-b*b/2
    if n==2:return a.active(*L)-b/2
    if n==3:return -F(1,6)
    return F()
def table(tag,w,p):
    unprojected,gamma,_=a.assemble(w)
    trial=Counter({m:o*v for m,o,v in unprojected})
    assert gamma<=F(p['gamma_U2'])
    aa={tuple(z['mode']):F(z['value']) for z in p['a']}
    A=[aa[ball[canon([i])[0]]] for i in ix]
    B=F(p['b'])
    trial[()]+=2*sum(A)+B*drift(())
    rows,c,config=control.build(w)
    assert all(p[k]==v for k,v in config.items())
    remaining=set(trial)
    for M,o,*_ in rows:
        M=tuple(M)
        remaining.discard(M)
        assert M==canon(M) and o==len({word(g[i] for i in M) for g in a.rot})
        raw=sum(B*drift(L)+2*A[L[0]]*drift(L[1:]) for L in set(permutations(M)))
        update(M,trial,o*raw)
    assert remaining=={()} and trial[()]==c
    assert F(p['gamma_corrected'])>=c
    for m,o,l,r in rows:
        assert F(l,10**18)<=trial[tuple(m)]<=F(r,10**18)
    return rows,trial

@lru_cache(None)
def root(x,n):
    u=ceil(scale**n*x)
    h=1<<((u.bit_length()+n-1)//n)
    l=0
    while l+1<h:
        m=(l+h)//2
        if m**n>=u:h=m
        else:l=m
    assert (h-1)**n<u<=h**n
    return F(h,scale)
@lru_cache(None)
def group(I):
    v=word(abs(sum(ball[i][k] for i in I)) for k in range(3))
    return v,len(set(permutations(v)))*2**(3-v.count(0))
@lru_cache(None)
def guide(I):
    p=group(I)[0]
    return root((F('.3')+sum(x*x for x in p))**3,4)

def trace(rows,trial,s):
    left,right=Counter(),Counter()
    e=F(s['eps'])
    assert e==F('.03') and s['r']==8
    for M,o,*_ in rows:
        if len(M)!=4:continue
        C=trial[tuple(M)]
        if not C:continue
        c=(C*mult(M)/6)**2/o
        for i,j,k,g in set(permutations(M)):
            z=guide((j,k))
            ratio=3*z/(z+guide((i,k))+guide((i,j)))
            mass=c*ratio**2*root((K[i]+e)**-7,8)/(q[g]*(e+F(K[j]+K[k],2)))
            count=ceil(mass*scale)
            left[group((i,))]+=count
            right[group((j,k))]+=count
    def top(L):return max(F(n,o*scale) for (m,o),n in L.items())
    x,y=top(left),top(right)
    t=F(sum(left.values()),scale)
    assert sum(left.values())==sum(right.values())
    assert x<=F(s['left']) and y<=F(s['right']) and t<=F(s['trace2'])
    for k in range(1,8):
        t*=x+2*sum(root(x**j*y**(k-j),k) for j in range(k))
    R2=F('.086788')+e*F('.247')**2
    R4=F(budget['gradient']['4'])+e*F(budget['field']['4'])
    price=root(t*R2**6*R4**9,16)
    assert price<=F(s['upper']) and t<=F(s['trace2r'])
    return dict(left=fmt(x),right=fmt(y),three=fmt(price))

def joint(p,s,c):
    # Use the archived upper mixed coefficients, in physical units.
    H=F(s['H'])
    d=F(s['d'])
    r=F(s['r'])
    j=[1+(1-r)*k-F('.0006')*k*k-H/50*((F('1.529')+1/d)*k if k else d) for k in K]
    assert min(j)>0
    diag=s['mixed']
    assert max(x/y for x,y in zip(q,j))<=F(diag['max_q_over_J'])
    exponents={'-2':F(1),'2':F(1,2),'-4':F(),'3':F(3,8),'n3j2':F(1,2),'n3j3':F(1,2)}
    u=F('.92')
    τ=u**8
    slope=intercept=F()
    for name,alpha in exponents.items():
        cost,eps=map(F,p['higher'][name])
        if name=='3':
            cost=F(s['oriented']['upper'])
            eps=F(s['oriented']['eps'])
        e=eps*F('.247')**2
        den=F('.086788')+e
        at=cost*u**int(8*alpha)
        derivative=at*alpha/(den*τ)
        slope+=derivative
        intercept+=at-derivative*(den*τ-e)
    t=r/(2*slope)
    A=F(diag['intercept'])
    B=F(diag['quadratic'])*10**12
    other=(F(diag['R1_center'][1])+F(diag['delta_N2_correction']))*10**6
    first=(A+t*t*B)/(2*t)+other
    prices=s['combined']
    assert slope<=F(prices['slope']) and intercept<=F(prices['higher_minus_gradient'])
    assert first<=F(prices['linear_plus_gradient']) and t<=F(prices['t_upper'])
    total=c+first+intercept
    assert total<=F(prices['upper'])
    return total

def run(tag):
    if tag=='full':
        w=[F(1)]*123
        p=read(cv/'full.json')
        fee=F()
    else:
        h,o,fee,lam=[F(sensor[tag][k]) for k in ('hidden','visible','independent','multiplier')]
        assert h<o and lam>h+(o-h)/3
        v=[F(2,K.count(k)) if k in (9,18,45) else F() for k in K]
        w=[(lam/2)**2/(lam-h-(o-h)*f) for f in v]
        p=trials[tag]['trial']
    rows,t=table(tag,w,p)
    z=trace(rows,t,shift[tag]['oriented'])
    cost=joint(p,shift[tag],t[()])+fee
    if tag!='full':assert cost<=F(shift[tag]['KL_upper'])
    return dict(rows=len(rows),trace_check=z,final_check=fmt(cost))

if __name__=='__main__':
    print(json.dumps({k:run(k) for k in ('full','A','B')},indent=2))
