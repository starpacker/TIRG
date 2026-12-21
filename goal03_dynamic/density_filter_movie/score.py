"""The continuous leading directional score, projected onto exactly five noisy frames.
Every kernel and squared norm is evaluated with integer or rational arithmetic.
"""
from pathlib import Path
import sys,json
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'density_filter_pair'))
from pair import F,camera,terms,T,load,q,neg,prod,fac,Counter,lru_cache
from itertools import product,permutations
from math import isqrt,ceil
from collections import defaultdict
import numpy as np
h=T/4
scale=10**45
rates={k:int(q[k]*500)for k in q}
assert all(q[k]*500==rates[k]for k in q)
def fixed(x):return x*scale//1
def printq(x,upper=True):
    B=10**25
    j=ceil(x*B)if upper else x*B//1
    return ('-'if j<0 else '')+str(abs(j)//B)+'.'+str(abs(j)%B).zfill(25)
def roundedroot(x):
    z=10**33
    t=isqrt(int(x*z*z))
    return F(t+1,z)
def dot(x):return F(x,125000)
@lru_cache(None)
def E(n):
    x=dot(n)
    assert abs(x)<=3
    return sum(x**i/fac(i)for i in range(95))
assert F(27)*3**95/fac(95)<F(1,10**96)
@lru_cache(None)
def one(a):return (E(a)-1)/dot(a) if a else F(1)
@lru_cache(None)
def two(a,b):
    if b:return (one(a+b)-one(a))/dot(b)
    return (E(a)-one(a))/dot(a)if a else F(1,2)
@lru_cache(None)
def factor(a,b,r,u,cls):
    if cls==0:p=one(a)
    elif r==0:p=two(a-u,b+u)
    else:p=E(-r*u)*one(a-u)*one(b+u)
    assert 0<p<12
    return fixed(p)
def noise():
    v=json.loads((home.parents[1]/'goal03r4_next/baseline.json').read_bytes(),parse_float=F)['development']['camera_noise']
    u=list(map(F,load('paired_caps/narrow.json')['noise_upper']))
    assert all(F('.00021')<x and abs(y-x-F('3e-18'))<F(1,10**21)for x,y in zip(v,u))
    return dict(zip([5987,10487,23987],v))
@lru_cache(None)
def inv(n):
    # Exact inverse at rounded nominal covariance.
    D=[[F(fixed(E(-abs(i-j)*n)*F(500,n)),scale)+(noise()[n]if i==j else 0)
          for j in range(5)]for i in range(5)]
    A=[D[i]+[F(i==j)for j in range(5)]for i in range(5)]
    for i in range(5):
        assert A[i][i]>0
        A[i]=[x/A[i][i]for x in A[i]]
        for j in range(5):
            if i==j:continue
            A[j]=[x-A[j][i]*y for x,y in zip(A[j],A[i])]
    R=np.array([r[5:]for r in A],dtype=object)
    assert (R@np.array(D,dtype=object)==np.eye(5,dtype=int)).all()
    return R
def sched(c):
    static=load('density_filter_pair/current.json')[c]['rows']
    for k,H,v in static:
        yield (neg(tuple(k)),)+tuple(map(tuple,H)),F(v)*h,None
    if c=='B':return
    for k,l in product(camera(c),repeat=2):
        p=terms(c,k,l,1);n=terms(c,k,l,-1)
        for ((H,J),r),w in p.items():
            w-=n[(H,J),r]
            if not w:continue
            assert len(H)==len(J)==1 and H[0]!=neg(J[0])
            assert r*500 in rates.values()
            yield (neg(k),H[0],neg(l),J[0]),-w*h*h/4,int(r*500)
@lru_cache(None)
def leg(n,f,i,r):
    s=1 if i>r else -1
    if f!=0 and f!=s:return None
    z=E(-n*abs(r-i))*(2 if f else F(500,n))
    assert 0<z<=2
    return fixed(z),s*n
@lru_cache(None)
def cells(N,P,F0):
    out=[]
    for r in range(4):
        v=[leg(n,f,i,r) for n,f,i in zip(N,P,F0)]
        if all(v):out.append((r,prod(x for x,y in v),sum(y for x,y in v)))
    return out
def tensors(c):
    dims=4 if c=='A' else 3
    new=lambda:np.zeros((5,)*dims,dtype=object)
    db=defaultdict(lambda:[new(),new()])
    count=0
    for modes,w,u in sched(c):
        assert len(modes)==dims and abs(w)<1
        dyn=int(u is not None)
        order=sorted(range(dims),key=lambda i:modes[i])
        W=tuple(modes[i]for i in order)
        a=db[W][dyn];coef=fixed(w)
        N=tuple(rates[k]for k in modes)
        for F0 in product(range(5),repeat=dims):
            dst=tuple(F0[i]for i in order)
            if dyn:
                A=cells(N[:2],(1,0),F0[:2]);B=cells(N[2:],(-1,0),F0[2:])
                z=sum(x*y*factor(a1,b1,r-s,u,1)for r,x,a1 in A for s,y,b1 in B if s<=r)
            else:
                z=sum(x*factor(a1,0,0,0,0)for r,x,a1 in cells(N,(1,)+(0,)*(dims-1),F0))
            a[dst]+=coef*z
        count+=1
    assert count<=86
    for W,(x,y)in db.items():
        same=[p for p in permutations(range(dims))if tuple(W[i]for i in p)==W]
        db[W]=(sum(x.transpose(p)for p in same),sum(y.transpose(p)for p in same),len(same))
    return db
def evaluate(W,x,m):
    # Unnormalised symmetrization by all m permutations already applied.
    y=x
    for i,t in enumerate(W):
        R=inv(rates[t])
        y=(R@y.reshape(5,-1)).reshape(x.shape)
        y=np.moveaxis(y,0,-1)
    norm=sum((x*y).flat)/(m*scale**(2*len(W)+4))
    assert isinstance(norm,F)and 0<=norm<=1
    return norm
def solve(c):
    blocks=tensors(c)
    kind=lambda W:'triad'if c=='B'else 'pair'if neg(W[0])in W else 'quartet'
    numbers=defaultdict(Counter)
    for W,(a,b,m) in blocks.items():
        for key,C in [('static',a),('history',b),('total',a+b),('symmetric',a+b+(a+b)[(slice(None,None,-1),)*len(W)])]:
            fee=evaluate(W,C,m)
            numbers[kind(W)][key]+=fee
            numbers['all'][key]+=fee
    assert numbers['all']['symmetric']<F(1,10**64)
    data={}
    eps=F(1,10**13)
    for key,values in numbers.items():
        row={}
        for k,v in values.items():
            row[k]=(max(F(),v*(1-eps)-F(1,10**26))/2,(v*(1+eps)+F(1,10**26))/2)
        row['cross']=tuple(row['total'][i]-row['static'][1-i]-row['history'][1-i] for i in range(2))
        data[key]={t:[printq(x,False),printq(y)]for t,(x,y)in row.items()}
    ref=load('density_filter_pair/current.json')[c]
    old=list(map(F,ref['total']))
    lo,hi=map(F,data['all']['total'])
    assert 0<lo<=hi<=T*old[0]
    return dict(order=ref['order'],blocks=len(blocks),terms=len(list(sched(c))),charges=data,
                four_JS_and_KL=[printq(lo,False),printq(hi)],
                JS=[printq(lo/4,False),printq(hi/4)],
                fraction=[printq(lo/(T*old[1]),False),printq(hi/(T*old[0]))])
if __name__=='__main__':
    rows={k:solve(k)for k in 'AB'}
    print(json.dumps(rows,indent=2))
    target=home/'checked.json'
    if '--write'in sys.argv:
        with target.open('x',encoding='ascii')as f:json.dump(rows,f,indent=2);f.write('\n')
    else:assert rows==json.loads(target.read_bytes())
