"""Direct conditional cost for each pair of translated Hodge-force powers."""
from baseline import *
from collections import Counter
from itertools import combinations_with_replacement
from math import factorial as fac,comb
from functools import cache
import sys
sys.path.insert(0,str(here.parent/'strong_angular'))
from angles import power as pow_hi
data=load('local_residual/bins')
N=data['counts']
@cache
def cap(p,z):
    h=load('tilted/mixed') if p!=2 else load('burn_stein/transfer')
    d=h[str(p)]
    m=[(1/F(d['s'])**p,F()),(F(),1/F(d['steps']['1']['gradient']))]
    planes=load('tilted/checked').get(str(p),{'rows':[]})['rows']+load('strong_angular/supports')[str(p)]
    m.extend((1/F(x),1/F(y)) for *_,x,y in planes)
    opts=[]
    for i,(a,b) in enumerate(m):
        for j,(c,d) in enumerate(m):
            det=a*d-b*c
            if not det:continue
            l,r=(z*d-c)/det,(a-b*z)/det
            if min(l,r)<0:continue
            assert l*a+r*c==z and l*b+r*d==1
            opts.append(l+r)
    return min(opts)
def budget(p,z):
    i=int(p)//2*2
    k=(p-i)/2
    v=pow_hi(cap(i,z),1-k)
    if k:v*=pow_hi(cap(i+2,z),k)
    return v
def row(j,p,z,x,axis):
    if not j:
        assert not x
        w=[F(1)]
    else:
        assert 0<=x<=F(1,2)
        c=budget(p,z)
        w=[pow_hi(c/(z+F(9*e,j)),2*x) for e in range(9*j+1)]
    out=[]
    for m in range(5-j):
        b=[]
        for v in data['blocks'][f'{j}_{m}']:
            y=Counter()
            for h,i,k,n in v:
                if h==axis:y[k]+=w[i]*F(n,data['grid'])
            b.append(y)
        out.append(b)
    return out
def cross(j,k,plan):
    r,h,d,z,w=plan
    assert r in (2,4,6,8,10) and h in [0,1,2]
    alpha=1-F(1,r)
    x=F(d,1000)
    y=alpha-x
    assert h==1 or (j==k and x==y and z==w)
    p=F(j+k)/alpha
    assert 2<=p<=14 and min(z,w)>0
    X=row(j,p,F(z,10000),x,h)
    Y=row(k,p,F(w,10000),y,h)
    a=[F()]*(9-j-k)
    for m,A in enumerate(X):
        for n,B in enumerate(Y):
            for l in range(1+min(m,n)):
                b,c=A[m-l],B[n-l]
                cost=sum(u*c[lbl]/N[lbl] for lbl,u in b.items())
                a[m+n-2*l]+=root(cost,2)*fac(l)*comb(m,l)*comb(n,l)
    coeff=[F(1)]
    for _ in range(r):
        v=[F()]*(len(coeff)+len(a)-1)
        for i,u in enumerate(coeff):
            for n,c in enumerate(a):
                for t in range(min(i,n)+1):
                    v[i+n-2*t]+=u*c*comb(i,t)*comb(n,t)*fac(t)
        coeff=v
    return root(coeff[0],r),a
def run():
    base=load('local_residual/baseline')
    plan=load('local_residual/plan')
    t=base['terms']
    fee=[F(base['gaussian'])]+[F(t[str(i)]['upper']) for i in (1,2)]+[
        F(t['3,0']['upper'])+F(t['3,1']['upper']),F(t['4,0']['upper'])]
    pairs={}
    for i in range(5):
        key=f'{i}{i}'
        if i and plan[key][0]:
            u,a=cross(i,i,plan[key])
            fee[i]=min(fee[i],root(u,2))
            pairs[key]=dict(bins=list(map(fmt,a)),upper=fmt(u))
    total=sum(v*v for v in fee)
    for i,k in combinations_with_replacement(range(5),2):
        if i==k:continue
        key=f'{i}{k}'
        c=fee[i]*fee[k]
        if plan[key][0]:
            u,a=cross(i,k,plan[key])
            pairs[key]=dict(bins=list(map(fmt,a)),upper=fmt(u),separate=fmt(c))
            c=min(c,u)
        total+=2*c
    return dict(diagonal_rms=list(map(fmt,fee)),pairs=pairs,squared_upper=fmt(total),
                norm_upper=fmt(root(total,2)))
if __name__=='__main__':print(json.dumps(run(),indent=1))
