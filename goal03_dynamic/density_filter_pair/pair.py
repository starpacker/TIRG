"""Two-time coefficient of the exact paired innovation identity."""
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_hist_hs'))
from moments import F,neg,defect,q,mass,fmt,load,directions,Counter,fac,Wick_product
from functools import lru_cache
from math import prod
from collections import defaultdict
def rev(H):return tuple(sorted(neg(i) for i in H))
def camera(c):
    d=directions(c)
    return d+tuple(neg(i)for i in d)
@lru_cache(None)
def source(c,k,s):
    out=defaultdict(dict);O=set(camera(c))
    for W,v in defect(k,s).items():
        H=tuple(i for i in W if i not in O)
        V=tuple(i for i in W if i in O)
        out[H][V]=v
    return out
def terms(c,k,l,s):
    if s==0:
        a=source(c,k,1)[()]
        b=source(c,k,-1)[()]
        d=source(c,l,1)[()]
        e=source(c,l,-1)[()]
        return {((i,j),F()):(x-b[i])*(y-e[j])/4 for i,x in a.items()for j,y in d.items()if x!=b[i] and y!=e[j]}
    out=Counter()
    p=source(c,k,-s)
    z=source(c,l,s)
    for H,A in p.items():
        if not H or rev(H)not in z:continue
        B=z[rev(H)]
        factor=mass(H,F(1))
        rate=sum(q[i]for i in H)
        for I,u in A.items():
            for J,v in B.items():
                out[(I,J),rate]+=factor*u*v
    return out
@lru_cache(None)
def phase(A,B):
    left,right=A
    a,b=B
    out=Counter()
    for X,u in Wick_product(left,rev(a)):
        for Y,v in Wick_product(right,rev(b)):
            if X==rev(Y):out[sum(q[i]for i in X)]+=u*v*mass(X,F(1))
    return out
def inner(A,B,coef=1):
    out=Counter()
    for (H,r),x in A.items():
        if not x:continue
        for (J,s),y in B.items():
            if not y:continue
            for t,z in phase(H,J).items():out[r+s+t]+=coef*x*y*z
    return out
def components(c,k,l):
    p=terms(c,k,l,1);n=terms(c,k,l,-1);b=terms(c,k,l,0)
    assert p.keys()==n.keys()
    d={i:(x-n[i])/2 for i,x in p.items()if x!=n[i]}
    a={i:(x+n[i])/2 for i,x in p.items()if x!=-n[i]}
    m=Counter(a)
    m.subtract(b)
    return dict(known=inner(p,p,F(1,2)),known_reverse=inner(n,n,F(1,2)),
                mixture=inner(m,m),odd=inner(d,d),cross=inner(a,b,2),triangle=inner(b,b))
T=F(2,125)
@lru_cache(None)
def integral(lam):
    z=T*lam
    assert 0<=z<=12
    # (1/(2T))*int_0^T (T-s)*exp(-lam*s) ds
    a=T*sum((-z)**i/fac(i+2)for i in range(76))/2
    b=a+T*z**76/(2*fac(78))
    assert 0<a<=b and b-a<F(1,10**28)
    return a,b
def bounds(G,t=integral):
    a=b=F(0)
    for i,v in G.items():
        l,h=t(i)
        if v<0:l,h=h,l
        a+=v*l;b+=v*h
    return [fmt(a,False),fmt(b,True)]
def one(c):
    rows=defaultdict(Counter);detail={}
    for k in camera(c)[:3]:
        for l in camera(c):
            z=components(c,k,l)
            label=str((k,l))
            detail[label]=bounds(z['odd'])
            for v,w in z.items():rows[v].update({r:2*x for r,x in w.items()})
    assert rows['known']==rows['known_reverse']
    rows['known'].update(rows.pop('known_reverse'))
    rows['net']=Counter(rows['known']);rows['net'].subtract(rows['mixture'])
    a=Counter(rows['odd']);a.update(rows['cross']);a.subtract(rows['triangle'])
    assert a==rows['net']
    if c=='A':assert not rows['triangle'] and not rows['cross']
    def entries(g):
        return dict(initial=fmt(sum(g.values())),history=bounds(g),terms=sum(bool(x)for x in g.values()))
    out={k:entries(v)for k,v in rows.items()}
    out['directed_odd']=detail
    x,y=out['net']['history'],out['known']['history']
    out['ratio']=[fmt(F(x[0])/F(y[1]),False),fmt(F(x[1])/F(y[0]))]
    return out
if __name__=='__main__':
    data={k:one(k)for k in 'AB'}
    for k,v in data.items():print(k,json.dumps({x:y for x,y in v.items()if x!='directed_odd'}))
    path=here/'checked.json'
    if '--write'in sys.argv:
        with path.open('x',encoding='ascii')as h:json.dump(data,h,indent=2);h.write('\n')
    else:assert data==json.loads(path.read_bytes())
