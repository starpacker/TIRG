"""Exact dynamic sector with five ordinary centered zero modes in degree nine."""
from pathlib import Path
import sys,json
from fractions import Fraction as F
from math import factorial,comb,ceil
from collections import Counter,defaultdict
from functools import cache
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_propagate'))
import remerge as j6
from remerge import k,t,h
assert k.h==F(1,250) and k.D==250000 and t.D==k.D and __debug__
D=k.D
m=2974
beta=F('.824')
ms=F(m,1000)
WICK={0:15/ms**3,1:15/ms**2,2:45/ms**2,3:10/ms,4:15/ms,5:F(1),6:F(1)}
def record(name,obj):
    path=here/(name+'.json')
    if '--write' in sys.argv:
        with path.open('x',encoding='ascii') as f:
            json.dump(obj,f,separators=(',',':'))
            f.write('\n')
    elif path.is_file():
        assert json.loads(path.read_bytes())==json.loads(json.dumps(obj)),name

def A(l,d):
    c=F(D,m*l)
    return {(0,0):c,(-m*l*d,m*l):-c}
def plus(out,p,f=1):
    for a,v in p.items():out[a]+=v*f
def times(out,p,q,f=1):
    for (a,b),x in p.items():
        for (c,d),y in q.items():out[a+c,b+d]+=x*y*f
def cut(word,j,weight):
    L=[u-j for u in word if u>j]
    n=len(L)
    assert n
    freq=sum(q for q,u in zip(k.rates,word) if u>j)
    base=-sum(q*(u-j) for q,u in zip(k.rates,word) if u>j)
    S1=Counter();S2=Counter();B=Counter();V=Counter()
    for d in L:
        p,q,r=A(1,d),A(2,d),A(3,d)
        plus(S1,p);plus(S2,q)
        times(B,q,q,F(1,12))
        # T12/6+T21/2
        plus(V,p,F(D,12*m))
        plus(V,q,F(D,2*m))
        plus(V,r,-F(D,12*m)-F(D,2*m))
    times(B,S2,S2,F(1,8))
    times(V,S1,S2,F(1,2))
    total=Counter()
    plus(total,B,n+2)
    plus(total,V,F(n+1,2))
    return {(base+a,freq+b,0):-h*beta*weight*y for (a,b),y in total.items() if y}

def direct(word,j,weight):
    # Independently order the two later insertions from latest to earliest.
    # Use distance from the right edge and powers of exp(-m h).
    lengths=[z-j-1 for z in word if z>j]
    def factor(a,l):
        return {(0,0):F(D,a*m),(a*l,a):-F(D,a*m)}
    def triangle(a,b,l,p):
        v=Counter()
        if l<=p:
            s=F(D,m*b)
            for u,x in factor(a,l).items():v[u]+=s*x
            for u,x in factor(a+b,l).items():v[u]-=s*x
        else:
            for (t0,z),x in factor(a,l).items():
                for (t1,r),y in factor(b,p).items():v[t0+t1,z+r]+=x*y
            for u,x in triangle(b,a,p,l).items():v[u]-=x
        return v
    nonzero={1:-beta,2:F(-1,2)}
    zero={1:-beta/2,2:F(-1,6)}
    n=len(lengths)
    out=Counter()
    for a,b,c in [(1,2,2),(2,1,2),(2,2,1)]:
        last=nonzero[c]*n+(a+b)*zero[c]
        for i,l in enumerate(lengths):
            for r,p in enumerate(lengths):
                f=nonzero[a]*(nonzero[b]+(a*zero[b] if i==r else 0))*last
                for u,x in triangle(a,b,l,p).items():out[u]+=f*x
    base=sum(q*(u-j-1) for q,u in zip(k.rates,word) if u>j)
    freq=sum(q for q,u in zip(k.rates,word) if u>j)
    return {(-base-freq-m*(a+b),freq+m*b,0):h*weight*y for (a,b),y in out.items() if y}

@cache
def data9():
    data=defaultdict(Counter)
    assert len(k.weights())==60
    for word,w in k.weights().items():
        assert min(word)==0
        for j in range(max(word)):
            row=cut(word,j,w)
            assert row==direct(word,j,w),(word,j)
            k.merge(data[j,tuple(-1 if r>j else r for r in word)],row)
    assert len(data)==60
    return data
def transfer(old,channels):
    res=defaultdict(lambda:defaultdict(Counter))
    for (i,rem,j),row in old.items():
        R=k.rates[i]+sum(k.rates[a]for a,r in rem if r==0)
        mid=[(k.rates[a],r)for a,r in rem if r>0]
        ell=min((r for a,r in mid),default=0)
        if mid:bare=t.unweight(row,R)
        for n in channels:
            nu=j6.rate(rem,n)
            for l in range(ell,j+1):
                v=nu+sum(a for a,r in mid if r>l)
                T=-nu*(j-l)-sum(a*(r-l)for a,r in mid if r>l)
                x=t.take(row,nu,T,v,l==j)
                t.merge(res[i,j6.cap(rem,l),l][n],x,h)
            for l in range(ell):
                v=nu+sum(a for a,r in mid)
                T=-nu*(j-l)-sum(a*(r-l)for a,r in mid)
                x=t.take(bare,nu,T,v,False)
                y=res[i,j6.cap(rem,0),l][n]
                if R!=v:
                    mul=h*F(R,R-v)
                    t.merge(y,x,mul)
                    t.merge(y,x,-mul,v-R,(R-v)if l==ell-1 else 0)
                else:
                    t.merge(y,x,h*F(R,k.D))
                    if l==ell-1:
                        for (a,b,jj),c0 in x.items():y[a,b,jj+1]-=c0*h*F(R,k.D)
    return {tag:{n:{y:v for y,v in row.items()if v}for n,row in rows.items()}for tag,rows in res.items()}
def integral(row):
    z=Counter()
    for (a,b,l),x in row.items():
        if not b:
            z[a]+=x/(l+1)
        else:
            u=F(D,b)
            v=x*u
            for r in range(l,-1,-1):
                z[a+b]+=v
                if not r:z[a]-=v
                v*=-u*r
    return z
def interval(v):
    a,b=t.enclose(v)
    # Same unit as density_five/channels.json, with both endpoints rational.
    return [k.fmt(a*10**6),k.fmt(b*10**6,True)]
@cache
def build9():
    data=data9()
    C,sep,M,E=k.drift(data)
    assert not M.keys() & E.keys()
    raw={**M,**E}
    assert len(raw)==84
    q=Counter();masses={}
    for row in data.values():q.update(integral(row))
    q.subtract(integral(C))
    for i in range(3):
        z=Counter();y=Counter()
        for (a,rem,j),row in raw.items():
            if i==a:z.update(integral(row))
        for (a,rem,j,l),row in sep.items():
            if i==a:y.update(integral(row))
        masses[k.rates[i]]=interval(z)
        y.subtract(z)
        assert not any(y.values())
        for u,x in z.items():q[u]-=x*F(k.rates[i],1000)
    assert not any(q.values())
    H=transfer(raw,(1,3,5))
    S=defaultdict(Counter)
    test=defaultdict(Counter)
    for (i,rem,j),row in raw.items():
        for n in (1,3,5):test[i,n].subtract(integral(row))
    for (i,rem,j),rows in H.items():
        for n,x in rows.items():
            if j==0:
                for (u,a,b),v in x.items():
                    if b==0:
                        S[i,n][u]+=v/h
                        test[i,n][u]+=v/h
            for u,v in integral(x).items():test[i,n][u]+=v*F(j6.rate(rem,n),1000)
    assert len(test)==9 and all(not any(x.values())for x in test.values())
    assert len(H)==84
    return integral(C),S,H,raw,masses
def combine():
    C6,S6,H6=j6.build()
    C9,S9,H9,raw,masses=build9()
    assert set(H6)==set(H9)
    assert len(S6)==12 and len(S9)==9
    H={tag:{**H6[tag],**H9[tag]}for tag in H6}
    S={**S6,**S9}
    C={6:C6,9:C9}
    assert all(not set(rows).difference(WICK)for rows in H.values())
    return C,S,H
def channels():
    C,S,H=combine()
    return dict(unit='1e-6',ordinary_power={6:6,9:5},
        words=len(k.weights()),ordered_comparisons=sum(max(w)for w in k.weights()),
        dynamic_only=True,reverse9=build9()[4],endpoint={j:interval(v)for j,v in C.items()},
        propagated={str(k.rates[i])+','+str(n):interval(v)for (i,n),v in sorted(S.items())},
        wick={n:str(w)for n,w in WICK.items()},checks=21)
if __name__=='__main__':
    o=channels()
    print(json.dumps(o,indent=1))
    record('channels',o)
