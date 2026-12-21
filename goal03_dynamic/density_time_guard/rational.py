"""Outward scalar margins for the exact (uncompressed) Lagrange time approximation."""
from window import schedule,tag0,root0,itineraries,z,f,key
from vertex import F,operators,scale
from functools import cache
from collections import Counter,defaultdict
from math import factorial as fac,comb,isqrt,ceil
import json
U=10**36
C=comb(20,10)
def up(x):return F(ceil(U*x),U)
def rt(x):
    assert x>=0
    y=x*U**2
    w=isqrt(y.numerator//y.denominator)
    return F(w+int(w*w<y),U)
def dec(t,d=18):
    p=ceil(10**d*t)
    return str(p//10**d)+'.'+str(p%10**d).zfill(d)
def q(i):return F('2.974')+9*sum(v*v for v in i)
@cache
def vertex(absolute=False):
    _,M=operators(absolute)
    return [{i:F(v,scale)for i,v in enumerate(row)if v}for row in zip(*M)]
def apply(src,absolute=False):
    dst=Counter()
    for j,y in src.items():
        if y:
            for n,t in vertex(absolute)[j].items():dst[n]+=t*y
    return dst
@cache
def mult(j,b):
    return {k:rt(max(k,j)/q(b))for k in (j+1,j-1)if k>0}
def reads(src,seq):
    for i in seq:
        ans=Counter()
        for j,x in src.items():
            for t,w in mult(j,i).items():ans[t]+=w*x
        src=ans
    return src
@cache
def pref(G,absolute=False):
    cnt=Counter(G[0])
    w=F(1)
    for x,n in cnt.items():w*=fac(n)/q(x)**n
    u={len(G[0]):rt(w)}
    for seq in G[1:]:u=reads(apply(u,absolute),seq)
    return u
@cache
def bound(lim,d,kind):
    n=20 if kind=='Gauss'else 10
    b=F(41987,125000)*lim
    t=sum(comb(d,j)*b**(n-j)/fac(n-j)for j in range(d+1))
    if kind=='Gauss':return up(t/(21*C*C))
    if kind=='lag':return up(t*rt(F(1,21))/C)
    assert kind=='cut'
    return up(t/C)
def mk(absolute=False):
    val=defaultdict(lambda:defaultdict(Counter))
    weights=z.weights()
    for T,w,p,e,E,low,g,G in itineraries():
        assert float(weights[T])==w
        mass=4000*abs(weights[T])/(2 if low[0]==low[1]else 1)
        b=low.count(0)
        for n,u in pref(G,absolute).items():
            pre=max(n,len(g[0])+len(g[1])+2 if b else 0,len(g[0])if b==2 else 0)
            for r,t in vertex(absolute)[n].items():
                raw=mass*t*u
                # Initial OU projection. Only the outer x quadrature is approximated.
                for l,(a,s)in enumerate(e):
                    i=f.abc[a]
                    V=e[:l]+e[l+1:]
                    power=max(pre,r+len(V),len(E))
                    x=raw*(p+1-s)/250
                    for m,W in reads({r:x},[y for y,j in sorted(V,key=lambda v:-v[1])]).items():
                        val['OU Gauss'][i+'/0'][m]+=W*bound(power,b+1,'Gauss')
                        val['OU mass'][i+'/0'][m]+=W
                for A,V,k,y,j in schedule(T,p,e):
                    label=tag0(A,k,y,j)
                    T0=max(t for _,t in A)
                    same=y is None
                    last=min(t for _,t in V)if V else p+1
                    cut=not V and k+(T0 if same else y)==p
                    dt=last-T0-k if same else 1
                    assert dt>0
                    if cut and same:dt=F(1,2)
                    lag=max(len(A),r+len(V),pre if cut else 0)
                    d=(b+1+int(same))if cut else int(same)
                    power=max(pre,r+len(V),len(A))
                    cap={'mass':F(1),'lag':bound(lag,d,'lag'),
                         'Gauss':bound(power,b+int(same and not V),'Gauss')}
                    if cut:cap['cut']=bound(pre,b,'cut')
                    # The x polynomial includes normalized u on the cut triangle.
                    # Its derivative needs the full square rather than the area.
                    if cut and same:cap['Gauss']*=2
                    add=apply(reads({r:raw*dt/62500},[y for y,l in sorted(V,key=lambda v:-v[1])]),absolute)
                    for h0,t0 in cap.items():
                        target=val[str(len(A))+' '+h0][label]
                        for m,p0 in add.items():target[m]+=p0*t0
    return val
@cache
def growth(k,l,p):
    x=F(81*(k+1),250*p)
    assert x<1
    return up((1-x/64)**-64)
def charge(data):
    table=defaultdict(Counter)
    for label,vals in data.items():
        i,s,k=key(label)
        assert len(s)<=1
        for p in (2,4):
            candidates=[]
            for h in ((24,32,40,48,56,64,80,96)if s else [32]):
                h0=F(1,p)-F(len(s),h)
                assert h0>0
                v=F(1)
                if s:
                    power=F(fac(h//2),q(s[0][0])**(h//2))
                    # Exact upper h-th root, on the same positive grid.
                    lo,hi=0,4*U
                    assert F(hi,U)**h>=power
                    while hi-lo>1:
                        mid=(lo+hi)//2
                        if F(mid,U)**h>=power:hi=mid
                        else:lo=mid
                    v=F(hi,U)
                norm=rt(sum((1/h0-1)**n*x*x for n,x in vals.items()))
                candidates.append(norm*v)
            table[i][p]+=min(candidates)*growth(k,len(s),p)
    sig=F('.425192');tau=F('.078723')
    A=T=G=F()
    out={}
    for i,m in zip(f.root,(6,24,12)):
        a=table[i][2];t=table[i][4];K=q(i)-q((0,0,0))
        g=json.loads((root0.parent/'density_multiplier_t/inputs.json').read_bytes())['moments'][str(tuple(sorted(map(abs,i))))]
        A+=a*a*q(i)**2/(m*4*K)
        T+=(a*a+sig*t*t)/m
        G+=F(g['2'])*a+sig*F(g['4'])*t
        out[f.abc[i]]=[dec(a),dec(t)]
    terms=[rt(F('1.458')*A),tau/2*rt(T),G/2]
    return dict(norms=out,terms=list(map(dec,terms)),total=dec(sum(terms)))
def run():
    rows=mk()
    out={k:charge(d)for k,d in rows.items()}
    tot=sum(F(v['total'])for k,v in out.items()if 'mass' not in k)
    return dict(bound=dec(tot),details=out)
if __name__=='__main__':print(json.dumps(run(),indent=1))
