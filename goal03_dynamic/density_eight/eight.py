"""Five uniform slots at degree eight: one split and one nonzero contraction."""
from pathlib import Path
import sys
location=Path(__file__).resolve().parent
sys.path.insert(0,str(location.parent/'density_five'))
from time5 import *
Q0=tuple(map(q,legs))
om=5948
m=2974
def plus(x,y):return tuple(a+b for a,b in zip(x,y))
def det(k,b):
    u=q(plus(k,b))
    assert plus(k,b) in g.modes and u!=m
    delta=m+q(b)+u-q(k)
    assert delta-2*q(b)==18000*g.dot(k,b)
    return delta
@cache
def tail(alpha,l,L):
    # degree-1 and degree-2 amplitudes immediately to the right of the contraction.
    I=g.I(alpha,l)
    S=Counter()
    for z in L:g.add(S,g.I(om,z))
    out=g.mul(S,I)
    y=Counter()
    g.add(y,out,F(1,2))
    g.add(y,I,F(2*D,3*om))
    g.add(y,g.I(alpha+om,l),-F(2*D,3*om))
    return I,y
def integrate(A,nu,p,r):
    # For x=p+u, integrate exp[-nu(s-x)/D] A(s-r) for s=max(x,r)..r+1.
    x=take({(t,b,0):v for (t,b),v in A.items()},nu,-nu*(r-p),nu,p==r)
    z=Counter()
    for (t,b,j),v in x.items():
        assert not v or j==0,(t,b,j,v)
        z[t,b]+=v
    return z
@cache
def shape(t,p,i,ell):
    k,b=legs[i],legs[ell]
    end=min(t[i],t[ell])
    assert i!=ell and end>p
    alpha=det(k,b)
    nu=alpha-2*q(b)
    out=Counter()
    # P(x,s) = sum_b A_2(min(t_b,s)-x)/2 - A_2(s-x)/3 .
    # Split off the factor exp[-om(s-x)] before integrating.
    for r in range(p,end):
        L=tuple(max(0,z-r)for z in t)
        n=sum(z>r for z in t)
        I,V=tail(alpha,L[i],L)
        A=F(D,om)*(F(n,2)-F(1,3))
        H=Counter({(0,0):A})
        for z in t:
            if p<z<=r:g.add(H,g.I(om,z-p),F(1,2))
        first=integrate(I,nu,p,r)
        g.add(out,g.mul(H,first))
        g.add(out,integrate(g.add(Counter(V),I,-A),nu+om,p,r))
    return out
def raw():
    tabs=defaultdict(lambda:defaultdict(Counter))
    count=0
    for t,w in g.weights().items():
        for p in range(max(t)):
            L=tuple(max(0,z-p)for z in t)
            active=[j for j,x in enumerate(L) if x]
            a=sum(q0*l for q0,l in zip(Q0,L))
            v=sum(Q0[i] for i in active)
            for i in active:
                for ell in active:
                    if i==ell:continue
                    k,b=legs[i],legs[ell]
                    other=tuple((legs[z],-1 if t[z]>p else t[z])for z in range(4)if z not in (i,ell))
                    label=canonical(((k,-3),(b,-1))+other)
                    row=tabs[q(k),q(b)][p,label]
                    g.add(row,shape(t,p,i,ell),-len(active)*h*h*w,-a,v)
                    count+=1
    return tabs,count
def merge_early():
    tabs,count=raw()
    sta=defaultdict(Counter)
    lag={}
    for pair,src in tabs.items():
        for (p,label),row in src.items():
            t,b=g.fee(label,p)[1]
            g.add(sta[pair],row,1,t,b)
        lag[pair]=g.parts(src)
    return {pair:integral({(t,b,0):v for (t,b),v in row.items()if v})for pair,row in sta.items()},lag,count
def full():
    orig,lag,count=merge_early()
    totals={}
    source=defaultdict(lambda:defaultdict(Counter))
    audit=0
    for (k,b),base in lag.items():
        d=det(next(x for x in legs if q(x)==k),next(x for x in legs if q(x)==b))
        assert all((b,-1,d) in contacts(label)for a,p,label in base)
        for j in coeff:
            # Because b always stays at x, the short rate can be used from
            # the start. No time threshold for an extra intermediate stop.
            z=d+(j-5)*m-2*b
            inp={tag:{z:row}for tag,row in base.items()}
            s,table=collect(inp)
            audit+=conservation(inp,s,table)
            for (kk,i),row in s.items():
                assert kk==k
                totals[k,i,d,j,b]=row[z]
            for tag,channels in table.items():
                source[tag][k,d,j,b]=channels[z]
    return count,orig,totals,source,audit
def run():
    count,C,S,hist,audit=full()
    def show(qs):
        return {','.join(map(str,k)):interval(tuple(10**6*x for x in enclose(z)))for k,z in sorted(qs.items())}
    return dict(original=count,endpoint=show(C),static=show(S),history=len(hist),
        signed_tests=audit,geometries=sum(map(len,hist.values())))
if __name__=='__main__':print(json.dumps(run(),indent=1))
