"""Exact spectral rates in the Gaussian Wick graphs of the Poisson lift."""
from receipt import save
from pathlib import Path
import sys, json
from math import comb,prod,factorial as fac
from collections import Counter
from fractions import Fraction as F
from itertools import permutations,product
from functools import cache
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_form'))
import lift as l
assert __debug__
edges=l.edges
P=l.P
energy=l.energy
rep=l.rep
K=5

@cache
def moments(n,c):
    # Weighted powers of the sum of q*500 on the multi-edge.
    assert n>=2
    a={}
    def add(p,w,e):
        z=a.setdefault(p,[0]*(K+1))
        for k in range(K+1):
            z[k]+=w
            w*=e
    if n==2 or c:
        for i,u in P.items():
            for j,v in P.items():
                p=i+j
                if c and p not in P:continue
                x=u*v*(l.h3(i,j,p)**c if c else 1)
                e=energy(i)+energy(j)
                if n==2:add(p,x,e)
                else:
                    assert n==3 and c
                    add(0,x*P[p],e+energy(p))
    else:
        for i,u in moments(2,0).items():
            if n==4:v=[(-i,u)]
            else:
                assert n==3
                v=((j,[w*energy(j)**k for k in range(K+1)]) for j,w in P.items())
            for j,y in v:
                z=a.setdefault(i+j,[0]*(K+1))
                for k in range(K+1):
                    z[k]+=sum(comb(k,b)*u[b]*y[k-b] for b in range(k+1))
    assert all(a[-p]==a[p]==a[rep(p)] for p in a)
    assert {p:tuple(v[:2]) for p,v in a.items()}==l.table(n,c)
    return a

def graph_keys(n):
    if n==4:return l.graphs()
    graphs=Counter()
    for i,j,k in product(range(5),repeat=3):
        i,j,k=sorted((i,j,k))
        key=i,j,0,k,0,0
        ds=l.degrees(key)[:3]
        if min(ds)>=1 and max(ds)<=4:graphs[key]+=1
    return graphs

def rates(n):
    # Terms required for u in span(h,Hh,H^2 h), Hh=2V
    if n==4:return [(0,0,0,0),(0,0,0,1)]+[(i,j,1,1) for i in range(3) for j in range(i,3)]
    assert n==3
    return [(0,0,0)]+[(i,j,1) for i in range(3) for j in range(i,4)]
def terms(k,multi):
    # Symmetrize over labeled vertices, expand (t_v+sum_{e~v} E_e)^k_v.
    d=len(k)
    choices=[(i,)+tuple(d+j for j,e in enumerate(multi) if i in e) for i in range(d)]
    q=Counter()
    perm=set(permutations(k))
    for p in perm:
        for a in product(*(choices[i] for i,h in enumerate(p) for _ in range(h))):
            q[tuple(a.count(i) for i in range(d+len(multi)))]+=1
    return [(a[:d],a[d:],w) for a,w in q.items()],len(perm)

def flows(tab):
    # Maximum spanning forest and leaf elimination as in lift.diagram.
    tree=[];free=[]
    colors=list(l.vertices)
    for i,j in sorted(tab,key=lambda e:-len(tab[e])):
        if colors[i]!=colors[j]:
            tree.append((i,j))
            colors=[colors[i] if x==colors[j] else x for x in colors]
        else:free.append((i,j))
    order=[]
    while tree:
        a=Counter(i for e in tree for i in e)
        i=next(i for i in a if a[i]==1)
        e=next(e for e in tree if i in e)
        j=sum(e)-i
        tree.remove(e);order.append((i,j,e))
    free.sort(key=lambda e:-len(tab[e]))
    choices=[list(tab[e]) for e in free]
    if choices:
        mult=Counter(rep(i) for i in choices[0])
        choices[0]=list(mult)
    for values in product(*choices):
        weight=mult[values[0]] if values else 1
        s=[0]*4
        vals={}
        for e,p in zip(free,values):
            i,j=e
            s[i]+=p;s[j]-=p
            vals[e]=p
        for i,j,e in order:
            p=s[i]
            if p not in tab[e]:break
            vals[e]=p
            s[j]+=p;s[i]=0
        else:
            assert not any(s)
            yield weight,vals

def diagram(key,n):
    ds=l.degrees(key)
    implicit=set()
    tab={};multi={}
    for edge,size in zip(edges,key):
        if not size:continue
        cub={i for i in edge if ds[i]==3} if size>=2 else set()
        assert not cub&implicit
        implicit.update(cub)
        if size>=2:multi[edge]=moments(size,len(cub))
        tab[edge]=multi.get(edge,P)
    explicit={i for i in l.vertices if ds[i]==3 and i not in implicit}
    grouped={}
    for weight,vals in flows(tab):
        for i in explicit:
            weight*=l.h3(*(v for e,v in vals.items() if i in e))
        t=[0]*n
        for e,p in vals.items():
            if e in multi:continue
            weight*=P[p]
            x=energy(p)
            for i in e:t[i]+=x
        label=tuple(rep(vals[e]) for e in multi)
        grouped.setdefault(label,Counter())[tuple(t)]+=weight
    assert grouped
    pref=F(prod(fac(k) for k in ds),prod(fac(z) for z in key)*l.D**sum(key)*l.den**ds.count(3))
    pref*=prod(l.hq[i] for i in ds if i!=3)
    ts={tuple(sorted(k)):terms(k,multi) for k in rates(n)}
    raw=Counter()
    tv={i for a,b in ts.values() for i,j,w in a}
    ev={j for a,b in ts.values() for i,j,w in a}
    for label,weights in grouped.items():
        tab_e=[a[p] for a,p in zip(multi.values(),label)]
        E={j:prod(T[r] for T,r in zip(tab_e,j)) for j in ev}
        if len(weights)==1:
            (t,z),=weights.items()
            T={i:prod(v**r for v,r in zip(t,i)) for i in tv}
        else:
            z=1
            T={i:sum(w*prod(v**r for v,r in zip(t,i)) for t,w in weights.items()) for i in tv}
        for k,(a,b) in ts.items():
            raw[k]+=z*sum(w*T[i]*E[j] for i,j,w in a)
    return {k:pref*F(w,ts[k][1]*500**sum(k)) for k,w in raw.items()}

def two(separate=False):
    S=Counter()
    for d in range(1,5):
        coeff=Counter()
        mult=Counter(rep(p) for p in P)
        for u in product(*([list(mult)]+[P]*(d-2) if d>=2 else [])):
            y=-sum(u)
            if y not in P:continue
            key=tuple(sorted(l.xyz[i] for i in u+(y,)))
            coeff[key]+=(mult[u[0]] if u else 1)
        assert sum(coeff.values())==[0,1,123,7009,599011][d]
        for w,cnt in coeff.items():
            L=l.rate(w)
            z=cnt*fac(d)*(2*l.coefficient(w)/L)**2/prod(l.q(i) for i in w)
            for k in range(7):S[d if separate else 0,k]+=z*L**k
    return S
def all_rates():
    S=two()
    for n in (3,4):
        for key,cnt in graph_keys(n).items():
            a=diagram(key,n)
            for k,w in a.items():S[k]+=w*cnt
    old=json.loads((here.parent/'density_form'/'checked.json').read_text())['graphs']
    for name,y in [('raw3',S[0,0,0]),('raw4',S[0,0,0,0]),('energy',S[0,0,0,1]/3),('cross',S[0,0,1]/2)]:
        a,b=map(F,old[name])
        assert a<=y<=b,(name,float(y),float(a),float(b))
    return {''.join(map(str,k)):str(w) for k,w in sorted(S.items())}
if __name__=='__main__':
    out=all_rates()
    print({k:float(F(w)) for k,w in out.items()})
    save('rates.json',out)
