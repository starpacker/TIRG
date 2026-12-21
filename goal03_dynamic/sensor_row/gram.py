"""Orthogonal trace removal on the six real observed coordinates."""
from price import *
from itertools import combinations_with_replacement
from collections import Counter
from functools import cache

@cache
def paired(k):
    raw=quadratic(k)
    v={i:(l,x) for i,l,x in raw}
    w=[(i,l,x if i==l else 2*x) for i,l,x in raw if i<=l]
    return v,w

def wick_gram(j,t,by):
    co=[Counter() for _ in range(5)]
    for l,(k,a) in by[j].items():
        r,b0=by[t][l]
        L=fixed(a,q(k)) if k in grid else 0
        U=fixed(b0,q(r)) if r in grid else 0
        x=grid.get(k); y=grid.get(r)
        v,w=paired(k)
        V,W0=paired(r)
        if L and U:
            co[2][tuple(sorted((x,-y)))]+=L*U
            if j==t:co[0][()]+=L*U
        if L:
            for i,h,c in W0:co[3][tuple(sorted((x,-i,-h)))]+=L*c
            if x in V:
                h,c=V[x]
                co[1][(-h,)]+=2*c*L
        if U:
            for i,h,c in w:co[3][tuple(sorted((i,h,-y)))]+=U*c
            if y in v:
                h,c=v[y]
                co[1][(h,)]+=2*c*U
        for i,(h,c) in v.items():
            if i not in V:continue
            g,d=V[i]
            co[2][tuple(sorted((h,-g)))]+=4*c*d
            if j==t:co[0][()]+=2*c*d
        for i,h,c in w:
            for g,u,d in W0:
                co[4][tuple(sorted((i,h,-g,-u)))]+=c*d
    return co

def sq(w,v):
    # 4! times the ordered coefficient square.
    return v*v*prod(fac(r) for r in Counter(w).values())*(24//fac(len(w)))

def moments(vals):
    a=[up(z) for z in vals]
    y=hermite(a,6)
    return a,{p:up(y[p//2],p) for p in (4,8,12)}

def standard(terms):
    by=defaultdict(dict)
    count=[0,0,0]
    for j,l,k,a in terms:
        by[j][l]=(k,a)
        count[1]+=int(k in grid)
        count[2]+=len(pairs[k])
    V=tuple(by)
    norm=[0]*5
    tr=[Counter() for _ in range(5)]
    ev=[]
    processed=set()
    for j,t in combinations_with_replacement(V,2):
        if (j,t) in processed:continue
        group={(j,t),(t,j),(neg(j),neg(t)),(neg(t),neg(j))}
        processed.update(group)
        arr=wick_gram(j,t,by)
        for n,row in enumerate(arr):
            norm[n]+=len(group)*sum(sq(w,v) for w,v in row.items())
            if j==t:
                for w,v in row.items():
                    tr[n][w]+=v
                    tr[n][tuple(sorted(-i for i in w))]+=v
        if j==t:ev.append(F(arr[0][()],scale**2))
    assert len(processed)==36 and len(ev)==3
    h=[sum(sq(w,v) for w,v in row.items()) for row in tr]
    ordinary=[F(z,24*scale**4) for z in norm]
    trace=[F(z,24*scale**4) for z in h]
    center=[x-y/6 for x,y in zip(ordinary,trace)]
    a,b0=moments(ordinary)
    t,tt=moments(trace)
    c,cc=moments(center)
    _,zz=moments([F()]+ordinary[1:])
    st=F(5,6)
    E=hermite([up(z)/scale for z in count],12)
    dot=lambda u:sum(fac(i)*x for i,x in enumerate(u))
    raw={}
    # The nonconstant part has its degree d factorial weight, with d starting at 1.
    raw[2]=min(up(sum(ev)*2/6+up(st*dot(center))),up(max(ev)+up(dot([0]+ordinary[1:]))))
    for p in (4,8,12):
        raw[p]=min(b0[p],up(tt[p]**2/6+up(st)*cc[p]**2),up(max(ev)+zz[p]**2))
    for p in (6,10):raw[p]=up(raw[p-2]**(p-2)*raw[p+2]**(p+2),2*p)
    return dict(raw=list(map(show,a)),tr=list(map(show,t)),traceless=list(map(show,c)),
                mean=list(map(show,ev)),price={p:show(x+up(E[p],p)) for p,x in sorted(raw.items())})

def run():
    out={}
    for key in ('A','B'):
        terms,_,_=geometry(key)
        z=standard(terms)
        assert z['tr']==read('sensor_row/price.json')[key]['wick']
        out[key]=z
    return out

if __name__=='__main__':print(json.dumps(run(),indent=1))
