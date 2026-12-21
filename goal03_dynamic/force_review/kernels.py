"""Reconstruct every nonzero-mode Gaussian bin from its contracted labels."""
from pathlib import Path
from functools import cache
from itertools import product,permutations
from collections import Counter,defaultdict
from fractions import Fraction as F
from math import comb,prod
import json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'force_mode'))
import check as upstream
import group as graph
import cross as legacy
assert __debug__
m=F('2.974')
b=F('.824')
k=lambda x:9*sum(a*a for a in x)
S={p:k(p) for p in product(range(-3,4),repeat=3) if 0<k(p)<=81}
O=(0,0,0)
assert S==upstream.kp
first=m-1-(b*b+sum(1/(m+j) for j in S.values()))/2
q=lambda j:m+j
def direct(i,j,h):
    return -b/2+F(i+j-h,100)
def flow(i,j,h):
    return ((i-h)*q(i)+(j-h)*q(j))/(50*(q(i)+q(j)+q(h)))


@cache
def force(I,K,kind):
    if len(I)==1:return first
    if len(I)==3:return -F(1,6)
    h=flow(*I,K)
    return {'D':direct(*I,K),'R':direct(*I,K)-2*h,'U':h}[kind]


# The original b2 has R and U branches. Register an extra D branch only in
# this local process. Every table is independently checked below.
saved=upstream.b2
upstream.b2=lambda i,j,h,kind:(direct(i,j,h) if kind=='D' else saved(i,j,h,kind))
def subtract(x,points):
    return tuple(a-sum(p[j] for p in points) for j,a in enumerate(x))
def inputs(H,r):
    for lead in product(S,repeat=r-1):
        v=subtract(H,lead)
        if v in S:yield (*lead,v)


@cache
def bins(K,kind):
    H=next(i for i,k0 in S.items() if k0==K)
    val=defaultdict(Counter)
    det=defaultdict(Counter)
    for l in range(1,4):
        if kind=='U' and l>2:continue
        for row in inputs(H,l):
            nonzero=tuple(map(S.get,row))
            for degree in range(l,4):
                if kind=='U' and degree!=2:continue
                f=force(nonzero+(0,)*(degree-l),K,kind)
                for b0 in range(l+1):
                    d=l-b0
                    coeff=f*comb(degree,l)*comb(l,d)
                    for a in range(degree-l+1):
                        c=degree-l-a
                        label=(a,b0,c,d)
                        v=coeff*comb(degree-l,a)
                        if d==0:
                            if b0==1:det[label][K]=abs(v)
                            elif b0==2:det[label][nonzero]=abs(v)
                            else:det[label][nonzero[0],sum(nonzero[1:])]+=1
                            continue
                        sq=v*v/prod(q(x) for x in nonzero[b0:])
                        weight=prod(nonzero[:b0])
                        for h in range(d+1):
                            shared=row[l-h:]+(row[b0-1:b0] if b0 else ())
                            momentum=subtract(H,shared)
                            val[label][d-h,momentum,weight]+=sq
    target,fix=upstream.bins(K,kind)
    assert all(dict(v)==dict(target[t]) for t,v in val.items()) and set(val)==set(target)
    assert all(dict(v)==dict(fix[t]) for t,v in det.items()) and set(det)==set(fix)
    return val,det


@cache
def images(u):
    pts=Counter(tuple(a*b for a,b in zip(v,s)) for v in permutations(u) for s in product([-1,1],repeat=3))
    assert len(pts)==graph.size(graph.orb(u))
    assert set(pts.values())=={48//len(pts)}
    return tuple(pts)


def explicit(K,kind):
    # Exact no-orbit-compression version of the binned contraction at theta=0.
    H=next(i for i,v in S.items() if v==K)
    groups=defaultdict(list)
    gram=defaultdict(Counter)
    for t,rows in bins(K,kind)[0].items():
        groups[t[:2]].append(t)
        for (free,u,weight),v in rows.items():
            label=subtract(u,(H,)) if t[1] else u
            raw=images(label)
            for key in raw:
                gram[t,t[3]-free][key]+=v/len(raw)
    count=0
    for (a,b0),labels in groups.items():
        result=Counter()
        for x,y in product(labels,repeat=2):
            for h in range(min(x[3],y[3])+1):
                v=sum(a0*gram[y,h][p] for p,a0 in gram[x,h].items())
                n=comb(x[3],h)*comb(y[3],h)*prod(range(1,h+1))
                result[x[2]+y[2],x[3]+y[3]-2*h]+=graph.ceilup(n*graph.rt(v))
                count+=1
        assert result==graph.sig(K,kind,(a,b0,1),F())
    return count


def report():
    prior=json.loads((here.parent/'force_mode/checked.json').read_bytes())
    data={}
    for K in [9,18,45]:
        row={}
        for kind in ['R','U','D']:
            val,det=bins(K,kind)
            num=explicit(K,kind)
            legacy_price=legacy.run(K,kind)
            if kind!='D':assert legacy_price==prior[str(K)][kind]
            row[kind]=dict(bins=sum(map(len,val.values())),explicit_pairs=num,baseline=legacy_price)
        data[K]=row
    return data


if __name__=='__main__':
    print(json.dumps(report(),indent=2))
