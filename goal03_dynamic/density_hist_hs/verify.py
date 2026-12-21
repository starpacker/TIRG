"""Independent visible projection using ordinary powers and explicit phase balance."""
from fractions import Fraction as Q
from collections import Counter
from math import factorial,prod
from pathlib import Path
from itertools import product
import json
home=Path(__file__).resolve().parent
K={p:9*sum(x*x for x in p)for p in product(range(-3,4),repeat=3)if sum(x*x for x in p)<=9}
q={p:K[p]+Q('2.974')for p in K}
def neg(i):return tuple(-x for x in i)
def count(H):return prod(factorial(j)for j in Counter(H).values())
def gaussian(H,axes):
    c=Counter(H)
    if any(c[i]!=c[neg(i)]for i in axes):return Q()
    return prod(factorial(c[i])/q[i]**c[i]for i in axes)
def source(t,vis,s):
    A=Counter()
    for a in K:
        b=tuple(x-y for x,y in zip(t,a))
        if b in K:
            d=-Q('0.18')*sum(x*y for x,y in zip(a,b))-Q('.412')
            if s<0:
                mean=sum(((K[i]-K[t])*q[i]for i in (a,b)))/(q[a]+q[b]+q[t])
                d-=mean/25
            A[tuple(sorted((a,b)))]+=d
        for p in K:
            r=tuple(x-y for x,y in zip(b,p))
            if r in K:A[tuple(sorted((a,p,r)))]-=Q(1,6)
    M={():{(t,):Q(20-3*s,40)}}
    for H,v in A.items():
        hid=tuple(i for i in H if i not in vis)
        if not hid:continue
        out=tuple(i for i in H if i in vis)
        D=M.setdefault(hid,Counter())
        D[out]+=v
        if len(out)==2 and out[0]==neg(out[1]):D[()]-=v/q[out[0]]
    return M
def square(d,axes):return sum(u*v*gaussian(I+J,axes)for I,u in d.items()for J,v in d.items())
def check(cam,s):
    row=json.loads((home/'moments.json').read_bytes())[cam]['plus'if s>0 else 'minus']
    axes=[(1,0,0),(1,1,0),{'A':(1,2,0),'B':(2,1,0)}[cam]]
    vis=axes+[neg(i)for i in axes]
    sources={t:source(t,vis,s) for t in axes}
    def block(k,l):
        a,b=sources[k],sources[l]
        out=Counter()
        for H,d in a.items():
            e=b.get(H)
            if not e:continue
            mass=count(H)/prod((q[i]for i in H),start=Q(1))
            for i,u in d.items():
                for j,v in e.items():
                    out[tuple(sorted(i+tuple(neg(x)for x in j)))]+=u*v*mass
        return out
    for t in axes:
        sources[neg(t)]={tuple(sorted(neg(i)for i in H)):{tuple(sorted(neg(j)for j in U)):v for U,v in d.items()}for H,d in sources[t].items()}
    M={(i,j):block(i,j) for i in vis for j in vis}
    trace=Counter()
    for i in vis:trace.update(M[i,i])
    result=dict(second=sum(x*gaussian(H,axes) for H,x in trace.items()),trace=square(trace,axes),
                matrix=sum(x*y*gaussian(H+J,axes)for (i,j),d in M.items()for H,x in d.items()for J,y in M[j,i].items()))
    for k,v in result.items():assert 0<=Q(row[k])-v<Q(1,10**21)
    print(cam,s,*(float(x)for x in result.values()))
if __name__=='__main__':
    for cam in 'AB':
        for s in (1,-1):check(cam,s)
