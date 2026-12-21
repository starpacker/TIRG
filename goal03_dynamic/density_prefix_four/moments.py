"""Real Fourier original 3D box. Four labelled Wick vertices (+k,+k,-k,-k)."""
from fractions import Fraction as F
from itertools import product,permutations,combinations
from math import factorial as fact,prod
from pathlib import Path
from collections import Counter
import json
here=Path(__file__).resolve().parent
eps=10**32
def nint(z):
    assert abs(z)<4
    return int(z*eps)
def word(k):
    return k[0]+32*(k[1]+32*k[2])
modes={word(x):9*sum(t*t for t in x) for x in product(range(-3,4),repeat=3)if sum(t*t for t in x)<=9}
q={x:F('2.974')+x for x in set(modes.values())}
w={i:nint(1/q[x]) for i,x in modes.items()}
e=F('1.974')-(F('.824')**2+sum(1/q[x] for x in modes.values()))/2
assert len(modes)==123
def fmt(x,d=18):
    a=-((-x*10**d)//1)
    return f'{a//10**d}.{a%10**d:0{d}d}'
vertices=range(4)
pairs=list(combinations(vertices,2))
group=[p for p in permutations(vertices) if {p[0],p[1]} in ({0,1},{2,3})]
def diagrams():
    # Keep connected graphs only. The two pair partitions are exact from the variance.
    allg=Counter()
    for a in product(range(4),repeat=6):
        d=[sum(n for n,ij in zip(a,pairs) if i in ij) for i in vertices]
        if min(d)<1 or max(d)>3 or any(a[j]+a[5-j]==sum(a) for j in range(3)):continue
        key=min(tuple(a[pairs.index(tuple(sorted((p[i],p[j]))))] for i,j in pairs) for p in group)
        allg[key]+=prod(fact(x) for x in d)//prod(fact(x) for x in a)
    return allg
def rows(k,reverse):
    t=modes[k]
    h=[{}, {}, {}, {}]
    h[1][(t,)]=nint(e)
    h[3][()]=nint(F(-1,6))
    for i,j in product(q,repeat=2):
        u=((i-t)*q[i]+(j-t)*q[j])/(50*(q[i]+q[j]+q[t]))
        h[2][i,j]=nint(F(i+j-t,100)-F('.412')-2*reverse*u)
    def lookup(seq):
        m=len(seq)
        if m==3:return h[m][()]
        return h[m][tuple(modes[j] for j in seq)]
    return lookup
def get2(k,table):
    y=0
    for j in range(3):
        z=0
        for p in product(modes,repeat=j):
            m=k-sum(p)
            if m not in w:continue
            f=table(p+(m,))
            z+=f*f*w[m]*prod(w[i]for i in p)
        y+=F(z*fact(j+1),eps**(3+j))
    return y
def order(a):
    opt=[]
    for p in permutations(vertices):
        out=[tuple(j for j in p[i+1:] for _ in range(a[pairs.index(tuple(sorted((p[i],j))))]))for i in range(3)]
        if all(out):opt.append(([len(x)for x in out],p,out))
    _,p,out=min(opt)
    return p,out
def graph(k,a,tables):
    p,out=order(a)
    want=[k,k,-k,-k]
    assigned=[[]for i in vertices]
    multi={0:[()],1:[(i,)for i in modes]}
    if any(len(j)==3 for j in out):multi[2]=list(product(modes,repeat=2))
    def process(ix):
        u=p[ix]
        if ix==3:
            assert sum(assigned[u])==want[u]
            return tables[0](assigned[u]),tables[1](assigned[u])
        v=out[ix]; b=want[u]-sum(assigned[u])
        val1=val2=0
        for r in multi[len(v)-1]:
            m=b-sum(r)
            if m not in w:continue
            new=r+(m,); seq=assigned[u]+list(new)
            for j,t in zip(v,new):assigned[j].append(-t)
            c,d=process(ix+1)
            W=prod(w[i] for i in new)
            val1+=c*W*tables[0](seq)
            val2+=d*W*tables[1](seq)
            for j in v:assigned[j].pop()
        return val1,val2
    return process(0)
def calc(k):
    code=word(k)
    tables=[rows(code,b) for b in (False,True)]
    v=[get2(code,f) for f in tables]
    prices=[2*x*x for x in v]
    groups=diagrams()
    for a,l in groups.items():
        g=graph(code,a,tables)
        for j,y in enumerate(g):
            prices[j]+=F(y*l,eps**(4+sum(a)))
    # Tail bound on all deterministic integer truncations, also for disconnected graphs.
    err=F(4**6*1296*123**4*10*4**9,eps)
    assert err<F('4e-11')
    return {key:dict(energy=fmt(v[j]+err),fourth=fmt(prices[j]+err)) for j,key in enumerate(('D','D-2U'))}
def report():
    return {key:calc(k)for key,k in zip('acd',[(0,0,1),(0,1,2),(0,1,1)])}
if __name__=='__main__':
    r=report()
    print(json.dumps(r,indent=1))
    file=here/'checked.json'
    if file.exists(): assert r==json.loads(file.read_bytes())
