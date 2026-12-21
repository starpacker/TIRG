"""Occupancy restriction, before using overlap constraints."""
from atoms import *
from functools import cache
from collections import defaultdict
@cache
def matching(i):
    Y=Counter()
    x=classes[i]
    for p in modes:
        for q in modes:
            t=plus(x,opp(p),opp(q))
            if t not in num:continue
            u=tuple(sorted((classid[num[p]],classid[num[q]],classid[num[t]])))
            Y[tuple(map(int,u))]+=1
    return [(u,n,prod(qr[t]for t in u),sum(qr[t]for t in u))for u,n in Y.items()]
def estimates(row):
    Z=defaultdict(float);D=Counter()
    baseline=diag=0.;updates=0
    for key,weight in row['weights'].items():
        h=decode(key)
        p=flatten(h)
        r=[qr[i]for i in p]
        n=len(p);rate=sum(r)
        base=weight*500**(n+3)/(288*10**36*prod(r))
        for j,a in enumerate(h):
            if not a:continue
            w=base*qr[j]*a
            y=list(h);y[j]-=1
            for u,b,d,s in matching(j):
                k=y.copy();ratio=1
                for r,t in enumerate(u):
                    k[t]+=1;ratio*=k[t]
                if u[0]==u[1]==u[2]:ratio//=6
                elif u[0]==u[1]or u[1]==u[2]:ratio//=2
                val=w*b/(d*(rate-qr[j]+s))
                Z[tuple(k)]+=(val*ratio)**.5
                diag+=val*ratio
                baseline+=val
                updates+=1
    return dict(terms=updates,outputs=len(Z),unsym=(baseline*comb(n+2,3))**.5,
           orthogonal_diag=baseline**.5,channel_diag=diag**.5,
           shell_triangle=sum(t*t for t in Z.values())**.5)
if __name__=='__main__':
    for k,v in json.loads((here/'atoms.json').read_bytes()).items():
        print(k,estimates(v),flush=True)
