"""Integer Schur test retaining every two-slot split in Re(P_4)."""
from residual import *
from itertools import combinations
from math import prod,factorial as fac
import numpy as np
def schur(W):
    waves=sorted(p.K)
    ix={k:i for i,k in enumerate(waves)}
    abc=list(combinations(range(4),2))
    D=10**18
    left=[];right=[];amount=[]
    for h,t in W.items():
        if t==0:continue
        H=tuple(ix[v]for v in h)
        count=prod(fac(u)for u in Counter(H).values())
        x=abs(t)*count/48
        x2=x*x/prod(p.q[k]for k in h)
        keys=[d.ceil(up(m*x2)*D)for m in (1,2,4)]
        used=set()
        for a in abc:
            i,j=[H[z]for z in a];o,r=[H[z]for z in range(4)if z not in a]
            k=123*i+j;l=123*o+r
            if (k,l)in used:continue
            used.add((k,l))
            left.extend((k,123*(122-j)+122-i));right.extend((l,123*(122-r)+122-o))
            amount.extend([keys[(i!=j)+(o!=r)]]*2)
    a,b,v=np.array(left),np.array(right),np.array(amount,float)
    assert len(np.unique(a*20000+b))==len(a)
    n=123**2
    def push(x):return np.bincount(a,v*x[b],minlength=n)
    x=np.ones(n)
    # The shift damps the +/- oscillation; certification uses only the final integers.
    for _ in range(80):
        u=push(x)
        x=.3*x+.7*u/u.max()
    c=[max(1,int(y*10**16))for y in x]
    y=[0]*n
    for i,j,w in zip(left,right,amount):y[i]+=w*c[j]
    return max(F(z,w*D) for z,w in zip(y,c))**2
def run2():
    ref=json.loads((here/'residual.json').read_bytes())
    a=F();rows={}
    for k,W in p.polys():
        z=str(p.K[k]); words={i:v for i,v in W.items()if len(i)==4}
        b=schur(words)
        old=[F(x)for x in ref['rows'][z]['strips']]
        print(z,'gain',float(b/old[1]),flush=True)
        x,row=price(p.bins(words,k)[4],k,(old[0],min(b,old[1])))
        rows[z]=row
        a+=2*x
    q=F(ref['q'])
    return dict(rows=rows,p=text(up(a)),q=text(q),delta=text(2*up(a)+q))
if __name__=='__main__':
    assert __debug__
    data=run2()
    print(json.dumps(data,indent=1),flush=True)
    f=here/'sparse.json'
    if '--store'in sys.argv:
        with f.open('x')as fp:json.dump(data,fp,indent=1);fp.write('\n')
    else:assert data==json.loads(f.read_bytes())
