"""Fourth moment under gamma of A_- corrected by twice low P."""
from pathlib import Path
import sys,json
from collections import defaultdict,Counter
from math import factorial as fac,prod
from functools import cache
from fractions import Fraction as F
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here.parent/f'density_{a}')for a in ('history_filter','hodge_second')]
import forms
import moments as m
import numpy as np
axes=[(1,0,0),(1,1,0),(1,2,0)]
vis=set(axes+[forms.neg(k)for k in axes])
@cache
def terms(t):
    out=[((t,),F('.575'),F())]
    for i,j in m.m.pairs(t):
        if i>j:continue
        s=(F(m.m.K[i]+m.m.K[j]-m.m.K[t],100)-m.m.b/2)
        out.append(((i,j),2*m.m.g(t,i,j)-s,2*forms.P(t,(i,j))))
    for i in m.K:
        for j,k in m.m.pairs(m.m.sub(t,i)):
            if i<=j<=k:out.append(((i,j,k),F()if {i,j,k}<=vis else -F(1,6),2*forms.P(t,(i,j,k))))
    return out
def price(degree):
    rows=[]
    for t in axes:
        tags=defaultdict(list)
        for L,old,b in terms(t):
            if len(L)>degree:b=F()
            if not (old+b):continue
            H=tuple(m.idx[i] for i in L)
            x=(old+b)*F(fac(len(H)),m.fact(H))
            y=m.ur(x*x/prod(m.m.q[i]for i in L),m.fr)*m.fr
            assert y.denominator==1
            z=int(y)*(1 if x>=0 else -1)
            for mask in range(1<<len(H)):
                I=tuple(i for j,i in enumerate(H)if mask>>j&1)
                U=tuple(i for j,i in enumerate(H)if not(mask>>j&1))
                tags[I].append((U,z))
        rows.append(m.split(tags))
    lo=hi=0
    for d in range(7):
        groups=sum((z[d]for z in rows),[])
        H,V,W=m.arrays(groups,d)
        M=np.ones(len(H),np.int64)
        z=M.copy()
        for i in range(1,d):
            z=1+z*(H[:,i]==H[:,i-1])
            M*=z
        ceiling=int(max(V))**2*int(max(M))
        assert ceiling < 2**63
        step=min((2**63-1)//ceiling,2**16)
        def cost(t):
            a=M*t*t
            return F(sum(int(a[j:j+step].sum())for j in range(0,len(a),step)),m.ff**2)
        lo+=4*cost(W)
        hi+=4*cost(V)
        del H,V,W
    return [str(lo),str(hi)]
if __name__=='__main__':
    assert __debug__
    result={}
    for n in [2,3]:
        result[str(n)]=price(n)
        print(n,*[float(F(z))for z in result[str(n)]],flush=True)
    f=here/'screen.json'
    if '--store'in sys.argv:
        with f.open('x')as g:json.dump(result,g,indent=1);g.write('\n')
    else:assert result==json.loads(f.read_bytes())
