"""Finite volume multiplier from a complete marked-word frequency to scalar H^-1.
Table 6..10 from marks of ranks 3..7. Callable 1..12 from 3..9. Exact rational arithmetic."""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
from collections import Counter,defaultdict
from math import isqrt,ceil,factorial as fac,comb
from functools import cache
import json,sys
here=Path(__file__).resolve().parent
def sq(x):return sum(a*a for a in x)
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def neg(x):return tuple(-a for a in x)
def rep(x):return tuple(sorted(map(abs,x)))
def ceil6(x):
    c=ceil(x*10**12)
    return str(c//10**12)+'.'+str(c%10**12).zfill(12)
def root(x):return F(isqrt((x*10**36)//1)+1,10**18)
ball=[u for u in product(range(-3,4),repeat=3)if sq(u)<=9]
shells=sorted({rep(u)for u in ball})
q0=F('2.974')
def q2(k):return q0+9*k
Q={u:q2(sq(u))for u in ball}
cam={9,18,45}
lin=q0-1-F('.824')**2/2-sum(1/x for x in Q.values())/2
constant=sum((v-q0)/(50*v)for v in Q.values())-F('.824')*(1+sum(1/v for v in Q.values())/2)-F('.824')**3/6
@cache
def rate(m,k):return m*q0+9*k
@cache
def binning(n):
    # Sum product inverse rates, keyed by output and integer kinetic energy.
    z=defaultdict(Counter)
    if n==0:z[(0,0,0)][0]=F(1)
    else:
        for p,r in binning(n-1).items():
            for i,t in Q.items():
                row=z[add(p,i)]
                b=sq(i)
                for j,x in r.items():row[j+b]+=x/t
    return z
def minenergy(k,p):
    if k==0:return 0 if not sq(p) else 1000
    j=[divmod(abs(x),k) for x in p]
    return sum(k*x*x+(2*x+1)*r for x,r in j)
def kernel2(d,t):
    if d==0:return constant**2
    if d==1:return lin**2
    if d==2:return (-F('.412')+F(9*t,100))**2
    assert d==3
    return F(1,36)
@cache
def blocks(d,s,focus):
    dst={}
    for p,r in binning(d-s).items():
        if p!=rep(p):continue
        mat=Counter()
        for u,t in binning(s).items():
            i=add(p,u)
            if i not in Q:continue
            if focus and rep(i)!=focus:continue
            for a,x in t.items():
                for b,y in r.items():
                    mat[a+sq(i),b]+=x*y*kernel2(d,a+b-sq(i))
        if mat:dst[p]=mat
    return dst
def scale(m,d,s):
    n=m+d-2*s
    return F(fac(n),fac(m))*(comb(m,s)*fac(d)//fac(d-s))**2
def estimate(m,d,s,focus=None):
    n=m+d-2*s
    assert 1<=n<=12 and 3<=m<=9
    pure=decay=F();where=None;table=Counter()
    for p,mat in blocks(d,s,focus).items():
        l=minenergy(m-s,p)
        if l>9*(m-s):continue
        # Complete sum must have even integer kinetic energy. Use all allowed
        # energies for the surviving legs, including some inaccessible tuples.
        t=(sq(p)-l)%2+l
        L0=rate(n,t)
        a=sum(v/(L0+9*b)for (e,b),v in mat.items())
        if a>pure:pure=a;where=p
        # Decay convention: input mass sum weighted by 1/Lambda.
        lo=sum(v*rate(m+1,t+e)/(L0+9*b)for (e,b),v in mat.items())
        # Sum can have a maximum in between. Use positive slope terms at
        # their right endpoints independently.
        hi=9*(m-s)
        z=sum(v*max(rate(m+1,t+e)/(L0+9*b),rate(m+1,hi+e)/rate(n,hi+b))for (e,b),v in mat.items())
        decay=max(decay,z)
        # For each surviving block, same pure bound applies simultaneously
        # to all columns. A source with energy K enters only matching blocks.
        for a0 in range(t,9*(m-s)+1,2):
            h=sum(v/rate(n,a0+b)for (e,b),v in mat.items())
            for e in {e for e,b in mat}:table[a0+e]=max(table[a0+e],h)
    c=scale(m,d,s)
    return dict(pure=root(c*pure),negative=root(c*decay),p=where,
                band={k:root(x*c)for k,x in table.items()})
def rows():
    cols={}
    for m in range(3,8):
        for d in range(4):
            for s in range(d+1):
                n=m+d-2*s
                if n<6:continue
                ans=estimate(m,d,s)
                cols[m,d,s]=ans
    return cols
def output(cols):
    allrows={};total={};counts=Counter()
    for (m,d,s),v in cols.items():
        n=m+d-2*s
        tag=f'{m}-{n}'
        rec=total.setdefault(tag,Counter())
        rec['pure']+=v['pure'];rec['negative']+=v['negative']
        for k,t in v['band'].items():rec[k]+=t
        allrows[f'{m}-{d}-{s}']=dict(n=n,p=v['p'],pure=ceil6(v['pure']),negative=ceil6(v['negative']))
        counts[m]+=1
    return dict(detail=allrows,cost={k:{i:ceil6(t)for i,t in sorted(z.items(),key=lambda x:str(x[0]))}for k,z in total.items()})
if __name__=='__main__':
    result=output(rows())
    for m,v in result['cost'].items():print(m,v['pure'],v['negative'],v.get(18),v.get(30))
    if '--store'in sys.argv:
        with (here/'blocks.json').open('x',encoding='ascii')as f:json.dump(result,f,indent=1);f.write('\n')
    else:assert json.loads(json.dumps(result))==json.loads((here/'blocks.json').read_bytes())
