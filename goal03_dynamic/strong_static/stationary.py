"""Shared angular and moment constraints on the signed one-time six-zero coefficient."""
from pathlib import Path
from fractions import Fraction as F
from functools import cache
from math import prod,comb
from itertools import product
from collections import defaultdict
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'burn_stein'))
sys.path.insert(0,str(here.parents[1]))
import transfer as tr
from goal03_dynamic.six_static.check import gn,up,out,orbit
assert __debug__
K=(9,18,45)
data=json.loads((here.parent/'burn_stein/transfer.json').read_text())
# Scale factors for ES^p and mixed gradients. No displacement budgets of other couplings enter.
R={int(k):F(t['s'])**int(k) for k,t in data.items()}
J={(int(k),int(j)):F(row['gradient']) for k,t in data.items() for j,row in t['steps'].items()}
anchor={(4,0,0):F('.40556'),(6,0,0):F('.40238'),(8,0,0):F('.37421')}
for a,b,vals in [(4,1,(21895,47970,23610)),(6,1,(24551,50774,21207)),
                 (6,3,(27741,44568,27691)),(8,1,(24826,50776,21704)),
                 (10,1,(22343,48341,22717))]:
    for i,v in enumerate(vals):anchor[a,b,i]=F(v,10**5)
params={4:('.85','1.27','.19706'),6:('.60','.7031','.31506'),8:('.35','.53747','.43189')}

@cache
def joint(p):
    # Affine support from the Stein radial weak generator.
    t,z,x=map(F,params[p])
    a,b=tr.constants(p,t)
    r=tr.R
    h=F(2,p)
    c=1-h
    f=up(1+t*z,c)
    A=1+(1+h)*x*x/24-c*(a+b*f/(1+t*z))/(x*x)-(1-1/F(p))*r/x
    B=tr.alpha-c*b*t*f/((1+t*z)*x*x)
    L=h*x**(p-2)*(a+b*f)+r*x**(p-1)/p+h*x**(p+2)/24
    assert min(A,B,L)>0
    return A*R[p]/L,B*J[p,1]/L

@cache
def orders(m):
    vals={F(e) for e in [4,6,8,10] if e>m or m==e==10}
    if m!=10:
        for p in range(2,25):
            r=F(m*p,p-1)
            if 4<=r<=10:vals.add(r)
    return sorted(vals)
def weights(r):
    p=int(r)//2*2
    return tuple((e,b)for e,b in [(p,(p+2-r)/2),(p+2,(r-p)/2)] if b)

def candidates(n):
    i,*w=n
    j=sum(w)
    m=i+j
    for r in orders(m):
        mix=weights(r)
        x=F(m)/r
        h=min(F(j),2*x)
        C=gn(''.join(map(str,w)),i,1-x)*comb(6,i)*comb(2,w[1])
        for k in ([0] if not j else range(1,min(int(j/h),int(r)//2)+1)):
            f=j-k*h
            assert f>=0
            u=C
            if i+f:u*=up(i/(i+f),F(i,2))*up(f/(i+f),f/2)
            if j:
                u*=prod(up(F(t,j),F(t,2)*(1-h/j))*up(F(1,l),h*t/(2*j)) for t,l in zip(w,K))
            beta={}
            for p,b in mix:
                if x>h/2:beta[p,0,0]=b*(x-h/2)
                for leg,t in enumerate(w):
                    if t:beta[p,k,leg]=b*h*t/(2*j)
            assert sum(beta.values())==x<=1
            if not set(beta)<=set(anchor):continue
            for idx,v in beta.items():
                p,k1,leg=idx
                u*=up(anchor[idx]*(R[p] if not k1 else J[p,k1]),v)
            yield F(out(u)),r,k,beta

def run():
    assert orbit()==24
    slopes=defaultdict(F)
    intercept=F()
    rows={}
    for n in product(range(7),range(2),range(3),range(2)):
        if not sum(n):continue
        v,r,k,beta=min(candidates(n),key=lambda z:z[0])
        intercept+=v*(1-sum(beta.values()))
        for idx,h in beta.items():slopes[idx]+=v*h/anchor[idx]
        rows[''.join(map(str,n))]=dict(r=str(r),k=k,at_anchor=out(v))
    assert set(slopes)<=set(anchor) and len(rows)==83
    ans=intercept
    info={}
    for p in (4,6,8,10):
        c=slopes[p,0,0]
        d=max(slopes[p,1,i] for i in range(3))
        e=max(slopes[p,3,i] for i in range(3))
        val=c+d+e
        if p in params:
            a,b=joint(p)
            t=min(c/a,d/b)
            val-=max(F(),t*(a+b-1))
        ans+=val
        info[p]=dict(field=out(c),gradient=out(d),higher=out(e),coupled_cost=out(val))
    fac=max(map(lambda x:abs(F(x)),json.loads((here.parent/'six/kernel.json').read_text())['stationary_coefficient']))
    upper=F(out(ans))
    return dict(abs_upper=out(upper),static_contribution=out(upper*fac),intercept=out(intercept),
                groups=info,terms=rows,terms_count=len(rows))
if __name__=='__main__':print(json.dumps(run(),indent=1))
