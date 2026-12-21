"""Signed little-group average of the centered far channel. No transition draws."""
import json,sys
from pathlib import Path
from math import factorial as fac,comb,ceil,prod
from functools import lru_cache
from fractions import Fraction as F
from itertools import product
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]))
from goal03_dynamic.scalar import check as s
from goal03_dynamic.coupling.products import area,UNIT,zmom
q=s.q
up=s.up
base={k:r for k,r in s.R.items()}
base[2]=F('.247')**2
def load(name):
    return json.loads((here.parent/name).read_bytes())
rank={F(k):F(d['cost']) for k,d in load('channel/rates.json')['bounds'].items()}
frac={F(k):F(d['cost']) for k,d in load('force_cv/costs.json')['bounds'].items()}
for p in rank:
    base[p]=min(base[p],rank[p])
moments={0:base,F('.1'):frac.copy(),F(1):rank.copy()}
# The same coupling gives these budgets for any positive coefficient of s^2.
for e in (F('.1'),F(1)):
    t=moments[e]
    t[2]=s.H[2]+e*base[2]
    for p in (4,6,8):
        value=s.H[p]+e*base[p]
        t[p]=min(t.get(p,value),value)
    for p in rank:
        t[p]=min(t.get(p,rank[p]),rank[p])
    for p in frac:
        if e==1:
            t[p]=min(t.get(p,frac[p]*10),frac[p]*10)
    assert t[14]==rank[14]
def interpolate(v,p):
    if p in v:return v[p]
    a=max(k for k in v if k<p)
    b=min(k for k in v if k>p)
    return up(v[a],(b-p)/(b-a))*up(v[b],(p-a)/(b-a))

@lru_cache(None)
def shell_cost(x,y,z,w,r):
    # Bound norm_{r/m} |W_0|^x prod S_i^b_i where S_i is real orbit norm.
    m=x+y+z+w
    if not m:return F(1)
    assert r>=m
    if r<2:
        return shell_cost(x,y,z,w,F(2))
    a=y+z+w
    vals=[]
    for e,data in moments.items():
        budget=interpolate(data,r)
        # a share of the nonzero degree is measured with T, the rest with s.
        for h in ([F()] if not e or not a else [F(),min(F(a),2*F(m)/r)]):
            if not h and e:continue
            cost=up(budget,h/2)*up(interpolate(base,r),F(m)/r-h/2)
            if a:
                v=prod(up(F(b,a),F(b,2))*up(F(1,k),h*b/(2*a)) for b,k in zip((y,z,w),(9,18,45)) if b)
                cost*=v
            if m>h:
                cost*=up((a-h)/(m-h),(a-h)/2)*up(F(x)/(m-h),F(x,2))
            vals.append(cost)
    return min(vals)

@lru_cache(None)
def early_moment(j,k,r):
    # Coefficients include conjugacy and averaging, but not the binomial.
    if r==0:return F(1)
    n=r//2
    assert r==2*n and n>0
    if j+k==0:
        # Four independent circular terms. Distinct signed monomials for fixed axis.
        v=[F(fac(2*l)*fac(l),fac(l)**2)/(q[2]**(2*l)*q[3]**l) for l in range(n+1)]
        coeff=[F(1)]+[F()]*n
        for _ in range(4):
            coeff=[sum(coeff[l]*v[t-l] for l in range(t+1)) for t in range(n+1)]
        return coeff[n]*fac(n)**2/4**r
    if j+k==1:
        # sum |D|^{2(2-j)} |C|^{2(1-k)} over a single axis, maximum over three
        v=[F(fac((2-j)*l)*fac((1-k)*l),fac(l))/(q[2]**((2-j)*l)*q[3]**((1-k)*l)) for l in range(n+1)]
        coeff=[F(1)]+[F()]*n
        for _ in range(4):
            coeff=[sum(coeff[l]*v[t-l] for l in range(t+1)) for t in range(n+1)]
        return 3*coeff[n]*fac(n)*(F(2 if j else 1,96))**n
    # A maximum of 12 independent |C| or 6 independent |D|, or a constant.
    v=F(2 if not k else 1,48*2**(j+k))**n
    if j+k==3:return v
    size,prec=(12,q[3]) if j==2 else (6,q[2])
    return v*sum((-1)**(i-1)*comb(size,i)*fac(n)/(prec*i)**n for i in range(1,size+1))

@lru_cache(None)
def late_moment(i,j,r):
    if r==0:return F(1)
    n=r//2
    assert r==2*n
    # Y^6 times the RMS over the three independent complex a modes.
    return prod(range(1,(6-i)*r,2))/q[0]**((6-i)*n)*(
        F(1,6**n) if j else F(fac(n+2),2)/(3*q[1])**n)

@lru_cache(None)
def gnorm(side,x,y,inv):
    f=early_moment if side==0 else late_moment
    if not inv:
        if side==0 and (x,y)==(2,1):return up(early_moment(2,1,2),F(1,2))
        if side==1 and (x,y)==(6,1):return up(F(1,6),F(1,2))
        raise ValueError
    # log-convexity and monotonicity of probability norms
    n=max(2,2*ceil(1/inv/2))
    a,b=n-2,n
    z=(1/inv-a)/2
    ans=up(f(x,y,a),inv*(1-z))*up(f(x,y,b),inv*z)
    if side==0 and x+y==1:
        ans=min([ans]+[up(f(x,y,l),F(1,l)) for l in range(n,n+8,2)])
    return ans

def terms(side,p):
    out=[]
    for x,y in product(range(3 if not side else 7),range(2)):
        m=x+y
        d=(0,0,x,y) if not side else (x,y,0,0)
        choices=[]
        pure=(x,y)==((2,1) if side==0 else (6,1))
        for r in sorted(set([F(i,2) for i in range(4,29)]+[m*p]+list(frac))):
            if r<m*p or r>14 or (r==m*p and not pure):continue
            inv=1/p-F(m)/r if m else 1/p
            if (0<inv<F(1,36)) or inv.denominator>1500:continue
            if not m and not r:continue
            a=gnorm(side,x,y,inv)
            v=shell_cost(*d,r)
            choices.append((a*v,r))
        val,r=min(choices)
        out.append([x,y,str(r),comb(2 if not side else 6,x)*val])
    return out
def main():
    assert __debug__
    data=[]
    for k in range(6,13):
        p=F(k,3)
        j=p/(p-1)
        a,b=terms(0,p),terms(1,j)
        x,y=[sum(v[-1] for v in t) for t in (a,b)]
        data.append(dict(p=str(p),q=str(j),early=s.out(x),late=s.out(y),cost=s.out(x*y*area()*UNIT),
             terms=[[[u,v,r,s.out(z)] for u,v,r,z in row] for row in (a,b)]))
    return dict(scope='one signed channel, physical stationary marginals at arbitrary lag',
                costs=data,best=min(data,key=lambda row:F(row['cost'])))
if __name__=='__main__':
    print(json.dumps(main(),indent=1))
