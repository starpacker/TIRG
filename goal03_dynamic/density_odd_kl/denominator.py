"""Five-frame A statistic. Exact polynomial multiplication and conditional complex-Gaussian orthogonality."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import product
from math import factorial as fac,ceil,lcm,prod,isqrt
from functools import cache
from pathlib import Path
import hashlib,json,sys
folder=Path(__file__).resolve().parent
base=folder.parent
repo=base.parent
def read(file):return json.loads((base/file).read_bytes())
grid=10**12
pgrid=10**27
h=F(1,250)
q=[F('11.974'),F('47.974'),F('20.974')]
sigma=F(read('density_mark_center/mass_checked.json')['sigma'])
D=read('density_force_p/creator.json')
pad=F(read('density_round_three/spectra.json')['multiplier'])
# Positive sensor upper bounds in a,c,-b order. Source variance order is a,b,c.
sensor=[747662000,223659000,438392000]
def up(x):return F(ceil(x*pgrid),pgrid)
def show(x):return str(ceil(x*pgrid)//pgrid)+'.'+str(ceil(x*pgrid)%pgrid).zfill(27)
def root(x,n):
    if not x:return F()
    w=x*pgrid**n
    if n==2:
        a=isqrt(ceil(w))
        return F(a+int(a*a<w),pgrid)
    lo,hi=0,pgrid
    while hi**n<w:hi*=2
    while lo+1<hi:
        mid=(lo+hi)//2
        if mid**n>=w:hi=mid
        else:lo=mid
    return F(hi,pgrid)
def coef():
    # Ascending times are never translated in this calculation.
    W=Counter()
    for u,v,c in [(1,1,6),(1,2,-8),(1,3,2),(2,2,1)]:
        for s,t in ((u,v),(v,u)):
            for j in range(s,5-t):
                x,y,z=j-s,j,j+t
                for i,p in ((x,1),(y,4),(z,1)):
                    for a,b,e in [(y,z,1),(x,y,1),(z,x,1),(x,z,-1),(z,y,-1),(y,x,-1)]:
                        w=F(c*p*e,12*s*t*(5-s-t))
                        W[(a,y,*sorted((i,b)))]+=w
    return {k:v for k,v in W.items()if v}
def exposure():
    r=[];var=[]
    for i,m in enumerate(q):
        x=m*h
        a=sum((-x)**j/fac(j)for j in range(19))
        b=a-x**19/fac(19)
        g=ceil(grid*a)
        assert 0<g<grid and F(g,grid)-b<2/F(grid)
        r.append(g)
        var.append((ceil(grid/m),ceil(grid*(1-b*b)/m),sensor[i]))
    return r,var
def expand(W,var,r):
    # Per mode indices: 0 initial, 1..4 OU increments, 5..9 sensor, 10..13 residuals.
    def options(i,t):
        val={0:r[i]**t*grid**(4-t),5+t:grid**4}
        for j in range(1,t+1):
            v=r[i]**(t-j)*grid**(4-t+j)
            val[j]=val[9+j]=v
        return tuple(val.items())
    data=defaultdict(Counter)
    l=lcm(*(v.denominator for v in W.values()))
    for t,v in W.items():
        w=int(v*l)
        for choices in product(*(options(i,y)for i,y in zip([0,1,2,2],t))):
            (a,u),(c,y),(b,z),(d,x)=choices
            key=(a,14+c,28+min(b,d),28+max(b,d))
            row=tuple(j for j in key if j%14>=10)
            col=tuple(j for j in key if j%14<10)
            data[row][col]+=w*u*y*z*x
    out={}
    for row,poly in data.items():
        d=4-len(row)
        B=Counter()
        count=0
        for col,v in poly.items():
            if not v:continue
            count+=1
            mode=tuple(col.count(14*i)for i in range(3))
            powers=prod(var[j//14][0 if j%14==0 else 1 if j%14<5 else 2]for j in col)
            mult=prod(fac(n)for j,n in Counter(col).items()if j%14)
            B[mode]+=v*v*powers*mult
        den=l*l*grid**(32+d)
        if count:out[row]=({a:F(v,den)for a,v in B.items()},count)
    return out
def add(a,b):return tuple(u+v for u,v in zip(a,b))
def moment(k):return prod(fac(v)for v in k)
def radial(B,real=False):
    m=sum(x*moment(k)for k,x in B.items())
    s=sum(x*y*moment(add(k,l))for k,x in B.items()for l,y in B.items())
    c=s-m*m
    if real:
        k=(1,1,2)
        c+=B.get(k,0)**2*moment(add(k,k))/2
    peak=m+sigma*root(c,2)
    return up(peak/(1+int(real))),up(m/(1+int(real)))
def gaussian_mom(B,n,r):
    # Total degree n_i in each of 3 independent gamma mode families.
    A=sum(x*moment(k)for k,x in B.items())
    def cost(l):
        return A**l*prod(F(fac(l*i),fac(i)**l)for i in n)
    return root(cost(r)+sigma*root(cost(2*r),2),2*r)
@cache
def drift(i,p):
    assert p%2==0 and 2<=p<=32
    A=D['acd'[i]]['higher']
    m=lambda k:F(A[str(k)])*pad
    return root(m(p)**p+sigma*m(2*p)**p,p)
@cache
def defect(i,p):
    # Every step retains the exact original drift. Rounding the reference rate is paid separately.
    coord=root(F(fac(p//2))+sigma*root(F(fac(p)),2),p)*root(1/q[i],2)
    return up(h*drift(i,p)+2*coord/grid)
def holder(B,row):
    n=[v-sum(x//14==i for x in row)for i,v in enumerate((1,1,2))]
    j=len(row)
    if j==4:return up(root(B[0,0,0],2)*prod(defect(i//14,8)for i in row))
    bound2=root(radial(B)[0],2)
    trial=[]
    for r in (2,3,4):
        a=gaussian_mom(B,n,r)
        for p in (4*j,6*j,8*j):
            theta=F(1,2)-F(j,p)
            w=(theta-F(1,2*r))/(F(1,2)-F(1,2*r))
            assert 0<=w<=1
            coef=root(bound2**w.numerator*a**(w.denominator-w.numerator),w.denominator)
            trial.append(coef*prod(defect(i//14,p)for i in row))
    return up(min(trial))
def run():
    W=coef()
    for (a,c,b,d),v in W.items():assert W[4-a,4-c,4-d,4-b]==-v
    r,var=exposure()
    rows=expand(W,var,r)
    no,ref=radial(rows[()][0],True)
    costs=Counter();nums=Counter();ranks=Counter()
    for key,(B,num)in rows.items():
        j=len(key)
        ranks[j]+=1;nums[j]+=num
        costs[j]+=holder(B,key)if j else root(no,2)
    rms=up(sum(costs.values()));second=up(rms**2)
    kl=2*(h*h/F(10**6))**2/second
    dec=10**34
    low=kl.numerator*dec//kl.denominator
    return dict(weights=len(W),mass=str(sum(abs(v)for v in W.values())),rate_scale=grid,
        rates=r,variance=var,words=dict(nums),groups=dict(ranks),gauss_proxy_M2=show(ref),
        actual_initial_proxy_M2=show(no),norms={str(k):show(costs[k])for k in range(5)},
        rms=show(rms),M2=show(second),KL_per_micro_squared='0.'+str(low).zfill(34))
if __name__=='__main__':
    result=json.loads(json.dumps(run()))
    dest=folder/'checked.json'
    if '--store'in sys.argv:
        with dest.open('x')as fp:json.dump(result,fp,indent=1);fp.write('\n')
    else:assert result==json.loads(dest.read_bytes())
    print(result)
