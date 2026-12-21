"""One-dimensional conditional Gaussian certificate. No simulation or numerical quadrature."""
from fractions import Fraction as F
from functools import cache
from collections import Counter
from pathlib import Path
from math import isqrt,comb,factorial,ceil
import json
here=Path(__file__).resolve().parent
def read(key):return json.loads((here.parent/key).with_suffix('.json').read_text())
C=read('tilted_hs/coeff')
S=read('stein/signed')['bounds']
M=read('stein/noise')['bounds']
assert __debug__
Q=10**22
D=10**65
W=10**12
s=C['scale']
n=64
T=16
rr=539*Q//1000
assert F('.539')**2<1-F(read('stein/form')['covariance_loss_upper'])
def div(a,b):return -((-a)//b)
def rt(a,b=1):return isqrt((a-1)//b)+1 if a>0 else 0
def root(x,p):
    assert x>=0
    unit=10**18
    a,b=0,unit
    y=ceil(unit**p*x)
    while b**p<y:b*=2
    while a<b-1:
        i=(a+b)//2
        if i**p>=y:b=i
        else:a=i
    return F(b,unit)

def bounds(j,arr):
    # n^2 times the range of a+bt+ct^2 on j/n <= t <= (j+1)/n.
    a,b,c=arr
    q=a*n*n+j*(b*n+c*j)
    r=q+b*n+c*(2*j+1)
    l,h=min(q,r),max(q,r)
    if c and (2*j*c+b*n)*(2*(j+1)*c+b*n)<0:
        d=(4*a*c-b*b)*n*n
        if c>0:l=min(l,d//(4*c))
        else:h=max(h,div(d,4*c))
    return l,h

def hermite(row):
    u={0:1}
    moments=[1]
    for _ in range(14):
        v=Counter()
        for i,x in u.items():
            for j in (0,2,3,4):
                z=x*row[j]
                for l,a in factors(i,j):
                    v[i+j-2*l]+=z*a
        u=v
        moments.append(v[0])
    return moments
@cache
def factors(i,j):
    return [(l,comb(i,l)*comb(j,l)*factorial(l)) for l in range(min(i,j)+1)]

def conditional(j,chains=False):
    al=[]
    A=[]
    B=[]
    diag=0
    for p,mult in zip(C['pivots'],C['sizes'],strict=True):
        a,b=bounds(j,p)
        k=s*n*n
        l=isqrt((k+a)*Q**2//k)
        u=rt((k+b)*Q**2,k)
        assert l>0
        al.append(l)
        A.append(Q-div(Q**2,l))
        B.append(Q-Q**2//u)
        diag+=mult*max((u-Q)**2,(Q-l)**2)
    a=min(al)
    lam=max(div(Q**4,a*(a+rr)**2),div(Q**3,4*a*a))
    assert lam<=Q
    # No nonzero first chaos can carry zero momentum.
    total=div(diag,Q)+div(lam*bounds(j,C['mean'])[1],n*n*s*s)
    assert total>0
    var=op=0
    for mult,poly,d in C['actions']:
        l,u=bounds(j,poly)
        l=l*lam+n*n*s*sum(c*t for c,t in zip(A,d,strict=True))
        u=u*lam+n*n*s*sum(c*t for c,t in zip(B,d,strict=True))
        var+=mult*max(l*l,u*u)
        op=max(op,abs(l),abs(u))
    a2=rt(var,2*(n*n*s*s)**2)
    a3=rt(lam**2*bounds(j,C['cubics'])[1],6*n*n*s**4)
    a4=rt(lam**2*C['fourths'],24*s**4)
    if chains:
        return chain_costs()([total,0,a2,a3,a4],div(op,2*n*n*s*s))
    return hermite([total,0,a2,a3,a4])

@cache
def chain_costs():
    from importlib.util import spec_from_file_location,module_from_spec
    spec=spec_from_file_location('hs_chain',here/'chain.py')
    obj=module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj.costs

def expneg(x,y):
    # D times exp(-x/y) from above.
    k=32
    u=div(D*(y<<k),(y<<k)+x)
    for _ in range(k):u=div(u*u,D)
    return u
def prob(j):
    # phi at center times interval length and a curvature allowance.
    k=(2*j+1)**2
    e=expneg(k,8*n*n)
    a=96*n**4
    assert a>k
    return div(e*398942281*a,10**9*n*(a-k))
def z2(j):
    # lower end in units W for (.824+t/sqrt(2.974))^2
    t=rt(W**2*1000,2974)
    l=824*W*n//1000+min(j*t,j*(t-1))
    h=824*W*n//1000+max((j+1)*t,(j+1)*(t-1))
    return max(l,-h,0)**2//(W*n*n)
@cache
def cells(chains=False):
    data=[]
    for j in range(-T*n,T*n):
        z=z2(j)
        row=conditional(j,chains)
        data.append((z,prob(j),row))
    return data

def even(p):
    if p not in range(4,15,2):raise ValueError('p must be 4,6,...,14')
def rat(x):return x if isinstance(x,F) else F(str(x))
@cache
def parts(p,delta,chains=False):
    k=p//2
    items=[]
    for z,probability,r in cells(chains):
        x=r[k]
        # Variance: Wick graphs with at least one edge between the two k-blocks.
        y=r[2*k]-x*x
        assert y>=0
        extra=min(x,ceil(delta*x)+rt(y*delta.numerator,delta.denominator))
        good=div(probability*(x-extra),Q**k)
        bad=div(probability*extra,Q**k)
        items.append((z,good,bad))
    return items
def _bound(p,c,L,delta,independent,chains):
    even(p)
    c,L,delta=map(rat,(c,L,delta))
    assert c>=0 and L>=0 and 0<=delta<=1
    cv,lv=int(c*W),int(L*W)
    k=p//2-1
    full=F(S[str(p)]['HS'])
    tail=F(expneg(T*T,2),D)
    old2=F(S[str(2*p)]['HS'])**p
    lost=old2*F(rt(tail.numerator*D**2,tail.denominator),D)
    tot=0
    v=W**k
    for z,g,b in parts(p,delta if independent else F(),chains):
        m=W+cv*min(z,lv)//W
        tot+=b+div(g*v,m**k)
    a=root(F(tot,D)+lost,p)+F(M[str(p)]['error'])
    if not independent and delta:
        inc=old2*F(rt(delta.numerator*D**2,delta.denominator),D)
        a=root(a**p+inc,p)
    return min(full,a)

def bound(p,c,L,delta=0,independent=True):
    return _bound(p,c,L,delta,independent,False)

def bound2(p,c,L,delta=0,independent=True):
    return _bound(p,c,L,delta,independent,True)

def table2(c,L,delta=0,independent=True):
    return {p:bound2(p,c,L,delta,independent) for p in range(4,15,2)}

def table(c,L,delta=0,independent=True):
    return {p:bound(p,c,L,delta,independent) for p in range(4,15,2)}

def report():
    def fmt(x):
        u=ceil(x*10**16)
        return f'{u//10**16}.{u%10**16:016d}'
    def cases(fn):
        rows={}
        for c,L,d in [('0','0','0'),('.05','3','0'),('.12','8','0'),('.12','8','.01'),('.18','12','0')]:
            rows[c+'_'+L+'_'+d]={p:fmt(x) for p,x in fn(c,L,d).items()}
        return rows
    return dict(step=f'1/{n}',cutoff=T,entries=len(cells()),cases=cases(table),chains=cases(table2))

if __name__=='__main__':print(json.dumps(report(),indent=1))
