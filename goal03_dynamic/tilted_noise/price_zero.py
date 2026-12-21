"""Certified zero-column prices for 1+c min(Z_0^2,L), no sampled Gaussian data."""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt,comb,factorial as fac,ceil
from functools import cache
from importlib.util import spec_from_file_location,module_from_spec
import json
assert __debug__
root=Path(__file__).resolve().parent.parent
spec=spec_from_file_location('zero_covariance',root/'stein/form.py')
form=module_from_spec(spec)
spec.loader.exec_module(form)
old=json.loads((root/'stein_diss/single.json').read_bytes())
P=tuple(range(4,15,2))
q=form.q(0)
z=form.b
coeff=tuple(form.quad(0,k,k)/form.q(k) for k in map(form.K,form.S))
b=coeff[61]
bins=coeff[:61]+coeff[62:]
D=-form.e1/q
ell=form.ell(0,0,0)
assert form.S[61]==(0,0,0) and z==F('.824') and q==F('2.974')
assert D>0 and min(coeff)>0 and b==1/(6*q*q) and ell==z/(2*q)>0
rho=F('.9')
assert 1+D-sum(coeff)-ell**2/q/(4*b)>rho**2
V=10**36
U=10**68
H=10**20
steps=500
def updiv(a,b):return -((-a)//b)
def upper(x,p=2):
    if x==0:return F()
    k=ceil(x*V**p)
    if p==2:return F(1+isqrt(k-1),V)
    l,h=0,1<<((k.bit_length()+p-1)//p)
    while l+1<h:
        j=(l+h)//2
        if j**p>=k:h=j
        else:l=j
    return F(h,V)
def floorroot(x):return isqrt((x*V*V)//1)
t0=F(floorroot(1/q),V)
t1=t0+F(1,V)
a0,a1=ell*t0,ell*t1
assert F('.08033148')<a0<a1<F('.08033149')
def poly(x,a):return D+a*x+b*(x*x-1)
@cache
def limits(lo,hi):
    # g does not change sign in a cell. Include the quadratic's vertex if necessary.
    assert lo<=hi and lo*hi>=0
    al,ah=(a0,a1) if lo>=0 else (a1,a0)
    dmin=min(poly(lo,al),poly(hi,al))
    if lo<=-al/(2*b)<=hi:dmin=D-b-al**2/(4*b)
    dmax=max(poly(lo,ah),poly(hi,ah))
    clo=z+lo*(t0 if lo>=0 else t1)
    chi=z+hi*(t1 if hi>=0 else t0)
    z2=max(F(),clo,-chi)**2
    n=max(V-floorroot(1+dmin),1+floorroot(1+dmax)-V)
    return F((z2*V)//1,V),F(n,V),dmin,dmax
def pointwise(lo,hi):
    """Return z2_lower,n_upper on signed standard-normal interval [lo,hi]."""
    return limits(F(lo),F(hi))[:2]
def reciprocal_exp(x):
    return F(1)/sum(x**i/fac(i) for i in range(13))

# Machin formula, alternating lower on atan(1/5), upper on atan(1/239).
def atan(n,k):return sum(F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(k))
pi_lo=16*atan(5,14)-4*atan(239,5)
top=F('.398942280402')
assert top**2*2*pi_lo>1
@cache
def density():
    d=ceil(V*top)
    s=ceil(V*reciprocal_exp(F(1,2*steps**2)))
    t=ceil(V*reciprocal_exp(F(1,steps**2)))
    rows=[F(d,V)]
    for _ in range(10*steps):
        d=updiv(d*s,V)
        s=updiv(s*t,V)
        rows.append(F(d,V))
    return tuple(rows)
@cache
def cells():
    """(g_lo,g_hi,z2_lo,prob_hi,n_hi), including true positive linear coefficient."""
    return tuple((lo,hi,z2,density()[min(abs(i),abs(i+1))]/steps,n)
                 for i in range(-10*steps,10*steps)
                 for lo,hi in [(F(i,steps),F(i+1,steps))]
                 for z2,n in [pointwise(lo,hi)])
@cache
def tail(p):
    """Integral over both tails of the unweighted main's p-th power, no root."""
    assert p%2==0 and p>=0
    d=density()[-1]
    value=d/10
    for j in range(2,p+1,2):value=d*10**(j-1)+(j-1)*value
    return 2*value*(b+a1/10+abs(D-b)/100)**(p//2)
@cache
def chi():
    # Nonnegative centered chi-square cumulants. Round moments after every step.
    A=10**105
    cumul={j:2**(j-1)*fac(j-1)*sum(x**j for x in bins) for j in range(2,29)}
    moments=[F(1),F()]
    for i in range(2,29):
        val=sum(comb(i-1,j-1)*cumul[j]*moments[i-j] for j in range(2,i+1))
        moments.append(F(ceil(A*val),A))
    return tuple(moments)

@cache
def bad(p,prob):
    """Unrooted p-moment of |sqrt(1+M00)-1| on a nonzero-dependent bad set."""
    assert p in P and 0<=prob<=1
    if not prob:return F()
    val=upper(F(prob)*raw(p),p)+upper(upper(F(prob)*chi()[2*p]),p)/(2*rho)
    return val**p

@cache
def integrands():
    # Each positive summand scaled by U and rounded up.
    B=sum(bins)
    rows=[]
    A=10**90
    weights=tuple(ceil(x*A) for x in chi())
    for lo,hi,z2,u,n in cells():
        _,_,dmin,dmax=limits(lo,hi)
        d=ceil(V*max(abs(dmin),abs(dmax)))
        den=V+floorroot(1+dmin-B)
        assert den>=V*19//10
        k=ceil(V*n)
        vals=[]
        vals2=[]
        # d^j / V^j and E chi^j; avoid tiny absolute moment truncation.
        d_pow=[d**j for j in range(15)]
        for p in P:
            main=updiv(U*u.numerator*k**p,u.denominator*V**p)
            moment=sum(comb(p,j)*d_pow[p-j]*weights[j]*V**j for j in range(p+1))
            joint=updiv(U*u.numerator*moment,u.denominator*A*den**p)
            vals.append(main)
            vals2.append(joint)
        rows.append((int(z2*V),tuple(vals),tuple(vals2)))
    zmin=(10*t0-z)**2
    main=tuple(ceil(U*tail(p)) for p in P)
    whole=tuple(ceil(U*(upper(tail(p),p)+upper(tail(0)*chi()[p],p)/(2*rho))**p)
                for p in P)
    rows.append((int(zmin*V),main,whole))
    return tuple(rows)

@cache
def raw(p):
    ix=P.index(p)
    return F(sum(a[ix] for _,a,_ in integrands()),U)

@cache
def prices(c,L=25):
    """Fraction inputs. L=None for no cap. All fields are rooted norm bounds."""
    c=F(c)
    assert c>=0
    if L is not None:
        L=F(L)
        assert L>=0
        cut=(V*L)//1
    num,den=c.numerator,c.denominator*V
    main=[0]*len(P)
    joint=[0]*len(P)
    for z2,a,bj in integrands():
        inv=updiv(H*den,den+num*(z2 if L is None else min(z2,cut)))
        power=1
        for j in range(len(P)):
            power*=inv
            main[j]+=a[j]*power
            joint[j]+=bj[j]*power
    ans={}
    for j,p in enumerate(P):
        m=upper(F(main[j],U*H**(j+1)),p)
        jm=upper(F(joint[j],U*H**(j+1)),p)
        off=F(old[str(p)]['column_offdiag'])
        diag=F(old[str(p)]['diagonal_remainder'])
        assert diag>=upper(chi()[p],p)/(2*rho)
        err=off**2/(rho*(rho+F('.539'))**2)
        ans[p]=dict(main=m,raw_main=upper(raw(p),p),diagonal_remainder=diag,
                    column_offdiag=off,zero=upper((m+diag)**2+err),
                    joint_main=jm,joint_zero=upper(jm**2+err))
    return ans

def run():
    assert 1<=sum(row[3] for row in cells())+tail(0)<F('1.001')
    assert all(upper(raw(p),p)<F(old[str(p)]['main']) for p in P)
    result={}
    for c,L in [('0.05',4),('0.10',25),('0.15',25),('0.20',25),('0.25',25),('0.30',25),('0.30',None)]:
        data=prices(F(c),L)
        result[c+'_'+str(L)]={p:{k:form.out(v) for k,v in rec.items()} for p,rec in data.items()}
    return result

if __name__=='__main__':print(json.dumps(run(),indent=2))
