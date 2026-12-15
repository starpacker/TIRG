"""Static constants in the reverse zero-mode projection."""
from pathlib import Path
import numpy as np
from mpmath import iv
import hashlib
from fractions import Fraction as Q
from math import prod
iv.dps=36
R=iv.mpf
root=Path(__file__).resolve().parent

def static():
    for row in (root/'freeze.sha256').read_text('ascii').splitlines():
        sha,f=row.split()
        assert hashlib.sha256((root/f).read_bytes()).hexdigest()==sha
    t0=R('5.5')
    # Outside truncation, use u=max(1,t/5.5, a/.85).
    v=R('.85')+R('.001')*(82*t0+R('.433')*t0**3)
    assert v<R('1.38')
    v=R('1.38')
    u=R('2.6')*v
    G=t0+t0**3/6
    d=t0*u*v/4+v*u*u/6+R('.0005')*(82*(t0+v)+R('.433')*(t0+u)**3)*(1+(t0+u)**2/2)
    assert G<34 and d<42 and 34+R('2.45')*t0+R('2.005')*d<140
    # If u>1, both coordinates must be checked in the union via the max.
    tail=iv.exp(R('.3')*t0**2-t0**4/24)+R('1.72')*iv.exp(-R('.3')*R('.85')**2/R('.002'))*R('.4')**(-R(123)/2)
    over=R('1.72')*iv.exp(-32)/(8*iv.sqrt(2*iv.pi))
    # Below truncation the integrands with v=X,Y states satisfy:
    # coefficient of t^6 <= sqrt(45)/36; of t^3 <= 45^.25 /6.
    assert R('.187')**2*36**2>45 and R('.433')**4*6**4>45
    caps=[R(0)]*3
    for j in range(1101):
        t=R(j+1)/200
        s=R(j)/200
        lw=R('.3')*t*t-s**4/24
        var=R('.0005')*(R('.187')*t**6-R('.2')*s**4+R('.36')*t*t)
        D=R('.851')+R('.001')*(82*t+R('.433')*t**3)
        U=R('2.6')*D
        Y=t+U
        G=t+t**3/6
        V=t*D*U/4+D*U*U/6+R('.0005')*(82*(t+D)+R('.433')*Y**3)*(1+Y*Y/2)
        b=R('2.45')*t+R('1.002')*t**3/6+R('2.005')*V
        weight=iv.exp(lw+var/2+8*iv.sqrt(var))
        x=[iv.exp(lw+var)*b*b,weight*G*G,weight*V*V]
        caps=[max(y,z) for y,z in zip(caps,x)]
    print('static integrand caps',*[x.b for x in caps])
    assert all(y<x for y,x in zip(caps,[700,350,350]))
    # Conditional Jensen before Cauchy on the retained event in the first
    # target. Tail squared expectation gains at most 1001 by Young.
    premium=140**2*(1001*tail+over)/R('.54')
    print('added premium for discarded points',premium.b)
    with np.load(root/'static.npz') as data:
        lo=data['lo']
        assert lo.shape==(512,3,2) and lo.dtype==np.int64
        terms=[]
        for j,x in enumerate(lo.transpose(1,2,0)):
            l,h=[sum(map(int,v)) for v in x]
            assert l<9*2**48<h
            value=R(9*2**48-l)/(h-l)
            out=iv.sqrt(value*(R('1.001') if j==0 else 1)+premium)
            terms.append(out)
            print('test, numerator endpoints, upper RMS',j,l,h,out.b)
        assert all(y<x for y,x in zip(terms,map(R,['.262','.145','.051'])))
    return terms

def field():
    K=[9*(i*i+j*j+k*k) for i in range(-3,4) for j in range(-3,4)
       for k in range(-3,4) if i*i+j*j+k*k<=9]
    lo=sum(Q(q,50)/(q+1+Q('3.36944')/2) for q in K)
    var=Q(2,2500)*sum(Q(q*q,(q+1)**2) for q in K)
    fourth=Q(prod(range(123,130,2)),50**4)
    print('zero mean lower, sd upper, fourth bound',float(lo),float(var)**.5,float(fourth))
    assert lo>Q('2.2808') and var<Q('.3044')**2 and fourth<41
    # For the fixed cap at least 2.24, use the normalized static tail.
    # This is the unconstrained cost of suppressing crossings.
    assert iv.sqrt(1+R('.306')**2)*(41*R('1e-14'))**R('.25')<R('.001')

if __name__=='__main__':
    static()
    field()
