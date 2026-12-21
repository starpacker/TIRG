"""Combine independent energy, Sobolev, and Markov bounds in the original units."""
from pathlib import Path
import json
from math import isqrt,ceil
from fractions import Fraction as F
assert __debug__
here=Path(__file__).resolve().parent
def read(key):return json.loads((here.parent/(key+'.json')).read_bytes())
def root(x):
    assert x>=0
    return F(isqrt(10**48*x.numerator//x.denominator)+1,10**24)
def out(x,upper=True):
    v=ceil(x*10**20) if upper else x*10**20//1
    f=str(abs(v)).zfill(21)
    return ('-' if v<0 else '')+f[:-20]+'.'+f[-20:]
def rate_bounds(band):
    a=read('density_multiply/checked')['base' if band==133 else 'if144']
    assert F(a['R'])==band and F(a['C'])==F('1.02')
    sig,E,M=(F(a[k]) for k in ('sigma','energy','weighted'))
    Z=1+sig**2
    return sig,E,Z,M
def mark(units,band):
    sig,E,Z,M=rate_bounds(band)
    rates=[9,45,18]
    dim=[6,24,12]
    xi=[4*k/(k+F('2.974'))**2 for k in rates]
    A,T,U=units
    b2=sum(a*a/n for a,n in zip(A,dim))
    bx=sum(a*a/(n*x) for a,n,x in zip(A,dim,xi))
    t=sum(a*a/n for a,n in zip(T,dim))
    tau=F(read('local_residual/paired')['norm_upper'])
    return dict(nabla=min(root(E*b2),root(M*bx)),T=root(t)*root(root(Z))*tau,U=sum(U)*root(Z))
def price(band):
    sig,E,Z,M=rate_bounds(band)
    a=read('density_propagate/checked')
    costs=mark([[F(z)*10**6 for z in row]for row in a['units']],band)
    costs['static']=F(a['m'])*10**6*sig
    half=sum(costs.values())
    lo=F(a['C'][0])*10**6-half
    hi=F(a['C'][1])*10**6+half
    q=read('density_three/checked')
    error=min(root(E)*F(q['sobolev']),sig*F(q['rms']))
    lower=F(q['center'][0])-error
    upper=F(q['center'][1])+error
    u=read('signed_caps/checked')
    old=10**6*F(read('free_mean/account')['six_zero_dynamic_upper'])
    rows={}
    for key,r in {'359':u['ordinary'],**u['additional']}.items():
        paid=F(r['partial_lower'])*10**6+old+lo
        assert paid>0 and lo<0
        rows[key]=dict(before=out(paid,False),after=out(paid+lower,False))
    return dict(sigma=out(sig),energy=out(E),Z=out(Z),weighted=out(M),
        j6=[out(lo,False),out(hi)],costs={k:out(x)for k,x in costs.items()},
        interval=[out(lower,False),out(upper)],rows=rows)
def result():
    r=read('density_high/checked')
    x=read('density_high/exact')
    n=read('density_high/census')
    assert (n['states'],n['cutoff'])==(7959,144)
    assert n['states']==r['source']['n'] and r['source']['R']==144 and F(r['source']['C'])==F('1.02')
    assert x['matrix_sha256']==r['gram']['matrix_sha256']
    assert x['row_max']<x['limit']==2**58 and r['factor']['lower_numerator']>0
    prices={str(k):price(k)for k in [133,144]}
    return dict(unit='1e-6 of E[O_Sigma]/h^2',bands=prices,nonconstant_terms=132,
           full_sign=None,stationary_A_KL_lower='0',reopen=False,gate_D=False,confirmation=False)
if __name__=='__main__':print(json.dumps(result(),indent=1))
