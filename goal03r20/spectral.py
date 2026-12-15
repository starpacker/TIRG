"""Passive four-step B. Price floor for a split spectral interpolation."""
from pathlib import Path
import sys
from math import prod,comb,factorial,lcm,isqrt
from itertools import product,combinations,combinations_with_replacement
from fractions import Fraction as F
from collections import Counter
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'goal03r18'))
import wick as wk

alpha=F(".94")
h=F(".001")
shift=F("1.67")
q=[k+1+shift for k in wk.orbit]
r=[1-alpha*h*x-h*h*x*x/2 for x in q]
s=[prod(r)/x for x in r]
w=list(map(F,("-.115","-.195","-.92")))
harm=sum(x*(a**4-b**4) for x,a,b in zip(w,r,s))/(4*h)
idx=[(i,(i+1)%3,(i+2)%3) for i in range(3)]
c=[alpha*(w[i]*r[i]**3-w[j]*s[j]**3*r[l]-w[l]*s[l]**3*r[j]) for i,j,l in idx]
accuracy=[k+3 for k in wk.k]
V=sum(F(1,x) for x in accuracy)
D=lcm(*accuracy)
inv=[D//x for x in accuracy]


def det_upper():
    # Half log ratio of Gaussian precision determinants.
    s=F()
    for k,n in Counter(wk.k).items():
        t=F(1,2*k+5)
        s+=n*(sum(t**(2*j+1)/(2*j+1) for j in range(16)) + t**33/(33*(1-t*t)))
    return s


def lower_pair(raw):
    out=Counter()
    for t,v in raw.items():
        for i,j in combinations(range(len(t)),2):
            if t[i]+t[j]==122:
                out[t[:i]+t[i+1:j]+t[j+1:]]+=v*inv[t[i]]
    return out


Zmax=F("1.313")


def tangent():
    # Common denominator g is chosen to encode A and A+harm*T exactly.
    g=lcm(harm.denominator,*[v.denominator for v in c])
    assert (harm*g).denominator==1 and all((x*g).denominator==1 for x in c)
    terms=[int(g*x) for x in c]
    m=wk.momentum
    shell=wk.k
    layers=[[i for i,x in enumerate(shell) if x==k] for k in wk.orbit]
    triples=[p for p in product(*layers) if sum(m[i] for i in p)==0]
    assert len(triples)==24
    high=Counter()
    inputs={x:[] for layer in layers for x in layer}
    for i,j,k in combinations_with_replacement(range(len(m)),3):
        x=wk.ids.get(m[i]+m[j]+m[k])
        if x in inputs:
            inputs[x].append(((i,j,k),1 if i==k else 3 if i==j or j==k else 6))
    for a in triples:
        for i,j,k in idx:
            for t,n in inputs[a[i]]:
                high[tuple(sorted(t+(a[j],a[k])))]-=100*n*terms[i]
    den=24*600*g
    low=lower_pair(high)
    one=lower_pair(low)
    out=Counter({t:p*2*D*D for t,p in high.items()})
    out.update({t:p*2*D for t,p in low.items()})
    out.update(one)
    T=Counter({tuple(sorted(t)):1 for t in triples})
    for t in T:
        out[t]+=6*167*sum(terms)*2*D*D
    return T,out,2*D*D*den


def derivatives(P):
    # Direction Q^-1 times the Fourier coefficients of evaluation at zero.
    # All derivatives have integer numerators, with an extra D per order.
    a=[P]
    for _ in range(4):
        s=Counter()
        for t,v in a[-1].items():
            for j,k in enumerate(t):
                s[t[:j]+t[j+1:]]+=v*inv[k]
        a.append(s)
    return a


def inner(x,y):
    if len(y)<len(x):
        return inner(y,x)
    totals=Counter()
    for t,value in x.items():
        other=y.get(t,0)
        if other:
            mult=1 if len(set(t))==len(t) else prod(factorial(n) for n in Counter(t).values())
            totals[len(t)]+=mult*value*other*prod(inv[k] for k in t)
    return sum((F(v,D**n) for n,v in totals.items()),F())


def moments(a,b):
    def term(n):
        return sum(comb(n,i)*inner(a[i],b[n-i]) for i in range(n+1))/D**n
    x=term(0)
    y=term(2)
    return x,V*x+y,3*V*V*x+6*V*y+term(4)


def lower(name,row,den):
    x,y,z=row
    k=y/x-z/(24*x)-det_upper()
    # Odd Taylor order gives a global lower for exp.
    e=sum(k**i/factorial(i) for i in range(10))
    p=x*e/(den**2*Zmax)
    m=F(isqrt(int(p*10**30)),10**15)
    print(name,"Gaussian square, S, U, exponent, norm lower",*(float(t) for t in (x/den**2,y/x,z/x,k,m)))
    return m


def check():
    print("harm, tangent coefficients",float(harm),*[float(x) for x in c])
    T,A,den=tangent()
    t,a=derivatives(T),derivatives(A)
    tt=moments(t,t)
    aa=moments(a,a)
    at=moments(a,t)
    assert tt[0]/24**2==1/(24*prod(F(3+k) for k in wk.orbit))
    scale=harm*den/24
    raw=[x+2*scale*y+scale**2*z for x,y,z in zip(aa,at,tt)]
    term=lower("T",tt,24)
    other=lower("nonlinear",aa,den)
    combined=lower("joint",raw,den)
    floor=abs(harm)*term+other
    print("split price floor",float(floor),"joint floor",float(combined))
    assert floor>F(".0034178") and combined>F(".0024943")


def diagnostic():
    # Existing exploratory static values. No extra random input.
    import numpy as np
    y=np.load(root/'goal03r18/static.npz')['raw']
    t=y[:,13]
    z=(y[:,1:4]+t[:,None]*np.array(q,float))@np.array(c,float)
    rms=lambda u:np.sqrt(y[:,0]@(u*u)/y[:,0].sum())
    print("pilot harmonic, nonlinear, joint",*[rms(u) for u in (float(harm)*t,z,float(harm)*t+z)])


if __name__=="__main__":
    check()
    if "--diagnostic" in sys.argv:
        diagnostic()
