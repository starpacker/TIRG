"""Polarized weighted score, using the same input certificate and the ten fixed directions."""
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
from itertools import product
from math import factorial as fac,comb,isqrt,ceil
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_multiply'))
import price as h
assert __debug__ and h.here==here.parent/'density_multiply'
def read(k):return json.loads((here.parent/(k+'.json')).read_bytes())
def sqrt(x):
    assert x>=0
    return F(isqrt(x.numerator*10**56//x.denominator)+1,10**28) if x else F()
def up(x):
    z=ceil(x*10**18)
    return str(z//10**18)+'.'+str(z%10**18).zfill(18)
def energy():
    m=F('2.974')
    Q={i:9*sum(x*x for x in i)+m for i in product(range(-3,4),repeat=3) if sum(x*x for x in i)<=9}
    R={i:4*(q-m)/q**2 for i,q in Q.items()}
    N=Counter();U2=Counter();w=F()
    def vel(i,j,k):return (Q[j]*(Q[j]-Q[i])+Q[k]*(Q[k]-Q[i]))/(50*(Q[i]+Q[j]+Q[k]))
    for i,j in product(Q,repeat=2):
        k=tuple(-a-b for a,b in zip(i,j))
        if k not in Q:continue
        y=vel(i,j,k)
        x=R[i]*y*y/(Q[j]*Q[k])
        N[k]+=4*x
        U2[i]+=2*x
        r=Q[i]*R[i]*y+Q[j]*R[j]*vel(j,k,i)+Q[k]*R[k]*vel(k,i,j)
        w+=F(2,3)*r*r/(Q[i]*Q[j]*Q[k])
    u0=sum(U2.values())
    assert u0==F(read('density_current/verified')['weighted_U'])
    return {0:u0,2:sqrt(2*sum(x*x for x in N.values())),3:sqrt(w),4:sqrt(6*sum(x*x for x in U2.values()))}
def prod(x,y):
    b=Counter()
    for i,a in x.items():
        for j,c in y.items():
            for l in range(1+min(i,j)):
                k=i+j-2*l
                b[k]+=a*c*comb(i,l)*comb(j,l)*fac(l)*sqrt(F(fac(k),fac(i)*fac(j)))
    return b
def trial():
    u={}
    for k in range(1,5):
        f={idx:x for idx,x in h.u.items() if idx[-1]==k}
        u[k]=sqrt(h.r.prod(f,f))
    S=energy()
    b=prod(S,{**u,0:F(1)})
    for i,z in u.items():
        if i>1:b[i]+=i*F(4*81)/F('83.974')*z
    std=sqrt(sum(z*z for i,z in b.items()if i))
    a=b[0]
    return a,std
def solve(mixed=None,lower=F()):
    W=read('density_current/gram')
    w=F(W['w'])
    B=F(read('density_current/form')['B_upper'])
    change=B/2-h.b
    R=F(144);C=F('1.02')
    s=h.limits(R,C)
    detail={}
    if mixed is None:
        A,std=trial()
        mixed=A+std*s
        detail=dict(mean=up(A),std=up(std))
    def one(alpha):
        M=h.residual_bound(alpha,change,R,C,s)
        return 2*M/w+2*alpha*mixed-alpha*alpha*lower,alpha
    value,alpha=min(one(F(i,200))for i in range(201))
    raw=read('density_multiplier_t/checked')
    units=list(map(F,raw['units'][0]))
    dual=sum(a*a/(n*h.xi[k])for a,n,k in zip(units,[6,24,12],[9,45,18]))
    new=sqrt(dual*value)
    ball=F(raw['result']['T_ball'])
    center=F(raw['result']['T_center'])
    return dict(**detail,alpha=str(alpha),joint_weighted=up(value),dual=up(dual),
                joint_charge=up(new),history=up(new+ball+center))
if __name__=='__main__':print(json.dumps(solve(),indent=1))
