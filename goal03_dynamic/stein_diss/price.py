"""Uniform synchronous moment transfer with an explicit Gaussian tail."""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from math import factorial,comb,ceil,isqrt
import json
here=Path(__file__).resolve().parent
R=F('.00141911')
assert F(json.loads((here.parent/'stein/form.json').read_bytes())['mean_error_upper'])<R
v=F(81)/F('83.974')
def out(x):
    y=ceil(x*10**16)
    return str(y//10**16)+'.'+str(y%10**16).zfill(16)
def root(x,p=2):
    if x==0:return F()
    x=F(x)
    unit=10**24
    y=ceil(x*unit**p)
    if p==2:return F(1+isqrt(y-1),unit)
    a=max(1,ceil(float(x)**(1/p)*unit))
    while a**p<y:a+=max(1,a//10**14)
    return F(a,unit)
@lru_cache(None)
def expm(x):
    y=F(1)
    for i in range(320,0,-1):y=1+x*y/i
    return F(ceil(10**140/y),10**140)
@lru_cache(None)
def exc(p,H):
    u=H**2/(2*v)
    # ∫ (G-u)^p_+ for G ~ Gamma(61,1)
    a=F(factorial(p+60),factorial(60))
    y=a
    for j in range(1,61):
        a*=u*(61-j)/(j*(p+61-j))
        y+=a
    return (v/H)**2*root(expm(u)*y,p//2)
def maximum(p,B,C):
    # max x^(p-2) * (C+R*x-B*x^2), B>0
    x=((p-1)*R+root(((p-1)*R)**2+4*p*(p-2)*B*C))/(2*p*B)
    return x**(p-2)*(2*C+R*x)/p
def one(p,HS,op=None):
    HS=F(HS)
    op=HS if op is None else F(op)
    C=HS**2+(p-2)*op**2
    best={}
    def record(k,w,*args):
        if w<best.get(k,[10**100])[0]:best[k]=(w,*args)
    for h in range(48,87):
        H=F(h,4)
        for i in [1,2,3,4,5,6,7,8]:
            beta=F(i,20)
            c=1-F('.03058')*H-F('.0486')/(1-beta)
            a=F('.02')*H
            cost=C+F('.1944')*exc(p,H)/beta
            eta=1+(81*c-root((81*c)**2+324*a*a))/2
            if eta<=0:continue
            rad=(R+root(R**2+4*eta*cost))/(2*eta)
            record('root',rad,H,beta,eta,F())
            for m in range(1,20):
                e=F(m,20)
                lam=c+(1-e)/81-a*a/(1-e)
                if lam<=0:continue
                for eps in (F(0),F('.1'),F(1)):
                    L=e-lam*eps
                    if L<=0:continue
                    # float trial only, exact reprice selected slopes
                    t=float(L);r=float(R);z=float(cost)
                    x=((p-1)*r+(((p-1)*r)**2+4*p*(p-2)*t*z)**.5)/(2*p*t)
                    val=x**(p-2)*(2*z+r*x)/p/float(lam)
                    record(str(eps),val,H,beta,e,lam)
    data={}
    for k,(q,H,beta,e,lam) in best.items():
        if k!='root':
            cost=C+F('.1944')*exc(p,H)/beta
            q=maximum(p,e-lam*F(k),cost)/lam
        data[k]=dict(upper=out(q),H=str(H),beta=str(beta),eta=str(e),lam=str(lam))
    return data
def main():
    hs=json.loads((here.parent/'stein/noise.json').read_bytes())['bounds']
    return {p:one(p,hs[str(p)]['N']) for p in range(2,15,2)}
if __name__=='__main__':print(json.dumps(main(),indent=2))
