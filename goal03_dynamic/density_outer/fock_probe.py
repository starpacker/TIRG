"""Float pilot for momentum-grouped Fock transfer. No approximation used as a certificate."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'cubic_control'))
import quick as c
from math import factorial as fac,prod,comb
from functools import cache
from collections import Counter,defaultdict
import numpy as np
Q=np.array(c.q)/500.
lin=float(c.S.lin)
bias=float(c.S.bias)
@cache
def modes(p,a):
    if a==4:
        assert p==0
        return [(c.enc(tuple(map(tuple,H))),1)for tag,H,l,r in c.read('density_four/four')['rows']]
    return c.replacement(p,a)
@cache
def data(p,a):
    x=modes(p,a)
    if not x:return np.empty((0,5))
    Y=[]
    for H,mul in x:
        q=Q[list(H)]
        if a==4:mul=c.orbit(H)*24//c.mul(H)
        Y.append([sum(q),sum(q*q),mul/prod(q),H.count(c.Z),round((sum(q)-2.974*a)/9)])
    return np.array(Y)
def combs(n,a,k):
    s=n-a
    m=s+k
    if min(s,m)<0 or m==0:return 0
    return (fac(n)*fac(m))**.5*fac(a+k-1)/(fac(s)*fac(a)*fac(k))
def block(n,a,k,p,v=0):
    m=n+k-a;s=n-a
    A=data(p,a)
    B=data(p,k)
    if len(A)==0 or len(B)==0:return 0
    u1=A[:,0]
    u2=B[:,0]
    C=2.974*s+v*9
    R0=np.sqrt(A[:,2]/(C+u1))
    R1=np.sqrt(B[:,2]/(C+u2))
    t=a+k
    if t==3:
        y=((u1-44.174)*u1-2*A[:,1])/100
        x=u1/100
        l=R0[:,None]*np.stack([y,x],axis=1)
        r=R1[:,None]*np.stack([np.ones_like(u2),u2],axis=1)
        base=np.linalg.norm(np.linalg.qr(l,mode='r')@np.linalg.qr(r,mode='r').T,ord=2)
    elif t==4 and a==k:
        base=(np.linalg.norm(R0*u1)*np.linalg.norm(R1)-np.sum(R0*u1*R1))/12
    else:
        base=np.linalg.norm(R0*u1)*np.linalg.norm(R1)*abs({1:bias,2:lin,4:-1/6}[t])
    return base*combs(n,a,k)
if __name__=='__main__':
    for n in (6,9,10,12):
        for a in range(1,5):
            for k in range(5-a):
                v=max((block(n,a,k,p),p)for p in set(c.w)if k or not p)
                print(n,a,k,tuple(round(x,5)for x in v),flush=True)
