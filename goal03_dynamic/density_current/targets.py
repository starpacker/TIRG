"""Affine data for the weighted, translated stationary score."""
from pathlib import Path
import sys
from fractions import Fraction as F
from functools import cache
import json
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent/'density_sos'))
import model as m
assert __debug__
mass=F('2.974')
lam=F('1.36522958')
e=F(1,50)
def delta(w,k):return 4*w*k/(k+mass)**2
@cache
def u(k,a,b):
    return ((a-k)*(a+mass)+(b-k)*(b+mass))/(3*mass+a+b+k)
def terms(w,L,arm,Y,T=30):
    P,sizes,slots,keys=m.setup()
    out=[]
    labels=sorted(P)
    for i,a,r,z,b,V,h,j in slots:
        q=labels[i]
        k=m.K(q)
        v=F(V,T) if h else F(V*Y,4*T*T)
        if 0<k<=81:
            s,r0=P[q][a]
            A=u(k,m.K(s),m.K(r0))
            if h:
                v-=delta(w,k)*arm*(k+mass)*A/(T*k)
            else:
                s,r0=P[q][r]
                v-=lam*delta(w,k)*arm**2*A*u(k,m.K(s),m.K(r0))/(L*T*T)
        out.append(v)
    return out
if __name__=='__main__':
    print(len(terms(F('.9'),F('2.68793304'),F(1),F(33))))
