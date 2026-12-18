"""Reversible midpoint conditioning, Efron-Stein for B. No importance weights here."""
from pathlib import Path
import sys
from functools import lru_cache
from fractions import Fraction
root=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(root/'source_fix'),str(root/'pupil/audit')]
import rebase
cal=rebase.install()
import coupled as C
from coupled import P,R,sqrt,h,iv
from mpmath import iv
from math import prod
q,c,J=P.q,P.c,P.J
@lru_cache(None)
def grad(i,l):
    k0=3-l
    j,k=(i+1)%3,(i+2)%3
    a=c[i]*P.a[i]**k0
    b=c[j]*P.b[j]**k0
    d=c[k]*P.b[k]**k0
    B=b*(1-h*q[k]);D=d*(1-h*q[j])
    T=B+D-a
    v=C.jump(j,k,l)[0]
    s=C.jump(k,j,l)[0]
    upper=T*T*P.pair2(j,k)+abs(T)*(B+D)*P.offdiag(j,k,l)+a*(B*v+D*s)
    dr=b*P.xnorm(j,4)*P.value('C',k,4)+d*P.xnorm(k,4)*P.value('C',j,4)
    return (sqrt(upper)+h*dr)**2
def mart(l):
    move=h*h/2*P.work(l)**2
    quad=2*h*h*sum((c[i]*P.b[i]**(3-l))**2*C.single_power(i) for i in J)
    lin=h*sum(grad(i,l) for i in J)
    return sqrt(lin+quad+move).b
def drift():
    d2=list(map(R,('.224360','.213677','.174759')))
    d4=list(map(R,('.442078','.437598','.431617')))
    g2=list(map(R,('.060006','.072495','.094867')))
    g4=list(map(R,('.549408','.549471','.549678')))
    # At the passive price W=1, tick tails are explicit.
    import secondary as X
    def bound(i,m,a,b):
        res=6
        p=R(0)
        L=(15 if m==1 else 6)
        for tick in range(48*res):
            u=R(tick)/res
            v=u+1/R(res)
            upper=X.marginal(i,m,tick,res)
            loss=max(R(0),((v/m)**m-L).b)**2-max(R(0),((u/m)**m-L).a)**2
            p+=upper*loss
        p+=R('1e-9')
        return sqrt(L*a*a+sqrt(p)*b*b)
    return h*sum(c[i]*(bound(i,2,d2[i],d4[i])/sqrt(R(q[i-1]*q[(i+1)%3]))+
               bound(i,1,g2[i],g4[i])/sqrt(R(q[i]))) for i in J)
def price():
    v,w,r=mart(2),mart(3),drift()
    m=((v+r)**2+w**2)/2
    print('Efron-Stein',*map(lambda x:float(x.b),(v,w,r,m)))
    return m
if __name__=='__main__':
    price()
