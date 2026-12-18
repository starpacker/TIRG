"""Revised stationary-passive jump and active startup power second moment."""
from single import R,iv,sqrt,mu,K,q,j,h,W,F,data
import rejection,radii
from functools import lru_cache
import sys

@lru_cache(None)
def corrected():
    prior,d2,vm,v=data()
    d=prior.copy()
    p=d['p']=prior['p'].copy()
    hi=d['hi']=mu.b
    l1=d['l1']=mu.a
    l2=d['l2']=(vm+l1*l1).a
    U=d['U']=prior['U'].copy()
    U[1]=hi
    U[2]=(v+hi*hi).b
    G=d['G']
    e2=d['e2']=h*sqrt(d2)+h*h*G(4)**2/4
    d['E02']=h*sqrt(d2-1)+h*h*G(4)**2/4
    d['FE02']=(h*sqrt(d['FD2']-3*l1)+h*h/4*U[2]**R('.25')*G(8)**2)**2
    d['l3']=9*l2**2/d['FD2']
    p['s1']=hi-h+h*h/4*G(2)**2
    add=h*h/2*sqrt(U[2])*G(4)**2+e2**2
    p['s2']=U[2]-4*h*l1+add
    p['ms2']=hi**2+hi/30-8*h*l1/3+add
    d['vs']=min(d['vs'].b,(p['ms2']-(l1-h)**2).b)
    drift=h*(2*sqrt(d2-1)+h*G(4)**2)
    raw=drift**2+4*h*(hi-2*h+h*h*G(2)**2)+4*h*h
    loss=rejection.loss()
    jump=raw-loss
    assert 0<jump<2*v
    d['lag']=2*v*(1-(1-jump/(2*v))**16)
    assert d['lag']<prior['lag']
    d['jump']=jump
    return d
def rates(N,verbose=False):
    d=corrected()
    rows=radii.frontier(N,verbose)
    nu=R('.000748')
    a=d['lag']
    transfer=R('2.36')**2*R('3.26155e-8')
    if verbose:print('jump and passive lag',d['jump'].b,a.b)
    def bound(i,j):
        B,V,l,u=W.c.price4(R(i)/1000,R(j)/1000,d,True)
        r=max(x[1] for x in rows)
        assert a>2*u and (1+r*r)*(a-2*u)**2<4*(B+V)
        x=sqrt(4*(B+V)-(a-2*u)**2)
        y=2*sqrt(B-l*l)
        z=2*sqrt(V)
        noise=2*nu*sqrt(d['hi']/30)
        const=4*nu*d['hi']+2*nu**2
        part=max(((x+noise)*r+(y+noise)*q+z*rho).b for q,r,rho in rows)
        return (a+part+const+transfer).b
    b,i,j=min((bound(i,j),i,j) for i in range(910,956,5) for j in range(60,101,10))
    if verbose:print('alpha and center units per 1000, total',i,j,b)
    return b
def price(even,odd,verbose=True):
    iv.dps=44
    assert W.fee('2.36',verbose=False)<R('.106401e-6')
    N=W.M.C.n48(F(even),F(odd),False)
    out=rates(N,verbose)
    W.M.rebase.guard()
    return out
if __name__=='__main__':price(*sys.argv[1:])
