"""Predictable drift recursion and the two opposite signs of recording noise."""
from matched import *
from clipped import fees
def noise():
    one=two=R(0)
    for i in J:
        j,k=(i+1)%3,(i+2)%3
        norm=choose(i,4,False)
        # At interior frames the two terms have opposite signs, so the
        # triangle bound remains valid even when shared across adjacent edges.
        one+=nu[i]*norm**2*(2+3*4)/32
        # For two noisy legs, the same-frame coefficient is c_i,
        # cross-frame slots have coefficients c_j and c_k.
        # Keep both cross-frame placements separate.
        x=nm(('x',i))
        two+=nu[j]*nu[k]*x**2*(14*c[i]**2+8*(c[j]+c[k])**2)/32
    three=prod(nu)*sum(t*t for t in c)/4
    return one,two,three
def rates(d4,g4):
    _,_,d,g=fixed()
    dm=[]
    for l in range(4):
        lin=h*sum(choose(i,l,False)**2 for i in J)
        move=h**2/2*sum(choose(i,l,True) for i in J)**2
        quad=2*h*h*sum((c[i]*b[i]**(3-l)*nm(('x',i)))**2 for i in J)
        mv=(lin+move+quad)/16
        dr=sum(d[i]*num(d4[i])*a[i]**(3-l)+g[i]*num(g4[i])*b[i]**(3-l) for i in J)/16
        dm.append((dr,mv))
    return dm
def total(d4,g4,verbose=False):
    dm=rates(d4,g4)
    y=R(0)
    for dr,mv in dm*4:
        y=sqrt((y+dr)**2+mv)
    N=noise()
    z=fees()[1]
    if verbose:print('clean, noise components, hit',*[float(r.b) for r in (y*y,*N,z)])
    return y*y+sum(N)+z
def endpoint(y0=R('.0004406207'),verbose=False):
    M=total(['.474314','.455066','.435090'],['.549428','.549526','.550011'],verbose)
    mu=y0-fees()[0]
    assert mu>0
    lb=2*(mu/250)**2/M
    if verbose:print('normalized lower, second upper, KL lower',mu.a,M.b,lb.a)
    return mu.a,M.b,lb.a
if __name__=='__main__':endpoint(verbose=True)
