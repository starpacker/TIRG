"""Exact rounded shell, scalar transport and velocity certificates.
No archive samples or trajectory evaluations. Run from repository root.
"""
from pathlib import Path
from fractions import Fraction as F
from math import factorial,comb,ceil
from itertools import product
from functools import lru_cache
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]))
from goal03_dynamic.edge_review import check as old
from goal03_dynamic.t228 import check as disp
rt,out=old.rt,old.out
I,K,n=old.I,old.K,old.n
h,nu,P=old.h,old.nu,old.P
lam,A=old.lam,old.A
assert min(old.radii.values())>0
S,J,budget,data=disp.displacement(F('12.64'),F('.149'),F('2.57'),disp.lattice()[0])
assert budget<F('.02690133428161787') and S<F('.086788')
disp.inputs()

def trim(x):
    return F(ceil(x*10**32),10**32)
def exp_minus(x):
    y=F(1)
    for i in range(320,0,-1):y=1+x*y/i
    return trim(1/y) if x<70 else 1/y
def tail(p,j):
    b=F('.453')
    u=F(1476)/b
    B=1476*rt(u*10000)/(b*10000-1476)*exp_minus(F('.012')*(10000-u))
    return trim(50000**p*(j*exp_minus(F('.3')*j-F('95.324'))+F('.81')*B))

def curl():
    grid={m:9*sum(i*i for i in m) for m in product(range(-3,4),repeat=3) if sum(i*i for i in m)<=9}
    def bound(k):
        return 4*F('.02')**2*sum((v-grid[r])**2 for q,v in grid.items()
            if (r:=tuple(a+b for a,b in zip(k,q))) in grid)/grid[k]
    return max(bound(k) for k in grid if grid[k])
def flow_check(p,j,H,cn,den):
    g=F('.02')
    aa=1-g*F('1.529')*rt(F(j))
    assert aa-g*g*j>=cn
    C=curl()
    assert C<=F('6.8832')
    B=F(p,8)*C*(j*H+tail(p-2,j))
    val=B+F('.008')/(1-cn)*tail(p,j)
    assert val<den
    phi=g*g*j/aa
    whole=(B+F('.008')*tail(p,j))/(1-phi)
    return dict(p=p,j=j,gradient=out(cn),curl=out(C),weighted_nonzero=out(val),
                radial=out(whole),tail_A_vp=out(tail(p,j)))
cn={2:F(),4:F('.165'),6:F('.110')}
H={2:F('1.631'),4:F(2591),6:F(14300000)}
H4=F(5450)
@lru_cache(None)
def c(i,p):
    return rt(H[p]/((1+cn[p]*K[i])*n[i]*2**(p//2-1)),p)
def z(i,p,t=1):
    return old.brown(p,t)+h*t*c(i,p)

@lru_cache(None)
def ray(i,p):
    # E|Z_i|^p, p integral
    if p%2:
        g=rt(old.pi)
        for k in range(1,p+1,2):g*=F(k,2)
    else:g=factorial(p//2)
    return trim(g*rt((1/(K[i]+F('2.974')))**p))
@lru_cache(None)
def normal(terms,p):
    if len(terms)==1:
        return ray(terms[0][0],p)
    (j,a),(l,b)=terms
    return sum(comb(p,k)*a**k*b**(p-k)*ray(j,k)*ray(l,p-k) for k in range(p+1))
@lru_cache(None)
def budget_r(terms,r):
    if r==2:
        return budget*sum(a*a/(n[i]*J[K[i]]) for i,a in terms)
    if r>=6 and r%2==0:
        C=sum(a*a*rt(F(2,n[i])**2,r) for i,a in terms)
        return trim(old.radii[str(r)]**r*(C/2)**(r//2))
    if r<6:
        return trim(rt(budget_r(terms,2)**(6-r)*budget_r(terms,6)**(r-2),4))
    return trim(rt(budget_r(terms,r-1)*budget_r(terms,r+1)))
def term_bound(terms,p,k,r):
    if k==0:return normal(terms,p)
    if k==p:return budget_r(terms,p)
    # E D^k G^(p-k) <= [E D^r]^k/r [E G^a]^(r-k)/r.
    # Interpolate E G^a between neighboring integer moments.
    a,b=divmod(r*(p-k),r-k)
    v=budget_r(terms,r)**k*normal(terms,a)**(r-k-b)*normal(terms,a+1)**b
    return trim(rt(v,r))
def scalar(terms,p):
    return sum(comb(p,k)*min(term_bound(terms,p,k,r) for r in range(max(2,k+1),15))
               for k in range(p+1))
def pair(i,p):
    j,l=(t for t in I if t!=i)
    def q(a):
        # F=(a |Xj|+|Xl|/a)/2, |Xj Xl|<=F^2
        return scalar(((j,a/2),(l,1/(2*a))),p)
    return min((rt(q(F(a,20)),p//2),a) for a in range(14,22))
@lru_cache(None)
def mode(i,p):
    if p==2:return rt(P[i])
    return rt(scalar(((i,F(1)),),p),p)
def t(i,p):
    j,l=(t for t in I if t!=i)
    return old.brown(p)*rt((lam[j]*mode(l,p))**2+(lam[l]*mode(j,p))**2)

def check_noise():
    import sympy as sp
    w,x,y,u=[sp.symbols(s+':3') for s in ('w','x','y','u')]
    def edge(x,y):
        return sum(w[i]*(x[j]*x[l]*y[i]-x[i]*y[j]*y[l])
                   for i,j,l in ((0,1,2),(1,2,0),(2,0,1)))
    for i in I:
        j,l=(t for t in I if t!=i)
        first=(w[j]+w[l]-w[i])*y[j]*y[l]
        first-=w[j]*(y[l]-x[l])*y[j]+w[l]*(y[j]-x[j])*y[l]
        mid=(w[j]-w[i])*(y[j]-x[j])*u[l]+(w[l]-w[i])*(y[l]-x[l])*u[j]
        mid+=w[i]*((x[j]-u[j])*(x[l]-u[l])-(y[j]-u[j])*(y[l]-u[l]))
        adj=(w[l]-w[j])*x[i]-w[j]*(y[i]-x[i])
        assert sp.expand(sp.diff(edge(x,y),x[i])-first)==0
        assert sp.expand(sp.diff(edge(x,u)+edge(u,y),u[i])-mid)==0
        assert sp.expand(sp.diff(edge(x,y),x[j],y[l])-adj)==0

def sensor(pair2):
    # Same grouping as the independent check, only the coefficient bounds change.
    one=two=three=F()
    for i in I:
        j,l=(t for t in I if t!=i)
        B=mode(j,4)*mode(l,4)
        x0=A[i]*pair2[i]+(A[j]+A[l])*B
        x1=2*lam[i]*pair2[i]+A[j]*z(l,4)*mode(j,4)+A[l]*z(j,4)*mode(l,4)
        # middle: original cancellation and expansion about the central frame
        y0=(A[i]+A[j])*z(j,4,2)*mode(l,4)+(A[i]+A[l])*z(l,4,2)*mode(j,4)
        y1=old.absolute([int(r==i)-int(r==j) for r in I])*z(j,4,2)*mode(l,4)
        y1+=old.absolute([int(r==i)-int(r==l) for r in I])*z(l,4,2)*mode(j,4)
        y1+=2*A[i]*z(j,4)*z(l,4)
        one+=2*min(x0,x1)**2+3*min(y0,y1)**2
        d=old.absolute([int(r==j)-int(r==l) for r in I])
        side=d*rt(P[i])+min(A[j],A[l])*z(i,2)
        two+=A[i]**2*(2*P[i]+3*z(i,2,2)**2)+8*min(side,(A[j]+A[l])*rt(P[i]))**2
        three+=8*A[i]**2
    return [one*nu/32,two*nu**2/32,three*nu**3/32]
def run():
    check_noise()
    f4=flow_check(4,455,H[2],cn[4],H[4])
    assert F(f4['radial'])<=H4
    f6=flow_check(6,505,H4,cn[6],H[6])
    pairs={p:[pair(i,p) for i in I] for p in (4,6,8,10)}
    pair2=[a for a,_ in pairs[4]]
    L=rt(sum(h*(lam[i]*pair2[i])**2+h*h*A[i]**2*P[i]/8 for i in I))
    C=U=T=0
    for i in I:
        j,l=(t for t in I if t!=i)
        C+=rt((h*lam[i]*z(j,6)*z(l,6)*c(i,6))**6,5)
        U+=rt((h*t(i,4)*c(i,4))**4,3)
        T+=old.brown(6)*t(i,3)/2
    C=rt(C**5,6)
    U=rt(U**3,4)
    R6=rt(sum(rt((2*h*lam[i]*pairs[6][i][0]*c(i,6))**6,5) for i in I)**5,6)
    R8=rt(sum(rt((2*h*lam[i]*pairs[8][i][0]*c(i,4))**4,3) for i in I)**3,4)
    R10=rt(sum(rt((2*h*lam[i]*pairs[10][i][0]*rt(c(i,2)*c(i,4)**4,5))**10,7) for i in I)**7,10)
    R=min(R6,R8,R10)
    noise=sensor(pair2)
    M=(L+R+C+U+T)**2+sum(noise)
    return dict(input='same B five-frame O, h=.004, stationary g=.02',flow=[f4,f6],
      displacement=out(budget),mode_bounds={p:[out(mode(i,p)) for i in I] for p in (2,3,4)},
      pair_bounds={p:[[out(y),a] for y,a in pairs[p]] for p in pairs},
      velocity_choices=list(map(out,[R6,R8,R10])),components=list(map(out,[L,R,C,U,T])),
      sensor=list(map(out,noise)),M2=out(M),KL_lower=out(2*old.mean**2/M,True))
if __name__=='__main__':
    assert __debug__
    print(json.dumps(run(),indent=1))
