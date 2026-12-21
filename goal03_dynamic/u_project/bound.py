"""Anisotropic Stein transfer, positive local curvature, exact Gaussian BL.
From the repository root: python -B -X utf8 goal03_dynamic/u_project/bound.py
"""
import sys,json
from pathlib import Path
from fractions import Fraction as F
from math import factorial
import sympy as sp
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'stein_perp'))
from coupled import up,logs,mgf,read,base,sign,op,ball,mass,exc,R,show,quartic
from block import matmul
assert __debug__

solo=read('stein_diss/single.json')
previous=read('stein_leg/terms.json')['transfer']
params={
# p  delta alpha  tau    eps     m     l    h   q  t    H     beta  initial upper root
2:  '.750  .048  .60 .010440 .6314 2.40   60   4 .00 12.75   .25   .155',
4:  '.785  .048  .45 .007370 .4519 2.00  100   6 .08 13.50   .25   .280',
6:  '.825  .047  .40 .004645 .3681 1.75  150   8 .11 13.75   .35   .415',
8:  '.855  .047  .35 .003077 .3114 1.60  220  12 .12 14.00   .35   .550',
10: '.875  .046  .35 .002235 .2960 1.55  270  14 .09 14.00   .40   .695',
12: '.885  .046  .33 .001870 .2778 1.50  330  14 .09 14.25   .40   .846',
14: '.900  .045  .30 .001391 .2425 1.40  420  20 .08 14.25   .45  1.003',
}
b=F('.94')
k=F('.078')

def cubic(d,al,tau,eps,m,l):
    x=sp.Symbol('x')
    A=d*x*x+(1-d)*x
    v=d*x*x+2*(1-d)*x-b
    P=A*x*x/6-al*v*v-k*(x-1)
    Q=16*P*(A/2+eps)-A**2*x*x
    V=l*l*Q+16*P*(tau*(x-1)**2-m)
    for y in (P,Q,V):
        p=sp.Poly(y,x,domain=sp.QQ)
        assert p.eval(0)>0 and not p.count_roots(-sp.oo,sp.oo)
    assert d/24>al*d*d

def shift(h,eps,m,l):
    # Upper bound log E[exp(-h F)] by tilting with exp(h eps ||Z||^2).
    H=h*eps
    assert 0<2*H<mass
    var=sum(1/(mass+a-2*H) for a in ball.values())
    sig2=F(int(var*10**8),10**8)
    L=(9+mass-2*H)*sig2
    z=h*m/L
    t=l*l/(2*sig2)
    # Exact alternating Taylor bounds on exp(-z) and int_0^1 exp(-t u^2) du.
    def poly(x,n,integral=True):
        return sum((-x)**i/(factorial(i)*(2*i+1 if integral else 1)) for i in range(n+1))
    e=poly(z,50,False)
    j=poly(z+t,50)-poly(z,49,False)*poly(t,49)
    assert j>0 and poly(t,49)>0 and poly(z,49,False)>0
    approx=e+up(2/(F('3.14159')*sig2))*l*j
    assert 0<approx<=1
    return mgf(H)+L*logs(approx)

def noise(p,d,t):
    s=str(p)
    hs=F(sign[s]['HS'])
    o=min(F(sign[s]['op']),F(op[s]['op']))
    a=min(o,F(solo[s]['zero']))
    e=F(solo[s]['column_offdiag'])/F('1.439')
    u=d*up((1/(1+9*t/d))**(p-2),p)
    assert 0<u<=1
    c=e*up(u)*(a+o)
    A=[[a*a,c],[c,u*o*o]]
    V=[[1,0],[0,1]]
    for _ in range(p//2):V=matmul(A,V)
    v=min(up(V[0][0]+V[1][1],p//2),u*o**2+(1-u)*a**2,o**2)
    return d*hs**2+(1-d)*a**2+(p-2)*v

def row(p,Q):
    d,al,tau,eps,m,l,h,q,t,H,beta,xmax=map(F,params[p].split())
    cubic(d,al,tau,eps,m,l)
    assert q>p and q==int(q) and 0<beta<1 and 0<d<=1 and t>=0
    B=shift(h,eps,m,l)
    a=H/50
    c=d*(1-F('1.529')*a)-F('.002025')/(al*(1-beta))
    D=noise(p,d,t)+F('.0081')*exc(p,H)/(al*beta)
    penalty=q/((q-p)*h)
    qroot=Q[int(q)]
    def check(x):
        g=(-B-p*q/(q-p)*logs(qroot/x))/h
        eta=D/x**2+R/x
        r=d*(1-eta-penalty)-tau
        v=c-(eta+penalty)*t+min(r/9,r/81)
        ok=v>0 and 1+g>eta and (1+g-eta)*v>a**2
        return ok,g,eta
    assert check(xmax)[0],(p,tuple(map(float,check(xmax))))
    lo=0
    hi=int(xmax*10**10)
    while hi-lo>1:
        y=(lo+hi)//2
        if check(F(y,10**10))[0]:hi=y
        else:lo=y
    x=F(hi,10**10)
    ok,g,eta=check(x)
    assert ok
    n=p//2
    slack=max([F()]+[F(n,j+1)*(1-d**(j+1))-9*t*d**j for j in range(n)])
    W=F(base[str(p)]['0']['upper'])/9
    S=up(x**p+slack*W,p)
    Q[p]=min(Q[p],S)
    return dict(W0_root=show(x),s_root=show(Q[p]),prior=base[str(p)]['root']['upper'],
                A_upper=show(x**p),delta=str(d),t=str(t),extra_s=show(slack*W),
                cost=show(D),q=int(q),q_root=show(qroot),eta_upper=show(eta),
                logMGF_upper=str(B),gain_lower='-'+show(-g) if g<=0 else str(int(g*10**10))+'e-10')

def main():
    quartic() # includes rational log 2 enclosure used by logs()
    Q={int(j):F(x['root']['upper']) for j,x in previous.items()}
    for j,x in base.items():Q[int(j)]=min(Q[int(j)],F(x['root']['upper']))
    table={p:row(p,Q) for p in reversed(params)}
    return dict(order={p:table[p] for p in params},new_samples=0)

if __name__=='__main__':print(json.dumps(main(),indent=2))
