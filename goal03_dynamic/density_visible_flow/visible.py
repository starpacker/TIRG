"""Stationary projection of the explicit Hodge velocity without a lower envelope on the marginal."""
from fractions import Fraction as F
from itertools import product
from collections import Counter,defaultdict
from pathlib import Path
from math import factorial as fac,ceil,isqrt
import json,sys
home=Path(__file__).resolve().parent
load=lambda k:json.loads((home.parent/(k+'.json')).read_bytes())
sig=F(load('density_mark_center/mass_checked')['sigma'])
def up(x,n=21):
    v=10**n
    return F(ceil(x*v),v)
def root(x):
    y=x*10**52
    a=isqrt(y.numerator//y.denominator)
    return F(a+int(a*a<y),10**26)
def dec(x):
    y=up(x)
    d=10**21
    return f'{int(y*d)//d}.{int(y*d)%d:021d}'
K={t:9*sum(i*i for i in t)for t in product(range(-3,4),repeat=3)if sum(i*i for i in t)<=9}
Q={k:v+F('2.974')for k,v in K.items()}
def neg(k):return tuple(-i for i in k)
def minus(x,y):return tuple(i-j for i,j in zip(x,y))
def u2(k,p,q):
    a=(K[p]-K[k])*Q[p]+(K[q]-K[k])*Q[q]
    return a*a/(2500*(Q[k]+Q[p]+Q[q])**2*Q[p]*Q[q])
def block(name):
    O=[(1,0,0),(1,1,0),(1,2,0)if name=='A'else(2,1,0)]
    O+=list(map(neg,O))
    e=Counter();s=Counter();lin=Counter();ho=defaultdict(Counter);oo=Counter()
    for k in O:
        for p in K:
            q=minus(k,p)
            if q not in K:continue
            y=u2(k,p,q)
            if p not in O and q not in O:
                e[k]+=2*y
                s[p]+=y
            elif p in O and q not in O:
                j=O.index(p)%3
                lin[j]+=4*y
                ho[q][k,j]+=4*y
            elif p in O and q in O:
                j,l=sorted((O.index(p)%3,O.index(q)%3))
                assert j!=l
                oo[j,l]+=2*y
    assert all(v>0 for v in e.values())and len(e)==6
    assert (not oo) == (name=='A')
    # Schur in hidden variable index with the positive weight |coefficient|.
    # For each hidden input q, bound (sum_i x_i L_iq)^2 by weighted Cauchy.
    G=Counter()
    for T in ho.values():
        for (i,j),x in T.items():G[i,j]+=len(T)*x
    # E_gamma |U_OO|^2 and second moment of that square.
    mean=sum(oo.values(),F())
    var=sum(x*y*(int(fac(2)**len(set(i)&set(j)))-1) for i,x in oo.items()for j,y in oo.items())
    c=min(max(lin.values()),max(G.values()))
    return max(e.values()),max(s.values()),c,mean,var,dict(
       shellHH=[dec(e[k])for k in O[:3]],op2=dec(max(s.values())),trace=[dec(lin[i])for i in range(3)],
       linear=dec(c),OO={str(k):dec(x)for k,x in oo.items()},mean=dec(mean),variance=dec(var))
def expneg(x):
    # Exact upper via lower Taylor sum.
    p=t=F(1)
    for j in range(1,61):p*=x/j;t+=p
    return up(1/t)
def cap(e,s,c,b):
    v=e+c*b
    r=root(s/v)
    # For variance v+d, E[(Z+sqrt(v))^4] <= A v^2 + B v d + 3 d^2.
    A=10+24*r+48*r*r
    B=12+24*r+48*r*r
    assert A<16
    # mean residual of density square after positive part, Gamma(3,1)
    h=expneg(b)
    d=c*h*(3+2*b+b*b/2)
    d2=c*c*h*(12+6*b+b*b)
    cost=(max(B,F(16))*d+3*d2/v)/8
    return 2*v*sig**2+cost,dict(scaled_norm=dec(r),fourth=dec(A),slope=dec(B),cut=str(b),
                              scale=dec(v),excess=dec(cost))
def result(name):
    e,s,c,m,w,data=block(name)
    u,details=min((cap(e,s,c,F(i,10))for i in range(1,151)),key=lambda v:v[0])
    # Two independent treatments of the completely visible part.
    full=m+sig*root(w)
    cross=m+sig*root(w+4*(e+5*c)*m)
    proj=min((root(u)+root(full))**2,u+cross)
    tau2=F(load('hodge_force/checked')['i_(D-U) H']['total_energy_upper'])+sig*root(F(load('density_multiplier_t/inputs')['variance']))
    # Each oriented observed pair accounts for at most one third of its shell.
    T=root(tau2/3)
    fee=(root(proj)+T)**2
    return dict(inputs=data,**details,unseen=dec(u),visible=dec(full),visible_with_cross=dec(cross),
           projected_U=dec(proj),T_rms=dec(T),static=dec(fee),per_movie=dec(F('.016')*fee))
def run():return {k:result(k)for k in 'AB'}
if __name__=='__main__':
    z=run();print(json.dumps(z,indent=1))
    if (home/'prices.json').exists():assert load('density_visible_flow/prices')==z
