"""Joint derivative and Gaussian-Lebesgue kinetic bounds on three active shells."""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt
import json,sys
import shell_verify as c
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_resolve'))
import split as r
assert __debug__
sqrt=r.sqrt_up
up=r.up
a,d,e=r.data('free')
v=list(map(F,r.choice))
p2=sum(x*y*w for x,row in zip(v,e) for y,w in zip(v,row))
a0=sum(x*y for x,y in zip(v,a))
d0=sum(x*y*w for x,row in zip(v,d) for y,w in zip(v,row))
b=r.b;eta=r.eta
n=len(r.basis)
u={(1,i,k):w for (i,k),w in zip(r.basis,v[1:n+1])}
P={(0,0,0):b}
def add(key,w):
    P[key]=P.get(key,0)+w
for k in range(1,5):add((1,1,k),F(-1,2))
for (_,i,k),w in u.items():
    add((1,i,k),b*w);add((1,i+1,k),eta*w);add((2,i,k),-w/2)
for (i,k),w in zip(r.basis,v[n+1:]):
    add((3,i,k),w);add((1,i+1,k),-w)
U0=r.prod(u,u);U1=r.prod(P,u)
Ug=sum(w*z*r.pair((1,i+1,k),(1,j,l)) for (_,i,k),w in u.items() for (_,j,l),z in u.items())
assert 0<U0<F('.000941') and U1<0 and 0<Ug<F('.043318')
xi={k:4*k/(k+c.m)**2 for k in set(c.Q)}
ratio=1-F(1,10**17)
def limits(R,C):
    ell=1-eta-b/R
    assert ell>0
    A=ell*R+p2/d0
    B=a0/d0*sqrt(p2)
    D=a0*a0/d0-b*C-ell*R*(C-1)
    s=(B+sqrt(B*B-A*D))/A
    assert D<0 and A*s>B and A*s*s-2*B*s+D>0 and s*sqrt(p2)<a0
    return s
def quadratic(c0,c1,c2,s):
    assert c1>=0
    point=s
    if c2<0:point=min(s,c1/(-2*c2))
    return c0+c1*point+c2*point*point
def residual_bound(alpha,change,R,C,s):
    ell=1-eta-b/R
    p=sqrt(p2+2*change*U1+change*change*U0)
    c0=b+(1-eta)*R*(C-1)-2*alpha*a0+alpha*alpha*d0
    c0+=change*((1-alpha)**2+alpha*alpha*U0)
    return quadratic(c0,2*alpha*p,change-ell*R,s)
def estimate(case,upper,R,C,alpha):
    assert F(case['lam'])==2*eta
    assert case['shell'] in (0,9,18,45)
    s=limits(R,C)
    k=case['shell']
    if k:
        q=k+c.m
        dim=c.Q.count(k)
        w=2*eta*F(case['coef'])
        change=(upper+w*q*dim/2)/2-b
        trial=Ug+q*dim*(1+U0)/2-q*(dim-2*sqrt(2*dim*U0))/4
    else:
        w=F(case['w'])
        change=upper/2-b
        trial=max(xi.values())*Ug
    assert change>0
    residual=residual_bound(alpha,change,R,C,s)
    cost=(sqrt(2*residual/(ratio*w))+alpha*sqrt(trial))**2
    return dict(alpha=str(alpha),change=up(change),trial=up(trial),residual=up(residual),cost=up(cost))
def source():
    out={}
    for name in ('low','high','a','d','c'):
        p=json.loads((here/(name+'.json')).read_bytes())
        proof=c.check(p)
        assert p['shell']==dict(a=9,d=18,c=45).get(name,0)
        out[name]=(p,proof)
    return out
def compute(tab,R,C):
    bound={}
    for name,(p,summary) in tab.items():
        price=F(summary['B_upper'])
        options=[estimate(p,price,R,C,F(i,100)) for i in range(0,101)]
        bound[name]=min(options,key=lambda j:F(j['cost']))
    best=min(F(bound[z]['cost'])for z in ['low','high'])
    s=limits(R,C)
    total=R*(1+s*s-C)
    shells={}
    for name in ['a','d','c']:
        k=tab[name][0]['shell']
        q=k+c.m
        dim=c.Q.count(k)
        E=min(total,best/xi[k])
        gradient=sqrt(E/dim)
        kinetic=sqrt(F(bound[name]['cost'])/dim)
        X=(gradient+sqrt(gradient**2+q*(1+s*s)))/q
        shells[k]=dict(dim=dim,xi=str(xi[k]),E=up(E),gradient=up(gradient),kinetic=up(kinetic),X=up(X))
    return dict(R=str(R),C=str(C),sigma=up(s),energy=up(total),weighted=up(best),forms=bound,shells=shells)
if __name__=='__main__':
    tab=source()
    out=dict(certificates={k:p[1] for k,p in tab.items()},base=compute(tab,F(133),F('1.02')),if144=compute(tab,F(144),F('1.02')))
    for key in ('base','if144'):print(json.dumps(out[key],indent=1))
    dest=here/'checked.json'
    if '--write' in sys.argv:
        with dest.open('x',encoding='ascii') as f:
            json.dump(out,f,indent=1)
            f.write('\n')
    elif dest.exists():assert json.loads(dest.read_bytes())==json.loads(json.dumps(out))
