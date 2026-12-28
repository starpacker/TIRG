from itertools import product
from fractions import Fraction as F
from math import prod
ps=[p for p in product(range(-3,4),repeat=3) if sum(q*q for q in p)<=9]
P=set(ps);K={p:9*sum(q*q for q in p) for p in ps};a={p:K[p]+1 for p in ps}
assert len(ps)==123
z=sum((F(1,a[p]) for p in ps),F(0));s=z-1
v=F(122)/(82+s/2);delta=5*v/(10+(v+4*s)/2)
chi_up=1/(1+delta);znew=s+chi_up
chi_low=1/(1+znew/2)
EZKmin=sum((F(K[p])/(F(a[p])+znew/2) for p in ps),F(0))
EZKmax=sum((F(K[p],a[p]) for p in ps),F(0))
assert EZKmin>F('113.3820') and EZKmax<F('118.8323')
zero=(0,0,0)
for kind,Vup,gmult,errup,Hlow,Mabs,curv in [
    ('J',F(5557),2,F('76.3'),F('150.4640'),F('51.27'),F('224.6')),
    ('beta',F(649),1,F('26.1'),F('87.2820'),F('29.74'),F('148.4'))
]:
    Vw=F(0);qw=F(0)
    for p in ps:
        for k in ps:
            i=tuple(p[j]+k[j] for j in range(3))
            if i not in P: continue
            coeff=-(K[p]+K[k]) if kind=='J' else 9*sum(p[j]*k[j] for j in range(3))
            W0=2 if i==zero else a[i]
            Vw+=F(4*coeff**2,W0*a[p]*a[k]);qw+=F(1,W0*a[p]*a[k])
    assert Vw<Vup and qw<F('1.047')
    assert errup**2>=Vw*qw
    gamma=gmult*EZKmin
    assert gamma-errup>Hlow and (gamma-errup)*chi_low>Mabs
    assert 2*gamma-3*errup>curv
    print(kind,'Vw',float(Vw),'qw',float(qw),'Hprime lower',float(gamma-errup),'M upper',float(-(gamma-errup)*chi_low),'compensated curvature lower',float(2*gamma-3*errup))
