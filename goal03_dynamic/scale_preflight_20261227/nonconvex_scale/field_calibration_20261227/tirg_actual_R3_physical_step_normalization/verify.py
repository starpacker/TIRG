from fractions import Fraction as F
from itertools import product
ks=[9*sum(v*v for v in a) for a in product(range(-3,4),repeat=3) if sum(v*v for v in a)<=9]
N=len(ks)
assert N==123
zplus=sum((F(1,k+1) for k in ks),F(0))
cplus=1+zplus/2
zminus=sum((1/(F(k)+cplus) for k in ks),F(0))
q4plus=6*(N-sum((F(k+1)/(F(k)+cplus) for k in ks),F(0)))
Kmass=2*N+q4plus/3
h=F(1,250)
low_field=h/(1+h*cplus)
low_mass=h*zminus*zminus/(zminus+h*Kmass)
up_mass=h*zplus
assert low_field>=F('0.00395125888')
assert low_mass>=F('0.00983609970')
assert up_mass<=F('0.01667118153')
assert q4plus<=F('40.580442943')
assert zminus>=F('3.2455562410')
assert Kmass<=F('259.526814315')
for key,val in [('EZ upper',zplus),('EZ lower',zminus),('Q4 upper',q4plus),('field step lower',low_field),('mass step lower',low_mass),('mass step upper',up_mass)]:
    print(key, float(val))
# Conservative rational square-root witnesses for A^{3/2} norms.
suma=sum(k+1 for k in ks)
assert suma==6495
assert F('80.6')**2 >= suma
assert F('96.1')**2 >= 18*N*zplus
assert 2*F('80.6')+F(2,3)*F('96.1')<226
for name,k,L,rootw,margin in [
    ('b',18,19,['6.5','6.17','6.29'],'0.0002980'),
    ('c',45,24,['9.81','9.6','4.04'],'0.0000750')
]:
    a=F(k+1)
    rb=[F(s) for s in rootw]
    assert rb[0]**2>=2*a+zplus
    assert rb[1]**2>=2*a
    assert rb[2]**2>=6*(N+2)/a
    assert sum(rb)<L
    pmin=1/(k+cplus)
    strict=2*h*pmin-h*h/2*(8-4*a*pmin)-h**3/6*226*L
    assert strict>F(margin)
    print('mass to',name,'negative strict margin',float(strict))
