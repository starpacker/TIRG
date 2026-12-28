from fractions import Fraction as F
from itertools import product
ks=[9*sum(a*a for a in p) for p in product(range(-3,4),repeat=3) if sum(a*a for a in p)<=9]
N=len(ks); assert N==123
s=sum((F(1,k+1) for k in ks if k>0),F(0))
v=F(122)/(82+s/2)
delta=5*v/(10+(v+4*s)/2)
chi=1/(1+delta)
znew=s+chi
chimin=1/(1+znew/2)
z2=sum((F(1,(k+1)**2) for k in ks),F(0))
assert F('1.065')**2>=z2
assert F('2.387')**2>=chi*(znew+4*F('1.065'))
h=F(1,250)
assert chimin>F('0.3408173') and chi<F('0.700451')
for name,k,L,lo,up in [('b',18,F('21.23'),'-0.003220','-0.000945'),('c',45,F('48.15'),'-0.003750','-0.000415')]:
    err=h*h/2*F('2.387')*L+h**3/6*F('54.42')*L
    low=-h*chi-err; high=-h*chimin+err
    gamma=h/(1+h*(k+1+znew/2))
    assert low>F(lo) and high<F(up)
    if name=='b':
        assert gamma>F('0.0036909')
        assert -2*(gamma+low)<F('-0.0009418')
    print(name,'field step mixed interval',float(low),float(high),'Gamma lower',float(gamma),'cubic upper via gauge',float(-2*(gamma+low)))
print('delta',float(delta),'chi upper',float(chi),'EZ upper',float(znew))
# Reproduce imported norm bounds exactly, then Witten-anchor improvement.
zold=s+1
cplus=1+zold/2
q4old=6*(N-sum((F(k+1)/(k+cplus) for k in ks),F(0)))
assert F('3.186')**2>=q4old/4
assert F('54.42')**2>=N+82*zold+N*q4old/2
for k,L in [(18,F('21.23')),(45,F('48.15'))]:
    a=k+1
    assert L*L>=a*a+a*zold+q4old/4
error=h*h/2*F('2.387')*F('3.186')+h**3/6*F('54.42')*F('3.186')
assert error<F('.000062690')
for name,k,lo,hi,cub in [('b',18,'-.0027608','-.0012487','-.0018603'),('c',45,'-.0026226','-.0011751','-.0014677')]:
    a=k+1
    jl=h-a*h*h/2;ju=jl+a*a*h**3/6
    plow=-F('.700451')*ju-error
    phigh=-F('.3408173')*jl+error
    gamma=h/(1+h*(a+znew/2))
    pcub=-2*(gamma+plow)
    assert plow>F(lo) and phigh<F(hi) and pcub<F(cub)
    print(name,'Witten field-only interval',float(plow),float(phigh),'cubic upper',float(pcub))
