"""Outward verification of conservative finite-box bridge constants."""
from mpmath import iv
R=iv.mpf
S=iv.sqrt
E=iv.exp
iv.dps=40
d=123
h=R('.001')
R0=R('.5')
assert R(16)**(-d)>E(-342)
assert S(R(d))/32<R0
assert R(82)*R0**2/2+d*R0**4/24<11
assert S(R(d))<12
assert 82*R0+d*R0**3/6<44
assert 82+d*R0**2/2<98
assert R('.02')*12*81*R0**2<R('4.87')
assert R('.02')*12*81*2*R0<20
assert 1/(2*iv.pi)**(R(d)/2)>E(-114)
assert 1<(4*iv.pi*h)**(-R(d)/2)<E(270)
assert R('1.044')**2/(4*h)<273
assert R('4.87')*R('1.044')/2<R('2.55')
assert h*R('4.87')**2/4<R('.006')
assert (20*R('1.044')+R('4.87')*R('2.098'))/2<16
assert R('1.044')*R('2.098')/(2*h)+88<1200
assert E(R('5.1'))*16+1<3000
assert R(12)*R('1e-18')*16*(3000+1200)<R('1e-12')
assert E(R('2e-12'))-1<R('3e-12')
assert 125+48*(342+300)<31000
assert E(354)+48*E(270)<E(355)
assert (R('2e-18'))**(17*123)>E(-85300)
assert R('5e-8')**2>E(-34)
assert 35800+2*(35800+4835)+85300+34<203000
print('volume, source, transition, perturbation and parity bounds OK')
print('absolute unnormalized Q contraction exceeds exp(-203000)')
