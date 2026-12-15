"""Exact stationary source sign with the physical (unknown) two-point powers."""
from mean import K,F,V
assert sum(1/(F('2.5')+k) for k in K)-V/(4*F('2.5')**2)>3
# Radial identity and score, coefficient of <H,X> set to zero.
def radial(omit,d):
 t=F('.007');l=F('.01');u=F(1,6)
 d=F(d)
 c=[k*(1-F('.00015')*k) if k not in omit else 0 for k in K]
 w=[1+k+d/2 for k in K]
 a=sum(j*(1/x+d/(2*x*x)) for j,x in zip(c,w))-V/4*max(F(j)/(1+k)**2 for j,k in zip(c,K))
 a+=-246*t*F('1.2')-123+(2*t*l*6372-t*t*6495)/(4*u)
 b=1-sum(j/(2*x*x) for j,x in zip(c,w))-t*t*F('61.5')/(4*u)
 assert b+2*u*d>0
 val=a+b*d+u*d*d
 print('omit',omit,'at',d,'linear and constant',float(b),float(a),'value',float(val))
 return val
assert radial([], '7.3')>0
assert -radial([9,18],3)<F('21.4')*(1-F('.00015')*18)
assert -radial([45],3)<F('.027')*24*45*(1-F('.00015')*45)
M=[1+k+F('3.65')+V/(4*K.count(k)) for k in (9,18,45)]
a,b,d=M
assert [K.count(k) for k in (9,18,45)]==[6,12,24]
# Weighted Cauchy bound. Avoid square roots by a rational comparison.
x,y=F('1.08')*54,F('.72')*216
assert 0<403-x-y and (403-x-y)**2<4*x*y
direct=403/F('21.4')-F('.36')*d
paired=F('.63')*a+F('.27')*b-F('.81')/F('.027')
curvature=F('.72')/d+F('2.88')/b
minimum=(F('.81')-F('.027')*(F('.63')*a+F('.27')*b))/(a*b)
print('reciprocal bounds',*map(float,M))
print('normalized direct lower, effective upper',float(direct),float(paired))
print('negative paired magnitude lower, after division by rate upper',float(minimum),float(minimum/F('85.95')))
print('negative curvature magnitude lower',float(curvature))
assert direct>F('.95') and paired<F('-15.23')
assert minimum/F('85.95')>F('.0000153')
assert curvature>F('.14145')
