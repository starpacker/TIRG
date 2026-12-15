"""Rational separation of the stationary uniform mode from zero, no moment closure."""
from fractions import Fraction as F
from itertools import product
K=[9*sum(i*i for i in a) for a in product(range(-3,4),repeat=3) if sum(i*i for i in a)<=9]
assert len(K)==123 and sum(K)==6372
V=F('1.631')
def prove(s,l,t,d,m):
 l,t,d,m=map(F,(l,t,d,m))
 u=100*l/6
 # 0 >= gap for any admissible law. The m-dependent part is
 # m^2/(4u)-(s*(6+r)+246*t)*m. Worst case on forbidden ray is endpoint.
 assert s*(m/(2*u)-6*s-246*t)<0
 c=[k*(s*F('.12')+100*l-(2*s*l+l*l*k)/(4*u)) for k in K]
 assert min(c)>=0
 w=[1+k+d/2 for k in K]
 loss=V/4*max(j/(1+k)**2 for k,j in zip(K,c))
 # lower tangent to sum c_i/w_i at r=d
 a=sum(j*(1/x+d/(2*x*x)) for j,x in zip(c,w))-loss
 b=-sum(j/(2*x*x) for j,x in zip(c,w))
 a+=-(s*6+246*t)*m-12300*l+(m*m+2*t*(s*123+l*6372)-t*t*6495)/(4*u)
 b+=-s*m+100*l-(1+t*t*F('61.5'))/(4*u)
 floor=a-b*b/(4*u)
 print('excluded endpoint',m,'quadratic',list(map(float,(u,b,a))),'minimum',float(floor),'exact positive',floor>0)
 assert floor>F('.1')
prove(1,'.0125','.023','5','.45')
prove(-1,'.007','-.0217','4.65','1.20')
# Center on the actual mean and Wick order at the existing reference.
# Ratio of direct drive to unit mass-induced quadratic forcing.
m0=F('2.670105867352688')
q=[m0+k for k in [9,18,45]]
D=F('.04')*sum(i*j for i,j in zip([27,18,-9],q))
cut=D/sum(q)
den=q[0]*q[1]*q[2]*sum(q)
T=lambda m:(D-m*sum(q))/den
print('critical shift for the reference source',float(cut))
print('direct, centered lower and upper (reference contribution only)',*[float(T(x)) for x in (0,F('1.20'),F('.45'))])
assert 0<cut<F('.13') and T(F('.45'))<0
