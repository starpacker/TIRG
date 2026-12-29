"""Rational bounds on exact sinh-hat quadrature constants for the five-frame row."""
from fractions import Fraction as Q
from math import factorial as fact
z=Q(7,50)
def bounds(k):
    p=sum(z**n/fact(n) for n in range(k,40+k,2))
    return p,p+2*z**(40+k)/fact(40+k)
s,S=bounds(1)
c,C=bounds(0)
w,W=z/S,z/s
a,A=(c-1)/(z*S),(C-1)/(z*s)
j,J=(s/2-(C-1)/z)/(z*S*S),(S/2-(c-1)/z)/(z*s*s)
b,B=2*a*a-2*J,2*A*A-2*j
assert min(s,c,w,a,j,b)>0
for name,l,r in [('w',w,W),('a',a,A),('J',j,J),('side',b,B),('middle',4*a*a,4*A*A),
                 ('eta',b/(4*A*A),B/(4*a*a)),('side/(2w)',b/(2*W),B/(2*w)),
                 ('middle/(2w)',2*a*a/W,2*A*A/w)]:
    print(name,l*10**12//1,-(-r*10**12//1),'units = 1e-12')
assert B/(2*w)<Q(208416,10**6)
assert 2*A*A/w<Q(500001,10**6)
# Transport costs for Lipschitz test remainders. Each common-sinh density
# is between w and 1 times its linear-hat version, using the determinant identity.
# Side sector t<s: independent coupling.
# Integral over linear ordered left profile of 2-s, t, (2-s)^3.
t0=Q(1,6)+Q(1,2)*(Q(1,3)+Q(1,12))
u1=Q(1,2)*(Q(1,6)+Q(1,12))
u3=Q(1,2)*(Q(1,20)+Q(1,60))
assert t0==Q(3,8) and u1==Q(1,8) and u3==Q(1,30)
from math import comb
r5=sum(Q(comb(5,i)*comb(5-i,j)*(-1)**j,(i+2)*(j+2)) for i in range(6) for j in range(6-i))+Q(1,56)
costr=u1+t0+r5/(240*a*a)
costu=B-w*w*u1+u3/(6*a)
costx=2*A*A-a*w/3
for name,cost in [('side internal',costr/(2*w)),('side spectator',costu/(2*w)),('cross each',costx/(2*w))]:
    print(name,-(-cost*10**8//1),'units = 1e-8')
# Nonzero linear moment for any row retaining unit constant contact.
l,r=8*(a*a-J)/W,8*(A*A-j)/w
print('unavoidable absolute linear moment',l*10**12//1,-(-r*10**12//1),'units = 1e-12')
assert l>Q(166,100)
