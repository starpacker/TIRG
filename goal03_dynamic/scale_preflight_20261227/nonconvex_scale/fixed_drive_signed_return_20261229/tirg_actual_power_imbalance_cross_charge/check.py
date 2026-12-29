"""Symbolic exact check of low polynomial differentiation and bare coefficients."""
import sympy as s
b,c,H,Ab,Ac,Ap,Am,u,r,g,zp,zm=s.symbols('b c H Ab Ac Ap Am u r g zp zm')
# Euler degree of real quadratures; S_i and single-mode quadratic terms degree 2,
# mixed terms degree 1 in each.
H2=u/2*(b+c)*H+u/2*(Ab+Ac)+u*(Ap+Am)
Eb2=2*b*s.diff(H2,b)+2*Ab*s.diff(H2,Ab)+Ap*s.diff(H2,Ap)+Am*s.diff(H2,Am)
Ec2=2*c*s.diff(H2,c)+2*Ac*s.diff(H2,Ac)+Ap*s.diff(H2,Ap)+Am*s.diff(H2,Am)
assert s.expand(-(Eb2-Ec2)+u*H*(b-c)+u*(Ab-Ac))==0
assert s.expand(-(Eb2+Ec2)+u*H*(b+c)+u*(Ab+Ac+2*Ap+2*Am))==0
H4=u/4*(b*b+c*c)+u*b*c
Eb4=2*b*s.diff(H4,b); Ec4=2*c*s.diff(H4,c)
assert s.expand(-(Eb4-Ec4)+u*(b+c)*(b-c))==0
assert s.expand(-(Eb4+Ec4)+u*((b+c)**2+2*b*c))==0
LB=288*g*zp+72*g*zm; LC=180*g*zp-36*g*zm
assert s.expand(LB-LC-108*g*(zp+zm))==0
assert s.expand(LB+LC-252*g*(zp+zm)-216*g*(zp-zm))==0
assert s.expand(-36*b+90*c+63*(b-c)-27*(b+c))==0
assert s.expand(-36*b-90*c+63*(b+c)-27*(b-c))==0
# exact neutral Fourier coefficient of b,c independent charges
from itertools import product
coeff=0
for terms in product([(1,0,'B'),(-1,0,'b'),(0,1,'C'),(0,-1,'c')],repeat=4):
    if sum(a[0] for a in terms)==sum(a[1] for a in terms)==0: coeff+=1
assert coeff==36 # 6+6+24
print("All 9 exact polynomial and Fourier-multiplicity checks PASS")
