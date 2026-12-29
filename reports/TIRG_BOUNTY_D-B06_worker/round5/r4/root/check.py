"""Algebraic tests. Finite Fourier polynomials and identities, no physical integration."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from sympy import symbols,expand
a2=F('.0972')
assert 81*a2/(648*F('.016'))+1296*a2/648 < 1
print("joint Young cost",81*a2/(648*F('.016'))+1296*a2/648)
# Deterministic R=3 real even polynomial. All coefficients below are complex Fourier convention, real valued.
def dotv(x,y):
    return sum(t*s for t,s in zip(x,y))
def diff(i,j):return tuple(x-y for x,y in zip(i,j))
def neg(i):return tuple(-x for x in i)
B=[k for k in product(range(-3,4),repeat=3) if 0<dotv(k,k)<=9]
eta={k:F((11*dotv(k,k)+k[0]*k[1]+k[2]**2)%7-3,10) for k in B}
assert all(eta[k]==eta[neg(k)] for k in B)
def mult(x,f):
    return {k:sum(x.get(diff(k,l),0)*f[l] for l in B) for k in B}
def inner(x,f):return sum(x[k]*f[k] for k in B)
pair=defaultdict(int);s=0
for k in B:
 for l in B:
    p=diff(k,l);pair[p]+=1;s+=eta.get(p,0)**2
assert s==sum(pair[k]*eta[k]**2 for k in B)
Z=mult(eta,eta)
A=inner(eta,eta)
D={k:Z[k]-eta[k]*inner(eta,Z)/A for k in B}
den=inner(D,D)
assert den>0 and inner(D,eta)==0
for q in [F(-13,7),F(0),F(5,4)]:
    b={k:-(q*Z[k]+q*q*eta[k])/6 for k in B}
    assert -6*inner(D,b)/den==q
    # Test joint norm before stationarity substitutions
    z=A+q*q
    eta4=sum(sum(eta.get(diff(k,l),0)*eta[l] for l in B)**2 for k in pair)
    eta3=inner(Z,eta)
    psi3=q**3+3*q*A+eta3
    psi4=q**4+6*q*q*A+4*q*eta3+eta4
    # Projected second component and the part outside the ball
    y={k:Z[k]+3*q*eta[k] for k in B}
    out=eta4-A*A-inner(Z,Z)
    assert inner(y,y)+out==psi4-z*z+2*q*psi3-2*q**4-q*q*A
print('R=3 all nonzero modes',len(B),'min pair count',min(pair[k] for k in B),'Gram residual',den)
print('PASS Galerkin projection, projected q drift, and joint norm')
q,m,x,A,t,H,U,V,W,K,F0,b0=symbols('q m x A t H U V W K F0 b0')
drift=H-q*(t+A/6)-q**3/18
k=t+x/6+(q*q+q*m+m*m)/18
assert expand(drift-(-k*(q-m)+H-q*(A-x)/6-m*(t+x/6)-m**3/18))==0
assert expand((W-U)*(-K*W-(A-x)*W/6+U)+K*W**2-
             ((1+K)*W*U-U**2+U*W*(A-x)/6-W**2*(A-x)/6))==0
s,r,w=symbols('s r w')
assert expand(K*(W**2)-K*W*U-U*W+U**2 + (W-U)*(-K*W+U))==0
rate=2+2/s
assert expand(3-2*rate+2/s)==-1-2/s
assert expand((t+(x+m*m+V)/6)*W-V*W/6 +m*W**2/6+W**3/18-
               W*(t+x/6+((m+W)**2+(m+W)*m+m*m)/18))==0
print('PASS drift centering, lag identities, observer rate, and spectral remainder')
