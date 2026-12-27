"""Strict moment, cap and log-Jacobian upper for joint odd-kz hidden path map.
All inputs from verified old collaborator signed archive; no new sampling.
Usage: python -B mh_odd_plane_transport_price.py /path/to/TIRG_Phase03_signed
"""
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
from itertools import product
from functools import cache
from math import factorial, floor
from scipy.special import ndtri
import sys
assert len(sys.argv)==2
archive=Path(sys.argv[1]).resolve();sys.path.insert(0,str(archive/'src'))
import current as C # real source radii, original H(.9) protected TV.
iv=C.iv;R=C.R;h=C.h;tv=C.pref[64][1];sqrt=C.sqrt;exp=iv.exp
W=[k for k in product(range(-3,4),repeat=3)if sum(i*i for i in k)<=9];K={k:9*sum(v*v for v in k)for k in W};H=[k for k in W if k[2]%2]
assert len(H)==52
def rr(f):return R(f.numerator)/f.denominator
Lw=Counter()
for i in H:
 for j in H:
  m=tuple(a-b for a,b in zip(i,j))
  if m in K:Lw[m]+=(F(1,50)*(K[j]+K[m]-K[i]))**2
coef=max(v/K[m]for m,v in Lw.items()if K[m]);assert coef==F('.864')
print('joint hidden linear block dimension',len(H),'exact Frobenius^2 / J coefficient',coef)
cap=R(16);Jmin=cap*cap/rr(coef)
d=(Jmin-123-123*iv.log(Jmin/123))/2
# Passive gradient energy is dominated by chi-square 123 (convex Gaussian tilt);
# H(.9) source prefix L2 <= exp(.9), and physical path TV once.
# Sharper even-event normal completion instead of generic L2:
p0=exp(-d)
def Q(x,n):
 a,b,c,d0=R(0),R(1),R(1),x
 for i in range(1,n+1):a,b,c,d0=b,x*b+i*a,d0,x*d0+i*c
 return b*exp(-x*x/2)/(d0*sqrt(2*iv.pi))
q0=R(floor(-ndtri(float((p0/2).b))*1e7)-1)/10**7
assert 2*Q(q0,31)>p0
bad=tv
for i in range(48,65):
 s=sqrt(R(i)*R('.9')/32);assert q0>s
 bad+=Q(q0-s,18)+Q(q0+s,18)
print('J cap threshold',Jmin,'true cap exception all 17 states',bad.b)
# exact Gaussian weighted squared-length moments under bare Q=K+1.
# Real conjugate pair has two independent reals, each same weight.
weights=[rr(Lw[m])/R(K[m]+1)for m in W]
@cache
def Lmom(p):
    assert p%2==0
    j=p//2
    cs=[R(1)]
    for k in range(1,j+1):cs.append(sum(2**(l-1)*sum(a**l for a in weights)*cs[k-l]for l in range(1,k+1))/k)
    return factorial(j)*cs[j]
def er(i):return C.radius(i)[0] if i<64 else C.dens(R('.9')/32,C.radius(63))[0]
def LM(i,p):
    if p%2:return sqrt(LM(i,p-1)*LM(i,p+1))
    return min((cap**p).b,(Lmom(p)+er(i)*sqrt(Lmom(2*p))).b)
# f_H vector centered Gaussian quadratic; exact total second moment under
# Q=K+1.6, bound vector fourth via 15^(1/2)*second, Gibbs envelope.
fvar=F(0)
for i in H:
 for j in W:
  m=tuple(a-b for a,b in zip(i,j))
  if m in K:fvar+=2*(F(1,100)*(K[j]+K[m]-K[i]))**2/((K[j]+F('1.6'))*(K[m]+F('1.6')))
B=exp(R('.54'))/R('.62632568')
print('odd force variance gamma',rr(fvar),'true static second upper',(B*rr(fvar)).b)
ff=R(0)
for i in range(48,65):
 w=R('.5')if i in (48,64)else R(1)
 ff+=w*(B+er(i)*sqrt(15*B))*rr(fvar)
# xplus is original; c recurrence centered: max c <= h/4 sum(||f_i||+||f_j||) /
# (1 - mh cap/2). On original full-force good event cap||f||<=7.5,
# max c<= .06/.68; truncated payoff transferred under old TV.
cm=R('.06')/(1-16*h*cap/2)
c2=h*h*16*ff/(4*(1-16*h*cap/2)**2)+cm*cm*tv
print('true clipped max shift square upper',c2.b,'force-good max shift',cm.b)
# Determinant ratio: exact products, first-order trace =0.
# Jplus/Jminus = det(I+B1...Bm)/det(I+B_{m-1}...B0)
# M bounds sum h Frobenius norms over all source states (compressed distinct).
Mmax=17*h*cap
assert exp(Mmax)<3
u1=(exp(Mmax)-1)/Mmax;u2=(exp(Mmax)-1-Mmax)/Mmax**2
u3=(exp(Mmax)-1-Mmax-Mmax**2/2)/Mmax**3
r3=u3/2+(2*u2+u2**2*Mmax)/8+u1**3/(24*(1-(exp(Mmax)-1)/2))
# For each of the two products, logdet remainder <= r3 M^3.
# Quadratic difference is h²/8 tr((Lm-L0)(2Sinterior-Lm-L0)).
# Cauchy RMS use actual H source moment (not independent).
rms0=sqrt(LM(48,2));rms1=sqrt(LM(64,2))
delta=rms0+rms1
other=2*sum(sqrt(LM(i,2))for i in range(49,64))+delta
quad=h*h/8*delta*other
M3=h**3*17**2*sum(LM(i,3)for i in range(48,65))
J=quad+2*r3*M3
# bounded absolute log-Jacobian on ALL paths, from same deterministic formula.
Jcap=h*h/8*(2*cap)*(2*16*cap)+2*r3*Mmax**3
print('actual H expected abs Jacobian price quadratic and high remainder',quad.b,(2*r3*M3).b)
print('true absolute log-Jacobian expectation upper',(J+Jcap*tv).b,'deterministic abs cap',Jcap.b)

# Volume-balancing log-scale gamma=log Jratio/(2d(m+1)).
# Uniform deterministic bound by exact same series for all compressed lengths.
gammas=[]
for m in range(1,17):
 M=(m+1)*h*cap
 u1=(exp(M)-1)/M;u2=(exp(M)-1-M)/M**2;u3=(exp(M)-1-M-M**2/2)/M**3
 r3=u3/2+(2*u2+u2**2*M)/8+u1**3/(24*(1-(exp(M)-1)/2))
 jc=h*h/8*(2*cap)*(2*m*cap)+2*r3*M**3
 gammas.append((jc/(2*len(H)*(m+1))).b)
gam=max(gammas)
print('balanced determinant exactly cancels; deterministic max |log scale|',gam)
