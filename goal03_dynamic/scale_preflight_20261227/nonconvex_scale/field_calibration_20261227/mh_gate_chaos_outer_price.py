"""Interval price for high-shell Gaussian Hermite gate residual under original
passive proposals, transferring bounded path payoffs via existing H(.55) audit.
No random acquisitions. Passive-centred approximant evaluated on true path.
"""
from collections import Counter,defaultdict
from itertools import product
from math import factorial,comb,prod
from fractions import Fraction as F
from mpmath import iv
iv.dps=60;I=iv.mpf
h=I('.001');N=123
W=[k for k in product(range(-3,4),repeat=3)if sum(i*i for i in k)<=9]
Q={k:1+9*sum(i*i for i in k)for k in W}
S=[k for k in W if Q[k]==82];v=2*h*len(S)
def plus(k,l):return tuple(a+b for a,b in zip(k,l))
def neg(k):return tuple(-a for a in k)
def rat(q):return I(q.numerator)/q.denominator
C={0:Counter({(0,0,0):1})}
for d in range(1,5):
 c=Counter()
 for k,m in C[d-1].items():
  for l in S:c[plus(k,l)]+=m
 C[d]=c
assert len(W)==N and len(S)==30 and C[4][(0,0,0)]==3906
# Exact fourth moment of spatial integral of :zeta^4:, sum all four-vertex
# Wick graphs (opposite edge multiplicities match).
Z4=0
for a,b,c,mult in [(4,0,0,3),(3,1,0,6),(2,2,0,3),(2,1,1,3)]:
 if a==4:flow=C[4][(0,0,0)]**2
 elif not c:flow=sum(C[a][k]**2*C[b][k]**2 for k in C[b])
 else:
  # e13=p, e14=q, e23=r; e12=−p−q, e24=e12−r, e34=p+r.
  flow=sum(C[2][plus(p,q)]*C[2][plus(p,r)] for p,q,r in product(S,repeat=3) if plus(neg(plus(p,q)),neg(r))in C[1])
 ways=factorial(4)**4//(factorial(a)*factorial(b)*factorial(c))**2
 Z4+=mult*ways*flow
var4=24*(2*h)**4*C[4][(0,0,0)]
mom4=(2*h)**8*Z4
print('pure quartic local chaos variance',var4,'fourth moment',mom4,'kurtosis',mom4/var4**2)
chi=lambda p:I(prod(range(1,p,2)))**(I(1)/p)
sx2=sum(I(1)/Q[k]for k in W)
linear_mu2=sum((1-h*Q[k])**2/Q[k]for k in W)+2*h*(N-len(S))
def mu(p):
 # Gaussian convex order for linear functionals of (x,low innovation).
 # Nonlinear projected cubic evaluated pointwise by Fourier projector Cauchy.
 return iv.sqrt(linear_mu2)*chi(p)+h*iv.sqrt(N)/6*(iv.sqrt(sx2)*chi(3*p))**3
def xnorm(p):return iv.sqrt(sx2)*chi(p)
# a_j conditional L2 in high Gaussian; then Lp over source and low proposal.
c2max=max(sum(C[2][plus(k,neg(l))]for k in W)for l in W)
c3max=max(C[3][k] for k in W);c3count=sum(C[3][k]for k in W)
def A(j,p):
 if j==0:return mu(3*p)**3+3*v*mu(p)
 if j==1:return 3*iv.sqrt(v)*(mu(2*p)**2+v)
 if j==2:return 3*iv.sqrt(2*(2*h)**2*c2max)*mu(p)
 if j==3:return iv.sqrt(6*(2*h)**3*c3count)
 raise ValueError
def local3(p):
 # c3 = B mu − x/12. Use modewise linear Gaussian convex order, then cubic L2.
 B={k:I(1)/6-h*82/4-h*Q[k]/12 for k in W}
 # Norm of weighted vector of linear modes: weighted Minkowski in Lp².
 linear=chi(p)*iv.sqrt(sum(C[3][k]*((B[k]*(1-h*Q[k])-I(1)/12)**2/Q[k]+2*h*B[k]**2*(Q[k]!=82))for k in W))
 # Bound weighted norm of projected cubic by coefficient max times L2 physical x³/6.
 coeff=max((I(C[3][k])*B[k]**2).b for k in W)
 nonlinear=h*iv.sqrt(coeff)*xnorm(3*p)**3/6
 return iv.sqrt(6*(2*h)**3)*(linear+nonlinear)
def out(p):
 nl=defaultdict(lambda:I(0))
 for j in range(4):
  for k in range(4):
   for r in range(min(j,k)+1):
    d=j+k-2*r
    if d<3:continue
    if (j,k,r)==(0,3,0)or(j,k,r)==(3,0,0):
      z=iv.sqrt(6*(2*h)**3*c3max)*A(0,p)
    else:
      coeff=factorial(r)*comb(j,r)*comb(k,r)*iv.sqrt(I(factorial(d))/(factorial(j)*factorial(k)))
      # A3 constant: do not double outer moment on other factor.
      z=coeff*A(j,p if k==3 else 2*p)*A(k,p if j==3 else 2*p)
    nl[d]+=z
 c4=abs(I(1)/24-h*82/12)
 l3=local3(p)
 if p==2:
    # Minkowski outer L2 and exact high orthogonality.
    l4=c4*iv.sqrt(var4)
    d=[(l3 if i==3 else l4 if i==4 else I(0))+h/144*nl[i] for i in range(3,7)]
    res=iv.sqrt(sum(x*x for x in d))
 else:
    l4=c4*mom4**I('.25') if p==4 else c4*iv.sqrt(var4)*(p-1)**2
    res=I(p-1)**I('1.5')*l3+l4+sum(I(p-1)**(I(i)/2)*h/144*nl[i] for i in range(3,7))
 return res,l3,l4,nl
def up(x):
 s=10**15
 return str(F(int((x*s).b)+1,s))
for p in (2,4,8):
 r,l3,l4,nl=out(p)
 print('p',p,'gate remainder Lp upper',r.b,'L2-of-local3 outer',l3.b,'local4 Lp',l4.b)
 print('nonlocal chaos outer prices',{i:str(a.b) for i,a in nl.items()})
 if p==4:
    H2=iv.exp(I('.55'))*r*r
    tv=I('.000000006421563')
    for cap in ['.002','.005','.01']:
      c=I(cap)
      v2=H2+c*c*tv
      print('cap',cap,'actual clipped R² per step <=',v2.b,'16 step sum', (16*v2).b)

# Second route: integrate high Gaussian proposal innovation BEFORE likelihood
# transfer. On H(.55) current drift force is clipped by scalar beta in [0,1].
# Its approximation L2 is centred at that exact conditional mean (including beta).
# Under passive source law plus independent lower Gaussian innovations, beta is
# allowed to depend on past: use uniform full-force bound in point/Fourier norms.
g=I('.02');gradvar=N-sx2
def fnorm(p):
 return g*gradvar*chi(2*p)**2
def mu(p):
 return iv.sqrt(linear_mu2)*chi(p)+h*iv.sqrt(N)*(xnorm(3*p)**3/6+fnorm(p))
def local3(p):
 B={k:I(1)/6-h*82/4-h*Q[k]/12 for k in W}
 linear=chi(p)*iv.sqrt(sum(C[3][k]*((B[k]*(1-h*Q[k])-I(1)/12)**2/Q[k]+2*h*B[k]**2*(Q[k]!=82))for k in W))
 coeff=max((I(C[3][k])*B[k]**2).b for k in W)
 nonlinear=h*iv.sqrt(coeff)*(xnorm(3*p)**3/6+fnorm(p))
 return iv.sqrt(6*(2*h)**3)*(linear+nonlinear)
def outer_conditional_sigma(p):
 nl=defaultdict(lambda:I(0))
 for j in range(4):
  for k in range(4):
   for r in range(min(j,k)+1):
    d=j+k-2*r
    if d<3:continue
    if (j,k,r)==(0,3,0)or(j,k,r)==(3,0,0):
      z=iv.sqrt(6*(2*h)**3*c3max)*A(0,p)
    else:
      coeff=factorial(r)*comb(j,r)*comb(k,r)*iv.sqrt(I(factorial(d))/(factorial(j)*factorial(k)))
      z=coeff*A(j,p if k==3 else 2*p)*A(k,p if j==3 else 2*p)
    nl[d]+=z
 l3=local3(p);l4=abs(I(1)/24-h*82/12)*iv.sqrt(var4)
 terms=[(l3 if i==3 else l4 if i==4 else I(0))+h/144*nl[i]for i in range(3,7)]
 return iv.sqrt(sum(x*x for x in terms)),terms
o,terms=outer_conditional_sigma(4)
cost=iv.exp(I('.55'))*o**2
print('active conditional-high-integrated sigma outer L4',o.b,'by-degree outer L4',[str(t.b)for t in terms])
print('H(.55) E R² via source prefix only',cost.b)
for cap in ['.002','.005','.01']:
 c=I(cap);tv=I('.000000006421563')
 v2=cost+c*c*tv
 print('true clipped R² with cap-centred gate',cap,'per-proposal',v2.b,'16-step sum',(16*v2).b)
# Directed mathematical reference: tilt accepted density by
# w=clip((abs(L)-abs(L2))/2,-c/2,c/2), self-loop w=0, normalize at source.
# D(K||K_ref)=log E exp(w)−E w <= .5 exp(c) E w².
# This is NOT direction KL of the movie, only reference-comparison KL.
for sc in ['.001','.002','.005','.01']:
 c=I(sc);bounded=cost+c*c*I('.000000006421563')
 if c*c<bounded:bounded=c*c
 print('directed reference KL comparison (nat) c',sc,'16 steps',(2*iv.exp(c)*bounded).b)
