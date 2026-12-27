"""Original MH +/- proposal gate displacement with common source and innovation.
Only deterministic Wick enumerations / protected legacy source density bounds.
Scope: same physical source, NOT differently filtered source coupling.
"""
from pathlib import Path
from itertools import product
from functools import cache
from fractions import Fraction as F
from math import factorial,comb,prod
import sys
from mpmath import iv
assert len(sys.argv)==2
root=Path(sys.argv[1]).resolve()
src=root/'shell_dec/price.py';ns={'__file__':str(src)}
exec(compile(src.read_text().split('for k in (1,3,5):')[0],str(src),'exec'),ns)
R=ns['R'];sqrt=iv.sqrt;iv.dps=45
h=R('.001');a=2*h;g=R('.02');W=ns['W'];Q=ns['Q'];n=len(W)
up=ns['up'];vec=ns['vec'];graph=ns['graph'];rootp=ns['root']
bare={k:1/R(Q[k])for k in W}
gam={k:1/(R(Q[k])+R('.6'))for k in W}
ell={k:(1-h*Q[k])**2*gam[k]+a for k in W}
ell_bare={k:(1-h*Q[k])**2*bare[k]+a for k in W}
diff_bare={k:h*h*Q[k]+a for k in W}
def add(k,l):return tuple(i+j for i,j in zip(k,l))
def neg(k):return tuple(-i for i in k)
def dot(k,l):return sum(i*j for i,j in zip(k,l))
def fc(k,l):return -9*g*dot(k,l)
z=(0,0,0)
pairs=[(i,j,add(i,j))for i in W for j in W if add(i,j)in Q]
triples=[(i,j,k,add(s,k))for i,j,s in [(i,j,add(i,j))for i in W for j in W]for k in W if add(s,k)in Q]
# Exact covariance-weighted quadratic f and cubic N=Pi x^3/6, in point or vector norm.
@cache
def fconst(power):
 mean=sum(fc(k,neg(k))*gam[k]for k in W)
 var=2*sum(fc(i,j)**2*gam[i]*gam[j]*Q[k]**(2*power)for i,j,k in pairs)
 return mean,sqrt(var)
@cache
def nconst(kind,power):
 cov=gam if kind=='x' else ell
 linear=sum(cov.values())/2
 s1=linear*sqrt(sum(cov[k]*Q[k]**(2*power)for k in W))
 s3=sqrt(sum(cov[i]*cov[j]*cov[k]*Q[s]**(2*power)for i,j,k,s in triples)/6)
 return s1,s3
# Hermite rank-one even moment upper for homogeneous chaos via full Wick graphs.
@cache
def hp(q,p):
 assert p%2==0
 # Polynomial He_q^p; signed exact Gaussian integral.
 H=[0]*(q+1)
 for r in range(q//2+1):H[q-2*r]=(-1)**r*factorial(q)//(2**r*factorial(r)*factorial(q-2*r))
 T=[1]
 for _ in range(p):
    A=[0]*(len(T)+q)
    for i,c in enumerate(T):
     for j,d in enumerate(H):A[i+j]+=c*d
    T=A
 m=sum(c*prod(range(1,i,2))for i,c in enumerate(T)if i%2==0)
 assert m>0
 return rootp(R(m),p)/sqrt(R(factorial(q)))
@cache
def tilt(p):return R('2.74')**(R(1)/p)
@cache
def chi(p):return hp(1,p)
@cache
def f(p,power=0):
 mean,var=fconst(power)
 return tilt(p)*(abs(mean)+hp(2,p)*var)
@cache
def N(p,kind='x',power=0):
 s1,s3=nconst(kind,power)
 return tilt(p)*(chi(p)*s1+hp(3,p)*s3)
# Pointwise or spatial Lr norm under outer Lp (p>=r), and vector weighted
# norms for f,N, both controlled componentwise by the same Wick variances.
@cache
def Y(p):return sqrt(sum(ell_bare.values()))*chi(p)+h*N(p)
@cache
def diff(p):return sqrt(sum(diff_bare.values()))*chi(p)+h*N(p)
@cache
def QY(p):return vec([ell_bare[k]*Q[k]**2 for k in W],p)+h*N(p,'x',1)
@cache
def Ny(p):
 return N(p,'ell')+h/2*(sqrt(sum(ell_bare.values()))*chi(3*p))**2*N(3*p)+h*h/2*sqrt(sum(ell_bare.values()))*chi(3*p)*N(3*p)**2+h**3/6*N(3*p)**3
# Leading signed harmonic cubic:
# Hc=<Q²[(1-hQ)x+sqrt(a)xi], f(x)>. Exact joint Wick variance and linear contraction.
tri0=[(i,j,k)for i,j,s in pairs for k in [neg(s)]]
def c0(i,j,k):return Q[k]**2*(1-h*Q[k])*fc(i,j)
def sym(i,j,k):return (c0(i,j,k)+c0(i,k,j)+c0(j,k,i))/3
s3x=sqrt(6*sum(sym(i,j,k)**2*gam[i]*gam[j]*gam[k]for i,j,k in tri0))
s1x=(1-h)*fconst(0)[0]*sqrt(gam[z])
# Noise coordinates independent; f variance and mean weighted by Q².
m2,v2=fconst(2)
s3noise=sqrt(a)*v2;s1noise=sqrt(a)*m2
s3=sqrt(s3x*s3x+s3noise*s3noise);s1=sqrt(s1x*s1x+s1noise*s1noise)
print('signed harmonic Gaussian L2 third and first chaos',up(s3,12),up(s1,12),'x and noise third',up(s3x,12),up(s3noise,12))
@cache
def harm(p):return tilt(p)*(hp(3,p)*s3+chi(p)*s1)
@cache
def d(p):return h*f(p)
@cache
def E(p):return Y(3*p)*d(3*p)**2/2 # even nonlinear gradient adjustment
@cache
def O(p):return Y(3*p)**2*d(3*p)/2+d(3*p)**3/6 # odd nonlinear gradient adjustment
@cache
def odd(p):
 main=h*h/2*(harm(p)+h*N(2*p,'x',1)*f(2*p,1))
 rem=h/2*(QY(2*p)*O(2*p)+(Ny(2*p)+E(2*p))*(h*f(2*p,1)+O(2*p)))
 defect=diff(4*p)**2*(2*Y(4*p)+sqrt(sum(bare.values()))*chi(4*p))*d(4*p)/12+(2*Y(4*p)+sqrt(sum(bare.values()))*chi(4*p))*d(4*p)**3/12
 return main+rem+defect,main,rem,defect
@cache
def even(p):
 G=QY(2*p)+Ny(2*p)
 term=h/4*(2*G*E(2*p)+E(2*p)**2+(h*f(2*p,1)+O(2*p))**2)
 defect=Y(4*p)*diff(4*p)*d(4*p)**2/4+d(4*p)**4/24
 return term+defect
# Passive source moments, used under actual even source prefix with clipped/payoff TV.
for p in (2,4,8,12,16):
 D,main,rem,defect=odd(p)
 print('p',p,'odd',up(D,13),'harmonic',up(main,13),'nonlinear',up(rem,13),'defect',up(defect,13),'even',up(even(p),13))
sys.path.insert(0,str(root/'src'));import current as C
iv.dps=45
er=max(C.radius(i)[0].b for i in range(48,64));tv=max(C.pref[i][1].b for i in range(48,64))
# Bounded function F= min(1, |even| + odd²/2) for smooth term:
def smooth(p):return even(p)+odd(2*p)[0]**2/2
# Gate-even magnitude <= min(1, smooth + tau_D(L0)/2), D=odd+abs(even).
# Split tau at fixed eta under same-source passive proposal (allowed by prior
# original gate estimate, whose source/innovation majorants include active f).
# Clipped tail fee min(1,(D-eta)_+/2)^2: for power p>=2 maximize (D-eta)^2/D^p.
# Bound true E by even source radius and TV; pay source conditional x, xi independent.
def tail_scalar(eta,p,r):
 # bound E min(1,(D-eta)/2)_+^r using passive Lp (p>r)
 Dp=odd(p)[0]+even(p)
 fac=R(r)**r*R(p-r)**(p-r)/(R(p)**p*2**r*eta**(p-r))
 return min(R(1).b,(fac*Dp**p).b)
def tail(eta):
 v2=min(tail_scalar(eta,p,2)for p in (4,6,8,10,12,14,16))
 v4=min(tail_scalar(eta,p,4)for p in (6,8,10,12,14,16))
 return min(R(1).b,(v2+er*sqrt(v4)+tv).b)
Sm=min(R(1).b,(smooth(2)**2+er*smooth(4)**2+tv).b)
print('true clipped smooth L2 upper',up(sqrt(Sm),15))
t2={'0.00001':'5.227243e-12','0.00003':'4.8057931e-11','0.0001':'5.72797453e-10','0.0003':'6.118262999e-9','0.001':'1.02007029997e-7','0.003':'1.708174551542e-6'}
for estr,q in t2.items():
 eta=R(estr);tail2=tail(eta);price=(sqrt(Sm)+sqrt(R(q))/2+sqrt(tail2))**2
 print('eta',estr,'actual same-source even alpha L2² upper',up(price,15),'16 sum micro',up(16*price*10**6,8),'bounded gate-tail L2',up(sqrt(tail2),13))
