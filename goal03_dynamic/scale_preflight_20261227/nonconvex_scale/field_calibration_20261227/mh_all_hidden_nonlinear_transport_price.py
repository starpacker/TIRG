"""Exact force derivative enumeration and true original source cap/shift prices.
No new samples. Uses collaborator signed protected source moments.
Usage: python -B script /path/to/TIRG_Phase03_signed
"""
from itertools import product
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from math import floor
from scipy.special import ndtri
import sys
assert len(sys.argv)==2
sys.path.insert(0,str(Path(sys.argv[1]).resolve()/'src'))
import current as C
R=C.R;iv=C.iv;sqrt=C.sqrt;exp=iv.exp;h=C.h;tv=C.pref[64][1]
W=[k for k in product(range(-3,4),repeat=3)if sum(i*i for i in k)<=9];K={k:9*sum(i*i for i in k)for k in W}
def rr(a):return R(a.numerator)/a.denominator
coef=[]
for cam in ([(1,0,0),(-1,-1,0),(1,2,0)],[(1,0,0),(-1,-1,0),(2,1,0)]):
 V=set(cam+[tuple(-a for a in k)for k in cam]);H=[k for k in W if k not in V]
 cnt=Counter()
 for k in H:
  for i in W:
   m=tuple(a-b for a,b in zip(k,i))
   if m in K:cnt[m]+=(F(1,50)*(K[i]+K[m]-K[k]))**2
 coef.append(max(v/K[m]for m,v in cnt.items()if K[m]))
assert coef==[F(1233,625)]*2
Jcap=R(500);L=sqrt(rr(coef[0])*Jcap)
kap=16*h*L/2;lip=kap/(1-kap);assert kap<R('.5')
# Old force bound D=16h||f||² <= c_* J².
Fcoeff=sqrt(R('.0000704')/(16*h));Fmax=Fcoeff*Jcap
cmax=16*h*Fmax/2
# Deterministic condition ensuring both original and reverse transported source
# stay INSIDE the cap ellipsoid, so all hidden direct active terms cancel exactly.
Jgood=R(300);Jrev=(sqrt(Jgood)+18*cmax)**2
assert Jrev<Jcap
print('hidden coefficient exact',coef[0],'Lipschitz',L.b,'kappa',kap.b,'map displacement Lipschitz',lip.b)
print('deterministic shift max',cmax.b,'reverse J upper if source J<=300',Jrev.b)
# Prob actual 17 source states >300, even event normal completion.
def Q(x,n):
 a,b,c,d=R(0),R(1),R(1),x
 for i in range(1,n+1):a,b,c,d=b,x*b+i*a,d,x*d+i*c
 return b*exp(-x*x/2)/(d*sqrt(2*iv.pi))
p0=exp(-(Jgood-123-123*iv.log(Jgood/123))/2)
q0=R(floor(-ndtri(float((p0/2).b))*1e7)-1)/10**7
assert 2*Q(q0,31)>p0
bad=tv
for i in range(48,65):
 s=sqrt(R(i)*R('.9')/32);assert q0>s
 bad+=Q(q0-s,18)+Q(q0+s,18)
print('both source and mapped within Jcap, actual exception upper',bad.b)
gg=sum(1-1/u for u in C.Q);sd=C.sd;m2=gg*gg+sd*sd
j4=4*sqrt(m2)+sqrt(16*m2+sd**4)
ff=R(0)
for i in range(48,65):
 er=C.radius(i)[0]if i<64 else C.dens(R('.9')/32,C.radius(63)[0:2])[0]
 M2=gg*gg+2*gg*er*sd+sd*sd+er*j4
 w=R('.5')if i in (48,64)else R(1)
 ff+=w*Fcoeff**2*M2
c2=h*h*16*ff/(4*(1-kap)**2)+cmax*cmax*tv
print('true full simultaneous max displacement squared upper',c2.b)
# Better good event when force cap not exceeded and original in Jcap:
print('actual force-good max c <=', (16*h*R('7.5')/(2*(1-kap))).b)

# Causal triangular alternative: no Jacobian and no implicit solve. Both
# physical x+ and backward-reconstructed x- stay in Jcap if original
# source J<=350 plus original force <=7.5 across the 17 states.
Jgood2=R(350);Fgood=R('7.5');cgood=16*h*Fgood
factor=sum((1+h*L)**j for j in range(16))
cbgood=h*(Fgood+L*cgood)*factor
dgood=cgood+cbgood
Jback=(sqrt(Jgood2)+9*dgood)**2
assert Jback<Jcap
print('causal force-good max forward/back shift, relative, reverse J',*[x.b for x in (cgood,cbgood,dgood,Jback)])
p02=exp(-(Jgood2-123-123*iv.log(Jgood2/123))/2)
q02=R(floor(-ndtri(float((p02/2).b))*1e7)-1)/10**7;assert 2*Q(q02,31)>p02
# Force-cap event p90 from original protected table, same even transfer.
pf=C.act[90][0];qf=R(floor(-ndtri(float((pf/2).b))*1e7)-1)/10**7;assert 2*Q(qf,31)>pf
bad2=tv
for i in range(48,65):
 s=sqrt(R(i)*R('.9')/32);assert min(q02,qf)>s
 bad2+=Q(q02-s,18)+Q(q02+s,18)+Q(qf-s,18)+Q(qf+s,18)
print('causal true two-sided Jcap exception upper',bad2.b)
# L2(H) source force bounds for clipped active force with J<=Jcap projection.
# Use Minkowski over actual source history, no independence assumption.
F2=[]
for i in range(48,65):
 er=C.radius(i)[0]if i<64 else C.dens(R('.9')/32,C.radius(63))[0]
 F2.append(sqrt(Fcoeff**2*(gg*gg+2*gg*er*sd+sd*sd+er*j4)))
cL=h*sum(F2[:16]);cbL=h*sum((1+h*L)**(j-1)*(F2[j]+L*cL)for j in range(1,17))
# Both forward and reconstructed reverse capped maps have deterministic
# max shifts <=16h Fmax (full cap). Transfer clipped squares via TV.
cm=16*h*Fmax
print('causal actual max fwd square upper',(cL**2+cm**2*tv).b)
print('causal actual max back square upper', (min(cbL**2,cm**2)+cm**2*tv).b)
