"""Frozen T4 trial: exact shell-orbit recurrence, true passive stationary
nonconservative central current moment, no trajectories. This is NOT observed KL.
"""
from itertools import product
from collections import Counter,defaultdict
from math import prod
from fractions import Fraction as F
from mpmath import iv
iv.dps=55;R=iv.mpf
W=[k for k in product(range(-3,4),repeat=3)if sum(a*a for a in k)<=9]
K={k:9*sum(a*a for a in k)for k in W};h=R('.001');lam=R('.94');eta=R('.83');Qstar=R('2.67010586735269');Z=R('.62632568')
def orbit(k):return tuple(sorted(map(abs,k)))
O=Counter(map(orbit,W));ko={o:9*sum(i*i for i in o)for o in O}
q={o:Qstar+ko[o]for o in O};ar={o:iv.sqrt(1-2*h*q[o])for o in O};o0=(0,0,0)
traits=Counter()
for i in W:
 for j in W:
  k=tuple(-a-b for a,b in zip(i,j))
  if k in K:traits[(orbit(i),orbit(j),orbit(k))]+=1
types={tuple(sorted(k))for k in traits};print('types',len(types));assert len(types)==53
f=lambda i,j,k:R('.01')*(ko[i]+ko[j]-ko[k])
c=sum(O[i]*R('.02')*ko[i]/q[i]for i in O)
A=R(0);T={key:R(0)for key in types}
for t in range(48):
 m={o:R(0)for o in O}
 for (i,j,k),count in traits.items():
  m[j]+=count*(f(i,j,k)-3*T[tuple(sorted((i,j,k)))])/q[i]/O[j]
 T1={}
 for key in types:
  i,j,k=key
  source=(f(i,j,k)*q[k]*ar[i]*ar[j]+f(j,k,i)*q[i]*ar[j]*ar[k]+f(k,i,j)*q[j]*ar[k]*ar[i])/3
  T1[key]=(1-lam+lam*ar[i]*ar[j]*ar[k])*T[key]+lam*h*(source+eta*((c-A)/6+(m[i]+m[j]+m[k])/3))
 A=(1-lam+lam*ar[o0])*A+lam*h*(q[o0]*c+eta*sum(O[i]*m[i]/q[i]for i in O))
 T=T1
z=A*A/q[o0]+6*sum(count*T[tuple(sorted((i,j,k)))]**2/(q[i]*q[j]*q[k])for (i,j,k),count in traits.items())
print('A48',A,'z48',z)
V={(i,j,k):f(i,j,k)-3*T[tuple(sorted((i,j,k)))] for i,j,k in traits}
VS={(i,j,k):(V[i,j,k]+V[j,k,i]+V[k,i,j])/3 for i,j,k in traits}
C0=-A+3*sum(O[i]*T[tuple(sorted((i,i,o0)))]/q[i]for i in O)
lap=6*sum(O[i]*T[tuple(sorted((i,i,o0)))]for i in O)
print('constant residual',C0,'lap',lap)
# Actual Gibbs density upper via tilted q=K+1.6+2s, certified old partition lower.
def estimate(s):
 w={i:R(ko[i])+R('1.6')+2*s for i in O}
 B=iv.exp(6*(R('.3')+s)**2)/Z*iv.sqrt(prod(((ko[i]+R('1.6'))/w[i])**O[i]for i in O))
 mean=C0+sum(O[i]*V[i,i,o0]/w[i]for i in O)
 var={k:R(0)for k in O}
 DV2=R(0);varF={k:R(0)for k in O}
 for (i,j,k),count in traits.items():
  var[k]+=2*count*V[i,j,k]**2/(w[i]*w[j]);varF[k]+=2*count*f(i,j,k)**2/(w[i]*w[j]);DV2+=4*count*V[i,j,k]**2/w[j]
 energy=mean**2+sum(var.values())
 qenergy=mean**2+sum((ko[k]+1)*var[k]for k in O)
 v=sum(O[i]/w[i]for i in O);HS=iv.sqrt(sum(var.values())/2)
 NL=v*(mean**2+10*HS**2+4*abs(mean)*HS)/2
 div2=lap**2/w[o0]
 # Integration-by-parts Stein identity E(VG-div V)^2=E V^T Hess V+tr(DV^2).
 vg=(iv.sqrt(B*(qenergy+NL+DV2))+iv.sqrt(B*div2))**2
 # Fourth norm of quadratic+constant vector: coordinatewise Wick cumulants,
 # <= |mean| + 15^(1/4)*quadratic centered L2.
 V4=B**R('.25')*(abs(mean)+R(15)**R('.25')*iv.sqrt(sum(var.values())))
 # Frobenius DV is Gaussian linear, probability L4 <=3^1/4 L2.
 dv4=B**R('.25')*R(3)**R('.25')*iv.sqrt(DV2)
 # Print selected projected energies under q* is diagnostic only; these static bounds are true.
 return dict(v2=B*energy,vg=vg,dv2=B*DV2,div2=B*div2,v4=V4,dv4=dv4)
prices=[estimate(R(j)/8) for j in range(17)]
p={k:min(x[k].b for x in prices)for k in prices[0]}
print('interval best actual passive static bounds',p)
def normR(p):
 r=R('1.8')+iv.sqrt(R('3.24')+12*p)
 return r*(iv.exp(R('.3')*r-r*r/24)/Z)**(R(1)/p)
def G(p):
 return iv.sqrt((p-1)*sum(O[i]*(ko[i]+1+normR(p//2))for i in O))
g2=G(2);g4=G(4);g6=G(6);g8=G(8)
# V(x).d: exact conditional second moment.
vlin=iv.sqrt(h*h*p['vg']+2*h*p['v2'])
# .5 d^T DV d: noncentral Gaussian decomposition.
vquad=h*iv.sqrt(2*p['dv2']+p['div2'])+iv.sqrt(2*h**3)*p['dv4']*g4+h*h/2*p['dv4']*g8**2
# V_quad(d).d cubic symmetric tensor; use Parseval and Gaussian Wick.
row={i:R(0)for i in O}
for (i,j,k),count in traits.items():row[i]+=count*VS[i,j,k]**2/O[i]
op=iv.sqrt(max(v.b for v in row.values()))
sym2=sum(row[i]*O[i]for i in O)
tr=sum(O[i]*VS[i,i,o0]for i in O)
pure=(2*h)**R('1.5')*iv.sqrt(6*sym2+9*tr**2)
mixed2=3*iv.sqrt(2*h)*op*h*h*g4**2
mixed1=3*(2*h)*h*iv.sqrt(2*op**2*g2**2+tr**2*(1+normR(1)))
# |G0| L2² <= 1+R/2 (using looser above R).
det=op*h**3*g6**3
vcu=(pure+mixed2+mixed1+det)/2
edge=vlin+vquad+vcu
print('actual passive nonconservative edge L2 component bounds',vlin.b,vquad.b,vcu.b,'total',edge.b)
print('16-edge reversible antisymmetric sum variance upper', (16*edge**2).b,'naive n²',(256*edge**2).b)
# Much sharper: actual accepted edge measure is reversible, so endpoint
# average squared <= average endpoint squares, no Taylor drift products.
ev=h*h*p['vg']+2*h*p['v2']
print('reversible accepted edge squared upper',ev.b,'16-step antisymmetric current variance upper',(16*ev).b,'n² naive',(256*ev).b)
# Direct visible-component current: both A/B have one real conjugate pair in
# same three orbit shells; projected *path* current is not observed direction.
camera=[orbit(k)for k in [(1,0,0),(-1,-1,0),(2,1,0)]]
frac={i:R(2*camera.count(i))/O[i]for i in O}
lapP=6*sum(O[i]*frac[i]*T[tuple(sorted((i,i,o0)))]for i in O)
def visible(s):
 w={i:R(ko[i])+R('1.6')+2*s for i in O}
 B=iv.exp(6*(R('.3')+s)**2)/Z*iv.sqrt(prod(((ko[i]+R('1.6'))/w[i])**O[i]for i in O))
 var={k:R(0)for k in O};DV=R(0)
 for (i,j,k),n in traits.items():
  var[k]+=2*n*frac[k]*V[i,j,k]**2/(w[i]*w[j]);DV+=4*n*frac[k]*V[i,j,k]**2/w[j]
 v2=sum(var.values());v=sum(O[i]/w[i]for i in O)
 qenergy=sum((1+ko[k])*var[k]for k in O)
 NL=v*5*v2/2 # .5 E field² V_P(field)² <= .5*v*10HS²
 # HS²=v2/2 and cubic nonzero modes have no constant.
 div=lapP**2/w[o0]
 vg=(iv.sqrt(B*(qenergy+NL+DV))+iv.sqrt(B*div))**2
 return B*v2,vg
zv=[visible(R(j)/8)for j in range(17)]
pv2=min(x[0].b for x in zv);pvg=min(x[1].b for x in zv)
print('both camera shells direct visible current static energy',pv2,'dotG',pvg,'16-step variance', (16*(h*h*pvg+2*h*pv2)).b)
