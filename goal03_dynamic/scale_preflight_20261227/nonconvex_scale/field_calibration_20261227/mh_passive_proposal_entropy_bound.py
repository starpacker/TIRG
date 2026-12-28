"""Directed finite-h bound on actual passive proposal reversal entropy via Gibbs IBP.
No numerical samples. Valid for original quartic Fourier model before common MH acceptance.
"""
from fractions import Fraction as F
from mpmath import iv
from math import nextafter,inf
from pathlib import Path
import json
from mh_passive_proposal_entropy import W,K,Q,Nmode,wgt,trip
iv.dps=45;I=iv.mpf
def fi(q):return I(q.numerator)/q.denominator
def up(q):return nextafter(float(q.b),inf)
h=fi(F(1,1000));a=F(7,10);v=[1/(F(int(q))+a)for q in Q];m=sum(v)
# rigorous Z lower in previous partition proof
cap=iv.exp(fi(F(3,2)*a*a))/I('0.7532717187253563')
N=I(Nmode);Qmax=I(int(max(Q)));sumQ=I(int(sum(Q)));sumQ2=I(int(sum(Q*Q)));sumQ3=I(int(sum(Q**3)))
ER=cap*fi(m);Ex4=cap*fi(3*m*m);Ex6=cap*fi(15*m**3)
# H=Q+M_phi²/2, trace compression Jensen for positive M; trace weighted triple counts for derivative tensor.
traceH3=sumQ3+I('1.5')*sumQ2*ER+I('.75')*Qmax*N*Ex4+I('.125')*N*Ex6
D3=cap*fi(sum(int(k)*s for k,s in zip(wgt,v)))
C3=traceH3/4+5*D3/12
# Physical G_field=(Q+m/2)φ + proj(:φ³:)/6 under shifted Gaussian.
varlin=sum((F(int(q))+m/2)**2*s for q,s in zip(Q,v));cub=iv.sqrt(fi(m**3/6))
def normreal(p,var):
 fac=1
 for j in range(1,p,2):fac*=j
 return iv.sqrt(var)*I(fac)**(I(1)/p)
def xnorm(p):return cap**(I(1)/p)*normreal(p,fi(m))
def gnorm(p):return cap**(I(1)/p)*(normreal(p,fi(varlin))+I(p-1)**I('1.5')*cub)
# ||G||_mu,2²=E tr H, actual Gibbs IBP
g2sq=sumQ+N/2*ER;g2=iv.sqrt(g2sq);x2=iv.sqrt(ER);x6=xnorm(6);g6=gnorm(6);g4=gnorm(4)
A=Qmax*g2+x6*x6*g6/2+N*x2
B=x6*g6*g6/2+N*g2
C=g6**3/6
D=N*iv.sqrt(N)+iv.sqrt(N)*xnorm(4)*g4
E=iv.sqrt(N)*g4*g4/2
C5=B*B/4+A*C/2+D*E+I(int(max(wgt)))*g2sq/2
C6=B*C/2+E*E/2
C7=C*C/4
# C4 is strictly nonpositive by exact Gibbs integration by parts; do not subtract its magnitude.
kl=h**3*C3+h**5*C5+h**6*C6+h**7*C7
tv=iv.sqrt(kl/2)
out=dict(scope='rigorous bound on true passive proposal forward/reverse KL and actual passive MH rejection probability; not camera arrow',
density_cap=up(cap),leading_coefficient_upper=up(C3),C5_upper=up(C5),C6_upper=up(C6),C7_upper=up(C7),h0001_terms=[up(z)for z in (h**3*C3,h**5*C5,h**6*C6,h**7*C7)],KL_upper=up(kl),mean_reject_upper=up(tv))
(Path(__file__).parent/'MH_PASSIVE_PROPOSAL_ENTROPY_BOUND.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
