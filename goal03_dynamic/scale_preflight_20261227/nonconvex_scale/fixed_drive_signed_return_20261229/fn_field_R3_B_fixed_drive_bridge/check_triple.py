from fractions import Fraction as F
from itertools import product
from collections import defaultdict,Counter
from functools import lru_cache
from math import factorial,isqrt
import json
from pathlib import Path
R=3;W=[k for k in product(range(-3,4),repeat=3) if sum(x*x for x in k)<=9];WS=set(W)
K=lambda k:9*sum(x*x for x in k);neg=lambda k:tuple(-x for x in k);sub=lambda a,b:tuple(x-y for x,y in zip(a,b))
q=lambda k:K(k)+F('2.974');s=lambda k:1/q(k)
z0=F('.824');g=F('.02');h=F('.004');sigma=F('.4251917227372341')
S=sum(s(k) for k in W)
# centered Wick D_p original actual forward relative OU
@lru_cache(None)
def Dpoly(p):
 z=defaultdict(F);z[(p,)]+=F('2.974')-1-z0*z0/2-S/2
 for i in W:
  j=sub(p,i)
  if j in WS:z[tuple(sorted((i,j)))]+=g/2*(K(i)+K(j)-K(p))-z0/2
 for i in W:
  for j in W:
   k=sub(sub(p,i),j)
   if k in WS:z[tuple(sorted((i,j,k)))]+=-F(1,6)
 return z
def diff(poly,k):
 z=defaultdict(F)
 for r,v in poly.items():
  n=r.count(k)
  if n:
   rr=list(r);rr.remove(k);z[tuple(rr)]+=n*v
 return z
def norm(poly):
 z=defaultdict(F)
 for r,v in poly.items():
  mul=F(1)
  for k,n in Counter(r).items():mul*=factorial(n)*s(k)**n
  z[len(r)]+=v*v*mul
 return z
def norms(p):
 n1=defaultdict(F);n2=defaultdict(F)
 for k in W:
  d=diff(p,k)
  for j,v in norm(d).items():n1[j]+=v
  for l in set(j for r in d for j in r):
   for j,v in norm(diff(d,l)).items():n2[j]+=v
 return n1,n2
def sqrtup(x,d=10**10):return F(isqrt(x.numerator*d*d//x.denominator)+1,d)
def fourthup(x):return sqrtup(sqrtup(x))
# degree homogenous Gaussian chaos kurtosis 1,3,15 (vector Hilbert Cauchy)
def L2mu(n):return fourthup(1+sigma*sigma)*sum(fourthup(F({0:1,1:3,2:15}[k]))*sqrtup(v) for k,v in n.items())
ks=[(1,0,0),(1,1,0),(-2,-1,0)]
root=Path(__file__).resolve().parent.parent
mom=json.loads((root/'tirg_original_ca938c0/goal03_dynamic/density_history_filter/moments.json').read_text())['1']
D4=[sqrtup(F(mom[k]['norm4_squared'])) for k in ['a','d','c']]
D1=[];D2=[];chaos=[]
for k in ks:
 n1,n2=norms(Dpoly(k));D1.append(L2mu(n1));D2.append(L2mu(n2));chaos.append([[str(x) for x in n1.values()],[str(x) for x in n2.values()]])
X2=[sqrtup(s(k)*(1+sigma)) for k in ks]
X4=[fourthup(s(k)**2*(2+sigma*sqrtup(F(20)))) for k in ks]
L=[q(k)*h for k in ks] # upper |1−e^-qh|
U2=sqrtup(2*h)
V2=[l*x+U2 for l,x in zip(L,X2)]
E4=[h*x for x in D4]
# actual globally contracting flow Db_sym<=−1, Hess drift bound from 123 real basis Parseval+Bernstein
# EZ <= EγZ + sigma sqrt(Varγ Z) + shift² + 2|shift| sigma sqrt(s0); simple actual centered comparator
Zupper=S+sigma*sqrtup(2*sum(s(k)**2 for k in W))+z0*z0+2*z0*sigma*sqrtup(s((0,0,0)))
B2=len(W)*sqrtup(Zupper)+2*g*81*sqrtup(F(len(W)))
angle=F('.000101134973092449428')
noE=L[0]*L[1]*L[2]*angle
one=[];two=[]
for i in range(3):
 j,k=[a for a in range(3) if a!=i]
 # no U: D_i at t, X_jX_k at0, holder.
 z0term=h*L[j]*L[k]*D4[i]*X4[j]*X4[k]
 # one U: two timing integrations ∫0^h∫0^t =h²/2, factor2.
 z1term=h*h*(L[j]*X2[j]+L[k]*X2[k])*D1[i]
 # two U: ∫0^h t²dt and Hess-flow contribution ∫ t³dt.
 z2term=4*h**3/3*D2[i]+h**4*D1[i]*B2
 one.append([z0term,z1term,z2term])
 two.append(E4[j]*E4[k]*V2[i])
three=E4[0]*E4[1]*E4[2]
upper=noE+sum(sum(x) for x in one)+sum(two)+three
print(json.dumps({'D4':list(map(float,D4)),'DgradL2':list(map(float,D1)),'DhessL2':list(map(float,D2)),'X2':list(map(float,X2)),'X4':list(map(float,X4)),'EZ_upper':float(Zupper),'D2b_op_L2':float(B2),'no_E':float(noE),'one_E_terms':[[float(x)for x in v]for v in one],'two_E':list(map(float,two)),'three_E':float(three),'triple_increment_upper':float(upper),'upper_exact_rational':str(upper)},indent=2))
# sharper fixed-coordinate tangent residual Duhamel under true contraction
def L4mu(n):return sqrtup(fourthup(1+sigma*sigma))*sum(sqrtup(F(7**k))*sqrtup(v) for k,v in n.items())
Grad4=[];col=[]
polys=[Dpoly(k) for k in ks]
for i,k in enumerate(ks):
 n1,n2=norms(polys[i]);Grad4.append(L4mu(n1))
 co=defaultdict(F)
 for p in W:
  for rank,v in norm(diff(Dpoly(p),neg(k))).items():co[rank]+=v
 col.append(L2mu(co))
one2=[]
for i in range(3):
 j,k=[a for a in range(3) if a!=i]
 d_ij=L2mu(norm(diff(polys[i],neg(ks[j]))))
 d_ik=L2mu(norm(diff(polys[i],neg(ks[k]))))
 dd_ijk=L2mu(norm(diff(diff(polys[i],neg(ks[j])),neg(ks[k]))))
 z0term=one[i][0]
 z1term=h*h*(L[j]*X2[j]*d_ik+L[k]*X2[k]*d_ij)+h**3/3*Grad4[i]*(L[j]*X4[j]*col[k]+L[k]*X4[k]*col[j])
 z2term=4*h**3/3*dd_ijk+h**4/2*D2[i]*(col[j]+col[k])+h**4*D1[i]*B2
 one2.append([z0term,z1term,z2term])
upper2=noE+sum(sum(x)for x in one2)+sum(two)+three
print(json.dumps({'Grad4':list(map(float,Grad4)),'Dcol2':list(map(float,col)),'one_E_sharper':[[float(x)for x in r]for r in one2],'sharper_triple_upper':float(upper2),'exact_upper':str(upper2)},indent=2))
# exact original protected aggregate rows + triple-increment complement.
def iv(x):return (F(x),F(x))
def plus(a,b):return (a[0]+b[0],a[1]+b[1])
def negative(a):return (-a[1],-a[0])
def minus(a,b):return plus(a,negative(b))
def times(a,b):
 z=[x*y for x in a for y in b];return min(z),max(z)
def divide(a,b):
 assert b[0]*b[1]>0
 return times(a,(1/b[1],1/b[0]))
def expneg(x):
 assert 0<=x<1
 p=sum((-x)**j/F(factorial(j)) for j in range(13))
 return p-x**13/F(factorial(13)),p
weights=[]
for u,w0 in [(12,F('-.115')),(21,F('-.195')),(48,F('-.92'))]:
 I=divide(minus(expneg(u*h),expneg((81-u)*h)),iv(81-2*u))
 weights.append(divide(iv(h*w0),I))
t=[iv(F(63861,67435)),iv(F(197922,337175)),iv(F(-166227,337175))]
A=(h*F('0.004017864638848425287659'),h*F('0.004223367947285670967029'))
B=(F('0.000011508098131048195'),F('0.000012101866714003277'))
St=(-upper2,upper2)
dta=minus(t[1],t[0]);dtc=minus(t[2],t[0]);dwa=minus(weights[1],weights[0]);dwc=minus(weights[2],weights[0])
det=minus(times(dta,dwc),times(dwa,dtc))
Wc=divide(minus(times(dta,minus(B,times(weights[0],St))),times(dwa,minus(A,times(t[0],St)))),det)
# tighter interval retaining shared S once by separating linear coefficients
cA=divide(negative(dwa),det);cB=divide(dta,det)
cS=divide(minus(times(dwa,t[0]),times(dta,weights[0])),det)
Wc2=plus(plus(times(cA,A),times(cB,B)),times(cS,St))
assert Wc2[1]<0
def out(x,upper=False,D=10**15):
 return str(F(-(-x.numerator*D//x.denominator) if upper else x.numerator*D//x.denominator,D))
print(json.dumps({'aggregate_A':list(map(float,A)),'aggregate_B':list(map(float,B)),'weights':[[float(y) for y in x]for x in weights],'c_row_coeffs':[[float(y)for y in x]for x in [cA,cB,cS]],'Wc_loose':list(map(float,Wc)),'Wc_signed_shared':list(map(float,Wc2)),'Wc_directed_rational':[out(Wc2[0]),out(Wc2[1],True)],'exact_negative_guard':Wc2[1]<0},indent=2))
