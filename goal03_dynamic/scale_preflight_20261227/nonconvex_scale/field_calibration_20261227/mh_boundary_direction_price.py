"""Analytic boundary free-block square and Bernoulli-JS price.
Real original R3 passive local moment and original H(.9) protected transfer.
No sampling. Endpoints refer to the central observation window inside 112 steps.
"""
from fractions import Fraction as F
from itertools import product
from functools import cache
from math import factorial,prod
from mpmath import iv
iv.dps=55;I=iv.mpf
h=I('.001');g=I('.02');Z=I('.62632568')
w=[k for k in product(range(-3,4),repeat=3)if sum(v*v for v in k)<=9]
K={k:9*sum(v*v for v in k)for k in w}
q={k:1+K[k]for k in w}
def rat(x):return I(x.numerator)/x.denominator
def normR(p):
 r=I('1.8')+iv.sqrt(I('3.24')+12*p)
 return r*(iv.exp(I('.3')*r-r*r/24)/Z)**(I(1)/p)
def chi1(p):return I(prod(range(1,p,2)))**(I(1)/p)
def chi2(p):return I(2**(p//2)*factorial(p//2))**(I(1)/p)
def G3(p):return iv.sqrt(p*(46+normR(p//2)))
def ftotal(p):return g*(123-sum(I(1)/v for v in q.values()))*chi1(2*p)**2
def xfield(p):return iv.sqrt(sum(I(1)/v for v in q.values()))*chi1(p)
def costs(k):
 rows=[]
 for i in [k,tuple(-v for v in k)]:
  for l in w:
   m=tuple(x-y for x,y in zip(l,i))
   if m not in K:continue
   # Df output l,input i vs Df adjoint output l,input i.
   do=F(1,50)*(K[i]+K[m]-K[l])
   da=F(1,50)*(K[l]+K[m]-K[i])
   c=da-do/2
   rows.append((m,c,da,do))
 def coef2(idx):
  dic={v:F(0)for v in w}
  for row in rows:dic[row[0]]+=row[idx]**2/q[row[0]]
  return sum(dic.values()),sum(x*x for x in dic.values())
 cn,cn4=coef2(1);fn,fn4=coef2(3)
 dn=sum(r[2]**2 for r in rows);dg=sum(r[2]**2*q[r[0]]for r in rows)
 cross=sum(r[1]*r[2]for r in rows)
 cn,cn4,fn,fn4,dn,dg,cross=map(rat,[cn,cn4,fn,fn4,dn,dg,cross])
 # Pair 3 exact Gaussian f3^2 moment at precision K+1.6.
 var=F(0)
 for l in w:
  m=tuple(a-b for a,b in zip(k,l))
  if m in K:var+=4*(F(1,100)*(K[l]+K[m]-K[k]))**2/((F('1.6')+K[l])*(F('1.6')+K[m]))
 bounddens=iv.exp(I('.54'))/Z
 @cache
 def f3(p):
  if p==2:fac=I(1)
  elif p==4:fac=I(15)**I('.25')
  else:fac=I(p-1)
  return fac*iv.sqrt(rat(var))*bounddens**(I(1)/p)
 @cache
 def Df(p):
  return (fn*fn+2*fn4)**I('.25')if p==4 else chi1(p)*iv.sqrt(fn)
 @cache
 def B(p):
  c=(cn*cn+2*cn4)**I('.25')if p==4 else chi1(p)*iv.sqrt(cn)
  return c+h*iv.sqrt((p-1)*(dg+dn*normR(p//2)))
 @cache
 def A(p):
  if p==2:return iv.sqrt(2*h+h*h*G3(2)**2)
  if p==4:return (h**4*G3(4)**4+8*h**3*G3(2)**2+8*h*h)**I('.25')
  return h*G3(p)+iv.sqrt(h)*chi2(p)
 @cache
 def DF(p):
  # Df_x delta; delta=-h G3+sqrt(h) eta3; eta3 independent of x.
  if p==2:lin=iv.sqrt(h*fn+h*h*Df(4)**2*G3(4)**2)
  elif p==4:
   M=h*Df(8)*G3(8)
   lin=(M**4+6*M*M*h*Df(4)**2+3*h*h*Df(4)**4)**I('.25')
  else:lin=h*Df(2*p)*G3(2*p)+iv.sqrt(h)*chi1(p)*Df(p)
  return lin+I('.9')*A(2*p)**2
 @cache
 def DN(p):
  # cubic projection difference: ||Pi||2=1 and sup|delta_field|<=sqrt2 ||delta||.
  return iv.sqrt(2)/2*A(2*p)*xfield(4*p)**2 + A(4*p)**2*iv.sqrt(normR(p)) + A(3*p)**3/3
 @cache
 def VV(p):
  if p==2:
   B2=cn-2*h*cross+h*h*(dg+dn*normR(1))
   BA2=h*B2+h*h*B(4)**2*G3(4)**2
   return iv.sqrt((iv.sqrt(BA2)+I('.45')*A(4)**2)**2+h*dn/2*A(2)**2)
  if p==4:
   m=h*B(8)*G3(8)
   lin=(m**4+6*m*m*h*B(4)**2+3*h*h*B(4)**4)**I('.25')+I('.45')*A(8)**2
   s=h*dn/2*A(4)**2
   return (lin**4+6*lin*lin*s+3*s*s)**I('.25')
  return h*B(2*p)*G3(2*p)+iv.sqrt(h)*chi1(p)*B(p)+I('.45')*A(2*p)**2+iv.sqrt(h*dn/2)*chi1(p)*A(p)
 @cache
 def Fdelta(p):
  # actual f3 dot delta, not product of independent physical f3/position.
  m=h*f3(2*p)*G3(2*p);s=iv.sqrt(h)*f3(p)
  if p==2:return iv.sqrt(m*m+s*s)
  if p==4:return (m**4+6*m*m*s*s+3*s**4)**I('.25')
  return m+chi1(p)*s
 @cache
 def m0(p):
  return (1-46*h)/2*Fdelta(p)+h/2*ftotal(2*p)*DF(2*p)+h/4*DF(2*p)**2+h/2*(ftotal(2*p)+DF(2*p))*DN(2*p)
 @cache
 def phi(p):
  if p==2:
   M2=m0(2)**2+h/4*DF(2)**2
   return iv.sqrt(M2+h*VV(2)**2)
  if p==4:
   M=m0(4);s=h/4*DF(4)**2
   M4=(M**4+6*M*M*s+3*s*s)**I('.25')
   V=iv.sqrt(h)*VV(4)
   return (M4**4+6*M4*M4*V*V+3*V**4)**I('.25')
  return m0(p)+iv.sqrt(h)*chi1(p)*(DF(p)/2+VV(p))
 return phi,(cn,fn,dn,rat(var),f3(2),DF(2),m0(2),VV(2))
if __name__=='__main__':
 a,ds=costs((1,2,0));b,dt=costs((2,1,0))
 print('matrix and moment prices',[str(x.b)for x in ds])
 for p in (2,4,6,8,16,32,48,64,96):
  x=a(p);assert abs(a(p)-b(p))<I('1e-30')
  print('passive phi Lp',p,x.b)
 print('protected clipped moment E min(phi²,1) <=', (iv.exp(I('.9'))*a(4)**2+I('4.719787e-12')).b)
