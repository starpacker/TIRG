from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'witness'))
from observer import coefficients,rr,R,iv,F,h,sqrt
from calendar_bound import c18,cdf,seed,grid_up,step
from functools import lru_cache
from math import factorial as fact,prod
def clock(p):
 s=p*(p-1)
 total=iv.exp(s*R('.27'))
 for i in range(27,224):
  pr=c18.probability(F(i,100))
  z=seed(2*pr)-5
  assert cdf(z)>rr(pr)
  b=R(i+1)/100
  total+=s*iv.exp(s*b)*cdf(z-grid_up(p*sqrt(2*b)))/100
 return total**(1/p)

q=(10,19,46)
c=tuple(abs(rr(x)) for x in coefficients())
nu=tuple(map(R,('.000748','.000439','.000224')))
J=range(3)
n=(3,6,12)
def xnorm(i,p):
 return R(fact(p//2))**(1/R(p))/sqrt(R(q[i]))
@lru_cache(None)
def gnorm(i,p):
 # Rank two Gibbs integration by parts. Verify every scalar supersolution.
 M=R(1)
 for k in range(1,p//2+1):
  if k<=2:r=R(('0','3.36944','4.26')[k])
  else:
   z=R('1.8')+sqrt(R('3.24')+6*k)
   r=z*(iv.exp(R('.3')*z-z*z/24)/R('.54'))**(1/R(k))
  a=k*q[i]*M
  b=(k-R('.5'))*r
  x=a**(1/R(k))+b
  for _ in range(30):x=(a+b*x**(k-1))**(1/R(k))
  x=R(str(float(x.b)))+R('1e-7')
  assert x**k>a+b*x**(k-1)
  M=x**k
 return M**(1/R(p))
def fnorm(i,p):
 return R('.02')*R(prod(123+2*j for j in range(p)))**(1/R(p))
def bnorm(i,p):
 return gnorm(i,p)+fnorm(i,p)
def mix(ids,types):
 # Stopped L2 of a product of early or current fields and current drifts.
 def one(b,w):
  def v(p):return prod((b if a else xnorm)(i,p) for i,a in zip(ids,types))
  return sqrt(v(2*len(ids))**2+R(w)*v(4*len(ids))**2)
 if sum(types)==1:
  return one(gnorm,'.229')+one(fnorm,'.229')
 return one(bnorm,'.552' if sum(types) else '.229')
def num(x):return x if hasattr(x,'_mpi_') else R(str(x))
def pieces():
 va=vb=vc=noise=R(0)
 D=[];G=[]
 for i in J:
  j,k=(i+1)%3,(i+2)%3
  Q=mix((j,k),(0,0))
  a=c[i]*Q
  s=c[i]*mix((i,j,k),(1,0,0))
  for l,m in ((j,k),(k,j)):
   a+=c[l]*(Q+h*mix((l,m),(0,1)))
   s+=c[l]*(mix((i,l,m),(1,0,0))+h/2*mix((i,l,m),(1,0,1)))
  va+=h*a**2
  vb+=h*s
  vc+=2*h*h*c[i]**2*mix((i,),(0,))**2
  noise+=nu[i]*Q**2+nu[j]*nu[k]*mix((i,),(0,))**2
  # Rotation used on a nonnegative expectation, never on the amplitude.
  D.append(4*h*c[i]*sqrt(R('2.367305'))*(R(12*fact(25))**(1/R(24)))/(2*sqrt(R(q[j]*q[k]))))
  G.append(4*h*c[i]*sqrt(R('2.367305'))*R(n[i])**(1/R(24))*xnorm(i,24))
 noise=sum(c)**2*(noise+prod(nu))/2
 return sqrt(va+vb**2/2+vc),noise,D,G
@lru_cache(None)
def fixed():return pieces()
def second(d4,g4):
 assert len(d4)==len(g4)==3
 m,v,d,g=fixed()
 r=sum(x*num(y) for x,y in zip(d,d4))+sum(x*num(y) for x,y in zip(g,g4))
 return (m+r)**2+v+R('.000011556')
if __name__=='__main__':
 w=clock(R('2.4'))
 assert w<R('2.367305')
 print('clock L2.4',w)
 m,v,d,g=fixed()
 print('martingale',m,'noise',v)
 print('d4',*[float(a.b) for a in d])
 print('g4',*[float(a.b) for a in g])
 for x,y in [('.6','.3'),('.6','.4'),('.7','.45'),('.8','.5'),('1.','.6')]:
  print(x,y,second([x]*3,[y]*3))
 assert second([.6]*3,[.4]*3)<R('.0002')
