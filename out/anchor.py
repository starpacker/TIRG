import numpy as np
from scipy.special import logsumexp,expit
from logistic import quadkl
from fractions import Fraction as F
import mpmath as mp
mp.mp.dps=70
a=np.load('steady/anchor.npz')
x=a['films'];y=a['y'];v=a['var'];s=a['stats']
u=np.concatenate([x,x[:,::-1]])
def dist(i,j):
 z=u[i]-u[j]
 # exact rational starting from stored binary floats (no float subtraction)
 return sum(2*sum((F(b)-F(c))**2 for b,c in [(u[i,k,l].real,u[j,k,l].real),(u[i,k,l].imag,u[j,k,l].imag)])/F(v[l]) for k in range(5) for l in range(3))
d=min(dist(i,j) for i in range(16) for j in range(i))
print('min squared separation',float(d));assert d>645
def w(a,b):
 return mp.log(mp.cosh(mp.mpf(float(a))/50))-mp.mpf(float(b))/5000
r=[w(i,j)-w(k,l) for i,j,k,l in s]
p=[1/(8*(1+mp.exp(-x))) for x in r]+[1/(8*(1+mp.exp(x))) for x in r]
q=p[8:]+p[:8]
assert min(p)>mp.mpf('.01')
D=sum(x*mp.log(x/y0) for x,y0 in zip(p,q))
print('orientation discrete',mp.nstr(D,42))
zz=sum(quadkl(abs(float(g)),.5,204)*expit(abs(float(g))) for g in r)/8
def k(j):
 c=mp.exp(mp.mpf(j)/2)
 return c/(1+c)*sum((x-y0)**2/(x+c*y0) for x,y0 in zip(p,q))
Z=k(0)/4+sum(k(i) for i in range(1,205))/2
print('quadrature',mp.nstr(Z,42),'relative',mp.nstr(Z/D-1,12),'double',zz)
assert abs(Z/D-1)<1.3e-15 and abs(zz-float(Z))<1e-15
# actual 8 noisy anchor readings, two surrogate orientations
scores=-np.sum(abs(y[:,None]-u[None])**2/v,axis=(2,3))
f=lambda a:logsumexp(scores+np.log(np.array(a,float)),axis=1)
print('paired log ratio',f(p)-f(q));print('own mode',np.array(r,float))
print('one sided log ratio',logsumexp(scores[:,:8],axis=1)-logsumexp(scores[:,8:],axis=1))
print('nearest-centre error <=',15*mp.exp(-mp.mpf(645)/8))
print('one sided lower',645/4-2*mp.log(8))
# |logcosh(a)-logcosh(b)| <= ||a|-|b||
# or |a²-b²|/2 for small values
for i,j,k,l in s:
 i,j,k,l=map(F,[i,j,k,l])
 bound=min(abs(abs(i)-abs(k))/50,abs(i*i-k*k)/5000)+abs(j-l)/5000
 assert bound<1
 print('rational log envelope',float(bound))
