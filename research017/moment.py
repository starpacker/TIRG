from pathlib import Path
import numpy as np
import mpmath as m
from hashlib import sha256
m.mp.dps=200
a=np.load(Path(__file__).resolve().parents[1]/'out/steady/anchor.npz')
assert sha256(a['y'].tobytes()).hexdigest()=='a4fe3f6ca81173332f1a335adc518513b2cfc0f18b9e59224d5939858ba139c6'
def score(i,j):return m.log(m.cosh(m.mpf(float(i))/50))-m.mpf(float(j))/5000
r=[score(i,j)-score(k,l) for i,j,k,l in a['stats']]
z=[m.tanh(t/2)**2 for t in r]
nodes=[(m.tanh(m.mpf(j)/4)**2,m.mpf('.5' if j else '.25')) for j in range(205)]
def test(z):
 def moment(k):return m.fsum(x**k for x in z)/len(z)
 ref=m.fsum(w*(1-b)*x/(1-b*x) for b,w in nodes for x in z)/len(z)
 print('W',m.nstr(ref,25))
 lo=0
 for k in range(1,9):
  lo+=moment(k)*m.fsum(w*(1-b)*b**(k-1) for b,w in nodes)
  hi=lo+moment(k+1)*m.fsum(w*b**k for b,w in nodes)
  assert lo<=ref+m.mpf('1e-60') and ref<=hi+m.mpf('1e-60')
  print(k,*[m.nstr(x,16) for x in (lo,hi,hi-lo)])
test(z)
test([m.mpf(1),0,0,0,0,0,0,0])
# Hermite envelopes. Polynomial division in increasing degree order.
def envelope(z,roots):
 def multiply(p,a):
  return [x-a*y for x,y in zip([0]+p,p+[0])]
 p=[m.mpf(1)]
 for a in roots:p=multiply(p,a)
 n=len(roots)
 moments=[m.fsum(x**j for x in z)/len(z) for j in range(n)]
 value=0
 for b,w in nodes:
  c=b**(n-1)/m.fprod(1-b*a for a in roots)
  q=[]
  for j in range(n):q.append(int(j==1)-c*p[j]+(b*q[-1] if j else 0))
  assert abs(b*q[-1]-c)<m.mpf('1e-30')
  value+=w*(1-b)*m.fdot(q,moments)
 return value
for sample in (z,[m.mpf(1)]+[0]*7):
 # same moment budget through degree four
 M=lambda j:m.fsum(x**j for x in sample)/len(sample)
 for end in [0,1]:
  U=lambda j:abs(M(j+1)-end*M(j))
  det=U(0)*U(2)-U(1)**2
  if det==0: roots=[m.mpf(1-end),m.mpf('.5')]
  else:
   s=(U(0)*U(3)-U(1)*U(2))/det
   t=(U(1)*U(3)-U(2)**2)/det
   roots=[(s+i*m.sqrt(s*s-4*t))/2 for i in [-1,1]]
  assert all(0<=x<=1 for x in roots)
  val=envelope(sample,[end]+roots*2)
  print('Radau',end,m.nstr(val,25))
  if end==0: low=val
 print('width',m.nstr(val-low,12))
