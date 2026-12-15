"""Direct L1 marginal at the physical drive, signed total-degree expansion, plus LR tail."""
from math import factorial
from pathlib import Path
from mpmath import iv
import json
iv.dps=42
R=iv.mpf
root=Path(__file__).resolve().parents[1]
def read(d):
 s=(root/d).read_text(encoding='utf-16')
 return {int(l.split()[0]):R(l.split(',')[1].split(']')[0])*R('1.0000000000000000000000001') for l in s.splitlines() if '[' in l}
probs={**read('research273/price.txt'),**read('research306/table.txt')}
assert list(probs)[-111:]==list(range(30,141))
assert all(0<r<1 for r in probs.values())
def radius(N,step):
 total=R(0);a=R(0);p=R(1)
 for k,r in probs.items():
  b=R(k)/10
  assert b>a
  # stopped remainder: orthogonal deterministic-time second moments
  v=sum(((2*b)**j-(2*a)**j)/factorial(j) for j in range(N+step,152,step))
  v+=2*(2*b)**152/factorial(152)
  total+=iv.sqrt(p*v)
  a=b;p=r
 hit=2*iv.exp(14)*iv.sqrt(p)
 # restore unbounded clock for retained coefficients
 y=R('1.1')
 spill=iv.sqrt(R('7.62e-50')*sum((28*y)**j/factorial(j) for j in range(step,N+1,step)))/(1-y**(R(N)/2-32))
 return total+hit+spill
# Bound the true log tail by reverse exponential tilt at r=2.
# For both signs and both cameras, clock L and B have the same stop bound.
def logtail():
 t=R(14)
 # hit p(max(L,B)>14) under active by stopped likelihood
 p=iv.exp(t)*iv.sqrt(2*probs[140])
 exc=R('1e-18')+R('24.4')*p
 # h=log p under P: h=L+M; E|increment of M after l| by Ito
 # (forward only), stopped part via normal call at 49
 v=R(49);w=R(25)
 z=v/iv.sqrt(2*t)
 fwd=exc+iv.sqrt(2*p*exc)+iv.sqrt(2*t)*iv.exp(-z*z/2)/iv.sqrt(2*iv.pi)/(1+z*z)
 cap=R('1.5')*(t+v)+3*t+w
 loss=R('1.5')*fwd+3*exc+iv.exp(-2*w)/2
 return cap,loss
if __name__=='__main__':
 for n in (20,28,36,42,48,54,58,60,62):
  print('degree A B',n,*(float(radius(n,j).b) for j in [2,1]))
 a,b=logtail()
 print('cap and true log excess',a,b)
 assert a==R('161.5') and b<R('1.9e-17')
 assert radius(54,1)<R('3.9e-18') and radius(54,2)<R('2.8e-18')
