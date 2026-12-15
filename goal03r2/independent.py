"""Independent scalar audit using decimal bounds on deterministic exponential tails."""
from decimal import Decimal as D, localcontext
from pathlib import Path
import math
def total(step):
 root=Path(__file__).resolve().parents[1]
 samples={}
 for file in ['research273/price.txt','research306/table.txt']:
  for row in (root/file).read_text(encoding='utf-16').splitlines():
   if '[' not in row:continue
   samples[int(row.split()[0])]=D(row.split(',')[1].split(']')[0])*D('1.0000000000000000000001')
 # evaluate full exponential or cosh minus the retained sum independently
 def rest(t):
  if not t:return D(0)
  e=(2*t).exp()
  if step==2:e=(e+1/e)/2
  return e-sum((2*t)**j/math.factorial(j) for j in range(0,55,step))
 p=D(1);val=cost=D(0)
 for i,r in sorted(samples.items()):
  top=rest(D(i)/10)
  cost+=((top-val)*p).sqrt()
  val=top;p=r
 hit=2*D(14).exp()*p.sqrt()
 # sum 500 individual restoration increments plus geometric remainder
 a=D(28);prob=D('7.62e-50');rate=D('1.1')
 for _ in range(500):
  old=a;a*=rate
  cost+=(prob*sum((a**j-old**j)/math.factorial(j) for j in range(step,55,step))).sqrt()
  prob/=rate**64
 cost+=(prob*sum((a*rate)**j/math.factorial(j) for j in range(step,55,step))).sqrt()/(1-rate**(-5))
 return cost+hit
with localcontext() as c:
 c.prec=140
 for step,expected in [(1,'3.9e-18'),(2,'2.8e-18')]:
  x=total(step)
  print('step, tighter sum',step,x)
  assert x<D(expected)
