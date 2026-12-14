from pathlib import Path
import sys
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'research178'))
from cert import bound
bound('.00055590','2.60927','4.49266',324,'.102',319)
exec((root/'research176/risk.py').read_text().split('if __name__')[0])
rho=1-R('.00055590')
for i in [635,637,639]:
 print(i,odd(i,rho),flush=True)
a=iv.log((1+iv.sqrt(1-rho*rho))/rho)
assert a<R('.03336')
from fractions import Fraction as F
M=10**16
n=636
def floor(q):return q.numerator*M//q.denominator
def step(j):
 t=F(j,4096)
 v=(t*F('.03336'))**2
 b=floor(1-v/2+v*v/24-v**3/720)
 assert b>0
 h=M
 for x in bin(n)[2:]:
  h=h*h//M
  if x=='1':h=h*b//M
 return h*t.denominator**2//(t.denominator**2+t.numerator**2)
y=rho**n*sum(step(j) for j in range(1,8*4096+1))/(4096*M*iv.pi)
print(n,y)
