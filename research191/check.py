from fractions import Fraction as F
from pathlib import Path
exec((Path(__file__).resolve().parents[1]/'research181/stein.py').read_text().replace('lower=[66,94,57][j]', '''for K in [64,128,256]:
  corr=F(1)-F(4,7*K)
  value=Y+corr*lo/q(a)
  lower0=[66,94,56][j]
  assert value>lower0 and ((value-lower0)*q(a))**2>corr**2*c*z
  if j>0:
   h=[0,10,28][j]
   assert lo>q(a)*h and (lo-q(a)*h)**2>c*z
 lower=[66,94,57][j]'''))
from fractions import Fraction as F
k=64
var=2*sum(F(y*y)/(u*(1/F(q)+u/5)) for y,q,u in [(10,19,F('.000439')),(28,46,F('.000224'))])
gap=2*F(10,256)*var/F(50**4,1)/(4*k*k)
print('D norm square, gap',float(var),float(gap))
# 1D scalar linear drive Euler, random sign chosen for entire movie
for K in (64,128):
 h=F(1,K)
 for j in range(4):
  i=K*(12+j)//16
  n=K*(16-j)//16
  first=(F(i*(i-1))-F(n*(n-1)))*h*h/2
  assert first==2*(F(7,8)-h/2)*(F(i,K)-F(7,8))

