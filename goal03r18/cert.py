"""One-sided product tests with exact integer aggregation of rounded static data."""
from fractions import Fraction as F
import numpy as np
import hashlib
from pathlib import Path
here=Path(__file__).resolve().parent
def test():
 for row in (here/'freeze.sha256').read_text().splitlines():
  h,p=row.split()
  assert hashlib.sha256((here.parent/p).read_bytes()).hexdigest()==h
 y=np.load(here/'gibbs.npy')
 n=2**20
 assert y.shape==(n,3) and np.isfinite(y).all()
 w,b,f=y.T
 assert w.min()>0 and w.max()<4.49
 # For each column assume the combined function errors below. The dyadic
 # bounds also include the final product rounding.
 def lower(x,m2,t,err):
  m2,t,err=map(F,(m2,t,err))
  def mean(a):
   z=np.ceil(a*2**48)
   assert abs(z).max()<2**52
   return F(sum(map(int,z)),n*2**48)
  lo=-mean(-x)-err
  sq=mean(x*x)+2*err*F.from_float(float(abs(x).max()))+err*err+F(1,10**14)
  return lo-t*(sq+m2)/2-9/(t*n)
 z=lower(w,'20.1','.0008','1e-7')
 z1=-lower(-w,'20.1','.0008','1e-7')
 f0=lower(w*f,'.000397','.2','1e-10')
 b2=-lower(-w*b*b,'2.56e-7','8','1e-12')
 f2=-lower(-w*f*f,'5.43e-8','17','1e-12')
 assert z>0 and z1>z and f0>0
 print('Z, Z up, f, b2 up, f2 up',*(float(x) for x in (z,z1,f0,b2,f2)))
 lo,odd,even=map(F,('.0029416','.0027865','.0030301'))
 assert f0/z1>lo and b2/z<odd**2 and f2/z-lo**2<even**2
 for n,eu,ev,err in [(48,'.199','.443','1.27e-9'),(52,'.225','.468','2.84e-9'),(56,'.270','.503','6.11e-9')]:
  margin=lo-F(eu)*even-F(ev)*odd-F(err)
  print('instantaneous floor through',n,float(margin))
  assert margin>{48:F('.00110'),52:F('.00095'),56:F('.00071')}[n]
if __name__=='__main__':test()
