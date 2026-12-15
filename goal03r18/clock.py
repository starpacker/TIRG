"""Static endpoint transfer by a stopped likelihood. No trajectories."""
from pathlib import Path
from mpmath import iv
from fractions import Fraction as F
from math import factorial
from scipy.special import ndtri
import csv
iv.dps=44
R=iv.mpf
base=Path(__file__).resolve().parents[1]
def rr(x):return R(x.numerator)/x.denominator
excess=[(F(64*int(k),100000),F(int(e),10**36)) for k,e in csv.reader(open(base/'research338/excess.csv'))]
def read(path):
 for line in (base/path).read_text('utf-16').splitlines():
  if '[' not in line:continue
  k=int(line.split()[0])
  yield F(k,10),F(line.split(',')[1].split(']')[0])*F('1.000000000000000000001')
stops=list(read('research273/price.txt'))+list(read('research306/table.txt'))
assert max(x for x,_ in stops)==14
def probability(x):
 p=min([F(1)]+[p for t,p in stops if t<=x]+[e/(x-t) for t,e in excess if t<x])
 assert 0<p<1
 return p

def gaussian(x):
 # Gaussian right tail for signed x, via alternating Taylor with rigorous remainder.
 t=-x*x/2
 n=72
 assert abs(x)<5
 s=R(0)
 for j in reversed(range(n)):
  s=1/R(2*j+1)+s*t/(j+1)
 s+=R([-1,1])*abs(t)**n/(factorial(n)*(2*n+1))
 return R('.5')-x*s/iv.sqrt(2*iv.pi)

def mills(x,n):
 assert x>0
 t=R(0)
 for j in range(n,0,-1):t=j/(x+t)
 return iv.exp(-x*x/2)/iv.sqrt(2*iv.pi)/(x+t)

def quantile(p):
 z=-ndtri(float(p))
 # floating proposal only
 for offset in ['.0001','.001','.01','.05']:
  v=R(str(z))-R(offset)
  if mills(v,15)>rr(p):return v
 raise ValueError

def early(n):
 # m(v)=19(v-a)+. Pay the m integral only once using the variance.
 c=R(n)/64
 a=R('.098')*c
 m=R('.001771')*n
 variance=R('2.413e-7')*n*n
 assert m>a
 y=(iv.exp(2*a)+iv.exp(-2*a))/2-1 + 19*((m-a)**2+variance)
 # use the upper time and lower threshold by the submartingale property
 for j in range(392,1040):
  h=c*(j+1)/4000
  b=19*c*(j-392)/4000
  w=iv.sqrt(2*h)
  t=iv.sqrt(b)*iv.exp(h)
  z=iv.log(t+iv.sqrt(1+t*t))/w
  v=iv.exp(2*h)*(gaussian(z-2*w)+gaussian(z+2*w))-2*(iv.exp(-2*h)+2*b)*gaussian(z)
  assert v>0
  y+=v*c/4000
 return y

def layer(y,l,h,z):
 w=iv.sqrt(2*h)
 return y+(h-l)*iv.exp(2*h)*(mills(z-2*w,10)+mills(z+2*w,10))

def transfer(n):
 # normalized clock x=64t/n
 a=R(n)/64
 y=early(n)
 xx=list(range(260,400,2))+list(range(400,1000,10))+list(range(1000,4801,25))
 for i,j in zip(xx,xx[1:]):
  x=F(i,1000)
  z=quantile(probability(x)/2)
  h=a*j/1000
  y=layer(y,a*i/1000,h,z)
  if j in (3000,3600,4000,4800):
   u=iv.sqrt(y)
   v=iv.sqrt(y+1-iv.exp(-2*n*R('.001771')))
   p=probability(F(j,1000))
   hit=mills(quantile(p)-iv.sqrt(2*h),10)
   print('n,stop,U-1,V,passive,active',n,float(h.b),float(u.b),float(v.b),float(p),float(hit.b),flush=True)
   yield j,u,v,hit

def poly(hit):
 # W = (1,.84,-.61) dot V(b+f)
 # s=norm of field, use uniform L^160(s) < 7
 assert 8*(123+2*79)<7**4
 c=iv.sqrt(1+R('.84')**2+R('.61')**2)/(24*iv.sqrt(6))
 linear=abs(10+R('.84')*19-R('.61')*46)/(24*iv.sqrt(2)*3*iv.sqrt(3))
 m=linear*7**3+c*(R('.02')*81*iv.sqrt(123)*7**4+R(123)/6*7**5)
 return 2*m*hit**(R(155)/160)
limits={
 48:{3000:('.197','.442','2.539e-11','1.04e-6'),
     4000:('.198','.443','5.112e-13','2.36e-8'),
     4800:('.199','.443','2.503e-14','1.27e-9')},
 52:{4800:('.225','.468','5.758e-14','2.84e-9')},
 56:{4000:('.251','.493','2.087e-12','9.20e-8'),
     4800:('.270','.503','1.27e-13','6.11e-9')}
}
if __name__=='__main__':
 for n in [48,52,56]:
  for j,u,v,hit in transfer(n):
   err=poly(hit)
   print('continuous instantaneous cost',float(err.b))
   if j in limits[n]:
    assert all(t<R(b) for t,b in zip((u,v,hit,err),limits[n][j]))
