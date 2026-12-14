from mpmath import iv
from pathlib import Path
import math
from fractions import Fraction as Q
iv.dps=40
R=iv.mpf
exec(Path(__file__).with_name('pilot.py').read_text().split('S=defaultdict')[0])
Z=iv.exp((1+sum(R(1)/q(p) for p in K))**2/8)
V=3+384*R('.010')+252*R('.029')
mom=(iv.sqrt(975000)*V**R('.25')+iv.sqrt(2500)*R(15)**R('.25')+1)**4/math.prod(range(122,138,2))
print(Z,V,mom)
alpha=R('1.25456')
def cost(x,L):
 s=L/(2*x)
 return iv.exp(-s)*sum(math.comb(4,j)*(-L)**(4-j)*(2*x)**j*math.factorial(60+j)/math.factorial(60)*sum(s**i/math.factorial(i) for i in range(61+j)) for j in range(5))
def pay(L,k):
 b=cost(R(k)/100,L)
 a=R(0)
 for i in range(k,332):
  x=R(i)/100
  a=max(a,(cost(x+R('.01'),L)/(x*x-alpha)**4).b)
 print(L,k,b,a,(b+a*mom)*Z)
 return (b+a*mom)*Z
if __name__=='__main__':
 for i in [190,200,210,220]:assert pay(i,120)<(978 if i==210 else 12000)
