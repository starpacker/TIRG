from pathlib import Path
from fractions import Fraction as F
from math import factorial
s=F(2300);h=F('.001');a=F('.42');b=F('.8')
u=81*b*b
c=a**3/6+a*b*b/2
d=a*a*b/2+b**3/4
assert c*c+d*d<F('.247')**2
assert h*F('.247')+F('2.1')/s**2+F('1e-9')/s<h*F('.248')
assert (41*F('1.01')**2/s**2+(a**4+6*a*a*b*b+F('1.5')*b**4)/24+F('1e-9'))/s**2+h*F('.248')**2/4<F(1,64000)
eps=F('1e-10')
gain=F('.01')*(u*c*h-u*F('2.1')/s**2-u*F('.07')*eps/s-580*eps/s*h*F('.248'))-F('1e-7')*53**2/s
print(float(gain))
assert gain>F('.000075')
assert F('.954')**2+a*a+b*b<2
assert F('.0625')+F(23+500)/s**2-F('.954')/8+8*eps/s+F('.02')*eps*5000<-F('.056')
# radial control
R=1150
src=(Path(__file__).resolve().parents[1]/'research056/check.py').read_text()
exec(src[src.index('assert h/6'):src.index('R=8000\n# perturbations')])
for m,q in [(3,0),(1,2)]:
 v=h/48-h*F('.02')*700/s-F(m,2)/s**2
 loss=(h*F('.9')+q/s)**2/(4*v)
 print(float(loss))
 assert loss<F('.02') if m==3 else loss<F('.06')
assert h*s**2/(256*64)>F('.32')
assert F('.000074')*s+F('.055')>F('.22')
n=10**13
assert 2*n*F('.6')>F('.326')/5*(4*F('.326')/(5*F('.000074')))**4
assert sum(F('.6')**i/factorial(i) for i in range(12))+2*F('.6')**12/factorial(12)<F(1150,600)
k=6*10**15
assert F('.8')*k>(F('1.1')*s)**6/64000+100
assert sum(F(26)**j/factorial(j) for j in range(100))>32*k/s**2
print(float(52*k+F('.001')*(F(2*n,600))**2))
