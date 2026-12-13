from fractions import Fraction as F
from math import factorial
n=123
c=F(1,6)-F('.09')**2/4
assert c*748>n
# mu = stationary, pi = Gibbs
r4=748+34+2*F('3.37')*F('27.36')+4*F('27.36')
assert F('27.36')**2>748
C2=r4*(1+F(16,148))
print(float(C2),float(C2)**.5)
assert C2<35**2
for T in ['.048','1','5','10','20','30']:
 z=F('1.4')*F(T)
 D=F(35)*F('1.4')/4/sum(z**j/factorial(j) for j in range(1,151))
 print(T,float(D),float(D/2)**.5)
