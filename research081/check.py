from fractions import Fraction as F
from itertools import product
from collections import Counter
K=[p for p in product(range(-3,4),repeat=3) if sum(i*i for i in p)<=9]
Q=[1+9*sum(i*i for i in p) for p in K]
a,b,c=[sum(q**i for q in Q) for i in (1,2,3)]
assert (a,b,c)==(6495,408471,28106151)
assert b>45*82**2
assert 5302**2>c and (c-82**3)>5197*5302
pairs=Counter(tuple(x+y for x,y in zip(i,j)) for i in K for j in K)
N=max(sum(pairs[tuple(x-y for x,y in zip(k,i))] for i in K) for k in K)
assert N==7009
assert F('1.773')**2>F(22,7) and F('1.772')**2<F('3.1415')
err=F('77')
assert 4*err**2>N*F('3.37')
low=F(5197)/F('3.546')-err
m=F('4.168')
trace=c+F(3,2)*b*F('3.37')+F(9,4)*a*m**2+F(123,8)*15*m**3+N*F('3.37')
assert trace<5520**2
# diagonal second moment via QG plus delta V
dv=F(3,4)*a*m**2+F(123,8)*15*m**3+N*F('3.37')
assert dv<356**2
print('low',float(low),'trace',float(trace),'dv',float(dv))
for q in (10,19,46):
 j=next(j for j in range(1,500) if j*j>q*q*(q+F('3.37')/2))
 up=F(5520+j+356)/F('3.544')+err
 print(q,float(up),float((q+F('3.33')/2-up*F('.031623'))/1000),float((q+F('3.37')/2-low*F('.031622'))/1000))
