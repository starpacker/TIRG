from mpmath import iv
from math import factorial
iv.dps=42
Q=iv.mpf
assert Q('12.62')**4>5*123**2/3 and Q('1.87')**4>Q('12.2')
def upper(x):return iv.exp(-x*x/2)/iv.sqrt(2*iv.pi)/x
def lower(x):return upper(x)*x*x/(1+x*x)
for t in range(1,19):
 l=Q(t)
 w=iv.sqrt(iv.sqrt(10**7*Q('.97')*l/64))
 z=(w-Q('12.62'))/Q('1.87')
 c=Q('1.87')/(w*z)
 r=Q(97)/3*4*(c+3*c**2+6*c**3+6*c**4)*iv.exp(-z*z/2)
 y=z
 while not lower(y)>r:y-=Q('.01')
 assert y>iv.sqrt(2*l)
 p=upper(y-iv.sqrt(2*l))
 for k in range(2*t,260,2):
  rest=iv.sqrt((2*l)**(k+2)/factorial(k+2)/(1-(2*l)**2/((k+3)*(k+4))))
  if rest<p:
   print(t,k,float(p.b),float(rest.b),float((p+rest).b))
   break
