from cone import *
from math import factorial
from functools import lru_cache
terms=[R(62*63-k*(k-1))/factorial(k) for k in reversed(range(63))]
def cost(x,b):
 a=R('1e-7')*x*x
 s=iv.sqrt(b/a)/2
 v=terms[0]
 for u in terms[1:]:v=v*s+u
 return 4*a*v*iv.exp(-s)
data=cone()
@lru_cache(None)
def excess(k):
 b=R(k)/100000
 assert k>=400
 vals=[cost(x,b) for x,p in data]
 return vals[0]+sum(p*(v-u) for (_,p),v,u in zip(data[1:],vals[1:],vals))
def static(t,k):
 b=R(k)/100000
 assert t>64*b
 return excess(k)/(t/64-b)
if __name__=='__main__':
 for i in range(400,951,25):print(i,float(excess(i).mid))

