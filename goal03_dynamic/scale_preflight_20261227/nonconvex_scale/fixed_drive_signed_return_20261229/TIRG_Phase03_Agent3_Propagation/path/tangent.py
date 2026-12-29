"""Exact constants for the charged three-level error cascade."""
from bound import *
from collections import Counter
def orb(k):return tuple(sorted(map(abs,k)))
orbs=Counter(orb(k) for k in modes)
r=F(9526,1000)
v=root(sum(n*root(r*moments(k,3)[3],3) for k,n in orbs.items()))
print('V6',float(v))
for p in [6,3,2]:
    k=1+28*F(4*(p-1),p*p)
    print('p, rate, input L2 time constant',p,k,float(1/k))
    if p in (3,2):
        e=1 if p==2 else 2
        print('preceding L2 time error factor',float(e*v*root(1/k)))
p1=F(7119181,10**9)
price=F(47143,10**9)+root(F(9441,100000))*F(70152,10**6)+root(r)*F(2256,1000)*p1
loss=price+F(1,2)+score*F(4,100)+1232*F(55,100000)
print('reference price, combined loss',float(price),float(loss))
assert price<F(72,1000) and loss<F(1999,1000)
# Forward derivative rows and Taylor enclosure for e^(0.2 n)
d1=[F(x,12) for x in [-25,48,-36,16,-3]]
d2=[F(x,12) for x in [35,-104,114,-56,11]]
h=F(1,250)
b=sum(abs(d2[n]-F(2,5)*d1[n])*expup(F(n,5)) for n in range(1,5))
fee=h*h*(F(1999,1000)-loss)/b
print('conditional lower bound in units of 1e-12',fee*10**12//1)
assert fee>F(1,10**8)
assert root(2*h)*v<F(1688,100)
