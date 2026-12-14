from itertools import product
from fractions import Fraction as Q
K={k:9*sum(i*i for i in k) for k in product(range(-3,4),repeat=3) if sum(i*i for i in k)<=9}
a=sum(Q(v,v+1) for v in K.values())
b=sum(Q(2*(9*sum(x*y for x,y in zip(i,j)))**2,(u+1)*(v+1)) for i,u in K.items() for j,v in K.items() if tuple(x+y for x,y in zip(i,j)) in K)
print(float(a),float(b),float((a*a+b)/5000))
assert (a*a+b)/5000<Q(19,5)
