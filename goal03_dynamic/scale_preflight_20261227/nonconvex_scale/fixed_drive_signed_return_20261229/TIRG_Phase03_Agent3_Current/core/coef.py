from fractions import Fraction as F
from itertools import product
ks=[9*sum(j*j for j in i) for i in product(range(-3,4),repeat=3) if sum(j*j for j in i)<=9]
s=sum(1/(x+F(5,2)) for x in ks)
print(int((81-F(47,2)*s)*3*10**14),int((F(3,2)-s/2)*3*10**14))
