from fractions import Fraction as F
from math import prod
a=F('.2');b=F('.004')
for t in range(9,82):
 c=a+b*t
 d=F('.757')*b*t*t+(b+F('.9514')*a)*t+a-c*c
 assert d>9*c
print(float((122*a+6372*b)/18))
