from pathlib import Path
import sys
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'research214'))
from new import radial,iv,R
from math import factorial,comb
iv.dps=40
L=200
def fourth(x):
 s=L/(2*x)
 return sum(comb(4,j)*(-L)**(4-j)*(2*x)**j*factorial(61+j)/factorial(61)*iv.exp(-s)*sum(s**i/factorial(i) for i in range(62+j)) for j in range(5))
v=[fourth(x) for x,p in radial.data]
w=v[0]+sum(p*(b-a) for (_,p),a,b in zip(radial.data[1:],v,v[1:]))
b=R('.512')
a=R('2.88')
e=iv.sqrt((iv.exp(b)+iv.exp(-b))/2-1)
d=iv.sqrt(R('.0004')*5*R('.064')*iv.sqrt(w)*(iv.exp(3*b)-iv.exp(a))/(3*b-a))
print(w,e,d,e+d)
assert e+d<R('.471')
