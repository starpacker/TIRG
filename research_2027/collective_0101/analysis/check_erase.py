"""Exact convolution checks for ERASE_ZH, no integration or physical samples."""
from fractions import Fraction as Q
from itertools import product
from collections import defaultdict

def product_field(x,y,gradient=False):
    z = defaultdict(Q)
    for k, v in x.items():
        for l, w in y.items():
            z[tuple(i+j for i,j in zip(k,l))] += v*w*(-sum(i*j for i,j in zip(k,l)) if gradient else 1)
    return z

def cube(x):
    return product_field(x,product_field(x,x))

m,z,a=Q(4,5),Q(8,3),Q(7,23)
zero=(0,0,0)
modes=[k for k in product(range(-2,3),repeat=3) if sum(i*i for i in k)<=4]
X={k:Q(sum((j+7)*i**2 for j,i in enumerate(k))+2*k[0]*k[1]+1,53) for k in modes}
XX=product_field(X,X)
XX[zero]-=z
full3=cube(X)
full2=product_field(X,X,True)
checks=0
for B in [[zero], [k for k in modes if sum(i*i for i in k)<=1],
          [k for k in modes if k[0]*k[1]==0], modes]:
    x={k:X[k]-m*(k==zero) for k in B}
    Y={k:X[k]-x.get(k,0) for k in modes}
    y3,y2=cube(Y),product_field(Y,Y,True)
    r1=product_field(XX,x)
    r2=product_field(X,product_field(x,x))
    r3=cube(x)
    r4=product_field(X,x,True)
    r5=product_field(x,x,True)
    for k in B:
        actual=-(full3[k]-y3[k])/18+a*(full2[k]-y2[k])/4
        residual=-r1[k]/6+r2[k]/6-r3[k]/18+a*(2*r4[k]-r5[k])/4
        assert actual == -z*x[k]/6 + residual
        checks+=1
print("PASS: signed convolution identity on",checks,"coordinates with four deletion sets")
