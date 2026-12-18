"""Algebraic envelopes for unchanged readout, conditional on clean pulse amplitude."""
from fractions import Fraction as F
from math import prod
from collections import defaultdict
from itertools import product
nu=list(map(F,('.000748','.000439','.000224')))
a=[1-F('.000975')*(q+F('1.67')) for q in (10,19,46)]
t=[a[i]**4-prod(a[j] for j in range(3) if j!=i)**4 for i in range(3)]
c=[F('-.115'),(F('.92')*t[2]+F('.115')*t[0])/t[1],F('-.92')]
assert sum(x*y for x,y in zip(t,c))==0 and -F('.208')<c[1]<-F('.207')
def noise(z,absolute=True):
    # z is 5 x 3. Each edge has two cross-time placements of the chosen single leg.
    w=defaultdict(F)
    for j,i,b in product(range(4),range(3),range(2)):
        indices=tuple((j+(int(k==i)^b),k) for k in range(3))
        for mask in range(8):
            names=tuple(idx for k,idx in enumerate(indices) if (mask>>k)&1)
            term=(-1)**b*c[i]/4*prod(z[h][k] for h,k in indices if (h,k) not in names)
            w[names]+=abs(term) if absolute else term
    value=w.pop(())
    return value,sum(v*v*prod(nu[k] for _,k in u) for u,v in w.items())/2
def pulses(d,s,u,v):
    z=[[F(0)]*3 for _ in range(5)]
    z[2][0]=z[2][1]=s
    z[1][2]=v*s
    z[3][2]=-v*s
    z[0 if u>0 else 4][0]=d
    return z
def marker(power):
    return [[F(int(j in (1,2,3)))*power,0,0] for j in range(5)]
if __name__=='__main__':
    for j in (100,110,120,130,150,170,190):
        s=F(j,1000)
        z=pulses(F('.283'),s,1,1)
        b,v=noise(z,False)
        _,h=noise(z)
        print('s, mean, variance, unsigned, relative',*map(float,(s,b,v,h,h/b**2)))
    for r in (1,2,3,4):
        print('marker amplitude, variance',r,float(noise(marker(r))[1]))
