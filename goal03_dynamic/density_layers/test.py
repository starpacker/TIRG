"""Sharp failure of a staged entropy relaxation on exact conditional Gaussians."""
from fractions import Fraction as F
from itertools import product
from math import isqrt,factorial,comb,ceil
from collections import Counter
import json
assert __debug__
K=Counter(9*sum(i*i for i in t) for t in product(range(-3,4),repeat=3) if 0<sum(i*i for i in t)<=9)
assert sum(K.values())==122
m,b,a=F('2.974'),F('.824'),F('3.6')
def log1p(x):
    assert x>=0
    u=x/(2+x)
    n=26
    l=2*sum(u**(2*j+1)/(2*j+1) for j in range(n))
    return l+2*u**(2*n+1)/((2*n+1)*(1-u*u))
def halfmoment():
    def arctan(k,N):
        return sum(F((-1)**j,(2*j+1)*k**(2*j+1)) for j in range(N))
    lo=16*arctan(5,22)-4*arctan(239,7)
    hi=16*arctan(5,23)-4*arctan(239,6)
    sc=10**22
    y=F(isqrt(2*sc**2/(m*hi)//1),sc)
    assert y*y*m*hi<=2 and (y+F(2,sc))**2*m*lo>=2
    return y,y+F(2,sc)
def row(s,l):
    u,v=halfmoment()
    r=sum(n/(m+k+l) for k,n in K.items())
    t=sum(n*k/(m+k+l) for k,n in K.items())
    def V(z):
        E=[F(1),s*z,1/m,2*s*z/m,3/m**2]
        _,x,y,w,h=[sum(comb(i,j)*a**(i-j)*E[j] for j in range(i+1)) for i in range(5)]
        return (m*((m-1-r/2)*(y-b*x)+(F('.02')*t-m*b)*(x-b)-(h-b*w)/6)
                -(1+l*r)*(m-1-(y+r)/2))/2
    ent=sum(n*(k+m)/4*(log1p(l/(m+k))-l/(m+k+l)) for k,n in K.items())
    return min(V(u),V(v)),max(V(u),V(v)),ent,l*l*r/4
def down(x):
    n=x*10**16//1
    return f'{n//10**16}.{n%10**16:016d}'
def up(x):
    n=ceil(x*10**16)
    return f'{n//10**16}.{n%10**16:016d}'
def run():
    test=[row(-1,8),row(1,15)]
    low,high,entropy,transverse=[sum(t)/2 for t in zip(*test)]
    zero=m**2*(a-b)**2/4
    sigma2=sum((m*(a-b)**2/4)**j/factorial(j) for j in range(51))-1
    assert low-zero-entropy>F('.353') and zero+transverse-high>20 and sigma2>16**2
    return dict(potential=[down(low),up(high)],mean_energy=up(zero),entropy_price_upper=up(entropy),
        positive_surplus=down(low-zero-entropy),actual_transverse=down(transverse),
        deficit_with_Fisher=down(zero+transverse-high),comparison_sigma2_lower=down(sigma2),
        stationary_density_estimated=False,gate_D=False)
if __name__=='__main__':print(json.dumps(run(),indent=1))
