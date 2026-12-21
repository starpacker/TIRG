"""Exact Hilbert--Schmidt tables of weighted Fourier transfers, by ordered momentum."""
from fractions import Fraction as F
from collections import Counter,defaultdict
from itertools import product
from math import isqrt,lcm,factorial
import json
scale=10**10
D=500
coord=[i for i in product(range(-3,4),repeat=3)if sum(t*t for t in i)<=9]
wave=lambda x:x[0]+32*x[1]+1024*x[2]
energy={wave(x):1487+4500*sum(v*v for v in x)for x in coord}
assert len(energy)==123
def rt(x):
    assert x>=0
    y=F(x)*scale**2
    a=isqrt(y.numerator//y.denominator)
    return a+int(a*a<y)
def operators(absolute=False):
    P=lcm(*set(energy.values()))
    c={k:P*D//v for k,v in energy.items()}
    b0=-F('.824')-F('.824')**3/6+sum((F('.02')*(F(u,D)-F('2.974'))-F('.412'))*D/u for u in energy.values())
    b1=F('1.974')-F('.824')**2/2-sum(F(D,2*i)for i in energy.values())
    hs={(1,0):F(energy[0],D)*b0*b0,(1,1):b1*b1,(2,0):123*b1*b1}
    # Each entry is (total q numerator, product of scaled covariances).
    pairs=defaultdict(list)
    for i,a in energy.items():
        for j,b in energy.items():
            pairs[i+j].append((a+b,c[i]*c[j],(a,b)))
    raw=defaultdict(Counter)
    for p,rows in pairs.items():
        # Four old, none created. Two old and two created.
        A=sum(w for a,w,h in rows)
        B=sum(a*a*w for a,w,h in rows)
        raw[2,2][p]=A*B
        raw[4,0][0]+=2*A*B+2*sum(a*w for a,w,h in rows)**2
        if p in energy:
            q=energy[p]
            for a,w,(x,y) in rows:
                # d=2 kernel = (lambda - 2 q_x - 44.174)/100.
                v=a+q-22087
                raw[1,2][p]+=c[p]*w*(q*(v-2*q))**2
                terms=[j*(v-2*j)for j in (x,y)]
                raw[2,1][p]+=c[p]*w*(sum(map(abs,terms))if absolute else sum(terms))**2
        for i,q in energy.items():
            j=i+p
            if j in energy:
                u=energy[j]
                raw[1,3][j]+=A*c[i]*c[j]*u*u
                raw[3,1][j]+=(B+2*q*sum(a*w for a,w,h in rows)+q*q*A)*c[i]*c[j]
            if j==0:
                for a,w,(x,y)in rows:
                    v=a+q-22087
                    terms=[j*(v-2*j)for j in (x,y,q)]
                    raw[3,0][0]+=w*c[i]*(sum(map(abs,terms))if absolute else sum(terms))**2
    for (a,b),row in raw.items():
        power=a+b
        if power==4:den=P**4*(D*factorial(a)*factorial(b))**2
        else:
            assert power==3
            den=P**3*(100*D*D*factorial(a)*factorial(b)//2)**2
        hs[a,b]=F(max(row.values()),den)
    assert len(hs)==10
    op=[[0]*11 for i in range(13)]
    for (a,b),x in hs.items():
        for m in range(a,11):
            n=m-a+b
            if n:op[n][m]+=rt(x*factorial(m)*factorial(n)/factorial(m-a)**2)
    return hs,op
if __name__=='__main__':
    import sys
    h,A=operators("--absolute"in sys.argv)
    print(json.dumps(dict(scale=scale,coeff={str(k):str(y)for k,y in h.items()},matrix=A),indent=1))
