"""Exact projection of d(Psi) in the comparison Gaussian."""
from fractions import Fraction as F
from itertools import product
from functools import cache
from collections import Counter
m=F('2.974')
b=F('.824')
norm=lambda x:9*sum(a*a for a in x)
wave=[k for k in product(range(-3,4),repeat=3) if norm(k)<=81]
K={k:norm(k) for k in wave}
Q={k:K[k]+m for k in wave}
V=sum(1/q for q in Q.values())
s=sum(k/Q[i]for i,k in K.items())
O=(0,0,0)
def add(k,l):return tuple(i+j for i,j in zip(k,l))
def neg(k):return tuple(-i for i in k)
@cache
def g(ks):
    t=sum(ks)
    return (t*t-2*sum(x*x for x in ks)+m*t)/(100*(t+3*m))
def a(i,j,h):
    return g(tuple(sorted((K[i],K[j],K[h]))))
def costs():
    ww=Counter()
    for i,j in product(wave,repeat=2):ww[add(i,j)]+=1/(Q[i]*Q[j])
    c=F('.02')*s-b*(1+V/2)-b**3/6
    lin=m-1-(b*b+V)/2
    d={}
    for h in wave:
        quad=2*sum((a(i,j,h)-b/2)**2/(Q[i]*Q[j])for i in wave if (j:=add(h,neg(i))) in Q)
        cube=sum(ww[add(h,neg(i))]/Q[i] for i in wave)/6
        d[h]=(c*c*(h==O),lin**2/Q[h],quad,cube)
    return d
if __name__=='__main__':
    d=costs()
    for c in [F(0),F('.3'),F('.6'),F(1)]:
        p=[sum(d[h][j]/(1+c*K[h])for h in d)for j in range(4)]
        print(c,*map(float,p),float(sum(p)/2),flush=True)
