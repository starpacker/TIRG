"""A translation equivariant polynomial covariance with constant comparison error."""
from fractions import Fraction as F
from functools import cache
from itertools import product
from collections import Counter,defaultdict
from math import ceil
import json

assert __debug__
m,b=F('2.974'),F('.824')
def K(i):return 9*sum(a*a for a in i)
S=tuple(i for i in product(range(-3,4),repeat=3) if K(i)<=81)
ns=Counter(map(K,S))
keys=sorted(ns)
q=lambda k:k+m
L=lambda k:m/6+F(k,8)
tr=sum(v/q(k) for k,v in ns.items())
e0=-b-b**3/6-b*tr/2+sum(n*k/q(k) for k,n in ns.items())/50
e1=m-1-(b*b+tr)/2
H=dict(zip(keys,map(F,[m*b/2,'-5.5854','-1.9691','3.8531','9.5563','16.1891','23.9987','35.7399','42.6200']),strict=True))
w={k:F(t)/ns[k] for k,t in zip(keys,[533733,9523292,16299815,7940084,3728472,26540395,41227364,39269538,100000000],strict=True)}
add=lambda i,j:tuple(a+b for a,b in zip(i,j))
sub=lambda i,j:tuple(a-b for a,b in zip(i,j))

@cache
def r(i,j):return 2/(q(i)**2+q(j)**2)
@cache
def c(i,j):return q(i)*r(i,j)
@cache
def z(i,j,k):
    t=(i,j,k)
    m3=sum(q(s)*(sum(t)-2*s) for s in t)/100
    return (m3-sum(H[s] for s in t))*q(k)/w[k]/sum(q(s)**2/w[s] for s in t)
@cache
def ell(i,j,k):
    return c(i,j)*(b/2-H[k]/q(k)-z(i,j,k))
@cache
def quad(i,j,k):
    return L(0)*r(i,j)+(L(k)*c(i,j)**2 if k else 0)

def out(x):
    y=ceil(x*10**16)
    return str(y//10**16)+'.'+str(y%10**16).zfill(16)


def proof():
    assert len(S)==123 and 0<e0<F('.00142') and -F('.00006')<e1<0
    row=defaultdict(F)
    linear=defaultdict(F)
    free=defaultdict(F)
    HSc=Counter()
    mom=Counter()
    groups=Counter()
    for a in S:
        i=K(a)
        for d in S:
            j=K(d)
            t=add(a,d)
            k=K(t)
            assert c(i,j)*q(i)+c(j,i)*q(j)==2
            row[a]+=quad(i,j,k)/q(j)
            HSc[d]+=quad(i,j,k)/q(j)
            groups[t]+=c(i,j)**2/q(j)*L(k) if k else F()
            if k not in ns:continue
            free[t]+=z(i,j,k)**2*q(i)**2*r(i,j)/(4*L(0))
            lin=(ell(i,j,k)+ell(k,j,i))/2
            linear[d]+=lin**2/q(j)
            p=(i,j,k)
            target=sum(q(u)*(b/2-F(sum(p)-2*u,100)) for u in p)
            assert sum(q(l)*(b/2-H[l]/q(l)-z(g,h,l))
                       for g,h,l in [(i,j,k),(k,i,j),(j,k,i)])==target
            mom[p]+=1
    cost={}
    for a in S:
        i=K(a)
        correction=(b/2-H[i]/q(i))**2/(4*L(i))
        cost[a]=row[a]+e1/q(i)+free[a]+correction
    assert max(cost.values())<F('.71')
    assert max(row.values())<F('.034')
    return dict(shells=keys,modes=len(S),ordered_triads=sum(mom.values()),
        mean_error_upper=out(e0),linear_error_before_covariance=str(e1),
        covariance_loss_upper=out(max(cost.values())),wick_shift_upper=out(max(row.values())),
        completion_free_upper=out(max(free.values())),
        completion_shared_upper=out(max((b/2-H[i]/q(i))**2/(4*L(i)) for i in keys)),
        linear_HS_squared_mean_upper=out(sum(linear.values())),
        max_linear_HS_whitened_upper=out(max(linear.values())),
        max_gram_HS_squared_whitened_upper=out(max(HSc.values())),
        quadratic_trace_mean_upper=out(sum(row.values())),
        max_gram_coherent_squared_whitened_upper=out(max(groups.values())),
        loss_by_orbit={str(a):out(v) for a,v in cost.items() if tuple(sorted(a))==a and min(a)>=0})

if __name__=='__main__':
    print(json.dumps(proof(),indent=2))
