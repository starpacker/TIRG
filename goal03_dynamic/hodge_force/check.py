"""Stationary comparison: exact Gaussian Wick norms of i_(D-U) H."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import ceil,isqrt
import json

O=(0,0,0)
K={a:9*sum(i*i for i in a) for a in product(range(-3,4),repeat=3) if sum(i*i for i in a)<=9}
assert len(K)==123
b=F('.824')
r=F('2.974')
q={a:k+r for a,k in K.items()}
trace=sum(1/t for t in q.values())
e0=F('.02')*sum(k/q[a] for a,k in K.items())-b*(1+trace/2)-b**3/6
e1=r-1-(b*b+trace)/2


@lru_cache(None)
def sub(k,c):
    return tuple(i-j for i,j in zip(k,c))


@lru_cache(None)
def h(a,k):
    """H_{a,-k} coefficient. The remaining field leg is c=k-a."""
    if a not in K or sub(k,a) not in K:
        return F()
    return F(K[a]-K[k],25)/(q[a]+q[k]+q[sub(k,a)])


@lru_cache(None)
def sym(ks):
    qs=[k+r for k in ks]
    return sum(z*(F(sum(ks)-2*k,100)-b/2) for z,k in zip(qs,ks))/sum(qs)


def g(k,a,c):
    if raw:
        return F(K[a]+K[c]-K[k],100)-b/2
    return sym(tuple(sorted((K[k],K[a],K[c]))))


raw=False


@lru_cache(None)
def pairs(k):
    return tuple((sub(k,c),c) for c in K if sub(k,c) in K)


@lru_cache(None)
def contraction(k):
    return sum(h(a,k)/q[c] for a,c in pairs(k))


@lru_cache(None)
def linear(k):
    return e0*h(O,k)+2*sum(h(a,k)*g(a,c,k)/q[c] for a,c in pairs(k))


def kernel(k,legs):
    """Exact symmetric kernel for ordered inputs in centred, unwhitened Wick coordinates.

    Both output k and each input are integer momentum triples. No factorial is
    implicit in the expansion over ordered inputs. The vacuous input sum is zero.
    """
    if k not in K or any(i not in K for i in legs):
        return F()
    if tuple(sum(i[j] for i in legs) for j in range(3))!=k:
        return F()
    n=len(legs)
    if n==0:
        return e1*contraction(O)
    if n==1:
        return linear(k)
    if n==2:
        return (e1*sum(h(a,k) for a in legs)-contraction(k))/2
    if n==3:
        return sum(h(sub(k,c),k)*g(sub(k,c),legs[i-1],legs[i-2])
                   for i,c in enumerate(legs) if sub(k,c) in K)/3
    if n==4:
        return -sum(h(sub(k,c),k) for c in legs)/24
    return F()


def verify_projection():
    for k in K:
        for a,c in pairs(k):
            y=F(K[a]+K[c]-K[k],100)-b/2
            assert y-(q[a]*h(a,k)+q[c]*h(c,k))/2==g(k,a,c)
    assert sum(len(pairs(k)) for k in K)==7009


@lru_cache(None)
def pair_weights():
    table=defaultdict(F)
    # (u,-w) ranges over ordered pairs, including sums outside the retained ball.
    for u,w in product(K,repeat=2):
        table[sub(u,w)]+=1/(q[u]*q[w])
    return table


@lru_cache(None)
def triple_weight(k):
    T=pair_weights()
    return sum(T[sub(k,i)]/q[i] for i in K)


@lru_cache(None)
def quadratic_weight(k):
    return sum(g(k,a,c)**2/(q[a]*q[c]) for a,c in pairs(k))


def energy(k):
    P=pairs(k)
    p0=kernel(k,())**2
    p1=kernel(k,(k,))**2/q[k]
    p2=2*sum(kernel(k,(a,c))**2/(q[a]*q[c]) for a,c in P)
    p3=2*sum(h(a,k)**2*quadratic_weight(a)/q[c] for a,c in P)
    p4=sum(h(a,k)**2*triple_weight(a)/(6*q[c]) for a,c in P)
    diag=(p3,p4)
    T=pair_weights()
    for a,c in P:
        for p,d in P:
            z=sub(a,d)
            m=h(a,k)*h(p,k)/(q[c]*q[d])
            if z in K:
                p3+=4*m*g(a,d,z)*g(p,c,z)/q[z]
            p4+=m*T[z]/2
    assert min(p0,p1,p2,p3,p4)>=0
    return (p0,p1,p2,p3,p4),diag


def display(x):
    z=ceil(x*10**20)
    return ('-' if z<0 else '')+str(abs(z)//10**20)+'.'+str(abs(z)%10**20).zfill(20)


def report():
    assert __debug__
    linear.cache_clear()
    quadratic_weight.cache_clear()
    if not raw:
        verify_projection()
    total=[F()]*5
    diag=[F()]*2
    shells={}
    for k,n in sorted(Counter(tuple(sorted(map(abs,i))) for i in K).items()):
        vv,dd=energy(k)
        shells[str(k)]=dict(multiplicity=n,energy_upper=[display(x*n) for x in vv])
        for j,v in enumerate(vv):
            total[j]+=n*v
        for j,v in enumerate(dd):
            diag[j]+=n*v
    m=sum(total)
    root=isqrt((10**40*m)//1)
    assert F(root,10**20)**2<=m<F(root+1,10**20)**2
    if not raw:
        assert m<F('.051967')**2
    return dict(scope='comparison Gaussian gamma only, unwhitened Fourier vector',
           full_dimension=len(K),projection_identities=None if raw else 7009,
           energy_upper_by_degree=list(map(display,total)),
           degree_3_4_diagonal_upper=list(map(display,diag)),
           degree_3_4_interference_upper=[display(x-y) for x,y in zip(total[3:],diag)],
           total_energy_upper=display(m),norm_interval=[display(F(t,10**20)) for t in (root,root+1)],
           by_output_orbit=shells)


if __name__=='__main__':
    proj=report()
    raw=True
    print(json.dumps({'i_(D-U) H':proj,'i_D H':report()},indent=2))
