"""Independent exact Fourier polynomial audit of the Gaussian divergence identity."""
from fractions import Fraction as F
from itertools import product
from functools import cache
from collections import Counter,defaultdict
import json

assert __debug__
m=F('2.974')
b=F('.824')
o=(0,0,0)
def K(i):return 9*sum(t*t for t in i)
def q(i):return m+K(i)
def ell(i):return m/6+F(K(i),8)
def add(i,j):return tuple(x+y for x,y in zip(i,j))
def neg(i):return tuple(-x for x in i)
def R(i,j):return 2/(q(i)**2+q(j)**2)
def C(i,j):return q(i)*R(i,j)

S=tuple(i for i in product(range(-3,4),repeat=3) if K(i)<=81)
shell=Counter(map(K,S))
Q=sorted(shell)
H=dict(zip(Q,[b*m/2]+list(map(F,('-5.5854','-1.9691','3.8531','9.5563','16.1891','23.9987','35.7399','42.6200'))),strict=True))
L={s:F(t)/shell[s] for s,t in zip(Q,(533733,9523292,16299815,7940084,3728472,
                         26540395,41227364,39269538,100000000),strict=True)}
sig=sum(1/q(i) for i in S)
e1=m-1-(b*b+sig)/2
e0=-b-b**3/6-b*sig/2+F('.02')*sum(K(i)/q(i) for i in S)
assert len(S)==123 and sorted(shell)==[0,9,18,27,36,45,54,72,81]
pairs=defaultdict(list)
for i,j in product(S,repeat=2):pairs[add(i,j)].append((i,j))
assert sum(len(pairs[k]) for k in S)==7009

def base(k):return b/2-H[K(k)]/q(k)

@cache
def d0(a,c,f):
    t=(a,c,f)
    u=sum((m+s)*(sum(t)-2*s) for s in t)/100
    return (u-sum(H[s] for s in t))*(m+f)/L[f]/sum((m+s)**2/L[s] for s in t)


def d(i,j):return d0(K(i),K(j),K(add(i,j)))


def orbit(i):return tuple(sorted(map(abs,i)))
def prices(i):
    wick=sum(ell(add(i,j))*C(i,j)**2/q(j) for j in S if j!=neg(i))
    aux=ell(o)*sum(R(i,j)/q(j) for j in S)
    diag=base(i)**2/(4*ell(i))
    rem=sum(d(a,z)**2 for a,z in pairs[i])/(4*ell(o))
    t=(ell(o)*base(i)+ell(i)*sum(d(a,z) for a,z in pairs[i]))/(ell(o)+ell(i)*len(pairs[i])) if i!=o else F()
    gain=t*t*(1/ell(i)+len(pairs[i])/ell(o))/4
    prior=1-e1/q(i)-wick-aux-diag-rem
    return [1-e1/q(i),wick,aux,diag,rem,prior,gain,prior+gain]


def identity():
    # Raising two slots by Wick insertion; symmetrize with labelled legs.
    from itertools import permutations
    assert base(o)==0
    s={i:K(i) for i in S}
    for i,j in product(S,repeat=2):
        assert q(i)*C(i,j)+q(j)*C(j,i)==2
        assert q(i)**2*R(i,j)+q(j)**2*R(j,i)==2
    tri=set()
    for k in S:
        for i,j in pairs[k]:
            tri.add(tuple(sorted([s[i],s[j],s[k]])))
    for t in tri:
        pred=target=F()
        for i,j,k in permutations(t):
            x,z,v=m+i,m+j,m+k
            pred+=x*v*2*x/(x*x+z*z)*(b/2-H[k]/v-d0(i,j,k))
            target+=v*(b/2-F(i+j-k,100))
        assert pred==target
    # Fix a by signed coordinate permutations. Complete the quartet by momentum
    # conservation. 3 pair partitions supply the three possible pair-sum rates.
    n=0
    size=Counter(map(orbit,S))
    for a,w in size.items():
        for e in S:
            t=add(a,e)
            for i,j in pairs[neg(t)]:
                assert K(t)+K(add(a,i))+K(add(a,j))==s[a]+s[e]+s[i]+s[j]
                n+=w
    assert n==sum(len(row)**2 for row in pairs.values())
    return len(tri),n


def run():
    tri,n=identity()
    rows={k:prices(k) for k in sorted(set(map(orbit,S)))}
    a=min(t[5] for t in rows.values())
    c=min(t[7] for t in rows.values())
    assert a>F('.29067591675614') and c>F('.29068257110608')
    def floor(x):
        z=str(x*10**16//1).zfill(17)
        return z[:-16]+'.'+z[-16:]
    return dict(e0=str(e0),e1=str(e1),modes=len(S),shell_triples=tri,ordered_quartets=n,
                simple_lower=floor(a),shifted_lower=floor(c),
                by_orbit=[dict(rep=k,simple=floor(t[5]),shifted=floor(t[7])) for k,t in rows.items()])


if __name__=='__main__':
    print(json.dumps(run(),indent=1))
