"""Independent finite-field DFT of marker counts up to degree 18."""
from itertools import combinations_with_replacement, permutations, product
from math import comb,prod
import numpy as np
from scipy.special import ive
import rank
def key(v):return tuple(sorted(map(abs,v)))
def dft(p,g,expected):
    # Invert in F_p at 60th roots. A nonzero frequency <= 54 cannot alias zero.
    assert all(p%i for i in range(2,30001))
    w=pow(g,(p-1)//60,p)
    assert pow(w,60,p)==1 and all(pow(w,i,p)!=1 for i in (30,20,12))
    twiddle=np.array([(pow(w,j,p)+pow(w,-j,p))%p for j in range(60)],dtype=np.int64)
    nodes=np.array(list(combinations_with_replacement(range(31),3)),dtype=np.int64)
    weights=np.array([len(set(permutations(t)))*2**sum(0<x<30 for x in t) for t in nodes],dtype=np.int64)
    assert int(weights.sum())==60**3
    inv=pow(60**3,-1,p)
    def coeff(z):return int(np.dot(weights,z))*inv%p
    V=np.array([k for k in product(range(-3,4),repeat=3) if sum(x*x for x in k)<=9 and
                tuple(reversed(k))>tuple(-i for i in reversed(k))])
    assert len(V)==61 and p*p<2**62
    freq=twiddle[(nodes@V.T)%60]
    t=np.zeros((19,len(nodes)),np.int64)
    t[0]=1
    for j in range(len(V)):
        t[1:]=(t[1:]+t[:-1]*freq[:,j])%p
    for m in range(19):assert coeff(t[m])==expected[0][m]%p
    classes={key(v) for v in V}
    ref=rank.modes()
    for group in classes:
        js=[i for i,v in enumerate(V) if key(v)==group]
        h=freq[:,js]
        q=np.ones_like(h)
        for m in range(1,19):
            a=(q*h)%p
            value=coeff(a.sum(1)%p)
            counts=[u for u,v in zip(expected[1][m],ref) if key(v)==group]
            assert len(set(counts))==1 and value==sum(counts)%p
            q=(t[m,:,None]-a)%p
    print('DFT modulus, nodes, orbit classes',p,len(nodes),len(classes))
def phase():
    # High precision numerical comparison against the exact Gaussian phase response.
    from scipy.integrate import quad
    def loss(t):
        h=np.sqrt(np.pi*t)/2*(ive(0,t/2)+ive(1,t/2))
        return -np.log(h)
    for q,v in sorted(rank.losses().items()):
        z=(1-.001*(q+1.5))**2/(.002*q)
        out=quad(lambda x:np.exp(-x)*loss(x*z),0,np.inf)[0]/(1-4.168/(2*q)-1/(2*q*q))
        upper=float(v.b)
        assert out<upper<out*1.07
        print('harmonic loss, direct check, upper',q,out,upper)
if __name__=='__main__':
    assert __debug__
    counts=rank.counts()
    primes=[(900000421,2),(900000601,13),(900000781,10)]
    assert prod(p for p,g in primes)>18*comb(61,18)*2**18
    for p,g in primes:dft(p,g,counts)
    phase()
