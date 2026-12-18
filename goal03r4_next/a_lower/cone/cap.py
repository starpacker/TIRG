"""Exact cap polynomials and simultaneous order bounds for the auxiliary sphere."""
from fractions import Fraction as F
from math import lcm,comb,ceil,isqrt
from functools import lru_cache
from mpmath import iv
from formal import radii,ranks,nblock,block,np,here,seed,base,maxi
from scipy.special import betainccinv
from hashlib import sha256
iv.dps=52
R=iv.mpf
n=nblock*block
alpha=F('15.2')
def rr(q):return R(q.numerator)/q.denominator
den=lcm(*range(1,122,2))
a=[den//(2*i+1)*comb(60,i)*(-1)**i for i in range(61)]
J=sum(a)
C=10**6
@lru_cache(None)
def sphere(k):
    assert 0<=k<=C
    b=a[60];d=1
    for x in a[59::-1]:
        d*=C*C
        b=b*k*k+x*d
    z=F(J*d*C-b*k,2*J*d*C)
    assert 0<=z<=F(1,2)
    return z
def point(P):
    assert 0<P<=F(1,2)
    lo=0;hi=C
    while hi-lo>1:
        m=(lo+hi)//2
        if sphere(m)>=P:lo=m
        else:hi=m
    assert sphere(lo)>=P
    return lo
def success(rank):
    r=int(rank)
    if r<=512:
        p=F(ceil(float(betainccinv(r,n+1-r,np.exp(-float(alpha))))*10**15)+9,10**15)
        a=rr(p)
        y=(1-a)**n
        b=y
        for j in range(1,r):
            y=y*(n+1-j)/j*a/(1-a)
            b+=y
        assert b<iv.exp(-rr(alpha))
    else:
        # Chernoff for the event Bin(n,p) <= r-1.
        k=r-1
        z=alpha**2+2*k*alpha
        q=F(isqrt(z.numerator*10**18//z.denominator)+1,10**9)
        p=(k+alpha+q)/n
        assert n*p>k and (n*p-k)**2>=2*n*p*alpha
    assert 0<p<1
    return p
@lru_cache(None)
def quantile(k):
    p=success(k)
    b=point(p) if p<=F(1,2) else None
    return p,b
def cap(k,num):
    p,b=quantile(k)
    if not num:return p
    assert b is not None
    # sin(theta) = .993 r with r=num/1000
    d=993*num
    h=isqrt(C*C-b*b)
    assert h>=d
    new=(b*isqrt(C*C-d*d)+h*d)//C
    return min(p,sphere(new))
def verify():
    assert __debug__ and n==2**25
    assert F(81,83)<F('.976') and 10*F(81,83)**2<F('3.087')**2
    assert F('12.2')*F(82,83)**2-F(81,83)**2<F('3.310')**2
    assert F('.993')**2*F('3.310')<F('3.267')
    risk=sum(len(ranks(i)) for i in range(len(radii)))
    assert risk<=673 and risk*iv.exp(-rr(alpha))<R('.000169')
    with np.load(here/'sphere.npz') as ar:
        assert str(ar['seed'])==str(seed) and len(set(ar['hashes']))==len(ar['hashes'])==nblock
        assert np.array_equal(ar['radii'],radii)
        H=ar['histograms']
        assert H.shape==(len(radii),maxi) and H.min()>=0 and np.all(H.sum(1)==n)
        print('tests risk',risk,(risk*iv.exp(-rr(alpha))).b,'hash',sha256(H.tobytes()).hexdigest())
    rows=[]
    for i,num in enumerate(radii):
        z=np.cumsum(H[i,::-1])
        for rank in ranks(i):
            t=maxi-1-int(np.searchsorted(z,rank))
            p=cap(rank,num)
            # round upward to simplify all following rational operations
            rows.append((t,F(ceil(p*10**40),10**40),num,rank))
    # An upper envelope for the actual norm over all directions.
    assert 11*F(81,83)**2<F('3.237')**2 and base==10000
    rows.append((32370,F(0),-1,0))
    upper={}
    p=F(1)
    for t,w,i,r in sorted(rows):
        if w<p:
            assert t not in upper
            upper[t]=p-w
            if w<F('1e-7'):print('envelope',t,float(w),i,r)
            p=w
    assert sum(upper.values())==1 and p==0
    print('angular atoms',len(upper))
    return upper
if __name__=='__main__':
    u=verify()
    from scipy.special import gammaincc
    t=np.array(list(u))/base
    p=np.array(list(map(float,u.values())))
    for j in range(20,101,5):
        x=np.sqrt((j/100)/6.4e-6)/2/t
        print('pilot',j,gammaincc(61.5,x)@p*3.466,3.466*((6.4e-6*t*t*123*125*gammaincc(63.5,x)-(j/100)*gammaincc(61.5,x))@p))
