"""Independent order-tail, cap and radial audit. Does not draw any samples."""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from math import comb,ceil,isqrt
from hashlib import sha256
import numpy as np
from mpmath import iv
import sys
base=Path(__file__).resolve().parents[1]/'a_lower'
cone=base/'cone'
iv.dps=58
R=iv.mpf
def rr(x):return R(x.numerator)/x.denominator
def up(x,d):return -((-x)//d)
C=10**6
N=2**25
U=10**40
@lru_cache(None)
def positive(j):
    # First coordinate U on S^122. (1-U)/2 has the Beta(61,61) law.
    assert 0<=j<=C
    a,b=C-j,C+j
    return F(sum(comb(121,i)*a**i*b**(121-i) for i in range(61,122)),(2*C)**121)
@lru_cache(None)
def check_order(k):
    # Use the thresholds as proposals only, independently check the failure event.
    p,u=cap.quantile(k)
    assert 0<p<1
    if u is not None:assert positive(u+1)<p<=positive(u)
    if k<=512:
        q=rr(p)
        odds=(1-q)/q
        mass=comb(N,k-1)*q**(k-1)*(1-q)**(N-k+1)
        below=mass
        for i in range(k-1,0,-1):
            mass=mass*i*odds/(N-i+1)
            below+=mass
        assert below<iv.exp(-R('15.2'))
    else:
        x=N*p
        assert x>k-1 and (x-k+1)**2>=F('30.4')*x
    return p,u
def atoms():
    global cap
    sys.path.insert(0,str(cone))
    import cap
    assert F(81,83)<F('.976') and 10*F(81,83)**2<F('3.087')**2
    assert 11*F(81,83)**2<F('3.237')**2
    assert F('12.2')*F(82,83)**2-F(81,83)**2<F('3.310')**2
    assert F('.993')**2*F('3.310')<F('3.267')
    rows={}
    count=0
    with np.load(cone/'sphere.npz') as f:
        assert int(f['seed'])==57012474025628027503854883370
        assert int(f['block'])==2**17 and int(f['nblock'])==256
        assert len(f['hashes'])==len(set(f['hashes']))==256
        H=f['histograms']
        assert sha256(H.tobytes()).hexdigest()=='8c1e08d2b192b9cf221f18375052b49aee3bdcccce1b1c45c9b9c41f51c08576'
        assert np.all(H.sum(1)==N) and np.min(H)>=0
        assert list(f['radii'])==list(range(0,71,5))+[80,90,100,110,120,140,160,180,210,250]
        for i,r in enumerate(map(int,f['radii'])):
            ranks=[2**j for j in range(20)] if r else sorted({(m*2**k)//8 for m in range(8,16) for k in range(24)}|{2**24})
            assert ranks==list(cap.ranks(i))
            c=np.cumsum(H[i])
            for k in ranks:
                count+=1
                t=int(np.searchsorted(c,N-k+1))
                p,u=check_order(k)
                if r:
                    d=993*r
                    # old projection floors both square roots. Check against the exact polynomial.
                    lo=isqrt(C*C-u*u)
                    assert lo>=d
                    v=(u*isqrt(C*C-d*d)+d*lo)//C
                    p=min(p,positive(v))
                assert p==cap.cap(k,r)
                rows[t]=min(rows.get(t,U),ceil(p*U))
    assert count==656 and count*iv.exp(-R('15.2'))<R('.000165')
    rows[32370]=0
    prev=U
    out=[]
    for t,y in sorted(rows.items()):
        if y<prev:
            out.append((t,prev-y))
            prev=y
    assert sum(m for _,m in out)==U and len(out)==239
    print('order tests, atoms, risk below',count,len(out),'.000165',flush=True)
    return out
def inward(a,d):return a//d,up(a,d)
G=10**6
T=10**210
J=10**30
IPI=318309886183790671537767526745
def decay(z):
    # enclose exp(-z/G) via orders 17 and 18 and ten interval squarings.
    d=G*1024
    assert 0<z<d
    l=h=L=H=T
    for i in range(1,19):
        l=l*z//(d*i)
        h=up(h*z,d*i)
        if i%2:L-=h;H-=l
        else:
            if i<18:L+=l
            H+=h
    assert 0<L<=H<=T
    for _ in range(10):
        L=L*L//T;H=up(H*H,T)
    return L,H
@lru_cache(32768)
def gamma(z):
    # Compute Q(123/2,z/G) and Q(127/2,z/G) bounds with positive terms only.
    lo,hi=decay(z)
    a=isqrt(z*T*T*IPI//(G*J))
    b=1+isqrt(z*T*T*(IPI+1)//(G*J))
    # erfc(sqrt x) / [exp(-x)sqrt(x/pi)] by degree 3 and 4 Mills fractions.
    # E=2/(2x+1/(1+2/(2x+3/(1+4/(2x))))).
    def erfc(order):
        r,s=0,1
        for i in range(order,0,-1):
            if i%2:r,s=i*s,r+s
            else:r,s=i*G*s,2*z*s+G*r
        return 2*G*T*s,2*z*s+G*r
    u,v=erfc(3)
    L=u//v
    h,j=erfc(4)
    H=up(h,j)
    assert 0<L<=H
    m=n=2*T
    L+=m;H+=n
    for k in range(1,63):
        m=m*2*z//(G*(2*k+1))
        n=up(n*2*z,G*(2*k+1))
        L+=m;H+=n
        if k==60:
            A=L*lo*a//(T*T)
            B=up(H*hi*b,T*T)
    D=up(H*hi*b,T*T)
    assert 0<=A<=B<=D
    return A,B,D
def radial(out):
    assert R(IPI)/J<1/iv.pi<R(IPI+1)/J
    assert iv.exp(R('1.5'))/R('1.2929168')<R('3.467')
    # sum the same probabilities, with a 10x finer radius and tighter analytic erfc.
    target=[tuple(map(int,s.split())) for s in (cone/'force.tsv').read_text().splitlines()[1:]]
    assert [k for k,p,e in target]==list(range(20,301))
    scale=156250*10**8
    ratios=[]
    for k,p,e in target:
        P=E=0
        for t,m in out:
            z=isqrt(k*G*G*scale//(400*t*t))
            assert z<1023*G
            u,v=gamma(z)[1:]
            h=gamma(z+1)[0]
            P+=m*u
            E+=m*(123*125*100*t*t*v-k*scale*h)
        x=F(P*3467,1000*U*T)
        y=F(E*3467,1000*U*T*100*scale)
        assert 0<x<=F(p,10**60) and 0<y<=F(e,10**60),(k,float(x),p/1e60,float(y),e/1e60)
        ratios.append((float(x*10**60/p),float(y*10**60/e)))
    print('independent tighter radial bounds, all D=.20 to 3.00, ratio range',np.min(ratios,0),np.max(ratios,0))
if __name__=='__main__':
    assert __debug__
    radial(atoms())
