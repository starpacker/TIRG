"""Damped, positive bivariate transfer. Exact marked-state and analytic Gaussian checks."""
from fractions import Fraction as F
import numpy as np
from math import comb
import mpmath as mp
from itertools import product
def root(n,s,t):
    v=[1,s/2]
    for k in range(2,n+1):
        v.append((s*v[-1]-t*v[-2])/(2*k))
    return v[:n+1]
def shift(n,s,t):
    f=root(n,s,t)
    return np.array([[f[i-j] if i>=j else 0 for j in range(n+1)] for i in range(n+1)],dtype=object)
def finite():
    # Integer passive gate. Constant per-step damping exp(-t/2) divided out on both sides.
    # These marks test the polynomial identity only. Normalized likelihood is tested below.
    n=5
    t=F(1,8)
    zero=np.zeros((n+1,n+1),dtype=object)
    h={k:shift(n,F(k,4),t) for k in (-2,-1,1,2)}
    P=[(1,1,2),(-1,-2,2),(0,1,1),(0,-2,3)] # destination offset, proposal mark, integer mass
    assert sum(c for j,s,c in P)==8
    M=[zero.copy() for _ in range(3)]
    M[0][0,0]=F(1)
    # Keep step 0 as preparation here. Two noisy readouts, in integer units.
    for j in range(5):
        Y=[zero.copy() for _ in range(3)]
        for i in range(3):
            for step,s,c in P:
                out=(i+step)%3
                Y[out]+=c*(h[s]@M[i]@h[s].T)
        M=Y
        if j in (0,4):
            for i in range(3):M[i]*=1+int(i==(j//4))
    Z=[zero.copy() for _ in range(3)]
    for marks in product(P,repeat=5):
        i=0;mass=1;u=0
        for j,(step,s,c) in enumerate(marks):
            i=(i+step)%3
            u+=s
            mass*=c
            if j in (0,4):mass*=1+int(i==(j//4))
        f=root(n,F(u,4),5*t)
        Z[i]+=np.outer(f,f)*mass
    assert all((u==v).all() for u,v in zip(M,Z))
    print('finite rational entries checked',len(M)*(n+1)**2,'sum',sum(x.sum() for x in M))
def gaussian():
    # Uniform three-state ring, signed Gaussian innovation, independent rejection.
    # A film records the ring position. Exact transfer of the hidden real proposal.
    mp.mp.dps=70
    n=10
    t=mp.mpf('.0025')
    a=mp.mpf(3)/4
    v=mp.sqrt(t/2)
    def cdf(k):
        if k==0:return mp.mpf('.5')
        if k%2==0:return 0
        j=(k-1)//2
        return (-1)**j*v**k/(mp.sqrt(2*mp.pi)*2**j*mp.factorial(j)*k)
    plus=np.zeros((n+1,n+1),dtype=object)
    for i,j in product(range(n+1),repeat=2):
        plus[i,j]=sum((t/2)**l/mp.factorial(l)*comb(i+j-2*l,i-l)*cdf(i+j-2*l)
                      for l in range(min(i,j)+1))*mp.exp(-t/2)
    R=np.fromfunction(lambda i,j:(-1)**(i+j),(n+1,n+1),dtype=int)
    minus=R*plus
    # Independent half-normal moments and a triangular polynomial Gram product.
    B=np.zeros_like(plus)
    G=np.zeros_like(plus)
    for i,j in product(range(n+1),repeat=2):
        if i>=j and (i-j)%2==0:
            k=(i-j)//2
            B[i,j]=(-t/4)**k/(mp.factorial(k)*2**j*mp.factorial(j))
        G[i,j]=(2*mp.sqrt(t))**(i+j)*mp.gamma(mp.mpf(i+j+1)/2)/(2*mp.sqrt(mp.pi))
    assert max(abs(z) for z in (mp.exp(-t/2)*(B@G@B.T)-plus).flat)<mp.mpf('1e-65')
    # Ordinary truncated bivariate products. First 48 unobserved steps retain the uniform state.
    def mul(x,y):
        z=np.zeros_like(x)
        for i,j in product(range(n+1),repeat=2):
            if x[i,j]:z[i:,j:]+=x[i,j]*y[:n+1-i,:n+1-j]
        return z
    start=np.zeros_like(plus)
    for j in range(n+1):
        start[j,j]=mp.exp(-24*t)*(24*t)**j/mp.factorial(j)
    step=[(1-a)*(plus+minus),a*plus,a*minus]
    K=step
    for _ in range(2):
        K=[sum(mul(K[i],K[(k-i)%3]) for i in range(3)) for k in range(3)]
    P=[1-a,a*mp.ncdf(mp.sqrt(2*t)),a*mp.ncdf(-mp.sqrt(2*t))]
    for _ in range(2):P=[sum(P[i]*P[(k-i)%3] for i in range(3)) for k in range(3)]
    # Four increments commute here only. Group identical triples of counts exactly.
    U={};W={}
    for i in range(5):
        for j in range(5-i):
            k=4-i-j
            p=start
            for r,l in enumerate((i,j,k)):
                for _ in range(l):p=mul(p,K[r])
            weight=comb(4,i)*comb(4-i,j)
            U[i,j,k]=p.sum()*weight
            W[i,j,k]=P[0]**i*P[1]**j*P[2]**k*weight
            assert U[i,j,k]>0
            assert abs((R*p).sum()*weight-P[0]**i*P[2]**j*P[1]**k*weight)<mp.mpf('1e-13')
    def kl(x):return sum(x[i,j,k]*mp.log(x[i,j,k]/x[i,k,j]) for i,j,k in x)
    def q(x):return sum((x[i,j,k]-x[i,k,j])**2/(x[i,j,k]+x[i,k,j])/2 for i,j,k in x)
    diff=sum(abs(x-W[k]) for k,x in U.items())
    assert abs(sum(W.values())-1)<mp.mpf('1e-60')
    assert diff<mp.mpf('1e-13') and abs(kl(W)-kl(U))<mp.mpf('1e-13')
    print('Gaussian accepted ring 243 films, L1, KL true and truncated, Q true and truncated',
          *[mp.nstr(z,24) for z in (diff,kl(W),kl(U),q(W),q(U))])
def main():
    assert __debug__
    finite();gaussian()
if __name__=='__main__':main()
