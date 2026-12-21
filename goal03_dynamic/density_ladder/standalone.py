"""Direct stationary Wick transfer, no repository imports.

t=Transfer(10**46, degree=8)
t.push(H, amount)  # amount >= scale * w_H * |a_H|^2 / lambda_H
report=t.price()   # strings rounded upward in the units used by a_H

Pass only nonempty, zero-momentum words as bytes of lexicographic mode IDs.
Each coefficient must multiply an AVERAGE over its cubic orbit. Combine or
bound repeats on that orbit before push. Add the constant interval separately.
"""
from fractions import Fraction as F
from itertools import product,combinations,permutations
from collections import Counter,defaultdict
from math import isqrt,lcm,comb,ceil,factorial as fac
from functools import cache
assert __debug__
M=tuple(v for v in product(range(-3,4),repeat=3)if sum(i*i for i in v)<=9)
assert len(M)==123 and M[61]==(0,0,0)
K=tuple(9*sum(i*i for i in v)for v in M)
q=tuple(1487+500*k for k in K)
code=tuple(i*4096+j*64+k for i,j,k in M)
energy=dict(zip(code,K))
@cache
def orbit(k):
    a=(k+32)%64-32
    b=((k-a)//64+32)%64-32
    c=(k-a-b*64)//4096
    x,y,z=sorted(map(abs,(a,b,c)))
    return (x*64+y)*64+z
def root(x):
    assert x>=0
    if not x:return F()
    s=10**36
    return F(isqrt((x.numerator*s*s-1)//x.denominator)+1,s)
def up(x):
    assert x>=0
    n=ceil(x*10**18)
    return str(n//10**18)+'.'+str(n%10**18).zfill(18)
@cache
def force():
    # Per single momentum, NOT an orbit total.
    D=lcm(*q)
    P={w:500*D//r for w,r in zip(code,q)}
    T=Counter()
    for a,x in P.items():
        for b,y in P.items():T[a+b]+=x*y
    beta=F('.824')
    zero=sum(k*F(10,t)for k,t in zip(K,q))-beta*(1+F(sum(P.values()),2*D))-beta**3/6
    linear=F('1.974')-(beta**2+F(sum(P.values()),D))/2
    A=defaultdict(Counter)
    A[0,0][0]=zero**2
    for v,w in P.items():
        A[1,1][0]+=linear**2*w/D
        A[1,0][v]+=linear**2*w/D
        for u,r in P.items():
            s=v+u
            if s not in P:continue
            a=F(energy[v]+energy[u]-energy[s],100)-beta/2
            z=a*a*w*r/(D*D)
            A[2,2][0]+=z
            A[2,1][v]+=z
            A[2,0][s]+=z
    # For j=3 the coefficient is constant. Convolve the two unmarked
    # momentum distributions before restricting the output to the ball.
    for v,w in P.items():
        z=F(sum(r*T[v-u] for u,r in P.items()),36*D**3)
        A[3,0][v]=z
        A[3,3][0]+=z
        A[3,2][v]=F(w*sum(T[u-v]for u in P),36*D**3)
    for v,w in T.items():
        A[3,1][v]=F(w*sum(P.get(u-v,0)for u in P),36*D**3)
    E={}
    B={}
    for (j,l),b in A.items():
        e=sum(b.values())
        assert E.setdefault(j,e)==e
        c=Counter()
        for p,y in b.items():assert c.setdefault(orbit(p),y)==y
        B[j,l]=c
    R=sorted({orbit(k)for k in T})
    lookup=tuple({k:i for k in T if (i:=orbit(k))in B[3,l]}for l in range(4))
    return B,lookup
@cache
def sectors(n,z):
    return tuple(tuple((l,comb(z,l+1-k),1487*(l+1-k))for l in range(max(0,k-1),4)
                        if 0<=l+1-k<=z)for k in range(min(4,n)+1))
class Transfer:
    def __init__(self,scale,degree=8):
        assert isinstance(scale,int)and scale>0
        assert isinstance(degree,int)and 1<=degree<=20
        self.scale=scale
        self.degree=degree
        self.shift=10**20
        self.bins=[[defaultdict(int)for l in range(4)]for n in range(degree+1)]
        self.n=0
        self.count=Counter()
        self.B,self.look=force()
    def push(self,H,amount):
        d=len(H)
        assert 0<d<=self.degree and isinstance(amount,int)and amount>=0
        if not amount:return
        nz=[k for k in H if k!=61]
        n=len(nz);z=d-n
        P=[code[k]for k in nz]
        R=[q[k]for k in nz]
        assert sum(P)==0
        w=sum(R)+z*1487
        a=(amount*self.shift+w-1)//w
        T=self.bins[d]
        look=self.look
        rows=sectors(n,z)
        # Precompute partial sums for sizes 0..3. Size 4 only contributes
        # if the four removed legs themselves have zero momentum.
        for k,v in enumerate(rows):
            if not v:continue
            if k==4:
                for i,j,b,c in combinations(range(n),4):
                    if P[i]+P[j]+P[b]+P[c]==0:T[3][0]+=a*(R[i]+R[j]+R[b]+R[c])
                continue
            if not k:words=((0,0),)
            elif k==1:words=zip(P,R)
            elif k==2:words=((P[i]+P[j],R[i]+R[j])for i,j in combinations(range(n),2))
            else:words=((P[i]+P[j]+P[b],R[i]+R[j]+R[b])for i,j,b in combinations(range(n),3))
            for p,s in words:
                for l,m,t in v:
                    j=look[l].get(p)
                    if j is not None:T[l][j]+=a*m*(s+t)
        self.n+=1
        self.count[d]+=amount
    def price(self,sigma='1.046967238675849'):
        sigma=F(sigma)
        assert sigma>=0
        out=Counter()
        for d in range(1,self.degree+1):
            i=d-1
            for l in range(1+min(i,3)):
                S=self.bins[d][l]
                if not S:continue
                den=self.scale*self.shift*fac(i)*comb(i,l)
                for j in range(l,4):
                    y=self.B[j,l]
                    z=sum(m*y[k]for k,m in S.items())
                    t=i+j-2*l
                    out[t]+=comb(i,l)*comb(j,l)*fac(l)*root(fac(t)*z/den)
        sd=root(sum(v*v for i,v in out.items()if i))
        return dict(words=self.n,energy=up(F(sum(self.count.values()),self.scale)),
                    gaussian_mean_abs=up(out[0]),sd=up(sd),sigma=up(sigma),
                    by_degree={str(k):up(v)for k,v in sorted(out.items())},
                    direct=up(out[0]+sigma*sd))
