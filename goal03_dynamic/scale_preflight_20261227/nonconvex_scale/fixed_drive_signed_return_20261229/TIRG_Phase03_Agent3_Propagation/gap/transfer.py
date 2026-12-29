from score_inputs import *
from math import prod
from itertools import combinations_with_replacement as combrep
from collections import defaultdict
from functools import lru_cache
M=2
orbits=Counter(tuple(sorted(map(abs,v))) for v in modes)
table={k:moments(k,M) for k in orbits}
U=F(57)
def root(x,n=2): return rootup(x,n)
V4=root(sum(root(rho*table[k][2])*n for k,n in orbits.items()))
a,e,b=(1,0,0),(0,1,0),(-1,-1,0)
ml={k:F(5,2)+dot(k,k) for k in modes}
S=sum(1/x for x in ml.values())
d=-F(3,2)+S/2
lin={k:F(1)+dot(k,k) for k in modes}
def vk(k):return root(rho*table[tuple(sorted(map(abs,k)))][2],4)
def x4(k):return root(F(2,lin[k]**2),4)
def add(p,q):return tuple(i+j for i,j in zip(p,q))
def neg(p):return tuple(-i for i in p)
def sub(p,q):return add(p,neg(q))
def fac(key):return prod(factorial(n) for n in Counter(key).values())
@lru_cache(None)
def basis(k):
  T=defaultdict(F)
  T[(k,)]+=d
  for x,y in combrep(sorted(modes),2):
      z=sub(sub(k,x),y)
      if z>=y and z in modes:T[x,y,z]+=F(1,fac((x,y,z)))
  return T
def residual(legs):
    R=defaultdict(F)
    for i,k in enumerate(legs):
        for word,c in basis(k).items():
            if len(legs)==1:R[word]+=c
            else:
                y=legs[1-i]
                R[tuple(sorted((*word,y)))]+=c
                for n,x in enumerate(word):
                    if x==neg(y):R[word[:n]+word[n+1:]]+=c/ml[y]
    return R
def scoreX(legs):
    # |X_a X_b|^2 <= (Y+Z)^2/(4 m_a m_b). Gaussian Y,Z exponentials.
    n=len(legs)
    upper=[]
    for i in range(1,42):
        # t=sum(m_i*|X_i|^2); Cauchy and Gamma(n,1) tail
        # E[(t^n-i^n)_+^2]=int ( (z+i)^n-i^n)^2 (z+i)^(n-1) exp(-i-z)/(n-1)! dz
        v=sum(comb(n,j)*comb(n,k)*comb(n-1,l)*i**(3*n-1-j-k-l)*factorial(j+k+l)
            for j in range(1,n+1) for k in range(1,n+1) for l in range(n))//factorial(n-1)
        v=F(int(v)) # n<=2
        upper.append(root((score**2*i**n+U**2*root(rho*v/F(2718,1000)**i))/(n**n*prod(ml[j] for j in legs))))
    return min(upper)
def stats(legs):
    R=residual(legs)
    p=len(legs)
    u0=u1=u2=0
    for word,c in R.items():
        a0=sum(ml[k] for k in word)
        y=c*c*fac(word)/prod(ml[k] for k in word)
        u0+=y;u1+=y*a0;u2+=y*a0*a0
    r=root(rho*u0);dr=root(rho*u1);ar=root(rho*(u2+2*(p+2)*S*u1))
    q=sum(ml[k] for k in legs)
    l2=root(1/prod(lin[k] for k in legs))
    l4=prod(x4(k) for k in legs)
    if p==2:l4=root(rho*4/prod(ml[k]**2 for k in legs),4)
    drift=sum(vk(k)*prod(x4(j) for j in legs if j!=k) for k in legs)
    sx=scoreX(legs)
    print(legs,'r,dr,ar,L2,L4,drift,sx',*[float(x) for x in (r,dr,ar,l2,l4,drift,sx)])
    return r,dr,ar,l2,l4,drift,sx,q
print('V4',float(V4))
X=stats((e,))
H=stats((a,b))
def err(x,y):
    r,d,ar,l,l4,v,s,q=x
    t,u,at,j,j4,w,z,f=y
    B=[z*ar,j4*V4*d,(j*f+t)*v]
    print('error',*[float(x) for x in B],float(sum(B)))
    return sum(B)
h=F(1,250)
C=err(X,H)+err(H,X)
Ulo=F(1867,216000);Uhi=F(2631,216000)
L=X[-1]*Uhi+H[-2]*X[0]+H[3]*X[5]
total=C+abs(H[-1]-X[-1])*L
print('initial slope, final error const',float(L),float(total))
epsilon=h*h*total/12
print('err, contact, scaled min',float(epsilon),float(Ulo-epsilon),float(108*(Ulo-epsilon)))
assert total<F(15072,10)
assert 108*(Ulo-epsilon)>F(71647,100000)
