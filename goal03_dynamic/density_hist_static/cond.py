"""Deterministic one-real-mode quadrature for a pilot only."""
from evaluate import *
import numpy as np
from math import sqrt
def grams(dll,M,k,a,b,c=0):
    z=H.O
    M[k,]=b
    M[tuple(sorted((z,k)))]=a/2
    r={tuple(sorted((z,k))):(-F('.824')-q[z]*b)/2,
       tuple(sorted((z,z,k))):(-F('0.5')-q[z]*a)/3}
    assert not dll.shift(len(r),rec(r))
    assert not dll.frame(len(M),rec(M),0,None,co.encode(k),co.ir(c))
    L=[];dll.cond.argtypes=[ct.c_int]+[ct.c_void_p]*3
    for d in range(1,6):
        n=ct.c_int64()
        x=np.empty((30000,2),np.int32)
        y=np.zeros((30000,5,5))
        rc=dll.cond(d,x.ctypes.data,y.ctypes.data,ct.byref(n));assert not rc,rc
        L.append((x[:n.value].copy(),y[:n.value].copy()))
    return L
def energy(L,z):
    e=[1,z]
    for n in range(1,4):e.append(z*e[-1]-n*e[-2]/float(q[H.O]))
    B={}
    for d,(x,y)in enumerate(L,1):
        u=[{}for j in range(d+1)]
        for (a,b),v in zip(x,(y@e)@e):u[a][b]=max(0,v/comb(d,int(a)))
        B[d]=u
    return B
def calc(B):
    # Four vertices, signs ++--. Two types of pairings on squared vector.
    C={}
    for a,b in product(B,repeat=2):
        for sign in (-1,1):
            for i in range(min(a,b)+1):
                C[a,b,i,sign]=sum(x*B[b][i].get(sign*p,0)for p,x in B[a][i].items())
    Y=Counter();X=Counter()
    for a,b,c,d in product(B,repeat=4):
        if (a+b+c+d)%2:continue
        for i in range(min(a,b)+1):
            for j in range(min(a-i,c)+1):
                l=a-i-j;m=(a+b+c+d)//2-a-d+l
                r,s=b-i-m,c-j-m
                if min(m,r,s)<0:continue
                z=min(C[a,b,i,-1]*C[c,d,s,-1],C[a,c,j,1]*C[b,d,r,1],C[a,d,l,1]*C[b,c,m,1])
                n=prod(fac(t)for t in (a,b,c,d))//prod(fac(t)for t in (i,j,l,m,r,s))
                Y[a+c-2*j]+=n*sqrt(z)
                X[a+b-2*i]+=n*sqrt(z)
    seed=[sqrt(Y[j]/4+X[j]/8)for j in range(11)]+[0]*10
    size=21;M=np.zeros((size,size))
    for d,x in B.items():
        rms=fac(d)*x[0][0]/2
        def shift(r):
            return max((sqrt(x)+sqrt(r.get(-p,0)))/2 for p,x in r.items())
        flat=[0]+[min(rms/fac(d),shift(x[i])*shift(x[d-i])) for i in range(1,d)]
        s=[0]*size
        for n in range(size):
            s[n]=rms+(s[n-d] if n>=d else 0)
            for a in range(1,d):
                s[n]+=comb(d,a)**2*fac(a)*perm(n,d-a)*flat[a]
                m=n+d-2*a
                if n>=a and m<size:M[m,n]+=comb(d,a)*sqrt(perm(n,a)*perm(m,d-a)*flat[a])
            if n+d<size:
                M[n+d,n]+=sqrt(s[n]);M[n,n+d]+=sqrt(s[n])
    v=M@(M@seed)
    return np.array([sum(fac(d)*x[0][0]for d,x in B.items()),sum(Y.values()),v@v*256/70])
def test(dll,s,k,a,b,c=0):
    M=pol('A',s,k,True)[0]
    L=grams(dll,M,k,F(str(a)),F(str(b)),F(str(c)))
    t,w=np.polynomial.hermite_e.hermegauss(17)
    s=sum(calc(energy(L,v/sqrt(float(q[H.O]))))*y for v,y in zip(t,w))/sqrt(2*np.pi)
    print(k,a,b,c,s,(s[1]+float(sigma)*sqrt(s[2]))**.25,flush=True)
if __name__=='__main__':
    with engine('cond.c')as dll:
        for a,b in [(-.08,-.24),(-.035,-.2),(0,0),(-.1,-.23),(-.08,-.3)]:
            test(dll,1,view('A')[0],a,b)
