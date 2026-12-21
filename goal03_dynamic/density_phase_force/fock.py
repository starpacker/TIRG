"""Positive scalar evaluation of weighted Fock transfer for real-part moments."""
from packet import *
def ur(x):
    v=10**24
    i=isqrt(int(v*v*x))
    return F(i+(i*i<x*v*v),v)
def fall(n,k):
    return fac(k)*comb(n,k)
def rbound(D):
    size=4*max(D)+1
    A=[[F()for j in range(size)]for i in range(size)]
    def shift(r):
        return max((ur(x)+ur(r.get(-p,F())))/2 for p,x in r.items())
    for d,x in D.items():
        rms=fac(d)*x[0][0]/2
        s=[F()] * size
        flat=[F()]+[min(rms/fac(d),shift(x[i])*shift(x[d-i])) for i in range(1,d)]
        for n in range(size):
            s[n]=rms+(s[n-d] if n>=d else F())
            for a in range(1,d):
                s[n]+=comb(d,a)**2*fac(a)*fall(n,d-a)*flat[a]
                m=n+d-2*a
                if n>=a and m<size:A[m][n]+=comb(d,a)*ur(fall(n,a)*fall(m,d-a)*flat[a])
            if n+d<size:
                A[n+d][n]+=ur(s[n]);A[n][n+d]+=ur(s[n])
    v=[F(1)]+[F()]*(size-1)
    for _ in range(4):
        v=[sum(j*u for j,u in zip(row,v)) for row in A]
    return sum(y*y for y in v)*F(4**4,comb(8,4))
