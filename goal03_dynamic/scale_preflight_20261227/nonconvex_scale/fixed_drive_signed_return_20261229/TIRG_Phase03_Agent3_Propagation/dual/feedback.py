"""Exact geometric check and a uniform Neumann perturbation bound."""
from fractions import Fraction as Q
from math import isqrt
from collections import defaultdict
ep=Q(1,10000)
err=64*ep/9
margin=(Q(1,80)-err)**2/11-2*err**2/3
print('lower coefficient',float(margin))
assert margin>Q(1,90000)
assert 3*Q(9,10)>2
for R in (400,800,1600):
    n=R//40
    m=3*n-3
    f=defaultdict(Q)
    for i in [n,-n,m,-m]:
        for j in [n,-n,m,-m]:
            f[i+j]+=Q(1,4)
    assert f[0]==1 and f[2*n]==Q(1,4) and f[3-2*n]==Q(1,2)
    assert min(abs(j) for j in f if j)>8
    assert all(abs(i+j)!=4 for i in f for j in f)
    assert max(abs(j) for j in f)*2<=3*R//10
    def inside(i,b):return (3*R//5)**2<=i*i+b<=(R-4)**2
    count=0
    for u in range(R//4+1):
        for v in range(R//4+1):
            b=u*u+v*v
            p=isqrt((R-4)**2-b)
            k=p+4
            assert (R-2)**2<=k*k+b<=R**2
            assert not inside(k-3,b) and inside(k-4,b)
            assert inside(k-2*n,b) and inside(k-2*n-1,b)
            for j in f:
                assert inside(k+j,b)==inside(k+j-1,b)
            count+=1
    assert count>=R*R//16
    print('R',R,'outer rows',count,'bulk beat frequencies',2*n,3-2*n)
print("PASS")
