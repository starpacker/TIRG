"""Exact deterministic checks. No physical time stepping or data access."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product

s, a2, threshold = Q(3,25), Q(243,2500), Q(1,16)
assert 9-6*a2/s == Q(414,100)
assert min(1-4*s, 1-3*s)>0
det=(1-threshold)*(Q(1,3)-threshold)-Q(1,4)
assert det>0
assert Q(1,36)*4==Q(1,9) and 27>81*a2
print('Secant matrix determinant', det)
for R, m in [(4,2),(7,3),(12,4),(17,5)]:
    L=m*(R//m)
    assert L>=R/2 and 3*L*L<4*R*R
    counts=Counter(tuple(i%L for i in k) for k in product(range(-R,R+1),repeat=3)
                   if sum(i*i for i in k)<=R*R)
    assert len(counts)==L**3 and min(counts.values())>=1
    print('R, m, L, min_count',R,m,L,min(counts.values()))
for p in [1,2,3,5,9,21]:
    m=2
    while m**3<=2*p:
        m+=1
    d=m**3
    for u in (Q(1,100),Q(1),Q(3)):
        sq=[Q(0),Q(1,2),Q(7),Q(54)]
        rs=[1/(u+z) for z in sq]
        F=sum(rs)
        W=sum(z*r*r for z,r in zip(sq,rs))
        div=(d*F-2*W)*F**(p-1)
        if p>1:
            div-=2*(p-1)*F**(p-2)*sum(z*r**3 for z,r in zip(sq,rs))
        assert W<=F and div>=(d-2*p)*F**p>0
    r=Q(2*p,p+1)
    assert r/(2-r)==p
    alpha=r/(4-r)
    assert alpha/r+(1-alpha)/4==Q(1,2)
assert Q(3,8)-Q(1,4)*Q(3,2)==0
assert 1-2*Q(3,8)-Q(1,4)==0
assert Q(1)+Q(3,2)>2
assert 3*(1-2*Q(3,8))==Q(3,4)
print('PASS: grid, Hardy algebra, interpolation, susceptibility exponents')
