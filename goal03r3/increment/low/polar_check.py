"""Deterministic cross-checks for the polarized linear variance."""
from itertools import product
from fractions import Fraction as F
from math import prod
from polar import *
from lag_cost import energy,product_price

def polarization():
    samples=[1+2j,-2+3j,3-1j]
    tests=0
    for x,y,z,w in product(samples,repeat=4):
        u,v,s=x*y,x*w,y*z
        for A,B,C in ((5,2,1),(2,5,1),(2,1,1)):
            T=B+C-A
            lhs=(-A*u+B*v+C*s)
            lhs=(lhs*lhs.conjugate()).real
            sq=lambda a:(a*a.conjugate()).real
            rhs=-A*T*sq(u)+B*T*sq(v)+C*T*sq(s)+A*B*sq(v-u)+A*C*sq(s-u)-B*C*sq(v-s)
            assert rhs==lhs
            tests+=1
    print('polarization identities',tests)

def measures():
    # Reconstruct all signed closed triangles and count exactly the shared labels.
    cells=[[x for x,z in K.items() if z==v] for v in q]
    tri=[x for x in product(*cells) if all(sum(y)==0 for y in zip(*x))]
    assert len(tri)==24
    def same(u,v):return abs(dot(u,v))==dot(u,u)
    def prob(ids):
        return F(sum(all(same(a[i],b[i]) for i in ids) for a,b in product(tri,repeat=2)),len(tri)**2)
    for i in J:
        assert prob([i])==F(1,n[i])
        assert prob([i,(i+1)%3])==F(1,12)
    assert prob([0,1,2])==F(1,12)
    print('signed triangles, triple overlap',len(tri),prob([0,1,2]))

def spectral():
    # Endpoints and interior of [-1,1] including negative eigenvalues.
    for l in range(1,5):
        for j in range(-100,101):
            t=F(j,100)
            assert abs(1-t**l-l*(1-t))<=F(l*(l-1),2)*(1-t)**2
    print('spectral polynomial probes',4*201)

if __name__=='__main__':
    polarization()
    measures()
    spectral()
