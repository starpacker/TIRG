"""Finite-state joint contraction, negative control, and independent Gaussian variance."""
import numpy as np
from itertools import product
import movie
def exact():
    # State labels centered on 0; drive sign changes under field sign
    N=np.array([[.65,.24,.11],[.24,.52,.24],[.11,.24,.65]])
    D=np.array([[.01,-.08,.07],[.04,0,-.04],[-.07,.08,-.01]])
    assert np.max(abs(N-N[::-1,::-1]))<1.e-14 and np.max(abs(D+D[::-1,::-1]))<1.e-14
    L=N+D
    assert L.min()>0
    def power(X,j):return np.linalg.matrix_power(X,j)
    T=power(N,4)+sum(power(N,j)@D@power(N,3-j) for j in range(4))
    # Nested Duhamel, exact two insertions
    R=sum(power(L,j)@D@power(N,k)@D@power(N,2-j-k) for j in range(3) for k in range(3-j))
    np.testing.assert_allclose(T+R,power(L,4),atol=1.e-15)
    # Readout identifies state. Confirm the projected edge bound including startup.
    W=np.array([[0.,1.,-.6],[-1.,0.,1.],[.6,-1.,0.]])
    for K in (N,L,L[::-1,::-1]):
        P=power(K,4)
        y=np.ones(3)/3@power(K,48)
        states=np.array(list(product(range(3),repeat=5)))
        def mass(t):return y[t[:,0]]*np.prod(P[t[:,:-1],t[:,1:]],axis=1)
        a,b=mass(states),mass(states[:,::-1])
        O=(W[states[:,0],states[:,1]]+W[states[:,3],states[:,4]])/2
        KL=a@np.log(a/b)
        price=2*(a@O)**2/(a@(O**2))
        assert abs(a.sum()-1)<1.e-14 and KL>=price-1.e-14
        if K is N: assert abs(KL)<1.e-14 and abs(a@O)<1.e-14
        else:assert price>1.e-6
        print('enumerated mean, lower, true KL',a@O,price,KL)
def variance():
    C=1
    for q in (11,20,47):
        z=np.exp(-q*.004)/q
        C=np.kron(C,[[1/q+.001,z],[z,1/q+.001]])
    w=np.zeros(8)
    for i,v in enumerate([-.115,-.195,-.92]):
        w[2**(2-i)]=v
        w[7-2**(2-i)]=-v
    s=w@C@w/2
    assert abs(s-1.8418081652356567e-5)<1.e-17
    assert movie.edge()<movie.R('.000274837')
    print('Gaussian Kronecker variance',s)
if __name__=='__main__':exact();variance()
