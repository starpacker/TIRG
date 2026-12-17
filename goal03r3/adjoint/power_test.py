"""Independent identities and static checks. No physical proposals or trajectories."""
from fractions import Fraction as F
from itertools import product
from collections import Counter
from math import sqrt,exp
import mpmath as mp
import numpy as np
from scipy.special import ndtr,ndtri
import sympy as sy
import power_mid
import power_tv
import power
from clock import probability

def radial():
    # Recompute with an analytic erfc start and linear recurrence.
    mp.mp.dps=70
    a=mp.mpf('1.05')
    z=[mp.sqrt(mp.pi/10)*mp.exp(a*a/40)*mp.erfc(a/mp.sqrt(40))/2]
    z.append((1-a*z[0])/20)
    for i in range(1,13):z.append((i*z[-2]-a*z[-1])/20)
    tab=power.radial()
    def val(y):
        # Exact rational value of an mpmath binary endpoint.
        (s,k,e,_),v=y._mpi_
        assert v==(s,k,e,_)
        return (-1)**s*mp.mpf(k)*mp.power(2,e)
    for i in range(7):
        x=z[2*i+1]/z[1]
        assert val(tab[i].a)<=x<=val(tab[i].b) or i==0
    print('erfc powers',*[float(z[2*i+1]/z[1]) for i in range(1,7)])

def covariance():
    # Count ordered momentum triples by shell and a representative output mode.
    vectors={k:1+9*sum(t*t for t in k) for k in product(range(-3,4),repeat=3) if sum(t*t for t in k)<=9}
    count=Counter(vectors.values())
    triples={}
    # Include inequivalent lattice orbits of equal radius in the recursion.
    labels={v:tuple(sorted(map(abs,v))) for v in vectors}
    freq={labels[v]:q for v,q in vectors.items()}
    multiplicity=Counter(labels.values())
    assert sum(count.values())==123
    for i in freq:
        terms=Counter()
        for l in vectors:
            for j in vectors:
                k=tuple(i[a]-l[a]-j[a] for a in range(3))
                if k in vectors:
                    terms[labels[l],vectors[j],vectors[k]]+=1
        triples[i]=terms
    W={i:mp.mpf(1)/q for i,q in freq.items()}
    for _ in range(5):
        high=sum(multiplicity[i]*v for i,v in W.items())
        low=sum(c/(q+high/2) for q,c in count.items())
        updated={}
        for i,q in freq.items():
            v=sum(m*W[l]/(j*k) for (l,j,k),m in triples[i].items())
            updated[i]=min(W[i],1/(q+low/2)+v/(6*(q+low/2)**2))
        W=updated
    highest=sum(multiplicity[i]*v for i,v in W.items())
    assert W[(0,0,1)]<mp.mpf('.086388411') and highest<mp.mpf('3.36944')
    print('covariance and total power',float(W[(0,0,1)]),float(highest))

def gaussian():
    # Conditional moments from direct Gaussian integration by pairing.
    x,n,y,t=sy.symbols('x n y t',real=True)
    def moment(j):
        return 0 if j%2 else sy.factorial2(j-1)*(t/2)**(j//2)
    def avg(p):
        return sy.expand(sum(c*moment(i)*moment(j) for (i,j),c in sy.Poly(p,n,y).terms()))
    z=(x+n)**2+y*y
    S=x*x
    A=z-S-t
    b=[1,0,t*t+2*t*S,2*t**3+6*t*t*S,9*t**4+36*t**3*S+12*t*t*S**2]
    for j in range(5):assert avg(A**j)==b[j]
    assert avg(z**4)-sy.expand(avg(z**2)**2)==8*t*S**3+52*t*t*S**2+80*t**3*S+20*t**4
    # Gaussian OU midpoint with fixed covariance. Check the average of three legs.
    q=F(1,10)
    r=F(4,5)
    # Y=(X0+X1)/(1+r) gives Y-X0 independent of X0, and conversely.
    v=q*(1-r)/(1+r)
    M=2*q*q*(1-r*r)
    fourth=6*M*M
    avg4=F(1,3)*(fourth+2*M*M)
    a=F(24,25)
    # H=a|X+noise|²-|X|² for independent CN marginals with means q,v.
    # Matrix of H has trace a(q+v)-q and determinant -a qv.
    trace=a*(q+v)-q
    det=-a*q*v
    second=trace**2-2*det
    cumul4=6*(second**2-2*det**2)
    assert avg4<=16*((cumul4+3*second**2)+2*second**2)/3
    print('conditional Gaussian moments exact, OU fourth and ceiling',float(avg4),float(16*((cumul4+3*second**2)+2*second**2)/3))

def chain():
    # Uniform, reversible, negative eigenvalue and nonzero rejection.
    P=np.array([[1,16,3],[16,2,2],[3,2,15]],object)/F(20)
    f=np.array([F(1),F(4),F(2)],object)
    v=sum((f-sum(f)/3)**2)/3
    u=f[:,None]-f
    j=(P*u**2).sum()/3
    a=(np.linalg.matrix_power(P,16)*u**2).sum()/3
    # For signed mean eigenvalue use the exact Jensen bound.
    assert a<2*v*(1-(1-j/(2*v))**16)
    print('exact reversible spectral estimate',float(a),float(2*v*(1-(1-j/(2*v))**16)))

def transfer():
    # Independent floating diagnostic. Rewrite the nondecreasing majorant by summation by parts.
    D=.9
    rows=power_tv.excess
    X,S=np.array(rows,float).T
    S=np.r_[np.interp(D,X,S),S[X>D]]
    X=np.r_[D,X[X>D]]
    p=-np.diff(S)/np.diff(X)
    z=-ndtri(p/2)
    q=-ndtri(float(probability(F('3.008')))/2)
    w=1/(16*np.sqrt(np.pi*X[:-1]))
    total=[]
    for i in range(64):
        t=D*i/64
        u=sqrt(2*t)
        m=np.cosh(z*u)*exp(-t)
        M=np.maximum.accumulate(w*m)
        c=ndtr(u-z)+ndtr(-u-z)-p*m
        val=np.diff(np.r_[0,M])@S[:-1]+(w*c)@np.diff(X)+ndtr(u-q)+ndtr(-u-q)
        total.append(val)
    assert 1.02590e-8<sum(total[:48])<1.025925e-8
    assert 3.26150e-8<sum(total)<3.261549e-8
    print('independent TV prices',sum(total[:48]),sum(total))
    m=2.36
    s=.100748
    u=sqrt(2*.9*48/64)
    from scipy.integrate import quad
    def tail(r):
        z=-ndtri(exp(-r)/2)
        return ndtr(u-z)+ndtr(-u-z)
    cost=s*quad(tail,m/s,120,epsabs=1e-18)[0]
    assert cost<5.216163e-9
    print('numerical direct upper-tail integral',cost)

if __name__=='__main__':
    power.iv.dps=47
    radial()
    covariance()
    gaussian()
    chain()
    transfer()
    print('independent diagnostics complete')
