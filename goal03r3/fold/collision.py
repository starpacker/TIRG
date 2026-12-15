"""Fejer inverse certificate. Gaussian calibration by independent 1D transform."""
from math import comb
from mpmath import mp
import numpy as np
from scipy.integrate import quad
mp.dps=160

def polys(n):
    # (1-T_n(1-2r))/(2 n^2 r) = 1-r*P(r)
    a=[1]+[0]*n
    b=[1,-2]+[0]*(n-1)
    for _ in range(2,n+1):
        a,b=b,[2*b[i]-4*(b[i-1] if i else 0)-a[i] for i in range(n+1)]
    assert b[1]==-2*n*n
    return [mp.mpf(x)/(2*n*n) for x in b[2:]]

def sigma(omega):
    # Two thermal coordinates with finite preparation, damped rotation.
    data=[[mp.mpf('.955'),omega,mp.mpf('.74')],[mp.mpf('.973'),omega*2,mp.mpf('1.21')]]
    # each entry is an independent pair
    for rho,angle,init in data:
        def S(i,j):
            ti=48+4*(i//2);tj=48+4*(j//2)
            dt=ti-tj
            r=rho**abs(dt)*(1+(init-1)*rho**(2*min(ti,tj)))
            return r*(mp.cos(dt*angle) if i%2==j%2 else (1 if i%2 else -1)*mp.sin(dt*angle))+mp.mpf('.06')*(i==j)
        A=mp.matrix([[S(i,j) for j in range(10)] for i in range(10)])
        B=mp.zeros(10)
        rev=lambda i:8-2*(i//2)+i%2
        for i in range(10):
            for j in range(10):B[i,j]=A[rev(i),rev(j)]
        # Direct conditional factorization through the time-56 state
        h=56
        v=lambda i:1+(init-1)*rho**(2*i)
        def rot(i):
            z=angle*i
            return mp.matrix([[mp.cos(z),-mp.sin(z)],[mp.sin(z),mp.cos(z)]])
        rows=[rho**abs(i-h)*v(min(i,h))/v(h)*rot(i-h) for i in range(48,65,4)]
        E=mp.matrix(10,2)
        for i,R in enumerate(rows):E[2*i:2*i+2,:]=R
        residual=A-v(h)*E*E.T
        assert mp.norm(residual[:4,6:])<mp.mpf('1e-140')
        assert mp.norm(residual[4:6,:4])+mp.norm(residual[4:6,6:])<mp.mpf('1e-140')
        # Folded likelihood by noisy hidden-state filter (independent density check).
        for reverse in (False,True):
            y=mp.matrix([mp.cos(2+i*i) for i in range(10)])
            V=A if not reverse else B
            exact=mp.log(mp.det(V))+(y.T*V**-1*y)[0]
            if reverse:y=mp.matrix([y[rev(i)] for i in range(10)])
            loc=mp.zeros(2,1);var=v(48);total=0
            for i in range(5):
                obs=y[2*i:2*i+2,:];eps=obs-loc;w=var+mp.mpf('.06')
                total+=2*mp.log(w)+(eps.T*eps)[0]/w
                loc=rho**4*rot(4)*(loc+var/w*eps)
                var=rho**8*var*mp.mpf('.06')/w+1-rho**8
            assert abs(total-exact)<mp.mpf('1e-140')
        J=mp.cholesky((A+B)/2)**-1
        d=mp.eigsy(J*(A-B)*J.T/2,eigvals_only=True)
        assert max(abs(d[i]+d[9-i]) for i in range(5))<mp.mpf('1e-130')
        I=(sum((B**-1*A)[i,i] for i in range(10))-10)/2
        yield I,[abs(d[i]) for i in range(5)]

def check(omega):
    data=list(sigma(mp.mpf(omega)))
    d=sum([x for _,x in data],[])
    I=sum(i for i,_ in data)
    assert abs(I-2*sum(x*x/(1-x*x) for x in d))<mp.mpf('1e-130')
    M=mp.fprod(mp.sqrt((1+x)/(1-x)) for x in d)
    a=mp.fprod(mp.sqrt(1-x*x) for x in d)
    s=np.array([float(x) for x in d])
    integrand=lambda t:2/np.cosh(np.pi*t)/np.sqrt(np.prod(1+4*s**2*t*t))
    exact=1-float(a)*quad(integrand,0,20,epsabs=1e-13,epsrel=1e-13)[0]
    assert 2*exact<=float(I)+1e-13
    B=[mp.fprod(1/mp.sqrt(1+2*j*x/(1-x)) for x in d) for j in range(130)]
    # J_n = integral (d/B)^2 (m/B)^n B. Binomial convolution at fixed n.
    J=[]
    for n in range(127):
        J.append(M*sum(comb(n,k)*(B[k+2]*B[n-k]-2*B[k+1]*B[n-k+1]+B[k]*B[n-k+2]) for k in range(n+1))/2**(n+2))
    trial=J[0]/2-J[1]/16
    print('Gaussian',omega,'KL, Q, M, trial',float(I),exact,float(M),float(trial))
    for n in (8,32,64,126):
        lower=sum(c*(J[j]-J[j+1]/2+J[j+2]/16) for j,c in enumerate(polys(n)))
        upper=lower+M/(n*n)
        print('degree, residual bound',n,float(lower),float(upper))
        assert float(lower+trial)-1e-13<=exact<=float(upper+trial)+1e-13
if __name__=='__main__':
    check('0')  # finite startup produces a transient even without rotation
    check('.017')
