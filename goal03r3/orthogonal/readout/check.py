"""Separate checks of static integration by parts, reversible conditioning, and all noise slots."""
from itertools import product
from collections import defaultdict
import numpy as np
from scipy.integrate import quad

def radial():
    for t in (0.,.1,.7,2.):
        # Two complex legs, nonlinear potential F1+F2+t(F1+F2)^2.
        # Conditional on T=F1+F2, F1/T is uniform on [0,1].
        a=[quad(lambda u:u**(n+1)*np.exp(-u-t*u*u),0,np.inf,epsabs=1e-13,epsrel=1e-13)[0] for n in range(5)]
        _,w,h,j,k=np.array(a)/a[0]
        m=w/2
        A=1+3*t*w
        cov=(h+4*t*j+4*t*t*k)/6-1
        r=((1-A)**2*h+4*(1-A)*t*j+4*t*t*k)/6-(1-A*m)**2
        R=((1-A)**2*h+4*(1-A)*t*j+4*t*t*k)/3-(1-A*m)**2
        assert abs(cov-t*h/3)<1e-12
        assert abs(r-cov-A*A*(h/6-m*m))<1e-12
        assert abs(r)<=R+1e-12
        print('quartic coupling, Cov(D1,D2), Cov(S1,S2), residual variance',t,cov,r,R)

def T(x,y,a,b,c):
    return -a*x[0]*x[1]+b*x[0]*y[1]+c*x[1]*y[0]
def finite():
    K=np.array([[1,5,2],[5,0,4],[2,4,2]],float)
    p=K.sum(1)/K.sum()
    P=K/K.sum(1)[:,None]
    assert min(np.linalg.eigvals(P))<0
    Z=np.array([[1+2j,2-1j],[3-1j,2j],[-1j,1-3j]])
    tests=0
    for l in range(1,6):
        A=np.linalg.matrix_power(P,l)
        for a,b,c in ((2,3,4),(1,5,3),(6,1,2)):
            direct=rep=upper=0.
            for i,j in product(range(3),repeat=2):
                x,y=Z[i],Z[j]
                d=x-y
                wt=p[i]*A[i,j]
                L=T(x,y,a,b,c)-T(y,y,a,b,c)
                direct+=wt*abs(L)**2
                rep+=wt*(abs((b-a)*d[0]*y[1]+(c-a)*y[0]*d[1])**2+a*(b+c-a)*abs(d[0]*d[1])**2)
                for k in range(3):
                    upper+=wt*A[j,k]*abs(T(x,y,a,b,c)-T(Z[k],y,a,b,c))**2
            assert abs(direct-rep)<1e-9
            assert upper<=2*direct+1e-9
            tests+=1
    print('reversible tests including negative spectrum',tests)

def slots():
    x=np.array([[1+2j,2-1j,2j],[3-1j,2j,-1],[-1j,1-3j,3+1j],
                [3+1j,1-2j,1+1j],[1-2j,-1,2-1j]])
    coeff=np.array([1,3,7])
    amplitudes=defaultdict(complex)
    for step,i in product(range(4),range(3)):
        for direction in (1,-1):
            t0,t1=(step,step+1) if direction>0 else (step+1,step)
            times=[t0 if k!=i else t1 for k in range(3)]
            for mask in product((0,1),repeat=3):
                key=tuple((j,times[j]) for j in range(3) if mask[j])
                v=direction*coeff[i]
                for j in range(3):
                    if not mask[j]:v*=x[times[j],j]
                amplitudes[key]+=v
    sq=lambda z:round(abs(z)**2)
    actual=[sum(sq(v) for k,v in amplitudes.items() if len(k)==d) for d in (1,2,3)]
    one=two=0
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        a,b,c=coeff[[i,j,k]]
        def read(s,t):return T(x[s,[j,k]],x[t,[j,k]],a,b,c)
        one+=sq(read(1,0))+sq(read(3,4))
        one+=sum(sq(read(t-1,t)-read(t+1,t)) for t in (1,2,3))
        X=x[:,i]
        two+=a*a*(sq(X[1])+sq(X[3])+sum(sq(X[t-1]-X[t+1]) for t in (1,2,3)))
        two+=sum((b-c)**2*(sq(X[t])+sq(X[t+1]))+2*b*c*sq(X[t+1]-X[t]) for t in range(4))
    symbolic=[one,two,8*(coeff@coeff)]
    assert actual==symbolic
    print('first, second and third order squared coefficient sums',*actual)
if __name__=='__main__':
    radial()
    finite()
    slots()
