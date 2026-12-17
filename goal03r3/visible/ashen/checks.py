"""Independent finite-state, Gaussian and deterministic field tests.

No path simulation. Finite transition sums use exact fractions; logarithms
and exponential comparisons use interval arithmetic. Gaussian quadrature
and Fourier evaluations are implementation diagnostics only.
"""
from fractions import Fraction as F
from itertools import product
from mpmath import iv
from math import sqrt,exp,tanh,atanh,cosh,log
import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import numpy as np
iv.dps=45
R=iv.mpf
def rr(t):
    x=F(t)
    return R(x.numerator)/x.denominator
def setup():
    A,T=R('1.07'),R('1.6')
    l=1/(iv.exp(A)-1)
    def v(t):
        z=l*(iv.exp(t)+iv.exp(-t))/2
        return iv.sqrt(1+2*l+z*z)-z
    def G(t):
        return min(t,iv.log((1+l)/(l+v(T)*iv.exp(-t))))
    return l,T,v,G

def finite():
    # Three hidden and three visible states. A sign change acts on the hidden index.
    n=9
    x=np.arange(n)
    def matrix(f):
        return np.array([[F(f(i,j)) for j in range(n)] for i in range(n)],object)
    def make(f):
        m=matrix(f)
        return m/m.sum(1)[:,None]
    R0=make(lambda i,j:1+4*(i==j))
    assert np.array_equal(R0,R0.T)
    K=make(lambda i,j:2+8*(i==j)+5*(j//3==1)+3*(i%3==0 and j//3==2)
           +11*((j-i)%3==1 and j//3==i%3))
    H=[(K*14+R0)/15,(K*20+R0)/21,(K*25+R0)/26]
    w=[np.array([F(1)]*n,object)]
    for _ in range(4):w.append(w[-1]@((9*K+R0)/10))
    ts=[w[i]@K-w[i+1] for i in range(4)]
    true=np.array([F(1)]*n,object)
    hat=w[-1].copy()
    residual=w[-1].copy()
    p=matrix(lambda i,j:int(i==j))
    q=p.copy()
    c2=F(0)
    S=F(0)
    cap=F(1)
    for j in range(4):
        true=true@K
        hat+=ts[3-j]@p
        residual+=ts[3-j]@q
        c2+=sum((abs(p-q).sum(1)/2)**2)/n
        S+=cap
        if j<3:
            p=p@H[j]
            q=q@K
            cap*=max((H[j]**2/R0).sum(1))
    r2=sum(sum(t*t) for t in ts)/n
    assert np.array_equal(true,residual) and sum(true-hat)==0
    assert sum((hat-w[-1])**2)/n<=r2*S
    assert 0<(sum(abs(hat-true))/(2*n))**2<=r2*c2
    # Evaluate the camera via forward recursion against each visible mask.
    movies=list(product(range(3),repeat=3))
    def camera(a,L):
        def prob(i,j,k):
            return sum((a*(x%3==i)@L)*(x%3==j)@L*(x%3==k))/n
        return {m:prob(*m) for m in movies}
    movie=camera(true,K)
    assert sum(movie.values())==1
    # Translate the start by +1/-1 before the hidden reflection, a bijection.
    dct=[]
    for s in (1,-1):
        y=(s*(x//3)+1)%3*3+x%3
        Ks=K[np.ix_(y,y)]
        p0=true[y]
        assert camera(p0,Ks)==movie
        dct.append((p0,Ks,(6*Ks+R0)/7))
    l,T,v,G=setup()
    D=R(1);KL=R(0)
    for m,a in movie.items():
        b=movie[m[::-1]]
        D-=iv.sqrt(rr(a*b))*v(min(T,abs(iv.log(rr(a/b)))/2))
        KL+=rr(a)*iv.log(rr(a/b))
    Q=(dct[0][0]+dct[1][0])/2
    d=[max(a,F(1)) for a in Q]
    def h(i,j):return min([F(1)]+[K0[i,j]/K1[i,j] for _,K0,K1 in dct])
    total=R(0)
    left=R(0)
    covered={m:F(0) for m in movies}
    mass=F(0)
    for i,j,k in product(range(n),repeat=3):
        m=(i%3,j%3,k%3)
        p=R0[i,j]*R0[j,k]/n
        a=sum(d[i]*t[i]*L[i,j]*L[j,k] for t,_,L in dct)/(2*Q[i]*n)
        mass+=a
        z=Q[i]/d[i]*h(i,j)*h(j,k)
        zr=Q[k]/d[k]*h(k,j)*h(j,i)
        covered[m]+=a*z
        total+=rr(p)*(iv.log(rr(a/p))-G(-iv.log(rr(z*zr))/2))
        left+=rr(p)*iv.log(rr(a/p)*(l+rr(z)*v(min(T,abs(iv.log(rr(movie[m]/movie[m[::-1]])))/2))*iv.sqrt(rr(movie[m[::-1]]/movie[m]))))
    assert mass==sum(d)/n
    assert all(covered[m]<=movie[m] for m in movies)
    assert D>0 and KL>0
    assert 1-D+l*rr(mass)>iv.exp(left)
    assert iv.exp(left)>(1+l)*iv.exp(total)
    print('finite TV, quadratic defect, KL, Dv, ceiling',
          float(sum(abs(hat-true))/(2*n)),float(sum((hat-w[-1])**2)/n),float(KL.b),
          float(D.b),float(((1+l)*(1-iv.exp(total))+l*(rr(mass)-1)).b))

def gaussian():
    # Truth is an equal mixture of two opposite shifts. The movie is (x,y).
    # Reversal swaps them. R is N(0,I). Condition on x for the heat test.
    from scipy.optimize import brentq
    from scipy.integrate import quad
    J=.20;B=.48;t=.2
    A=B*B/2
    a=.988
    def h(w):return .6*atanh(w)+.4*w
    def work(x):
        z=B*x
        w=brentq(lambda s:h(s)-h(t)-a*z,-1+1e-14,1-1e-14)
        K=.5*((1+w)*log((1+w)/(1+t))+(1-w)*log((1-w)/(1-t)))
        n=(w-t-.97*z)**2/3
        F=.5*z*z+K-z*w+n
        return [F,n,w*w/(1-.4*w*w),
                -log(((1+t)*exp(z)+(1-t)*exp(-z))/2)+A]
    integrals=[quad(lambda x:work(x)[j]*exp(-x*x/2)/sqrt(2*np.pi),-10,10,epsabs=1e-12)[0] for j in range(4)]
    D=t*t/(1-.4*t*t)
    upper=A*(.4*.03**2+a*a*(D+a*a*A))
    assert integrals[3]<integrals[0]-integrals[1]<upper
    assert integrals[2]<D+2*a*a*A
    from scipy.special import roots_hermitenorm
    # Exact KL as difference of two 1D log cosh expectations.
    def evaluate(m):
        x,w=roots_hermitenorm(m)
        w=w/sqrt(2*np.pi)
        r=J*J+B*B
        direct=w@(np.log(np.cosh(r+sqrt(r)*x))-np.log(np.cosh(2*B*J+sqrt(r)*x)))
        p=np.exp(-r/2)*np.cosh(J*x[:,None]+B*x[None,:])
        eta=np.log(p/p.T)/2
        L=1/np.expm1(1.07)
        u=L*np.cosh(np.minimum(1.6,abs(eta)))
        d=1-w@(np.sqrt(p*p.T)*(np.sqrt(1+2*L+u*u)-u))@w
        upper=(1+L)*(1-np.exp(w@np.log(p)@w))
        assert d>0 and d<upper
        return direct,w@(2*p*eta)@w,d,upper
    x1,x2=map(evaluate,(128,176))
    assert abs(x1[0]-x1[1])<1e-12 and max(abs(np.subtract(x1,x2)))<1e-11
    print('Gaussian KLx, KLxy, Dv and Jensen',*x2)
    print('heat F, penalty, ED, reverse KL, bound',*integrals,upper)

def fields():
    # Deterministic original Fourier fields. Rebuild potential on a 13^3 grid.
    from static import prepare,pair,force,weak,individual,params,fx
    m,p=prepare()
    k=force.wave
    x=np.arange(123)
    fields=np.zeros((32,123),complex)
    for j in range(1,len(fields)):
        r=np.sin((x+1)*(j+1)*.57)+1j*np.cos((x+1)*(j+1)*.43)
        fields[j]=(r+r[::-1].conj())/np.sqrt(2*(force.K+2))
        fields[j,61]=(j%7-3)*.82
    n=13
    grid=np.array(list(product(range(n),repeat=3)))
    phase=np.exp(2j*np.pi/n*k@grid.T)
    def U(y):
        v=y@phase
        assert abs(v.imag).max()<1e-10
        return .5*(abs(y)**2@(force.K+1))+(v.real**4).mean(1)/24
    V=U(fields)
    mu0=.5*(abs(fields)**2@(force.K+2))
    shift=2.28/2.68*(1-.99732**27)
    exact=[]
    for s in (1,-1):
        y=fields.copy()
        y[:,61]+=s*shift
        w=1+weak.density(s*y)[:,:,15].sum(1)
        a=np.exp(V-U(y))
        exact.append((a,a*w))
    (a,c),(b,d)=exact
    direct=(np.exp(mu0-V),(a+b)/2,(a-b)/(a+b),(c+d)/2,(c-d)/2)
    dat=pair(p(fields),27)
    errors=[abs(u-v).max() for u,v in zip(direct,dat)]
    assert max(errors)<1e-10
    print('deterministic Fourier checks',errors)
    # Challenge the nuisance and signed transfer inequalities including e=0 limits.
    u=np.r_[np.geomspace(1e-14,.58,81),np.linspace(.58,2,161),3,6,12][:,None]
    t=np.linspace(-1,1,95)[None,:]
    gaps=[]
    for tau,L,T in params:
        la=1/np.expm1(L)
        a=1+la
        vT=sqrt(1+2*la+(la*cosh(T))**2)-la*cosh(T)
        b=((-vT*np.sqrt(u)+np.sqrt(vT*vT*u+4*la*a))/(2*la))**2
        d=np.maximum(b,u)
        c=np.minimum(u-1-np.log(u),u-1-np.log(d)+(d-u)*la/a+2*np.log(a/(la+vT*np.sqrt(u/d))))
        cost=c+fx(t)
        U=individual(dat,tau,L,T)/dat[0]
        W,A,m,v,o=dat
        for j in range(len(fields)):
            for r,s in ((0,0),(-1.0,.8),(.12,-1.24),(-.2,-1.75),(.003,.017)):
                e=u+r
                z=u*t+s
                pen=tau/A[j]*((e-v[j])**2+(z-o[j]-m[j]*(e-v[j]))**2/(1-m[j]**2))
                fee=np.where(u>=.58,3.31*max(abs(r),abs(s)),2*tau*8*max(0,r)+tau*A[j]*max(0,v[j]/A[j]-8)**2)
                gaps.append((U[j]+pen+fee-cost).min())
    assert min(gaps)>-1e-10
    print('minimum sampled scalar gap',min(gaps))
if __name__=='__main__':finite();gaussian();fields()
