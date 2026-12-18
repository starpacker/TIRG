"""Calibrate the exact posterior variance loss, ensemble and Laplace identities."""
from math import comb, exp
import numpy as np
from scipy.integrate import quad
from controls import old,ys
def center(arm,g,kill):
    K,_=old.chain(g)
    row=np.array(([11,10,9]*2 if kill else [11]*6))[:,None]
    K=K.astype(float)*row/(408*11)
    K48=np.linalg.matrix_power(K,48)
    K4=np.linalg.matrix_power(K,4)
    E=old.read(arm).astype(float)/10
    z0=np.ones(6)/6@K48
    parts=[]
    for y in ys:
        left=(z0*E[:,y[0]])@K4
        left=(left*E[:,y[1]])@K4
        right=K4@(E[:,y[3]]*(K4@E[:,y[4]]))
        parts.append(left*E[:,y[2]]*right)
    F=np.array(parts)
    B=F[[ys.index(y[::-1]) for y in ys]]
    assert (sum(F.flat)<.99)==kill
    # Uniform proposal over y and six center states. A redundant null atom
    # emulates a proposal where the chosen branch has zero MH likelihood.
    p=.75
    weight=np.r_[np.full(6,p/6),1-p]
    R=np.column_stack(((F+B)*(243*3/p),np.zeros(243)))
    D=np.column_stack(((F-B)*(243*3/p),np.zeros(243)))
    return R,D,weight
def direct(R,D,w,k):
    idx=np.indices((len(w),)*k).reshape(k,-1)
    p=np.prod(w[idx],axis=0)
    assert abs(sum(p)-1)<1e-12
    A=R[:,idx].mean(axis=1)
    B=D[:,idx].mean(axis=1)
    a=R@w;b=D@w
    X=np.divide(B,A,out=0*B,where=A>0)
    xx=X**2@p
    lower=np.mean(2*b*(X@p)-a*xx)
    upper=np.mean((B*X)@p)
    truth=np.mean(b*b/a)
    gap=np.mean(((A+a[:,None])*(X-(b/a)[:,None])**2)@p)
    assert lower<=truth+1e-14 and truth<=upper+1e-14 and abs(gap-(upper-lower))<1e-14
    tau=.001
    inv=1/(A+tau)
    inv_up=np.mean(b**2*(inv@p))
    inv_lo=np.mean(b**2*((2*inv)@p-(a+tau)*(inv**2@p)))
    middle=np.mean(b*b/(a+tau))
    assert inv_lo<=middle+1e-14 and middle<=inv_up+1e-14 and truth-middle<=tau
    print('K, split lower, Q, upper, inverse lower, regularized, inverse upper',k,lower,truth,upper,inv_lo,middle,inv_up)
    return lower,upper
def laplace(R,D,w,k):
    I=R@w
    C=np.divide(D*D,R,out=0*D,where=R>0)
    def integrand(z):
        t=np.exp(z)/k
        W=w*np.exp(-t*R)
        # Stable evaluation at large K.
        f=np.exp((k-2)*np.log1p(np.maximum(-.999999999999,np.expm1(-t*R)@w)))
        A=np.sum(W*R,axis=1);B=np.sum(W*D,axis=1)
        V=np.sum(W*C,axis=1)
        return t*(k-1)*np.mean(f*(A*V-B*B))
    gain=quad(integrand,-40,40,epsabs=1e-14,points=[-10,0,10])[0]
    upper=np.mean(C@w)-gain
    return upper
def clipped(R,D,w,limit):
    C=np.divide(D*D,R,out=0*D,where=R>0)
    alpha=np.ones_like(R)
    np.divide(limit,R,out=alpha,where=(R>limit))
    A=(alpha*R)@w;B=(alpha*D)@w;V=(alpha*C)@w
    a=R@w;b=D@w
    u=B/A
    upper=np.mean(C@w-V+B*u)
    lower=np.mean(2*b*u-a*u*u)
    truth=np.mean(b*b/a)
    residual=np.mean(((1-alpha)*(C-2*D*u[:,None]+R*u[:,None]**2))@w)
    assert abs(upper-lower-residual)<1e-14 and lower-1e-14<=truth<=upper+1e-14
    print('cap, lower, upper, withheld variance',limit,lower,upper,residual)
def finite():
    for arm in 'AB':
        R,D,w=center(arm,1,True)
        Rm,Dm,_=center(arm,-1,True)
        assert (np.max(abs((D-Dm)@w))<1e-16)==(arm=='A')
        z,z0,v=center(arm,0,False)
        assert np.max(abs(z0@v))<1e-14
        print('finite killed',arm)
        for k in [2,3]:
            _,u=direct(R,D,w,k)
            assert abs(u-laplace(R,D,w,k))<1e-13
        a=R@w;b=D@w
        for k in (10,100,1000,10**6):
            price=laplace(R,D,w,k)
            print('K, U_K - Q',k,price-np.mean(b*b/a))
        for cap in (.001,.01,1):clipped(R,D,w,cap)
def gaussian():
    # Two translated Gaussian labels. A scalar sufficient statistic U~N(+/-a,a).
    a=.01;rho=.7
    def f(u):return np.exp(-(u-a)**2/(2*a))/np.sqrt(2*np.pi*a)
    Q=quad(lambda u:f(u)*np.tanh(u)**2,-2,2,epsabs=1e-14)[0]
    V=quad(lambda u:f(u)*(.1*(1-abs(np.tanh(u))))**2,-2,2,epsabs=1e-14)[0]
    for k in (2,3,10,100):
        # Alive votes have X=tanh(U) +/- .1(1-|tanh(U)|); R=1/rho.
        e=sum(comb(k,j)*rho**j*(1-rho)**(k-j)/j for j in range(1,k+1))
        lo=Q*(1-(1-rho)**k)-V*e
        hi=Q+V*(1-(1-rho)**k)/(k*rho)
        exact=Q+V-(k-1)*V*quad(lambda t:np.exp(-2*t/rho)*(1-rho+rho*np.exp(-t/rho))**(k-2),0,np.inf,epsabs=1e-14)[0]
        assert abs(exact-hi)<1e-12 and lo<Q<hi
        print('binary Gaussian, K, lower, Q, upper',k,lo,Q,hi)
if __name__=='__main__':
    finite()
    gaussian()
