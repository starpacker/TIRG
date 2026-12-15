"""Independent checks for the propagator and the interval envelope. No paths."""
from fractions import Fraction as F
from itertools import product
import sys,os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'goal03r21'))
import numpy as np
import edge
def constants():
    k=[9*sum(x*x for x in v) for v in product(range(-3,4),repeat=3) if sum(x*x for x in v)<=9]
    assert len(k)==123
    for m,q in [('2.974','.469'),('5','.35673'),('10','.26422'),('20','.19469'),('40','.13623'),('100','.07592')]:
        assert sum(1/(F(m)+n)**2 for n in k)<F(q)**2
    coeff=[]
    for b in ['.005','.025']:
        t=1/(4*(F(1,6)-F(b)))
        a=F(1,2)-t/4
        coeff.append(t/10000+(t/200)**2/a)
        if b=='.005':
            assert a*sum(1/(F('2.974')+n)**2 for n in k)<F('.02487')
    assert 81*(coeff[1]-coeff[0])<F('.066274')
    for x,m,v in zip(['.010521','.079245','.155744'],[6,12,24],[9,18,45]):
        assert F(x)/(8*m)<min(F('.412')**8,F('.101')**8*(v+F('2.974'))**4)
    c,d,x,t,*_=edge.tangent()
    assert c<edge.R('.0002805')
    assert all(a<edge.R(b) for a,b in zip(d+x,['.00105006','.00125120','.00355730','.010521','.079245','.155744']))
    print('shell constants and dynamic support',coeff,float(t.b))
def chain():
    from scipy.linalg import expm
    for drive in (0.,.23,-.23):
        L=np.array([[-2,1+drive,1-drive],[1-drive,-2,1+drive],[1+drive,1-drive,-2]])
        U=np.array([1.,-1.,0.])
        V=np.array([0.,-2.,2.])
        u,v=12.,69.
        D=L@U+u*U
        G=L@V+v*V
        a=L.T@V+v*V
        b=L.T@U+u*U
        def W(t):return (V@expm(t*L)@U-U@expm(t*L)@V)/3
        J=(V@L@U-U@L@V)/3
        h=.004
        def I(t):return (np.exp(-u*t)-np.exp(-v*t))/(v-u)
        def R(t):return (a@expm(t*L)@D-b@expm(t*L)@G)/3
        nodes,w=np.polynomial.legendre.leggauss(12)
        rhs=I(h)*J+h/2*sum(r*I(h*(1-s)/2)*R(h*(1+s)/2) for s,r in zip(nodes,w))
        assert abs(W(h)-rhs)<1e-13 and (abs(W(h))<1.e-13)==(drive==0)
        print('three-state signed edge',drive,W(h),rhs)
    # Reversible diagonal OU: <V,P_t U>-<U,P_t V> vanishes for
    # distinct centered modes, and for a quadratic eigenmode paired with itself.
    rates=np.array([12.,21.,48.])
    C=np.diag(1/rates)
    for dt in (.001,.004):
        B=np.diag(np.exp(-dt*rates))
        assert np.allclose(B@C,C@B.T)
        # Wick covariance for a real three-mode movie under diagonal OU
        cov=np.kron(np.eye(2),C)+np.kron(np.array([[0.,1.],[1.,0.]]),B@C)
        order=[3,4,5,0,1,2]
        assert np.array_equal(cov,cov[np.ix_(order,order)])
    print('Gaussian OU covariance reversal holds at both lags')
def envelope():
    import solver as s
    X=np.load(home/'static.npy')
    S=np.column_stack((np.load(home/"sharp.npy"),np.load(home/"high.npy")))
    d=np.geomspace(1e-4,1e5,301)[:,None]
    r=np.geomspace(1/83.974,1/2.974,70)[None,:]
    h=r*d*d
    gamma=1+3*h+6*h**2
    mmax=d*d*np.minimum.reduce([np.full_like(r,.469),11.1*r,.35673*(1+2.026*r),.26422*(1+7.026*r),.19469*(1+17.026*r),.13623*(1+37.026*r),.07592*(1+97.026*r)])
    mmax=np.minimum(mmax,d*d*np.minimum.reduce([1.14341*(88.974*r-1),.60772*(93.974*r-1),.33648*(103.974*r-1)]))
    for t in [0,.125,1,3,6,7]:
        ix=np.linspace(0,len(X)-1,8,dtype=int)
        U=s.values(X[ix],t,S[ix])
        for a in [1,.25]:
            y=s.solve(U,a,int(t==7),8)
            assert np.isfinite(y).all()
            for row,bound in zip(U,y):
                g,H,j3,j4,E,n,R,D,G,Z,x,tt,M,T,L,gs,extra=row
                f=L-r-tt*(.04058-(.04058*2.974-.04)*r)
                o=f+np.maximum(0,np.sqrt(np.maximum(0,np.maximum(M,T-.8*r)-L+r))-tt*np.sqrt(.02487))**2
                B=.05*(gamma*E+(6+24*h)*h*n)+g*d+.05*(gamma-1)*R*d+H*d*d+j3*d**3+j4*d**4+.0000273*d**5
                A=(x+np.minimum(.412*np.sqrt(h),.101*d))**8
                if t==7:
                    f=o=min(L,0)-r-.04058*6
                for m in [h,mmax,(h+mmax)/2]:
                    force=.00585856*(D+np.minimum(G,gs*np.sqrt(r)+extra)*d+.02*d*d+(Z/2+np.minimum(np.sqrt(h),.258*d)/6)*m)**(8/3)
                    neg=.05*np.maximum(gamma*o*d*d+.005*m*m*(gamma if t!=7 else 6*h*h),gamma*(f-.066274*(1-2.974*r))*d*d+.025*m*m*(gamma if t!=7 else 6*h*h))
                    assert (B+a*(A+force)-neg).max()<=bound
        print('diagnostic grid inside upper prices',t)
if __name__=='__main__':
    constants()
    chain()
    envelope()
