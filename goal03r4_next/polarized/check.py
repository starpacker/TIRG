"""Exact finite support and analytic Gaussian tests of the stopped moment reductions."""
from kernel import *
from fractions import Fraction as F
import numpy as np
from scipy.integrate import quad
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'characteristic'))
import ensemble,pair_checks
def exact():
    # Integrate the stopped draws analytically for a rational model. The old
    # and new posterior weights differ. A zero column is present.
    a=[F(1,5),F(1,4),F(1,10),F(9,20)]
    r=[0,F(2,9),F(9),F(12,7)]
    h=[0,F(-2,3),F(1),F(-3,5)]
    for L in [F(1,4),F(1),F(2),F(8),F(20)]:
        u=[p*min(x,L) for p,x in zip(a,r)]
        v=[p*min(x,2*L) for p,x in zip(a,r)]
        b=[y-x for x,y in zip(u,v)]
        A=sum(u);Ap=sum(v)
        B=sum(x*s for x,s in zip(u,h))
        Bp=sum(x*s for x,s in zip(v,h))
        assert sum(b)<=A and Ap<=2*A
        for m in range(1,16):
            x=[B/A]*m
            xp=[Bp/Ap]*m
            l=sum(q*s for q,s in zip(b,h))
            val=l*sum(x[0]**j*xp[0]**(m-j) for j in range(m+1))
            val-=sum(b)*sum(x[0]**j*xp[0]**(m+1-j) for j in range(1,m+1))
            assert val==price(Ap,Bp,m+1)-price(A,B,m+1)
            test=sum(float(q)*score(float(s),x,xp) for q,s in zip(b,h))
            assert abs(float(val)-test)<2e-15
            assert 1+m*sum(b)*(1/A+2/Ap)<=1+2*m
    rng=np.random.default_rng(1481389377)
    def sample(y):
        k=np.searchsorted([.2,.45,.55,1.],rng.random())
        return 'one',float(r[k]),float(h[k])
    trial=[level(sample,rng,4,1) for _ in range(8192)]
    print('rational identities 75; synthetic run mean and oracle count',np.mean(trial,0))
def finite():
    for arm in 'AB':
        for sink in [False,True]:
            R,D,w=ensemble.center(arm,1,sink)
            Rm,Dm,_=ensemble.center(arm,-1,sink)
            assert (np.max(abs((D-Dm)@w))<1.e-15)==(arm=='A')
            H=np.divide(D,R,out=np.zeros_like(R),where=R>0)
            assert np.max(abs(H))<=1 and np.min(w)>0
            A=R@w;B=D@w
            truth=np.mean(2*B*np.arctanh(B/A))
            cap=2.**-8
            m=np.minimum(R,cap)*w
            prev=m.sum(1)
            old=(m*H).sum(1)/prev
            v=np.arange(2,14,2)
            z=np.array([np.mean(prev*old**n) for n in v])
            work=np.zeros(len(v))
            while cap<R.max():
                m1=np.minimum(R,2*cap)*w
                inc=m1-m
                curr=m1.sum(1)
                new=(m1*H).sum(1)/curr
                dr=inc.sum(1)
                dc=(inc*H).sum(1)
                for i,n in enumerate(v):
                    a,b=[old]*(n-1),[new]*(n-1)
                    z[i]+=np.mean(dc*product_sum(a,b)-dr*a[0]*b[-1]*product_sum(a[1:],b[:-1]))
                    cost=1+(n-1)*np.mean(dr*(1/prev+2/curr))
                    assert cost<=2*n-1+1e-10
                    work[i]=max(cost,work[i])
                prev,old,m,cap=curr,new,m1,cap*2
            expected=np.array([np.mean(A*(B/A)**n) for n in v])
            np.testing.assert_allclose(z,expected,atol=3e-18)
            l=np.dot(z[:-1],coefs(10))
            u=l+limit(12)*z[-1]
            assert l<=truth+1e-16 and truth<=u+1e-16
            print('chain, sink, mass, Q, KL, truncation width, calls n=2',arm,sink,A.mean(),z[0],truth,124*z[-1],work[0])
        R,D,w=ensemble.center(arm,0,False)
        assert max(abs(D@w))<1e-14
    K,C=ensemble.old.chain(0)
    assert (K==K.T).all() and (K.sum(1)==408).all() and min(np.diag(K-C))>0
def gaussian():
    # Conditional law for a sufficient Gaussian U~N(+/-a,a), with three
    # ancillary labels. Ratio 1,0.5,2 normalized by weights, plus a null atom.
    for a in (.001,.01,.04):
        def f(u):return math.exp(-.5*(u-a)**2/a)/math.sqrt(2*math.pi*a)
        def expval(f0):
            return quad(lambda u:f(u)*f0(u),-2,2,epsabs=1.e-17,points=[0])[0]
        def moment(u,n):
            h=math.tanh(u)
            q=.15*(1-abs(h))
            # R=(.5,2,1,0) with law (.4,.3,.2,.1). H=(h+q,h-q/3,h,0).
            # At cap 1: A0=.7, B0=.7h+.1q. At cap 2: A1=1, B1=h.
            x=h+q/7
            return .7*x**n+.3*score(h-q/3,[x]*(n-1),[h]*(n-1))
        y=np.array([expval(lambda u:moment(u,n)) for n in range(2,22,2)])
        v=np.array([expval(lambda u:math.tanh(u)**n) for n in range(2,22,2)])
        np.testing.assert_allclose(y,v,rtol=2e-10,atol=1e-29)
        z=np.dot(y[:-1],coefs(18))
        assert z<=2*a+1e-14 and 2*a<=z+124*y[-1]+1e-14
        print('Gaussian a, Q, exact KL, polynomial, remainder',a,y[0],2*a,z,124*y[-1])
if __name__=='__main__':
    exact();finite();gaussian();pair_checks.invisible()
