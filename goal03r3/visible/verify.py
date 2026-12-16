"""Algebra sanity checks. No Markov trajectories, proposals, or new uncertainty events."""
from integrate import scalar
import lift
from lift import st,pair,prepare,np,h,K
from scipy.special import xlogy
from scipy.integrate import quad
from scipy.stats import norm

def matrix():
    q=K+1.6
    rng=np.random.default_rng(14820)
    close,fn=prepare()
    try:
        for scale in [1.,2.5]:
            u,y0,eta=pair(rng,8)
            x=scale*u
            ans=fn(x,scale*y0,eta)
            direct=lift.direct(x,scale*y0,eta)
            np.testing.assert_allclose(ans,direct,atol=2.e-11,rtol=1.e-10)
            lhs=scalar(ans)[0]
            _,U,G,W,J=st.action(x)
            d=np.sqrt(h/2)*(q*x-G)
            l=1+1/np.sqrt(np.maximum(st.norm(d),1.e-100))
            z=(scale*y0-(1-h*q)*x)/np.sqrt(2*h)+np.sqrt(l)[:,None]*eta[:,None]*d
            def real(v):
                return np.r_[np.sqrt(2)*np.r_[v[:61].real,v[:61].imag],v[61].real]
            lr=[]
            for a,b,c in zip(map(real,z),map(real,d),l):
                mat=np.eye(123)+c*np.outer(b,b)
                lr.append(.5*(np.linalg.slogdet(mat)[1]+a@np.linalg.solve(mat,a)-(a-b)@(a-b)))
            np.testing.assert_allclose(lr,ans[:,4],atol=1e-10)
            p=np.exp(np.minimum(direct[:,6],0))
            r=np.clip(np.exp(-.003*np.logaddexp(0,-direct[:,7]/.003)),.001,.9999)
            D=xlogy(p,p/r)+xlogy(1-p,(1-p)/(1-r))
            w=np.exp(direct[:,0])
            b=np.clip(W-U,-1,24)
            eps=np.exp(-15.)
            normterm=np.cosh(.24*np.clip(x[:,61].real,-6,6))*(eps*w+(1-eps)*np.exp(.3*st.norm(x)-W))
            e,o=direct[:,2:4].T
            drift=e+230*(e-.00055)**2+800*o**2
            gate=D+140*(D-.0002)**2-140*np.maximum(D-.0002-15/280,0)**2
            rhs=normterm+w*(-1+b+.72*(b-.009)**2+16*drift+16*np.exp(lr)*gate)
            np.testing.assert_allclose(lhs,rhs,rtol=1.e-8,atol=1.e-10)
            print('rank-one / static differences',np.max(abs(ans[:,4]-lr)),np.max(abs(lhs-rhs)))
    finally:
        close()

def call():
    from reuse import pay,R
    for t,K in [(.26,13.),(.35,16.),(.35,18.),(.37,21.)]:
        w=np.sqrt(2*t)
        left=np.arccosh(np.exp(t)*K)/w
        res=quad(lambda x:2*norm.pdf(x)*(np.exp(-t)*np.cosh(w*x)-K),left,22,epsabs=1e-18)[0]
        upper=float(pay(R(str(t)),R(str(K))).b)
        print('call',t,K,res,upper)
        assert abs(res-upper)<1e-10

def finite():
    # Finite model with dependent repeated low-leg markers and two independent signs.
    p=np.array([[[.08,.07],[.11,.14]],[[.05,.22],[.19,.14]]])
    q=np.broadcast_to(p.mean((1,2),keepdims=True),p.shape)
    kl=lambda a,b:np.sum(xlogy(a,a/b))
    c=kl(p,q)
    a=p.sum(axis=1)
    b=p.sum(axis=2)
    d=kl(a,a.mean(1,keepdims=True))+kl(b,b.mean(1,keepdims=True))
    assert c>d>0
    print('joint orbit and both observable labels',c,d)

if __name__=='__main__':
    finite()
    call()
    matrix()

