"""Five-frame negative controls for the two divergences. No draws of any kind."""
from itertools import product
from pathlib import Path
from math import log
import numpy as np
import json
def finite():
    # A stationary six-state chain with a hidden sign, and explicit lazy events.
    # Visible phase only has exact drive parity. The second readout retains the sign.
    x=np.arange(6);s=1-2*(x%2);y=x//2
    a=np.array([[1,-1,0],[0,1,-1],[-1,0,1]])
    # b=a.T would make the full law reversible even at finite k.
    b=a.copy()
    h=s[:,None]*a[y[:,None],y]+s*b[y[:,None],y]
    words=np.array(list(product(x,repeat=5)))
    def law(k):
        # 60 times transition = 12 I + 8 ones + k*h, all row/column sums 60.
        M=8+k*h+np.eye(6,dtype=int)*12
        assert M.min()>0 and np.all(M.sum(0)==60) and np.all(M.sum(1)==60)
        P=M[words[:,:-1],words[:,1:]].prod(1)
        assert P.sum()==6*60**4
        # Paths with exactly r lazy rejections, never renormalized.
        z=np.zeros((len(words),5),np.int64);z[:,0]=1
        for j in range(4):
            i,l=words[:,j],words[:,j+1]
            z=(8+k*h[i,l])[:,None]*z+(12*(i==l))[:,None]*np.roll(z,1,axis=1)
        np.testing.assert_array_equal(z.sum(1),P)
        assert np.all(z.sum(0)>0)
        return P
    def dist(P):
        n=int(P.sum())
        p=P/n;q=p.reshape((round(len(p)**.2),)*5).T.ravel()
        m=.5*(p+q)
        KL=p@np.log(p/q)
        JS=p@np.log(p/m)
        # Integrated excess curvature, with exact inverse derivative primitives.
        X=abs((p-q)/(p+q))
        def tail(a):
            r=np.sqrt(a);t=np.maximum(X,r)
            f=lambda u:2*u*np.arctanh(u)
            j=lambda u:u*np.arctanh(u)+.5*np.log1p(-u*u)
            F=f(t)-f(r)-4*(j(t)-j(r))/(1-a)
            F-=(t-r)*(2*np.arctanh(r)+2*r/(1-r*r)-4*np.arctanh(r)/(1-a))
            return m@F
        assert abs(4*JS+tail(0)-KL)<1e-14
        return np.array([KL,4*JS,tail(.017)])
    def project(p):
        index=y[words]@(3**np.arange(4,-1,-1))
        u=np.zeros(3**5,dtype=np.int64)
        np.add.at(u,index,p)
        return u
    np.testing.assert_array_equal(law(0).reshape((6,)*5),law(0).reshape((6,)*5).T)
    A,B=project(law(3)),law(3)
    np.testing.assert_array_equal(A,project(law(-3)))
    assert np.any(B!=law(-3))
    v,w=dist(A),dist(B)
    assert 0<v[0]<w[0] and v[2]<=w[2]+1e-14
    assert v[0]<=v[1]/.983+w[2] and w[0]<=w[1]/.983+w[2]
    return dict(A=v.tolist(),B=w.tolist(),words=len(B))
def gaussian():
    # Two-dimensional stationary rotating OU sampled at T/4, noiseless and noisy.
    # Unit covariance, dX=(-X+omega J X)dt+sqrt(2)dW.
    dt=.004;out={}
    for omega in [0.,1.,3.]:
        R=lambda t:np.array([[np.cos(t),-np.sin(t)],[np.sin(t),np.cos(t)]])
        C=np.block([[np.exp(-dt*abs(i-j))*R(omega*dt*(i-j))for j in range(5)]for i in range(5)])
        idx=np.arange(10).reshape(5,2)[::-1].ravel()
        def KL(P):return .5*(np.trace(np.linalg.solve(P[np.ix_(idx,idx)],P))-10)
        k=KL(C);q=KL(C+.001*np.eye(10))
        discrete=16*np.exp(-2*dt)*np.sin(omega*dt)**2/(-np.expm1(-2*dt))
        assert abs(k-discrete)<1e-12 and -1e-12<q<=k+1e-12 and k<=2*omega**2*4*dt+1e-12
        if omega==0:assert abs(k)+abs(q)<1e-12
        # Any one component is a reversible Gaussian despite the hidden rotation.
        assert np.allclose(C[::2,::2],C[::2,::2][::-1,::-1])
        out[str(omega)]=[k,q,2*omega**2*4*dt]
    return out
def validate():
    d=json.loads((Path(__file__).resolve().parent/'latest.json').read_bytes())
    for k,x in d['stationary'].items():
        R=float(x['four_JS_rate'])
        assert abs(float(x['JS_term'])-.016*R/(1-float(x['a'])))<1e-15
        m=float(x['stationary'][1]);N=x['independent_restart_lower_20pct']
        assert (N-1)*m<.6*log(4)<=N*m
        assert m<float(x['prior'][1])
    a,b=[list(map(float,d['stationary'][k]['stationary']))for k in 'AB']
    R=[log(a[0]/b[1]**2),log(a[1]/b[0]**2)]
    np.testing.assert_allclose(R,np.array(d['ss_contrast']['R'],float),rtol=0.,atol=1e-13)
    assert abs(R[-1]-R[0]-float(d['ss_contrast']['width_upper']))<1e-13
if __name__=='__main__':
    validate()
    print(json.dumps(dict(finite=finite(),gaussian=gaussian()),indent=1))
