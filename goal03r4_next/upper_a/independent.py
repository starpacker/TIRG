"""Independent support envelope by all breakpoints, plus arbitrary-mass tests."""
import formal as f
import numpy as np
from project import fx,rows
tau,pen,g,D,k,b=f.params
eta=np.exp(-.00096*k)
B=np.array([b,.14,.23,.36,.6,1.,2.,4.])
alpha=1.-1./pen
def maxsupport(data):
    W,A,m,v,o,w,j=[x[:,None,None] for x in data]
    rows.n=38;rows.x0=.94
    grid=rows.table()
    # independent full breakpoint list for each of the 38 coarse cells
    lo,hi=[x[None,:,None] for x in grid.T[:2]]
    z=np.array([0,.15,.25,.35,.45,.6,.8,1.])
    edges=np.r_[-z[:0:-1],z]
    beta=np.sqrt(1./B)
    cuts=2*np.sqrt(eta)/(beta[1:]+beta[:-1])
    points=[np.broadcast_to(edges,(len(W),38,len(edges)))]
    rr=[]
    for s in (1,-1):
        p=A*(1+s*m)
        a=np.maximum(0.,w+s*j)/p
        # include all possible zero crossings, regardless of which b is active.
        points.extend([s*(p*cuts/hi-1.),s*(p*(2*np.sqrt(eta*B)-a*B)/hi-1.)])
        rr.append((p,a))
    points=np.clip(np.sort(np.concatenate(points,axis=2),axis=2),-1.,1.)
    left,right=points[:,:,:-1],points[:,:,1:]
    u=(left+right)/2
    idx=np.searchsorted(z[1:],np.abs(u))
    f2=np.diff(fx(z))/np.diff(z*z)
    f0=fx(z[1:])-f2*z[1:]**2
    G2=G1=G0=0.
    for (p,a),s in zip(rr,(1,-1)):
        b0=B[np.searchsorted(cuts,hi*(1+s*u)/p)]
        mid=2*np.sqrt(eta/b0)-a-hi/(p*b0)
        incl=mid-s*u*hi/(p*b0)>0
        scale=D*.5*p*incl
        G0+=scale*mid**2;G1-=scale*mid*s*hi/(p*b0);G2+=scale*(hi/(p*b0))**2
    def value(e):
        # Recover quadratic coefficients from three evaluations.
        def R(t):
            d=e-v; q=e*t-o
            return f2[idx]*t*t+f0[idx]-(G2*t*t+2*G1*t+G0) - ((tau-D)*(d*d+(q-m*d)**2/(1-m*m))-tau*alpha*q*q+D*np.minimum(0,d)**2)/A
        a,b,c=R(-1.),R(0.),R(1.)
        p=(a+c)/2-b; q=(c-a)/2
        t=np.clip(-q/(2*np.where(p<0,p,-1)),left,right)
        V=lambda x:b+x*(q+p*x)
        return np.max(np.maximum.reduce([V(t),V(left),V(right)]),axis=-1)
    q,r=value(lo),value(hi)
    M=np.minimum(np.maximum(q+grid[:,2],r+grid[:,3]),np.maximum(q+grid[:,4],r+grid[:,5]))
    M+=.5*tau*((hi-lo)**2/(A*(1.-abs(m))))[:,:,0]
    return np.max(M,axis=1)
def challenge(data):
    rng=np.random.default_rng(3784976)
    W,A,m,v,o,w,j=[x[:,None] for x in data]
    z=f.fn(data)
    U=np.maximum(0.,np.minimum(z[:,3],z[:,:3].max(axis=1)))[:,None]
    ref=maxsupport(data)
    eligible=z[:,1]>-1.e-8
    assert np.min(z[:,0]-ref)>-1.e-10
    # In all cases the all-cell computation may also include fine cells.
    match=np.abs(z[:,0]-ref)<1.e-10
    assert match.sum()>len(W)*.5
    print('coarse rows matching',int(match.sum()),'max error on matched',np.abs(z[:,0]-ref)[match].max())
    for y in range(12):
        # Include near-stationary trial, rare density, single-sign and heavy-tail values.
        def u(s):
            origin=(v+s*o)/(A*(1+s*m))
            if y<5:return origin*np.exp(rng.normal(size=(len(W),128))*(10**(y-3)))
            return np.exp(rng.uniform(-5,5,(len(W),128)))
        p,q=u(1),u(-1)
        ep=A*(1+m)*p;en=A*(1-m)*q
        e=(ep+en)/2;t=(ep-en)/(ep+en)
        def phi(a,W):
            return D*np.maximum(0.,np.max(2*np.sqrt(eta/B)-a[:,:,None]/B,axis=2)-np.maximum(0.,W))**2
        psi=0.
        for s,u0 in ((1,p),(-1,q)):
            r=A*(1+s*m)
            psi+=.5*r*(phi(u0,(w+s*j)/r)-phi(eta/u0,(v+s*o)/r))
        # Enumerate all active sets of the dual box for the support conjugate.
        P=(1+m)/2;Q=(1-m)/2
        X=p-(v+o)/(2*A*P);Y=q-(v-o)/(2*A*Q)
        def score(h,l):
            h=np.clip(h,-g,g);l=np.clip(l,-g,g)
            return A*(P*(2*h*X-h*h)+Q*(2*l*Y-l*l)-(pen-1)*(P*h-Q*l)**2)
        H=score(X-alpha*(P*X-Q*Y),Y+alpha*(P*X-Q*Y))
        for h in (-g,g):
            H=np.maximum(H,score(h,(Y+(pen-1)*P*h)/(1+(pen-1)*Q)))
            H=np.maximum(H,score((X+(pen-1)*Q*h)/(1+(pen-1)*P),h))
        C=np.minimum(e-1-np.log(e),e+1.37)
        La=1/np.expm1(1.37);a=1+La
        nu=np.sqrt(1+2*La+(La*np.cosh(1.74))**2)-La*np.cosh(1.74)
        d=np.maximum(e,((-nu*np.sqrt(e)+np.sqrt(nu**2*e+4*a*La))/(2*La))**2)
        C=np.minimum(C,-np.log(d)+2*np.log(a/(La+nu*np.sqrt(e/d)))+(d-e)*La/a+e-1)
        gap=U+psi+tau*H-C-fx(t)
        assert gap.min()>-1.e-9
    print('dual box challenges',len(W)*128*12)
if __name__=='__main__':
    f.initialize()
    for i in (0,119,255):
        data=next(f.centers(i))
        challenge([z[:96] for z in data])
