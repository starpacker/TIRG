"""Fixed original R3 accepted two-edge bridges, hypothetical hidden masses.
Deterministic quadrature; checks centered pair majorant, no physical samples.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss
from mh_bridge_shape_descriptor import ebasis,state,idx
from mh_local_affine_check import logk
from mh_bridge_resolvent_price import nu
k=(2,1,0); e=ebasis(k)
ix=idx[k]; iy=idx[tuple(-np.array(k))]
w=[state(s,p)for s,p in [(.8,.2),(1,.5),(1.2,-.3)]]
for a in w:a[ix]=a[iy]=0
def full(a,z):return a+e[0]*z[0]+e[1]*z[1]
end0=np.array([.12,-.10]);end1=np.array([.09,.02])
center=(end0+end1)/2;radius=.13
def quad(n,center,radius):
    x,w=leggauss(n);return center+radius*x,radius*w
def experiment(n,m,amp):
    x,dx=quad(n,center[0],radius);y,dy=quad(n,center[1],radius)
    grid=np.array(np.meshgrid(x,y,indexing='ij')).reshape(2,-1).T
    weights=dx[:,None]*dy[None,:]
    obsx,wx=quad(m,center[0],radius+.10);obsy,wy=quad(m,center[1],radius+.10)
    v=float(nu);gauss=lambda t:np.exp(-t*t/(2*v))/np.sqrt(2*np.pi*v)
    X=gauss(obsx[:,None]-x);Y=gauss(obsy[:,None]-y)
    def convolve(lat):return (X@lat@Y.T).ravel()
    p=[];q=[]
    for j in range(2):
        z=[a.copy()for a in w]
        for a in z:a[idx[(0,0,0)]]+=j*amp
        a=full(z[0],end0);b=full(z[2],end1)
        logs=np.array([(logk(a,u)+logk(u,b),logk(b,u)+logk(u,a)) for u in [full(z[1],s)for s in grid]])
        for l,out in [(logs[:,0],p),(logs[:,1],q)]:
            latent=np.exp(l-l.max()).reshape(n,n)*weights;latent/=latent.sum();out.append(convolve(latent))
    wt=np.outer(wx,wy).ravel()
    p=np.array(p);q=np.array(q)
    assert np.max(abs(p@wt-1))<5e-6 and np.max(abs(q@wt-1))<5e-6
    # Numerical observation quadrature reference, shared truncated OU bridge.
    a=.954;h=.001
    zref=((grid-a*end0)**2).sum(1)+((end1-a*grid)**2).sum(1)
    G=np.exp(-zref/(4*h)).reshape(n,n)*weights;G/=G.sum();G=convolve(G)
    # Distinct hidden posteriors are deliberately hypothetical.
    P=np.array([.8,.2])[:,None]*p;Q=np.array([.2,.8])[:,None]*q
    for t in (0.,.6,.95):
        Z=(1+t)*P+(1-t)*Q
        M=Z/2;rho=M@wt;rho/=rho.sum()
        K=M/rho[:,None];s=(P-Q)/Z
        g=(K*s)@wt;gbar=rho@g
        e=s-g[:,None];vbar=(rho[:,None]*K).sum(0)
        nbar=(rho[:,None]*K*(s-gbar)).sum(0)
        D=(nbar*nbar/vbar)@wt
        local=(rho*((K*e*e)@wt)).sum()
        N=(rho[:,None]*K*e).sum(0)
        H=nbar-N
        local_obs=(N*N/vbar)@wt;hidden_obs=(H*H/vbar)@wt
        cross=(2*N*H/vbar)@wt
        pair=0.;tri=0.
        for i in range(2):
            for j in range(2):
                W=K[i]+K[j]
                A=K[i]*e[i]+K[j]*e[j]+(g[i]-g[j])*(K[i]-K[j])
                pair+=.5*rho[i]*rho[j]*((A*A/W)@wt)
                tri+=.5*rho[i]*rho[j]*(g[i]-g[j])**2*(((K[i]-K[j])**2/W)@wt)
        d=((np.sqrt(K)-np.sqrt(G))**2)@wt;var=(rho*(g-gbar)**2).sum()
        common=4*(rho*d*((g-gbar)**2+var)).sum()
        assert D<=pair+1e-10 and hidden_obs<=tri+1e-10 and tri<=common+1e-10
        assert abs(D-local_obs-hidden_obs-cross)<1e-10
        assert local_obs<=local+1e-10
        print(n,m,amp,t,'D',D,'pair',pair,'local_obs',local_obs,'hidden_obs',hidden_obs,'signed_cross',cross,'tri',tri,'common',common)
if __name__=='__main__':
    for n,m in [(31,61),(45,81)]:
        experiment(n,m,.1)
