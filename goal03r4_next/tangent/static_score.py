"""Finite-shift transfer at isolated Fourier inputs. No transitions are sampled."""
from prep import *
import functools
h=.001
sig=np.sqrt(2*h)
q=K+1
def norm(x):return dot(x,x)
def project(a):return st.spec(a)[:,st.ix]
def action(x):
    g=st.space(x)
    y=project(g*g*g)/6
    return g,dot(y,x)/4+.5*dot(x*q,x),y+x*q
def hess(a,w):
    return q*w+project(.5*a*a*st.space(w))
def theta(x):
    u=st.space(x)
    f=.01*(2*project(st.space(x*K)*u)-K*project(u*u))
    return f*(np.sqrt(h*.5)*np.minimum(1,np.sqrt(.55/.016/np.maximum(norm(f),1.e-99))))[:,None]
nodes,weights=np.polynomial.legendre.leggauss(14)
def terms(x,eps,M):
    a,l,g=action(x)
    d=eps*sig-h*g
    z=x+d
    y,t,u=action(z)
    D=t-l-.5*dot(d,g+u)+h*.25*(norm(u)-norm(g))
    dx=.5*(u-g-hess(a,d+h*g))
    dz=.5*(u-g-hess(y,d-h*u))
    p=np.exp(-np.maximum(D,0))
    mask=(D>0)[:,None]
    # Velocity part of the accepted local score (represented as a row).
    def J(v):return v-h*hess(a,v)
    velo=M*(J((1-M)*eps)/sig-mask*(dx+J(M*dz)))
    th=theta(x)
    aa=th*M
    v=th-aa
    b=dot(v,eps)
    c=dot(aa,eps)
    w=.5*norm(v)
    r=.5*norm(aa)
    def both(x):
        return np.stack((np.cosh(x),np.sinh(x)),1)
    flag=both(b)*np.exp(-w)[:,None]
    flag[:,0]-=1
    raw=both(b+c)*np.exp(-w-r)[:,None]
    raw[:,0]-=1
    kappa=np.zeros_like(raw)
    for l,t in zip((nodes+1)*.5,weights*.5):
        kappa+=both(b+l*c)[:,::-1]*(t*np.exp(-w-l*l*r))[:,None]
    W=flag-mask*sig*dot(dz,aa)[:,None]*kappa
    return D,dx,dz,velo,raw,flag,W,p,kappa,aa
def gram(accepted,p,weights=None):
    """Self-normalized *diagnostic* at static nodes. Not an upper certificate."""
    weights=np.full(len(p),1/len(p)) if weights is None else weights
    q=weights*p
    u=accepted.T@q
    r=weights@(1-p)
    mass=weights.sum()
    assert r>0 and abs(mass-1)<1.e-12
    return (accepted.T*q)@accepted,np.outer(u,u)/r,r
def nodescore(x,xi,M):
    return terms(np.broadcast_to(x,(len(xi),len(x))),xi,M)
def check():
    rng=np.random.default_rng(44351729)
    x=fourier(rng.standard_normal((48,123)))/np.sqrt(K+1.6)
    eps=fourier(rng.standard_normal((len(x),123)))
    M=hidden('A')
    s=terms(x,eps,M)
    D,dx,dz,vel,R,F,W,p,kappa,aa=s
    assert min(D)<0<max(D)
    ax,l,g=action(x)
    z=x-h*g+sig*eps
    for a in 'AB':
        M=hidden(a)
        D,dx,dz,vel,R,F,W,p,kappa,aa=terms(x,eps,M)
        b=fourier(rng.standard_normal((len(x),123)))*M*.001
        coeff=rng.standard_normal((len(x),2))
        B=M*(b-h*hess(ax,b))+sig*aa*(coeff*kappa).sum(1)[:,None]
        assert np.max(abs(B*(1-M)))<1.e-15
        def gate(y,u):
            _,V,G=action(y);_,Z,Y=action(u)
            return Z-V+(norm(y-u+h*Y)-norm(u-y+h*G))/(4*h)
        dD=dot(dx,b)+dot(dz,B)
        de=2.e-4
        fd=(gate(x+de*b,z+de*B)-gate(x-de*b,z-de*B))/(2*de)
        assert np.max(abs(fd-dD))<8.e-10
        # Directional derivative in the single hidden force direction is the trace.
        k1=terms(x,eps+de*aa,M)[8];k2=terms(x,eps-de*aa,M)[8]
        trace=(coeff*(k1-k2)).sum(1)/(2*de)
        lhs=(coeff*R).sum(1)+dot(eps,(b-h*hess(ax,b)-B))/sig+trace-(D>0)*dD
        rhs=dot(vel,b)+(coeff*W).sum(1)
        print('camera, positive/negative D, gate gradient, full transported score',a,
              int((D>0).sum()),int((D<0).sum()),max(abs(fd-dD)),max(abs(lhs-rhs)))
        assert max(abs(lhs-rhs))<3.e-10
        # Field reversal times axial half-period. Camera A survives exactly.
        sign=-np.where(st.wave[:,0]%2==0,1,-1)
        rev=terms(x*sign,eps*sign,M)
        assert np.max(abs(rev[6]-W*np.array([1,-1])))<3.e-13
        assert np.max(abs(rev[3]-vel*sign))<2.e-13
        assert np.count_nonzero((sign==-1)&~M)==(0 if a=='A' else 2)
if __name__=='__main__':check()
