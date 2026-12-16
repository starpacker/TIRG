"""Two independent static quadrature blocks. No physical proposal or chain."""
from basis import *
import force
from math import sqrt
from itertools import permutations
h=.001
q=force.K+2.67
WAVE=force.wave
R=np.array([np.eye(3,dtype=int)[list(p)]*s for p in permutations(range(3)) for s in product([-1,1],repeat=3)])
modes=np.unique(np.array([[1,0,0],[1,2,0],[-1,-1,0]])@R,axis=0)
IX=np.searchsorted(force.code(WAVE),force.code(modes))
assert IX.max()<123 and (WAVE[IX]==modes).all()
assert len(IX)==24
ix=IX[:12]
vis=np.unique(IX)
vis=vis[vis<61]
assert len(vis)==21
mask=force.tables[-1][vis]
lookup=np.full(len(force.ids),-1,int)
lookup[np.searchsorted(force.ids,force.code(WAVE))]=np.arange(123)
other=lookup[mask]
KF=.02*(force.K[vis,None]+force.K[other]-force.K[None,:])*(other>=0)
def aux(rng,m):
    u=rng.normal(size=(m,123))
    v=(u[:,:61]+1j*u[:,62:])/np.sqrt(2)
    return np.column_stack([v,u[:,61],v[:,::-1].conj()])
def inner(a,b):
    return np.real(np.sum(a.conj()*b,axis=1))
def poly(x):
    a,c,b=np.moveaxis(x[:,:,0:3],2,0)
    t=np.stack([np.ones_like(a),b,b*b,c,c*b,c*b*b,a,a*b,a*b*b,a*c,a*c*b],axis=-1)
    return t
def diff(x,y,g):
    # Integral grad F(x+t(y-x)) dot g, F of degree at most 3.
    # Products contain no opposite Fourier legs.
    a,c,b=np.moveaxis(x,2,0)
    A,C,B=np.moveaxis(y,2,0)
    u,v,w=np.moveaxis(g,2,0)
    j=lambda x,y:(x+y)/2
    k=lambda x,y,z,t:(2*x*z+2*y*t+x*t+y*z)/6
    h0=k(b,B,b,B)
    h1=k(a,A,b,B)
    h2=k(c,C,b,B)
    return np.stack([np.zeros_like(a),w,2*w*j(b,B),v,v*j(b,B)+w*j(c,C),
                     v*h0+2*w*h2,u,u*j(b,B)+w*j(a,A),u*h0+2*w*h1,
                     u*j(c,C)+v*j(a,A),u*h2+v*h1+w*k(a,A,c,C)],axis=-1)
def reverse(y,gy,fy,y2,x):
    # 2 grad_y log l_rev = +/- A + B.
    u=x-y+h*gy
    t=y2[:,mask]
    b=y[:,other]*KF
    p=np.einsum('bik,bk->bi',t,fy)*.5+(1+force.K[vis])*fy[:,vis]
    r=-fy[:,vis]+h*p+np.einsum('bik,bk->bi',b,u)
    s=-h*np.einsum('bik,bk->bi',b,fy)
    z=np.zeros_like(y)
    w=np.zeros_like(y)
    z[:,vis]=r;w[:,vis]=s
    z[:,122-vis]=r.conj();w[:,122-vis]=s.conj()
    return z,w
def one(x,y,op,extra=None):
    ux,uy,ell,gx,gy,fx,J=op(x,y)
    _,_,rev,_,_,fy,_,y2=op(y,x,True)
    assert abs(ell+rev).max()<1e-10
    wt=np.exp(.835*inner(x,x)-ux)
    acc=np.exp(np.minimum(0,ell))
    z=y-(1-h*q)*x
    d=q*x-gx
    ratio=np.exp((inner(z,d)*.5-h*inner(d,d)/4))
    def odds(delta,f):
        u=inner(delta,f)/2
        v=np.exp(-h*inner(f,f)/4)
        return v*np.cosh(u),v*np.sinh(u)
    le,lo=odds(y-x+h*gx,fx)
    re,ro=odds(x-y+h*gy,fy)
    g,l=reverse(y,gy,fy,y2,x)
    X,Y=x[:,ix],y[:,ix]
    P=poly(X)
    G=J[:,ix]
    f=fx[:,ix]
    M=(x-h*gx)[:,ix]
    base=poly(M)-P*lam[:11]
    ga=(ell<0)[:,None,None]*G
    def vec(a):
        return a[:,None,None]
    def sf(a):
        return a[:,None,None]
    def stat(sig):
        m=M+(sig*h)*f
        F=poly(m)
        corr=sf(ratio*(le+sig*lo))*(sf(acc-1)*(F-P)+h*sf(acc)*diff(m,Y,ga))
        return F-lam[:11]*P+corr
    plus,minus=stat(1),stat(-1)
    D0=base+sf(ratio)*(sf(acc-1)*(poly(M)-P)+h*sf(acc)*diff(M,Y,ga))
    De=(plus+minus)/2
    Do=(plus-minus)/2
    u=g[:,ix]
    t=l[:,ix]
    def balance(delta,grad):
        return sf(ratio*acc)*(sf(delta)*base+h*diff(M,Y,grad+vec(delta)*ga))
    Je=balance(re-le,vec(ro)*u+vec(re)*t-vec(lo)*f)
    Po=balance(ro+lo,vec(re)*u+vec(ro)*t+vec(le)*f)+2*(lam[:11]-1)*P*sf(ratio*(acc-1)*lo)
    out=[D0,De,Do,Je,Po]
    if extra is not None:
        out.extend(extra(x,y,x-h*gx,P,Y,G,J*(ell<0)[:,None],g,l,acc*ratio,re,ro,ratio,fx,le,lo))
    return wt,P,np.stack(out,axis=1)
def rows(x,y,z):
    D0,De,Do,Je,Po=np.moveaxis(y,1,0)
    _,E,O,_,_=np.moveaxis(z,1,0)
    def at(u,t):
        return u[:,:,t]
    def mix(a,b):
        return at(a,T)*at(b,S)*at(x,M)
    def price(z):
        a=z.real.mean(1)
        return (a-a[:,ends])[:,keep]
    ev=price(mix(Je,E)+mix(Po,O))
    od=price(mix(2*De+Je,O)+mix(Po,E))
    return np.stack([ev,od],axis=1)
def run(m=2048,n=1,seed=181241):
    rng=np.random.default_rng(seed)
    temp,op=force.prepare()
    raw=[]
    for j in range(m//64):
        x=aux(rng,64)/np.sqrt(q)
        def block():
            d=[]
            for l in range(n):
                z=np.sqrt(2*h)*aux(rng,64)
                for t in [-1,1]:
                    w,P,D=one(x,(1-h*q)*x+t*z,op)
                    d.append(D)
            return w,P,sum(d)/(2*n)
        w,P,Y=block()
        _,_,Z=block()
        data=(rows(P,Y,Z)+rows(P,Z,Y))/2
        raw.append(np.column_stack((w,data.reshape(64,-1))))
    if os.name=='nt':
        import _ctypes
        _ctypes.FreeLibrary(op.library._handle)
    temp.cleanup()
    return np.vstack(raw)
def reduce(raw):
    w=raw[:,0]/sum(raw[:,0])
    a,b=raw[:,1:16],raw[:,16:]
    Z=coefficients().sum((1,2))[:,keep]
    print('static directional means in units 1e-9',w@a*1e9)
    H=list_filters()@Z
    for c in H:
        ev=a@c
        od=b@c
        mean=ev@w
        sd=np.sqrt(w@(ev-mean)**2)
        rms=np.sqrt(w@od**2)
        se=np.sqrt(w**2@(ev-mean)**2)
        print('mean se even SD odd rms',mean,se,sd,rms)
    for par in [0,1]:
        y=a.copy()-w@a
        G=(w[:,None]*y).T@y*.163**2
        if par:G+=(w[:,None]*b).T@b*.305**2
        val=(w@a)@np.linalg.pinv(G)@(w@a)
        print('quadratic signal over stress',par,np.sqrt(val))
if __name__=='__main__':
    m,n=map(int,sys.argv[1:])
    a=run(m,n)
    reduce(a)
