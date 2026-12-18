"""Independent scalar checks of the Wick Gram and local inequalities at fixed Fourier inputs."""
from matrix import *
from control import compare, drift, cost
def qform(G,b):return b@(G@b)
def fluct_wick(o,v):
    # Sum fixed output variances. Each is a scalar quadratic in 123 coordinates.
    a=h*h/2*(mul(o.U@v,o.U*o.q)+mul(o.U@(o.R@v),o.U))
    b=mul(o.U@v,o.U)
    m=o.m0
    L=h*h*o.q-h
    g1=s*(o.U.T@(2*mul(m,a)+mul(o.f,b))+L[:,None]*(o.U.T@mul(m,b)))/len(o.U)
    A=o.spec(a).reshape(*o.P.shape,-1)
    Bf=o.spec(b).reshape(*o.P.shape,-1)
    g2=s*s*(A[o.sums]+(h*h*o.addq/2-h)[:,:,None]*Bf[o.sums])
    return np.sum(g1*g1)+2*np.sum(abs(g2)**2)
def direct(o,b,W):
    v=o.grid(o.E@b);w=o.grid(W@b)
    m=o.m0
    A=h*h*o.lin(w)-h*(w-v)
    m1,m2,mu,Y=o.moments(o.x,o.m0,v,w)
    H=h*h*(o.R@o.M(m*w)+o.M(m*w)@o.R)+o.M(o.f*w+m*A)
    # Enumerate retained l,p,r and set k=p-r-l directly.
    a=four(v);d=four(w)
    ix=np.argwhere(o.P>0)
    out=0.
    j=lambda y:tuple(y.T)
    for l in ix:
        k=(ix[:,None,:]-ix[None,:,:]-l).reshape(-1,3)
        qk=o.Q[j(k%o.m)]
        keep=qk>0
        J=tuple(l)
        val=h*a[J]+(h*h*(qk+o.addq.ravel()+o.Q[J])-2*h)*d[J]
        out+=np.sum(abs(val[keep])**2)
    return mu,o.to(Y),H,s*s*out/6
def test():
    o=Basis()
    x=cases(o)[6][1]
    o.prepare(x);o.camera('A')
    basis=cases(o)[7][1]
    v=o.to(basis)/norm(basis)
    err=abs(qform(o.hfl,v)-fluct_wick(o,v))
    print('H_P fluctuation observed, error',qform(o.hfl,v),err)
    assert err<2e-17
    b=o.E.T@v
    for W in [o.W,o.J0]:
        mu,Y,G2,G3,hi=o.gram(W)
        u,y,H,t=direct(o,b,W)
        e=[abs(mu@b-u),np.max(abs(Y@b-y)),abs(qform(G2,b)-np.sum(H*H)/2),abs(qform(G3,b)-t)]
        BT,L,_,_=o.tangent(Y,G2,G3,hi)
        k=(o.eye-sq(o.u))@y/o.a
        S=np.outer(o.u,k)-np.outer(k,o.u)
        V=H+S@o.D2-o.D2@S
        e.append(abs(qform(L,b)-np.sum(V*V)/2))
        assert max(e)<3e-14
        print('HJ' if W is o.W else 'J','mean linear G2 G3 coupled G2 errors',*e)
    info,acc,alt,atom=compare(o)
    R=drift(o,info[0])
    c=cost(o,acc,alt,atom,R,60.)
    G=c*o.K
    def check(optim):
        return min(eigvalsh(sy(G+60*d-(a+b)/(1-o.rhi)))[0] for a,b in zip(optim,atom) for d in R)
    margin=max(check(acc),check([alt]*len(acc)))
    print('all directions c, residual minimum',c,margin)
    assert abs(margin)<1.e-12
    print('PASS')
if __name__=='__main__':test()
