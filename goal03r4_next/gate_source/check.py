"""Second implementation on individual Fourier centers. Compares exact low-order
fields and verifies majorants with all torus projections on 13^3 nodes."""
from engine import *
from probe import *
def verify():
    f,done=prepare()
    rng=np.random.default_rng(148)
    o=Fiber()
    te=np.asarray([[trig(k,u) for u in wave] for k in wave])
    P=np.einsum('giw,giv->wv',grid,grid)/18
    assert np.max(abs(P-np.eye(7)))<4.e-15
    for gain in [.3,1.,1.8,3.]:
        x=design(24)*gain
        y=f(x)
        e=0.;d=1.e10;r=1.
        for X,v in zip(x,y):
            z=np.zeros(o.P.shape,complex)
            z[tuple(wave.T)]=te@X
            a=inverse(z)
            m=a-h*o.G(a)
            t=o.force(a)*np.sqrt(.0005)
            t*=min(1,np.sqrt(.55/32)/norm(t))
            c0,c,_,_=o.moments(a,m,0*a,0*a)
            mu,S=o.Dmean(a,m)
            U=c0/norm(c0)
            x0=.3*dot(a,a)-np.mean(a**4)/24
            l=[0,1,2,3,4,9,10,11]
            # beta is exact as an upper formula on both grids. Its inputs only
            # contain torus polynomials of degree <= 4.
            o.local(a,m)
            w=[x0,norm(t)**2,mu,norm(c0),o.nonlinear(),*o.hermite(a,m,U)]
            e=max(e,np.max(abs(v[l]-w)))
            d=min(d,v[5]-S,v[6]-norm(c0-c))
            for j,r0 in enumerate([(1,2,0),(2,1,0)]):
                H=o.P.copy()
                for k in [(1,0,0),(1,1,0),r0]:
                    H[k]=H[tuple(-np.array(k))]=0
                a0=inverse(H*four(t))
                n,g,u,d0=v[12+4*j:16+4*j]
                e=max(e,abs(n-dot(a0,a0)))
                d=min(d,d0-abs(u-dot(c,a0)))
                # true mean-gradient term is bounded. The variance bound g
                # need not coincide across grids since high moments are upper bounds.
                r=min(r,g/norm(a0))
        print('gain, max low-order absolute discrepancy, min margin, min direction/norm',gain,e,d,r)
        assert e<1.e-11 and d>=0
    done()
if __name__=='__main__':verify()
