"""Exact-polynomial verification on deterministic test fields. Displayed prices use float arithmetic."""
from coarea import *
def cases(o):
    k=o.wave
    q=o.Q
    z=np.ones(q.shape)
    v=np.zeros_like(q,dtype=complex)
    ids=np.argwhere(o.P>0)
    # deterministic phases, not Gaussian nodes
    t=k[0]*.51+k[1]*1.20+k[2]*.97+.131*k[0]**3+.875*k[0]*k[1]*k[2]+.671*k[1]**3+.343*k[2]**3
    phase=np.exp(1j*t)
    a=inverse(o.P*phase/np.sqrt(np.maximum(1,q)))
    t2=np.sin(18*t)*3.1+3*k[1]*k[2]**2-.681*k[0]*k[1]**2
    d=inverse(o.P*np.exp(1j*t2)/np.sqrt(np.maximum(1,q)))
    hold=lambda f: inverse((o.P-o.vis)*four(f))
    return [
        ('origin',0*z,.10*z),('constant',z,.10*z),('constant2',2*z,.10*z),
        ('low',.1*d,.10*z),('half',.5*d,.10*z),('mid',.8*d,.10*z),
        ('typ',d,.10*z),('typ2',a,.10*z),('high',1.1*d,.10*z),
        ('hidden',d,.10*z+.02*hold(a)),('current',d,.06*hold(o.force(d))),
    ]
def checks():
    o=Fiber()
    x=cases(o)[6][1];b=cases(o)[-2][2]
    m=x-h*o.G(x);w=b-h*o.deriv(x,b)+h*o.force(x)
    c0,c,z,a=o.moments(x,m,b,w)
    q=cases(o)[7][1]
    # Directional polynomial identities in the two independent centre variables.
    t=.005
    mu=lambda x,m:sum(o.Dmean(x,m))
    def deriv(f):
        y=np.polynomial.polynomial.polyfit(np.arange(-3,4),[f(t*i) for i in range(-3,4)],6)
        return y[1]/t
    u=deriv(lambda y:mu(x+b*y,m+w*y))
    v=deriv(lambda y:mu(x,m+q*y*s))
    r=deriv(lambda y:dot(o.moments(x+b*y,m+w*y,b,w)[1],q))
    assert max(abs(z-u),abs(dot(c,q)-v),abs(dot(a,q)-r))<2e-10
    print('directional derivatives',z,u,dot(c,q),v,dot(a,q),r)
    # Two physical grid sizes and full field-sign reversal.
    for sign in (-1,1):
        j=Fiber(17)
        y=sign*cases(j)[6][1]
        B=cases(j)[-2][2]
        M=y-h*j.G(y)
        W=B-h*j.deriv(y,B)+h*j.force(y)
        X=budget(j,y,M,B,W,j.force(y)*h/s)
        Y=budget(o,x,m,b,w,o.force(x)*h/s)
        # Even moments of norms and first scalar derivative parity.
        for key in ('mu','r','mean','linear'):
            assert abs(X[key]-(sign if key=='mean' else 1)*Y[key])<5e-11,(key,X[key],Y[key])
        # The upper moments of sixth and eighth spatial powers are discrete majorants.
        same=budget(o,sign*x,sign*m,b,w,o.force(x)*h/s)
        for key in Y:
            assert abs(same[key]-(sign if key=='mean' else 1)*Y[key])<5e-11,(key,same[key],Y[key])
    print('grids 13,17 and field signs PASS')
def run():
    o=Fiber()
    for name,x,b in cases(o):
        m=x-h*o.G(x)
        theta=o.force(x)*h/s
        w=b-h*o.deriv(x,b)+s*theta
        values=budget(o,x,m,b,w,theta)
        if name=='origin':print('field, energy, r column and fees',*values)
        print(name,'%.5g'%dot(x,o.lin(x)),*['%.7g'%v for v in values.values()])
if __name__=='__main__':
    checks()
    run()
