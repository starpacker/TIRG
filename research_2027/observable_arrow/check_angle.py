"""30-degree harmonic filter with a full raw-pair variance calculation."""
import numpy as np
from pair import bounded_rate, recover, features, statistics
from check_pair import harmonic

def test_filter():
    # Average over a common rotation for arbitrary vectors, not a Gaussian assumption.
    alpha=np.arange(24)*2*np.pi/24
    for x,y in ((.3,.1),(2.,-1.7),(-2.,10.),(1.,.6)):
        for drift in (.3,1.,3.):
            Y=x*np.cos(alpha)
            for k in (1,3):
                for l in (1,3):
                    a=1 if k==1 else 4/3
                    b=1 if l==1 else 4/3
                    def moment(phi):
                        Z=y*np.cos(alpha+drift-phi)
                        return np.mean((a*Y**k)*(b*Z**l))
                    v=(moment(np.pi/6)+moment(-np.pi/6))/np.sqrt(3)
                    np.testing.assert_allclose(v,.5*x**k*y**l*np.cos(drift),atol=1.e-10)
    u=np.linspace(-1.,1.,4001)
    # Certificate: 3/4 - (cos(phi)-cos(3phi)/6)^2 factors exactly.
    p=1.5*u-2*u**3/3
    np.testing.assert_allclose(.75-p*p,(3-u*u)*(4*u*u-3)**2/36,atol=1.e-14)
    # Excite a third harmonic at a wrong angle.
    assert abs((np.cos(alpha)**6).mean()*16/9-.5)>.05
    # A singular static sample triggers a marked fallback, never a detection.
    sample=[[t,0,0,np.sqrt(.75),0.,0.] for t in [0.,.5]]
    res=bounded_rate(sample,1,1.,.4,angle30=True,gram_lower=.01,clock_lower=.01,
                     diffusion_lower=.1,cap=8.)
    assert res==dict(rate=0.,fallback=True)
    print("PASS: arbitrary projected cubics, angle extremal identity, marked fallback")

def asymptotic_noise(h,angle30):
    """Influence function for the plug-in EPR (separate static and dynamic means)."""
    raw,weights=harmonic(3,1.1,.3,.7,.9,h,.4,angle30=angle30,raw_only=True)
    t,i,j,c,y,z=raw.T
    x=t/h
    G,rows=statistics(raw,1,h,.4,weights,angle30=angle30)
    A=features(y,i,1,.4)
    B=features(z,j,1,.4)
    k=len(G)
    L,R=np.triu_indices(k)
    factors=np.full_like(t,1/np.sqrt(3)) if angle30 else c
    # Per-record symmetric matrix and its first three time powers.
    M=(A[:,L]*B[:,R]+A[:,R]*B[:,L])*(.25*factors[:,None])
    a,b=t==0,t>0
    D=np.column_stack([M[b]*x[b,None]**p for p in range(4)])
    s=weights[a]@M[a]
    d=weights[b]@D
    def unpack(z):
        V=np.zeros((3,3))
        V[L,R]=V[R,L]=z
        return V
    def value(s,d):
        X,Y,Z,U=map(unpack,d.reshape(4,6))
        rr=[(X-2*Y+Z,-2*X+2*Y,2*X,1.,-2.),
            (Y-2*Z+U,X-4*Y+3*Z,-4*X+6*Y,0.,1.)]
        return recover(unpack(s),rr,1,h)['entropy_density_raw']
    assert abs(value(s,d)-3.934285714285714)<1.e-8
    def diff(u,f,r):
        return np.array([(f(u+r*e)-f(u-r*e))/(2*r) for e in np.eye(len(u))])
    def grad_eval(r):
        vs=diff(s,lambda y:value(y,d),r)
        vd=diff(d,lambda y:value(s,y),r)
        sd0=np.sqrt(weights[a]@(((M[a]-s)@vs)**2))
        sd1=np.sqrt(weights[b]@(((D-d)@vd)**2))
        return np.array([sd0,sd1,np.hypot(sd0,sd1)*np.sqrt(2)])
    estimates=grad_eval(2.e-6)
    np.testing.assert_allclose(estimates,grad_eval(1.e-6),rtol=1.e-5)
    return estimates

if __name__=='__main__':
    test_filter()
    for sign in (-1,1):
        harmonic(3,1.1,.3,.7,.9*sign,.45,.4,angle30=True)
    print("window    scheme   sd_static  sd_dynamic   sd_total   n_for_10pct_sd")
    for h in (.15,.45,.9,1.8,3.6):
        for fixed in (False,True):
            s,d,w=asymptotic_noise(h,fixed)
            print("%6.2f %10s %11.3f %11.3f %11.3f %12.0f"%
                  (h,'30deg' if fixed else 'uniform',s,d,w,(w/.3934285714285714)**2))
