"""Design screen for the gate response driven by the current hidden force."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'atom_lift'))
from coarea import *
class Trial(Fiber):
    def cost(self,x,arm='A',info=False):
        w=np.exp(.3*dot(x,x)-np.mean(x**4)/24)
        m=x-h*self.G(x)
        self.local(x,m)
        c0,c,_,_=self.moments(x,m,0*x,0*x)
        mu,m6=self.Dmean(x,m)
        a=norm(c0)
        rem=self.nonlinear()
        U=c0/a
        coeff=self.hermite(x,m,U)
        t=-mu/a
        den=floor_r(mu,a,rem,coeff)
        # Using a simple single supporting halfspace without exact cubic price.
        pc=ndtr(-t)
        phi=np.exp(-t*t/2)/np.sqrt(2*np.pi)
        m1=max(0,mu,pc*mu+a*phi-rem*np.sqrt(max(0,pc*(1-pc)-phi**2)))
        m2=mu*mu+a*a+rem*rem
        rs=m1*m1/m2*(-np.expm1(-m2/max(m1,1.e-90)))
        den=max(den,rs)
        mass=ndtr((mu+m6)/norm(c))
        b2=rem+self.h6/np.sqrt(2)
        delta=self.direction(m,c/norm(c))
        pc=min(1.,mass+np.sqrt(7/12)*delta/norm(c)+.121*b2*b2/norm(c)**2)-den
        f=self.force(x)*np.sqrt(h/2)
        g=f*min(1.,np.sqrt(.55/32)/norm(f))
        H=self.P.copy()
        for v in [(1,0,0),(1,1,0),(1,2,0) if arm=='A' else (2,1,0)]:
            H[v]=H[tuple(-np.array(v))]=0
        d=inverse(four(g)*H)
        q=norm(g)**2
        r=norm(d)**2
        f0=abs(dot(c,d))
        fg=self.direction(m,d)
        G=np.hypot(f0,fg)
        t=2*np.sqrt(q)
        po=t+np.sqrt(12)*t**3/6+np.sqrt(24)*t**5/120
        pe=2*t**2/2+np.sqrt(24)*t**4/24
        extra=2*G*fg*pe+fg**2*(po**2+pe**2)
        ao=G*G*np.cosh(q)+np.exp(q)*extra/2
        ae=G*G*np.sinh(q)+np.exp(q)*extra/2
        do=min(pc*G/np.sqrt(max(pc,1.e-80)),pc*f0+fg*.5)+G*np.sqrt(np.cosh(q)-1)
        de=G*np.sqrt(np.sinh(q))
        ro=do**2/max(den,1.e-80)
        re=de**2/max(den,1.e-80)
        # Costs if c(x)=0. Source includes all degrees, raw hidden excess.
        le=np.cosh(q)-np.cosh(q-r)
        lo=np.sinh(q)-np.sinh(q-r)
        skip=(ao+ro+10*(ae+re)>lo+10*le)
        E,O=(le,lo) if skip else (ae+re,ao+ro)
        return np.array([w,q,r,f0,fg,G,mu,m6,a,rem,self.h6,delta,den,rs,pc,ao,ro,ae,re,E,O])
def inputs(o,n,start=0):
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tangent'))
    from prep import K,fourier,st
    g=np.random.default_rng(np.random.SeedSequence([31291354097296207454061589705011072,start]))
    v=fourier(g.standard_normal((n,123)))/np.sqrt(K+1.6)
    ix=tuple(st.wave.T)
    for x in v:
        t=np.zeros(o.Q.shape,complex)
        t[ix]=x
        yield inverse(t)
def display(L,keys):
    w=L[:,0]/sum(L[:,0])
    print('average RMS max, weighted pilot only')
    for x,k in zip(L.T,keys.split()):print(k,'%.7g %.7g %.7g'%(w@x,np.sqrt(w@(x*x)),x.max()))
    for a,b,e in [(1.25,.000859,.005278),(4/3,.000859,.00213),(1.5,.000859,.000859),(2,.002916,.002916)]:
        x,y=L[:,-2:].T
        u,v=[float((w@k**a)**(1/a)) for k in (x,y)]
        print('L',a,u,v, 'mixed RMS', [4*(np.sqrt(u*1.2)+np.sqrt(r*v)) for r in [.1,.2,.3,.4]])
if __name__=='__main__':
    o=Trial()
    L=np.stack([o.cost(x) for x in inputs(o,512)])
    display(L,'W gamma eta f0 fg G mu m6 a beta h6 delta r rs pc ao ro ae re even odd')
