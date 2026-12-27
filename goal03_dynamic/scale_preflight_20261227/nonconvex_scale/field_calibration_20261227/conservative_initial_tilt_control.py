"""Analytic conservative tilted-initial control; artificial audit only.
No read of unaveraged or running physical witness data.
"""
from paired_detector_weak_score import *
def tilted_signed(eta,Vm,Vp,Wm,Wp,zm,zp,c,nu):
    # Multiplication by the initial equilibrium density tilt; its normalizing
    # second order S0 term cancels in forward-minus-reverse.
    s1,s2=signed(eta,Vm,Vp,Wm,Wp,nu)
    a=c*(zm-zp);b=.5*c*c*(zm*zm-zp*zp)
    return s1+a,s2+c*(zm*lscore(eta,Vm,nu)-zp*lscore(eta,Vp,nu))+b
def tilted_moments(Vm,Vp,Wm,Wp,zm,zp,c,nu):
    dm=Vm-Vp;sm=Vm+Vp;dq=qnorm(dm,nu);sq=qnorm(sm,nu);cr=qinner(dm,sm,nu)
    a=c*(zm-zp);b=.5*c*c*(zm*zm-zp*zp)
    w=Wm-Wp+c*(zm*Vm-zp*Vp)
    return dq+a*a,qnorm(w,nu)+.25*(dq*sq+cr*cr)+b*b
def audit():
    rng=np.random.default_rng(202612270952);n=200000
    # scalar Gaussian stationary OU toy, finite passive initialization history.
    r=1.3;T=.2;d=.8;v=np.array([(1-np.exp(-r*T))/r,(1-np.exp(-r*(T+d)))/r])
    z=rng.normal(size=n)/np.sqrt(r)
    x=np.exp(-r*T)*z+np.sqrt((1-np.exp(-2*r*T))/r)*rng.normal(size=n)
    y=np.exp(-r*d)*x+np.sqrt((1-np.exp(-2*r*d))/r)*rng.normal(size=n)
    X=np.stack([x,y],axis=1);a=np.tanh(X);f0=a[:,0]**2-a[:,1]**2
    g=2*a*(1-a*a);h=(1-a*a)*(1-3*a*a)
    f1=g[:,0]*v[0]-g[:,1]*v[1];f2=h[:,0]*v[0]**2-h[:,1]*v[1]**2
    C2=f2+z*f1+.5*(z*z-1/r)*f0
    q=lambda f:[float(f.mean()),float(f.std(ddof=1)/np.sqrt(n))]
    bare=q(f2);tilted=q(C2);assert abs(tilted[0]/tilted[1])<5 and abs(bare[0]/bare[1])>5
    # Independent arbitrary Gaussian detector arrays (not OU paths).
    nu=np.array([.001,.0007,.0004]);v=rng.normal(size=(5,3))+1j*rng.normal(size=(5,3));u=v+.15*(rng.normal(size=v.shape)+1j*rng.normal(size=v.shape));w=.2*v;z2=.1*u
    eta=(rng.normal(size=(n,5,3))+1j*rng.normal(size=(n,5,3)))*np.sqrt(nu/2)
    s=tilted_signed(eta,v,u,w,z2,.6,-.2,-2.,nu);truth=np.array(tilted_moments(v,u,w,z2,.6,-.2,-2.,nu));s=np.stack(s,axis=-1)**2
    se=s.std(0,ddof=1)/np.sqrt(n);err=(s.mean(0)-truth)/se;assert np.max(abs(err))<5
    out=dict(scope='synthetic scalar reversible Gaussian OU and detector arrays; no actual physical data',seed=202612270952,n=n,OU_bare_second_mean_SE=bare,OU_tilted_second_mean_SE=tilted,variance_ratio_tilted_over_bare=float(C2.var()/f2.var()),synthetic_detector_moments=truth.tolist(),synthetic_detector_z=err.tolist())
    Path('conservative_initial_tilt_control_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':audit()
