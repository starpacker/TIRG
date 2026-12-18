"""Heuristic exploration on 051/dev only. Arithmetic of prefix norms
was provisional. Not used as an upper bound or in any formal pricing.
The validated method is majorant.py and the relevant pilot is probe.py.
"""
from pilot import *
import time
def stats(Z):
    inv=g['inv']
    q=g['q']
    x=inv(Z)
    X2=x*x; x3=X2*x
    QX=inv(q*Z)
    Gk=q*Z+g['freq'](x3)/6
    G=inv(Gk)
    QG=inv(q*Gk)
    r=-.001*G; m=x+r
    Qm=QX-.001*QG
    p=.246; c=12.99; z=816.942
    def avg(*args):
        return [v.mean((1,2,3)) for v in args]
    x0,x2,x3bar,x4,x6,x8,xG,GT1=avg(x,X2,x3,X2*X2,x3*x3,X2**4,x*G,G*(1+X2/2))
    m2=m*m
    m0,mm2,m3,m4,m6,m8,MGT1=avg(m,m2,m2*m,m2*m2,m2**3,m2**4,Qm*(1+m2/2))
    x32,uxy,dm2sq,dm3sq=avg((G-QX)*X2*6,(G-QX)*(X2-m2-p)*6,(X2-m2)**2,(x3-m*(m2+3*p))**2)
    xQ,mQ,mQ2,mmQ2=avg(x*QX,m*Qm,Qm*Qm,m2*Qm*Qm)
    nu3,xnu2,r2,r4,x2r2=avg(r*r*r+3*p*r,x*(r*r+p),r*r,r**4,X2*r*r)
    return np.array([x0,x2,x3bar,x4,x6,x8,xG,GT1,m0,mm2,m3,m4,m6,m8,MGT1,x32,uxy,dm2sq,dm3sq,xQ,mQ,mQ2,mmQ2,nu3,xnu2,r2,r4,x2r2])
def elements(X,S):
    x0,x2,x3,x4,x6,x8,xG,GT1,m0,mm2,m3,m4,m6,m8,MGT1,x32,uxy,dm2sq,dm3sq,xQ,mQ,mQ2,mmQ2,nu3,xnu2,r2,r4,x2r2=S
    w1=X[9]
    xx2=4*(w1*w1-1.68**2+1.68*x2)
    val=np.abs(np.array([GT1,xG/2+.5+x2/2+xx2/8,2*x0/3+5*x3/18,1/6+5*x2/24,x0/12,x0**0/72]))
    p=.246; c=12.99; z=816.942
    s=np.sqrt
    v2=mm2+p
    v4=m4+6*p*mm2+3*p*p
    v6=m6+15*p*m4+45*p*p*mm2+15*p**3
    v8=m8+28*p*m6+210*p*p*m4+420*p**3*mm2+105*p**4
    var2=4*p*mm2+2*p*p
    var3=9*p*m4+36*p*p*mm2+15*p**3
    dm2=s(dm2sq)+p
    boundm2=np.minimum(s(m4)+p,s(xx2)+dm2)
    non32=s(dm3sq)*boundm2+s(var2*var3)
    non22=dm2*(boundm2+s(xx2))+var2
    mean1=GT1-MGT1-(c+p/2)*m0-(m3+3*p*m0)/6+(-x32+uxy)/12
    mean2=(xG-mQ-c)/2-v4/12+(x2-v2)/2
    mean3=2*(x0-m0)/3+5*(x3-m3-3*p*m0)/18
    E=[abs(mean1)+non32/12,abs(mean2)+non22/8,abs(mean3),5*abs(x2-v2)/24,abs(x0-m0)/12,0*x0]
    qPi=s((82*(s(np.maximum(0,xx2-x2*x2))+s(dm2sq)))**2+mm2**2+z*(4*mm2+2*p))
    sig1=qPi/2+s(mmQ2+p*mQ2+4*c*mQ+z*v2+2*c*c)+1+s(v4)/2+5*3.34*s(v8)/12
    sig2=s(mQ2+z)+s(v6)/3+s(v2)+3.34*s(v6)/2
    der=[sig1,sig2,2/3+5*s(v4)/6,5*s(v2)/12,np.full(len(x0),1/12),0*x0]
    return val,E,der,abs(nu3),abs(xnu2)
def pilot():
    X=np.load(base/'research051/dev.npy')
    q0=np.loadtxt(base/'research051/quick.csv',delimiter=',')[:,-1]+1e-8
    states=g['vals'](X).T
    t0=time.time()
    S=np.hstack([stats(Z) for Z in np.split(X,4)])
    print('time per 512',time.time()-t0)
    sig=elements(states,S)
    q=np.exp(.1375*np.minimum(0,states[0]**2-11.25))
    bound=delta(states,signed=sig)
    describe(np.vstack((bound,q*bound[-1]/(8*q0))),'signed')
    print('T1 term, dev ranges')
    for j in [0,1,2]:
        describe(np.array(sig[j]),'val mean derivative'.split()[j])
    print('q, t, mu, M, H, T')
    inds=np.argsort(q*bound[-1]/(8*q0))[-5:]
    print(np.vstack((q,q0,bound))[:,inds].T)
if __name__=='__main__':pilot()
