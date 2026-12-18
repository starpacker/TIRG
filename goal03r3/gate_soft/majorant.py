"""Analytic Gaussian integration and whitened-ball trigger bound.
No physical time draw. All arrays have shape (statistic, center).
"""
from pathlib import Path
from scipy.fft import irfftn,rfftn,fftfreq,rfftfreq
from scipy.special import ndtr,ndtri
import numpy as np
here=Path(__file__).resolve().parent
base=here.parents[1]
K=np.stack(np.meshgrid(fftfreq(13)*13,fftfreq(13)*13,rfftfreq(13)*13,indexing='ij'))*3
Q=1+(K*K).sum(0)
mask=Q<82.5
params=dict(axes=(-3,-2,-1),norm='forward',workers=1)
def inv(z):return irfftn(z,s=(13,13,13),**params)
def freq(x):return rfftn(x,**params)*mask
def stats(Z):
    x=inv(Z)
    x2=x*x
    x3=x*x2
    GK=Q*Z+freq(x3)/6
    G=inv(GK)
    QX=inv(Q*Z)
    r=-.001*G
    m=x+r
    m2=m*m
    Qm=inv(Q*(Z-.001*GK))
    def avg(x):return x.mean(axis=(1,2,3))
    def norm(x):return np.sqrt(avg(x*x))
    d3=x3-(m2+3*.246)*m
    L=avg(-r+(QX*x2-Qm*m2)/2-(12.99+.123)*m+d3/6)
    vals=[abs(avg(G*(1+x2/2))),abs(L),abs(avg(x*(r*r+.246))),
          abs(avg(r*(r*r+3*.246))),norm(m2-x2),norm(d3),norm(Qm*m)]
    return np.array(vals),np.array([norm(x),norm(G),norm(QX)])
def enclosure(X,S,h,k=27,debug=False):
    assert 0<=h<=4 and 0<=k<=47
    xp2,xp4,xp6,xp8,xpi,G0,QG0,q0,w0,w1,f,a=X
    GT,L,xnu2,nu3,D2,D3,MQ=S
    p=.246; c=12.99; z=816.942
    s=np.sqrt
    # Whitened ball, both ends in the 095 good set.
    ui=2.05*h
    x2=np.minimum(4.79,xp2+h)
    x4=np.minimum(4.79,xp4+1.44*h)
    xi=np.minimum(15,xpi+ui)
    x6=np.minimum((xi*x4*x4)**(1/3),xp6+1.62*h)
    x8=np.minimum(s(xi*x4),xp8+1.72*h)
    dG=9.06*h+ui*x4*x4/2
    G=np.minimum(125+x6**3/6,G0+dG)
    q=np.minimum(125,q0+9.06*h)
    w0=np.minimum(13.2,w0+.02*s(11)*(2*a+h)*h)
    w=np.minimum(1.68+x4*x4/2,w1+ui*x2)
    t=s(.0005)*(w0+.146*w+.146**2*x2/2+.146**3/6)
    # r=-.001G and m=X+r.
    r=.001*G; ri=11.1*r
    qr=np.minimum(82*r,.001*(QG0+82*dG))
    dr=.001*dG; dmi=ui+11.1*dr; dm=h+dr
    m2=x2+r; m4=x4+3.34*r; m6=x6+5*r; m8=x8+6.1*r
    mi=xi+ri; qm=q+qr
    dX2=ui*(x2+xp2)
    W2=4*(w1*w1-1.68**2+1.68*xp2*xp2)
    assert np.all(W2+1e-8>=xp2**4)
    W=np.minimum(x4*x4,s(np.maximum(0,W2))+dX2)
    Wnz=s(np.maximum(0,W2-xp2**4))+dX2
    dD2=2*(ui*r+mi*dr)
    D2=D2+dD2
    D3=D3+3*(ui*D2+mi*mi*dr+p*dm)
    L=L+dr+(9.06*h*D2+q*dD2+82*dr*m4*m4+qr*2*dmi*m2)/2
    L=L+(c+p/2)*dm+(ui*D2+m4*m4*dr+p*dm)/2
    GT=GT+dG*(1+W/2)+G*dX2/2
    xnu2=xnu2+ui*r*r+2*xi*r*dr+p*h
    nu3=nu3+3*((3.34*r)**2+p)*dr
    MQ=MQ+(9.06*h+82*dr)*mi+qm*dmi
    # RAW and centered moments of Y=m+xi.
    v2=m2*m2+p
    v4=m4**4+6*p*m2*m2+3*p*p
    v6=m6**6+15*p*m4**4+45*p*p*m2*m2+15*p**3
    v8=m8**8+28*p*m6**6+210*p*p*m4**4+420*p**3*m2*m2+105*p**4
    var2=4*p*m2*m2+2*p*p
    var3=9*p*m4**4+36*p*p*m2*m2+15*p**3
    # Sum of first and higher order polynomial coefficients.
    b=2.28/2.68*(1-.99732**np.arange(k+1,k+17))
    B=np.r_[1,[(b**i).mean() for i in range(1,7)]]
    d=.00228
    D2p=D2+p
    dm2=(x2+m2)*r+p
    dm3=3*m4*m4*r+3*p*m2
    dm4=4*m6**3*r+6*p*m2*m2+3*p*p
    WM=np.minimum(m4*m4+p,W+D2p)
    n32=(x6**3*D2p+D3*WM+s(var2*var3))/12
    n22=(D2p*(W+WM)+var2)/8
    mean1=L+n32
    mean2=(q*r+qr*m2+c)/2+dm4/12+dm2/2+n22
    mean3=2*r/3+5*dm3/18
    vT2=x2*G/2+.5+x2*x2/2+W*W/8
    vT3=2*x2/3+5*x2*x4*x4/18
    det=d*(GT+2*B[1]*vT2+3*B[2]*vT3+4*B[3]*(1/6+5*x2*x2/24)+5*B[4]*x2/12+6*B[5]/72)
    # Gaussian Poincare.
    qPi=s((82*(Wnz+D2))**2+v2*v2+z*(4*m2*m2+2*p))
    sig1=qPi/2+s(MQ**2+p*qm**2+4*c*m2*qm+z*v2+2*c*c)+1+s(v4)/2+5*3.34*s(v8)/12
    sig2=s(qm*qm+z)+s(v6)/3+s(v2)+3.34*s(v6)/2
    sig3=2/3+5*s(v4)/6
    means=[mean1,mean2,mean3,5*dm2/24,r/12]
    sds=[sig1,sig2,sig3,5*s(v2)/12,1/12]
    mu=.0005*(det+sum(B[i]*e for i,e in enumerate(means,1)))
    M=.0005*(det+sum(B[i]*s(e*e+.002*v*v) for i,(e,v) in enumerate(zip(means,sds),1)))
    # Trapezoidal contribution by powers of Y-X.
    p2=r*r+p
    p4=ri*ri*r*r+6*p*r*r+3*p*p
    weights=[2*(B[1]+d),6*d,6*d*B[1],6*d*d,6*d*d*B[1]]
    tm=[nu3,xnu2,p2,x2*r,r]
    td=[3*s(p4),2*x2*s(ri*ri+p),2*s(p2),x2,1]
    tail=d**3*2*(x2+B[1])
    mu=mu+(tail+sum(v*a for v,a in zip(weights,tm)))/24
    M=M+(tail+sum(v*s(a*a+.002*b*b) for v,a,b in zip(weights,tm,td)))/24
    # Acceptor plus a single virtual rejection sign.
    H=(mu+M*(np.exp(t*t/2)+s(np.expm1(t*t))))/2
    W=M+2.74*ndtr(ndtri(np.minimum(1,H/(1-np.exp(-2.74))))+t)
    assert np.all(np.isfinite(W)) and np.all((0<mu)&(mu<=M+1e-12))
    if debug:return np.array([L,GT,MQ,mu,M,t,H,W])
    return W

