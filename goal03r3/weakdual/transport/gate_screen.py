"""Analytic feasibility screen. No camera data or random input."""
import numpy as np
def grid(sigma=.38,d=1.375,t=6.1,mode=0,v=9,C=3.4,center=10):
    y,q=np.mgrid[.04:3.3:240j,.01:1:110j]
    r=y*q
    h=d*d
    k=45**.25
    l=4.76**.25
    j=np.sqrt(3.76)
    beta=.999935
    var=.002*(122*1.0001**2+1.1**2)
    w=np.exp(.3*r*r-y**4/24)
    u=y*y*np.sqrt(1-q**4)
    X=r*r+j*u
    z=np.minimum(np.minimum(45*r**4,(y+l*d)**4),y**4+(2*r*r+6*j*u)*h+.76*h*h+4*(u+j*h)*d*np.sqrt(X))
    V=z+np.minimum(12*r*r*h,3*r**4)+4.76*h*h
    H=k*y**3/6
    A=np.sqrt((k*z**.75/6+np.minimum(h*r,2*r**3/(3*np.sqrt(3))))**2+(r*r*d)**2)
    e=(H+A+15)**2/4000
    L=np.minimum(26.5,3.88+np.maximum(0,V-y**4)/24)
    initial=12*(L-1)+.125+.13*np.maximum(L,7.4)**2
    m=y*(.999+k*.082**2/2)+k*.001*(7.5+H)
    Y=(m**4+6*var*m*m+3*var**2)**.25+t*np.sqrt(.002)*1.1*k
    D=sigma+(A**2+(k*Y**3/6)**2)/4000
    if mode>=1:D=sigma+(.5*A**2+.6*(k*Y**3/6)**2)/4000
    if mode>=2:D=sigma+(.25*A**2+.3*(k*Y**3/6)**2)/4000
    if mode>=3:D=sigma+np.zeros_like(y)
    p=beta*np.exp(-D)
    g=np.maximum(D+.002,-D*p+(1-p)*np.log((1-p)/(1-beta)))
    m=np.minimum(center,g)
    T=8*1.72+w*(initial+16*(v*(e+1.114*g)+C*(e**2+1.114*((2*e+2*m)*g-m*m))))
    imax=np.unravel_index(np.argmax(T),T.shape)
    print(sigma,mode,v,C,center,*[round(float(z[imax]),4) for z in (y,q,A,Y,D,w,e,g,initial,T)])
if __name__=='__main__':
    print('DESIGN ONLY. sigma, sixth-mode, v, C, conditional ceiling, y, r/y, A, Y, D, W, e, g, initial, nominal')
    for m in (.3,.5,.7,.9,1.,1.2):grid(center=m,C=6.8)
    for v in (9,6):
        for sig in (.38,.3,.24,.18):
            for mode in range(4):grid(sigma=sig,mode=mode,v=v)
