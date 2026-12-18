"""Diagnostic constants for the affine zero-coordinate lift on cells (r, |t|)."""
import numpy as np
def screen(r,t):
    T=r+t*t
    q=1+r/2
    l=.16801+.03133*r
    a=.008755
    b=(l*l/2)/q
    y=l*t+a*t**3
    c=t*r/3
    j=abs(t*t-2*r)*t/6
    f=r**.5/6
    w=np.exp(.15*T-T**2/48)
    return w*np.stack([.016+.0063+.00436*r+b+2*.5*l*a*t**4+.5*a*a*t**6+y**4/24+
                     ((j*c+3*f*(j+c)+9*f*f)/q+t**4/6)*b,
              .016*l*t+a*t**3+y**3/6+(j+3*f)*l/q,
              .5+y**2/4,y/6,0*y+1/24])
if __name__=='__main__':
    c=screen(np.arange(0,28,.03)[:,None],np.arange(0,6,.01)[None,:]).reshape(5,-1)
    for u in [0,.4,.6,.8,1,1.1,1.25,1.5]:
        f=u**np.arange(5)
        print(u,'max, separate',max(f@c)**2,(f@c.max(1))**2)
    print('coeff',c.max(1))
