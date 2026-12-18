from cone_pilot import *
from scipy.special import betainc, betaincinv
from math import pi
def caps(z,r):
    a=np.arccos(np.sqrt(betaincinv(61.,.5,2*ndtr(-z))))
    t=np.maximum(0,pi/2-a-r)
    return .5*betainc(61.,.5,np.sin(t)**2)
def p(r,H,C,mu=1.38,z=4.9):
    d=np.arange(.2,.901,.01)
    TX=(H+np.zeros_like(r))
    t=np.r_[np.arange(1.,TX[0],.01),TX]
    raw=caps(z,r)
    pct=np.r_[ndtr(-np.linspace(0,z,len(t)-len(r)+1)[:-1]),raw]
    pct=np.r_[1,pct]
    t=np.r_[t,3.28]
    l=gammaincc(61.5,np.sqrt(d[:,None]/6.4e-6)/2/t)
    return np.minimum(1.,C*(l@(-np.diff(np.r_[pct,0]))))
def run():
    r=np.arange(0.,.63,.002)
    c=np.cos(r);s=np.sin(r)
    vals=[]
    for tight in (False,True):
        a=.977;h=.92;M=3.09
        for mu in (1.3,1.7,3.09):
            amax=.977
            top=1.15
            H=np.sqrt(amax**2+(h*c**2+M*s**2)**2+4*s*c**3*top+4*(s*c*mu)**2+4*M*c*s**3*mu)
            if tight:
                H=np.sqrt(amax**2+(M*np.sin(np.minimum(pi/2,np.arcsin(h/M)+2*r)))**2)
            vals.append(p(r,H,3.466,z=4.6))
            if tight:break
    print('D ideal local actual loose global')
    for j in range(0,71,5):
        print(round(.2+j*.01,3),*['%.3g'%a[j] for a in vals])
if __name__=='__main__':run()
