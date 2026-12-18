"""Deterministic support budget. No sample data."""
import numpy as np
from scipy.stats import chi2
def test(D=.39,hcap=1.38,t=6.05,M=1.7,kh=4.76):
    k=45**.25
    beta=.999935
    r,y=np.meshgrid(np.linspace(.0,1.,161),np.linspace(1.,3.3,161))
    x=r*y
    h=hcap
    d=h*h
    a=x
    z=np.minimum(k*a,y+kh**.25*h)
    q=(kh-1)**.5
    u=np.sqrt(np.maximum(y**4-x**4,0))
    b=x*x*d+u*q*d
    z4=np.minimum(z**4,y**4-4*x*x*d+6*b+3*d*d+4*(u+q*d)*np.sqrt(b))
    C=k*y**3/6
    V=z4+12*a*a*d+6*d*d
    Cb=np.sqrt((k*z4**.75/6+d*a)**2+(x*x*h)**2)
    e=(C+Cb+15)**2/4000
    w=np.exp(.3*x*x-y**4/24)
    m=y*(.999+k*.082**2/2)+.001*k*(7.5+C)
    var=.002*(122*1.0001**2+1.1**2)
    Y=(m**4+6*var*m*m+3*var**2)**.25+t*np.sqrt(.002)*1.1*k
    Cy=k*Y**3/6
    dc=D+(Cb**2+Cy**2)/4000
    p=beta*np.exp(-dc)
    d=np.maximum(np.log(10),-dc*p+(1-p)*np.log((1-p)/.000065))
    L=np.minimum(26.5,np.log(48)+np.maximum(V-y**4,0)/24)
    init=12*(L-1)+.125+.13*np.maximum(L**2,7.4**2)
    full=13.76+w*(init+16*(9*(e+1.114*d)+M*(e*e+1.114*(2*e+d)*d)))
    i,j=np.unravel_index(np.argmax(full),full.shape)
    return full[i,j]
if __name__=='__main__':
    for D,h,t in ((.35,1.3,5.3),(.38,1.35,5.7),(.4,1.38,6.1),(.45,1.42,6.5),(.5,1.45,6.8)):
        print(D,h,t, *[round(test(D,h,t,M)) for M in (1.7,2.55,3.4,4.25,5.1,6.8,8.5)])
        s=chi2.sf(46.6*h*h,24)
        heat=np.exp(6*.515**2)*(.06754/D)**(144/13)
        print('probabilities',s,heat,np.exp(-t*t/2))
