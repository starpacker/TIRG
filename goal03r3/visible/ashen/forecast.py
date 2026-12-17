"""Scratch estimates. No formal nodes."""
import numpy as np
from math import exp,sqrt
def price(n=48,k=29,X=.013,Y=.00055,r=.03,g=.72):
    c=1/3
    h=1.061
    z=np.linspace(.01,1,10001)
    zz=np.maximum(0,z-g+r)**2+np.maximum(0,z-g-r)**2
    alpha=max(.5*zz*(1-.4*z*z)**2/z**4)
    delta=max(.5*zz)
    print('alpha,delta',alpha,delta)
    d=1-.4*r
    A=np.array([X,Y,1])
    x=np.array([1.,0,0]);y=np.array([0.,1,0]);J=np.array([0.,0.,1])
    heat=np.zeros(3);C=0;B=0;b=0;H=0;H1=0
    for j in range(64-n):
        m=.000435-.79e-6*k
        s=.000145
        w=m*m+s*s
        tol=sqrt(y@A-(x@A)**2)
        L=(x@A)/tol
        mix=(m-s*L)*x+s*y/(2*tol)+s*(1+L*L)/2*tol*J
        cost=mix+d*d*w*J
        heat+=d*d*cost+.4*r*r*m*J
        y+=12*d*d*cost
        x+=2*d*d*m*J
        C+=2*sqrt(sqrt(w)*4.26/16000)*(.00228*(j+k))**2
        B+=3.37/16000*(.00228*(j+k))**4
        b+=.53*(sqrt(2*sqrt(w))+.00115)**4+2*3.37/16000*(.00228*(j+k))**4
        H+=1.04*h*(2*m+25*.00115**2)
        H1+=1.04*h*2*s
    v=sqrt(y@A)
    w=alpha*(H*y+H1*sqrt(delta/alpha)*(y/v+J*v)/2)
    cost=sqrt(w@A)
    d0=(1-g-r)*sqrt(b)
    slope=(cost+d0)*(w/cost+d0*J)/(4*(3*g-1)-3)
    pr=sqrt(x@A)
    cross=C*(x/pr+J*pr)/2
    trigger=(64-n)*64/(64-k)*(.72*.000015206+322e-9)
    F=heat+B*J+slope+cross+trigger*J
    print('n,k,X,Y',n,k,x@A,y@A)
    print('heat,B,slope,cross,trigger',*[round(v*1e6,3) for v in (heat@A,B,slope@A,cross@A,trigger)])
    print('C, beta,zeta,total',F[2],F[0],F[1],F@A)
if __name__=='__main__':
    for k in [16,22,26,30,34,38]:
        X=.004+((48-k)/48)**2*.028
        price(k=k,X=X,Y=X*X*4)
