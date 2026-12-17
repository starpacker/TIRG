"""Non-certificate deterministic pricing of common-chart surrogates."""
from math import *
import numpy as np
def dynamics(X=.015,Y=.003,g=.72,r=.035):
    m=.000440
    s=.000170
    tiny=.00115;h=1.061
    c=1/3
    d=1-.4*r
    z=np.linspace(.01,1,10001)
    excess=.5*(np.maximum(0,z-g+r)**2+np.maximum(0,z-g-r)**2)
    delta=max(excess)
    alpha=max(excess*(1-.4*z*z)**2/z**4)
    A=np.array([X,Y,1]); x,y,J=np.eye(3)
    heat=np.zeros(3);C=0;B=0;b=0;H=0;H1=0
    for j in range(16):
        w=m*m+s*s
        tol=sqrt(y@A-(x@A)**2)
        L=(x@A)/tol
        mix=(m-s*L)*x+s*y/(2*tol)+s*(1+L*L)/2*tol*J
        cost=mix+d*d*w*J
        heat+=d*d*cost+.4*r*r*m*J
        y+=12*d*d*cost
        x+=2*d*d*m*J
        a=2.28/2.68*(1-.99732**(27+j))
        C+=2*sqrt(sqrt(w)*4.26/16000)*a**2
        B+=3.37/16000*a**4
        b+=.53*(sqrt(2*sqrt(w))+tiny)**4+2*3.37/16000*a**4
        H+=1.04*h*(2*m+25*tiny**2)
        H1+=1.04*h*2*s
    v=sqrt(y@A)
    q=alpha*(H*y+H1*sqrt(delta/alpha)*(y/v+J*v)/2)
    cost=sqrt(q@A)
    d0=(1-g-r)*sqrt(b)
    slope=(cost+d0)*(q/cost+d0*J)/(4*(3*g-1)-3)
    pr=sqrt(x@A)
    cross=C*(x/pr+J*pr)/2
    trigger=16*(g*.000017922201+332.819e-9)
    return heat+B*J+slope+cross+trigger*J
def direction(L):
    t=np.linspace(.001,12,25000)
    q=np.exp(-t)
    phi=lambda x:np.maximum(x,0)-1+np.exp(-np.maximum(x,0))
    d=1/np.expm1(L)
    a=d*np.cosh(t/2)
    v=np.sqrt(1+2*d+a*a)-a
    den=1+q-2*np.sqrt(q)*v
    def cost(w):
        r=np.max((t*(1-q)-w*phi(t-1.559972)-(1-w)*phi(t-3.041501))/den)
        return (r/(1-exp(-L)),w*.00037660+(1-w)*.00001324,w,r)
    return min((cost(x/100) for x in range(30,85)),key=lambda u:u[0]*.001+u[1])
def C(x,L):
    x=np.asarray(x)
    z=x+(1-np.exp(-L))*(-x)
    # d=max(exp(L) - (exp(2L)-1)*x,x)
    val=np.where(z<np.exp(-L),0.,0.)
    d=np.maximum(np.exp(L)-np.expm1(2*L)*x,x)
    val=-np.log(d+np.expm1(2*L)*x)+2*L+(d-x)*np.exp(-L)+x-1
    return val
if __name__=='__main__':
    for L in [.9,1,1.07,1.15,1.29,1.37]:
        t=np.linspace(0,.8,10001)
        p=C(t,L)
        print('L,C,fee,w,ratio',L,*direction(L),'tau',np.max(p/(1-t)**2))
    for g in [.692,.705,.72,.74,.76,.8]:
        for Y in [.0015,.003,.01,.03]:
            b,z,k=dynamics(Y=Y,g=g)
            print('g Y b z k f1',*[round(x,7) for x in (g,Y,b,z,k,b/.6+z/.36)])
