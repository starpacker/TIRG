"""Grid diagnostics for the limited hidden perturbation. No endpoint certification."""
import numpy as np
def costs(T,threshold=0.75,theta=.34):
    gamma=.37 if T<=.025**2 else .4 if T<=.028**2 else .45 if T<=.031**2 else .5 if T<=.036**2 else .55
    u=np.linspace(0,1,50001)
    z=np.maximum(0,u*u+u-gamma)
    alpha=1-u*u
    hp=np.maximum(0,np.maximum(alpha-gamma,1+u-2*gamma))
    hm=np.maximum(0,alpha-gamma)
    dp=8*(2*gamma-np.maximum(0,1+u-2*gamma)/2)
    dm=8*(2*gamma-np.maximum(0,1+u-2*u*u-2*gamma)/2)
    c=np.sqrt(np.minimum(16/9*(1-u*u/3)**3,8*u*u*(1+u*u)+(8+16*u*u/3)*T))
    att=np.minimum(1,alpha**2/(1-8*T))
    B=2e-8
    M=np.sqrt(2*B);k=np.sqrt(2*T)
    q=np.sqrt((1.55*T)**2+2.025*B)
    core=(c*T+hp*q)**2/dp+(c*T+hm*q)**2/dm
    outside=(2*T*z*z+4*z*att*T*T+2*z*hp*k*M)/dp
    d=u*u/(1-.4*u*u)
    J=.00035*d+.0018*d*d+max(0,T-.00035)**2/.0072
    us=J+.72*T*T-T*u*u-core-outside
    delta=4.5*k+2*T
    P=np.sqrt(2*T*threshold*.30)
    rr=.5*(np.sqrt(np.sqrt(3))*k+2*T)**2+M
    r=rr+2*(1+u)*(c*T+hp*q)/dp+2*(1-u)*(c*T+hm*q)/dm
    H=.5*np.cosh(delta)**2/(1-6.5*k*theta*u*np.exp(2*delta))
    C=H+(1+u)**2/dp+(1-u)**2/dm
    h=theta*u*P*np.maximum(0,u*P*(1-theta*C)-r)
    i=np.argmin(us+h);j=np.argmin(us)
    print(np.round(np.array([T*1e6,u[i],u[j],1e6*(us+h)[i],us[j]*1e6,1e6*h[i]]),6))
if __name__=='__main__':
    for t in [420,450,475,500,525,550,575,600,625,626,650,675,700,750,784,785,800,850,900,950,961,962,1000,1100,1200,1296,1300,1350,1400]:
        costs(t/1e6)
