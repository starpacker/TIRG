"""Finite-dimensional joint convex envelope screen in G/(1e-6) units."""
from forecast import *
from scipy.optimize import minimize
from scipy.special import roots_laguerre
def evaluate(m,c,W,G):
    # x = argmax(g x - dot(c,x**k)).
    u,v=0.,1.
    n=len(c)
    j=np.arange(1,n+1)
    def slope(x):
        return np.polyval((c*j)[::-1],x)
    while slope(v)<G[-1]:v*=2
    a=np.zeros_like(W);b=a+v
    for i in range(57):
        y=(a+b)/2
        pos=slope(y)<G
        a=np.where(pos,y,a)
        b=np.where(pos,b,y)
    x=a
    r=m-W@(x[:,None]**j)
    return c@r+W@(G*x),r
def joint(top,weight,cap,mean=1.3315):
    g,w=roots_laguerre(28)
    g=mean*g
    G=np.r_[g,cap];W=np.r_[w,weight]
    p0=np.r_[np.ones(top-1),.1]
    def one(m):
        m=m[:top]
        scale=1/m
        def f(b):
            val,grad=evaluate(m,b*scale,W,G)
            return val,grad*scale
        res=minimize(f,p0,jac=True,bounds=[(0,1000)]*(top-1)+[(1e-8,1e4)],
                 method='L-BFGS-B',options=dict(maxiter=100,ftol=1e-10))
        return np.r_[res.fun,res.x*scale]
    return one
def run():
    val=costs()
    m=np.array([[x[-1] for x in row] for row in val])
    for title,cap,rate in [('bare',9800.,7.482e-9/.0098**1.5),('gibbs',11500.,3.14e-9/.0115**1.5),('tilt',17187.5,5.25e-10/.0171875**1.5)]:
        for k in (3,4):
            full=np.stack([joint(k,rate,cap)(x) for x in m])
            print(title,k,'joint per-time, mean coeff only',full[:,0].mean(),joint(k,rate,cap)(m.mean(0))[0])
            for i in (0,3,7,11,15):print(i,full[i])
if __name__=='__main__':run()
