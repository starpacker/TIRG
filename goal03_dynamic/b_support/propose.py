"""Numerical suggestions only. fee.py replays the certificates over rationals."""
from fee import *
import numpy as np
from scipy.optimize import least_squares
rows=list(terms())
ex=np.array([[p.get(i,0)/24 for i in range(9)] for _,c,p in rows])
scale=np.array([float(c) for _,c,p in rows])
ref=np.r_[np.array([.4,.4,.33])**(8/3),np.array([.5,.39,.26])**8,[.32,.28,.21]]
B=np.array([.530361,.403147,.264882])**8
S,T,U=np.array(shell,float),float(tau),float(V)
prices=np.array(D+X,dtype=float)
def point(a):
    def evalpt(x,solution=False):
        t=ref*np.exp(x[:9])
        v=scale*np.exp(ex@np.log(t))
        y=(v@ex)/t
        c=y[6:]
        k=max(c)*(1+np.exp(x[9]))
        w=np.sum(c*S/(k-c))
        r=k*min(.5,(T*T+w)/(U+w))
        z=((k-r)/(k-c))**2*S
        z0=(r/k)**2*(U-sum(S))
        if solution:return t,k,r
        q=y[:6]*t[:6]/(a*prices)
        q[3:]=np.minimum(q[3:],B)
        return np.r_[np.log(t[:6]/q),np.log(z/t[6:]),
                ((np.sqrt(z)-np.sqrt(S))@(np.sqrt(z)-np.sqrt(S))+z0)/(T*T)-1]
    x=least_squares(evalpt,np.zeros(10),gtol=1e-13,xtol=1e-13,ftol=1e-13)
    assert max(abs(x.fun))<1e-7
    t,k,r=evalpt(x.x,True)
    t[:3]*=1.000001
    p=dict(point=[format(m,'.13g') for m in t],k=format(k,'.13g'),r=format(r,'.13g'),a=str(a))
    fee(p)
    return p
if __name__=='__main__':
    print(json.dumps({k:point(float(k)) for k in sys.argv[1:]},indent=1))
