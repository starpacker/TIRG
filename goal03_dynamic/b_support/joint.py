"""Propose stationary edge multipliers by matching supporting inequalities."""
from refine import *
import numpy as np
from scipy.optimize import least_squares
from propose import S,T,U,prices,ref
barrier='--barrier' in sys.argv
rows=list(both(barrier))
ex=np.array([[p.get(i,0)/24 for i in range(9)] for _,c,p in rows])
scale=np.array([float(c) for _,c,p in rows])
p2,p4,p6,p12=[np.array([float(power(i,r)) for i in I]) for r in (2,4,6,12)]
q=np.array(K)+3.
R=np.r_[ref,p4,p6]
def proposal(a):
    def evalpt(x,solution=False):
        t=R*np.exp(x[:15])
        v=scale*np.exp(ex@np.log(t[:9]))
        y=(v@ex)/t[:9]
        c=y[6:]
        k=max(c)*(1+np.exp(x[15]))
        w=np.sum(c*S/(k-c))
        r=k*min(.5,(T*T+w)/(U+w))
        z=((k-r)/(k-c))**2*S
        z0=(r/k)**2*(U-sum(S))
        if solution:return t,k,r
        d,b,l,j=t[:3],t[3:6],t[9:12],t[12:15]
        A=d**.375
        h2=A*l**.375*j**.25
        h3=A*b**.625
        h4=A*b**.125*p12**.5
        U2=(2*p2+h2)/q
        U3=(3*l+h3)/q
        U4=(4*j+h4)/q
        # w M = e_3
        L=(q-.375*h2/l)/3
        M=(L*q-.25*h2/j)/4
        den=M*(q-.125*h4/b)-L*.625*h3/b
        db=.375*(h2+L*h3+M*h4)/(d*den)
        zeta=np.maximum(0,y[3:6]-a*prices[3:])
        grad=y[:3]+zeta*db
        return np.r_[np.log(grad/(a*prices[:3])),
                np.log(np.minimum(U4/b,y[3:6]/(a*prices[3:]))),
                np.log(z/t[6:9]),np.log(U2/l),np.log(U3/j),
                ((np.sqrt(z)-np.sqrt(S))@(np.sqrt(z)-np.sqrt(S))+z0)/(T*T)-1]
    x=least_squares(evalpt,np.zeros(16),gtol=1e-13,xtol=1e-13,ftol=1e-13)
    assert max(abs(x.fun))<1e-7
    t,k,r=evalpt(x.x,True)
    t[:3]*=1.000001
    p=dict(point=[format(m,'.13g') for m in t],k=format(k,'.13g'),r=format(r,'.13g'),a=str(a))
    refine(p,barrier)
    return p
if __name__=='__main__':
    print(json.dumps({k:proposal(float(k)) for k in sys.argv[1:] if k!="--barrier"},indent=1))
