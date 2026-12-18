"""Exploration only: optimize the two attenuated factors directly."""
import sys
from pathlib import Path
from scipy.optimize import linprog,minimize
import numpy as np
from itertools import product
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'joint_fiber'))
from scout import A,phi,odds,geom,price
L=1.37
def col(x,c=4.1,tau=.3,sign=-1):
    r,y,z=x
    v,K,g,_=geom(r,y,z,tau,True,0)
    G=np.exp(tau)*g
    p=1+r;q=1-r
    cap=np.minimum(G,np.sqrt(p*q))
    x=np.minimum(L,np.log(p/cap))
    y=np.minimum(L,np.log(q/cap))
    D=A*(1-.5*(p*np.exp(-x)+q*np.exp(-y)+G*(x+y)))
    J=np.maximum(0,r*odds(r)-3.266*(1-v))
    return np.stack((D,K,J))
def price_lp(c=4.1,tau=.3):
    p=np.tanh(np.r_[np.arange(0,4,.15),.002,.01,.05,5.5,7.])
    pts=np.array(np.meshgrid(p,p,p)).reshape(3,-1)[:,1:]
    V=col(pts,c,tau)
    # Largest orientation is always opposite, by the mixed partial of the perspective.
    cost=np.maximum(*[price(pts,c,tau,sign=i,cap='linear')[2] for i in (-1,1)])
    Z=V/cost
    weight=np.array([.000777,.0008916096,.00007526458])
    subset=np.array([[A/4,0,0],[0,.25,0]])
    for it in range(14):
        out=linprog(weight*1e3,-subset,-np.ones(len(subset)),method='highs')
        assert out.success
        w=out.x
        def point(v):
            x=np.tanh(v)
            return col(x,c,tau)@w/price(x,c,tau,sign=-1,cap='linear')[2]
        d=w@Z
        cand=[np.argmin(d)]
        for _ in range(5):
            d[np.max(abs(pts-pts[:,cand[-1],None]),axis=0)<.15]=1e6
            cand.append(np.argmin(d))
        extra=[];hit=[]
        for j in cand:
            fit=minimize(point,np.arctanh(pts[:,j]),bounds=[(1e-6,8)]*3,method='L-BFGS-B')
            x=np.tanh(fit.x)
            if fit.fun<1-1e-8:
                extra.append(col(x,c,tau)/price(x,c,tau,sign=-1,cap='linear')[2])
                hit.append((fit.fun,fit.x))
        if not extra:break
        subset=np.vstack((subset,extra))
    print('diagnostic',c,tau,w,w@weight,min(w@Z),'last',hit[:2],flush=True)
if __name__=='__main__':
    for c in (3.8,4.1,4.4,4.7):price_lp(c)
