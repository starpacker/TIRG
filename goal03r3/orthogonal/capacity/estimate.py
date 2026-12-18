"""Floating diagnostic on conditional total mass constraints."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from contractions import *
import numpy as np
from scipy.special import ndtr
from scipy.optimize import minimize_scalar
def L(t):
    z=np.sqrt(t)
    return 2*(z*np.exp(-.5*t)/np.sqrt(2*np.pi)+(1-t)*ndtr(-z))
def one(v):return float(v.b)
def vals(k):
    P=[(D(i,k)*sig(k,i))**2/(q[i-1]*q[(i+1)%3]) for i in J]
    B=[(c[i]*sig(k,i-1)*sig(k,(i+1)%3))**2/q[i] for i in J]
    return np.array(list(map(one,P+B)))
def weighted(V):
    X=V[:3];Y=V[3:]
    x=X.sum();y=Y.sum()
    diag=2*x*x+2*(X@X)+y*y+Y@Y+2*(x*y+x*y-X@Y)
    corr=sum((1/r-1/12)*z*z for z,r in zip(X,n))
    return np.sqrt(diag/48+corr/4)
def calc(a=.5):
    W=np.array([vals(k) for k in range(1,5)])
    G=np.array([[one(i) for i in gaussian(k)] for k in range(1,5)])
    print('sig',W)
    for v,p in list(costs())[-3:]:
        r,t=map(one,(v,p))
        c=np.array([comb(4,k)*r**(4-k) for k in range(1,5)])
        V=c@W
        def bill(w):
            base=c@w
            price=lambda x:x*base+c@(w*L(a*base*x/w))
            ans=minimize_scalar(price,bounds=(0,1),method='bounded')
            return ans.fun,ans.x
        obs=np.array([bill(x)[0] for x in W.T[:3]]+[x/(2*(1-a)) for x in V[3:]])
        baseline=c@G[:,0]+np.sqrt(t*sum(comb(4,m)*f for m,f in enumerate(G[:,1],1)))
        d=np.maximum(0.,V-obs)[:3]
        saved=(d.sum()/2)**2/(c.sum()-1)
        premium=(t*sum(comb(4,m)*f for m,f in enumerate(G[:,1],1)))**.25
        prior=np.sqrt(weighted(V)+premium)+one(addenda(v,p))
        eps=np.sqrt(weighted(obs)+premium)+one(addenda(v,p))
        f=(baseline-saved)**.25+one(addenda(v,p))
        total=(1+np.sqrt(2))*np.sqrt(f**4+eps**4)/8
        print('r, a, ratio, saved, norm, HS, prior, f,total',r,a,obs/V,saved/baseline,weighted(obs),eps**2,prior**2,f**2,total)
if __name__=='__main__':
    for a in [.5,.65,.75,.85]:calc(a)
