"""Sensitivity only. Float quadrature for a shared positive-call portfolio."""
import sys,json
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
import numpy as np
from scipy.special import ndtr
from scipy.optimize import minimize_scalar
here=Path(__file__).resolve().parent
root=here.parent
sys.path[:0]=[str(root/'relief'),str(root/'gibbs_fix')]
from law_new import grid
from survival import load
w,m,M=load()
w=w/100
m=m/M
old={v['i']/100:v['H'] for v in json.loads((root/'label/report.json').read_text())['grid']}
xs,rs=np.array([(float(x),float(r)) for x,y,r,s,j in grid]).T
def excess(x):return np.interp(x,xs,rs)
def legs(s):
    q=np.exp(-s)
    a=np.log(2/(1+q))
    c=s*(1-q)/((1+q)*a-s*q)
    b=1-q+s*q-c*q*(s-a)
    return c,b
@lru_cache(None)
def weights(kink,stop=820):
    c,b=legs(kink/100)
    nodes=np.r_[np.arange(kink,stop,5)/100,[x for x in sorted(old) if x>=stop/100]]
    p,q=nodes[:-1],nodes[1:]
    def g(s):
        return s-np.exp(-s)+c*np.log1p(np.exp(-s)),np.exp(s)+s-c*np.log1p(np.exp(s))
    v,d=g(p)
    u,e=g(q)
    y=((e-d)-np.exp(p)*(u-v))/(np.exp(q)-np.exp(p))
    a=np.r_[b+0.,y]
    a[:-1]+=u-v-y
    a[-1]+=g(161.5)[0]-g(40)[0]
    assert min(a)>0
    return c,nodes[nodes<stop/100],a[nodes<stop/100],1e-8+sum(old[float(s)]*j for s,j in zip(nodes,a) if s>=stop/100)
def trial(kink=265,T=.237,h=.115,N=.023058,J=.002795,stop=820):
    c,s,r,high=weights(kink,stop)
    # rho grid, time counter and latent likelihood-floor strike
    t=np.minimum(.47,.223+(s-2.65)*.064)
    tt=np.minimum(.56,T+(s-2.65)*.085)
    eta=np.clip(.987-.055*(s-2.65),.7,.989)
    z=eta*np.exp(.5*s-t)
    a=2*r/(1+np.sqrt(1-eta**2))
    base=a@(z*excess(t)+z*(1+h)**2/(8*h)*excess(tt))
    # all trials priced on the same w
    u=np.r_[np.arange(.2,8,.005),np.arange(8,20,.02),np.arange(20,95,.05)]
    y=u[:,None]
    v=np.sqrt(tt/2)
    price=np.zeros(len(y))
    for j in range(-4,5):
        k=z*(1+j*h/4)
        l=np.log(y/k)/v
        price+=(1 if abs(j)==4 else 2)/16*((y*ndtr(l+v/2)-k*ndtr(l-v/2))@a)
    d=(y-w)**2
    cost=lambda q:(price[:,None]-q*d).max(0)@m+q*N*N
    res=minimize_scalar(cost,bounds=(.02,2.),method='bounded')
    guard=a.sum()*(.00000051+3.26155e-8)
    pred=c*J+base+high+guard+res.fun
    return np.array([pred,kink,T,h,c,base,high,guard,res.x,res.fun-res.x*N*N,res.x*N*N])
if __name__=='__main__':
    print('design only, uncertified')
    for i in [235,245,255,265,275,285]:
        print(trial(i))
    for t in [.222,.237,.25,.27]:
        for h in [.06,.10,.14]:
            print(trial(260,t,h))
