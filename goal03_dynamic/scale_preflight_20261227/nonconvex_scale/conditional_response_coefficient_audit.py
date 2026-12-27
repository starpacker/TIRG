"""Exact Gaussian examples for observed conditional response coefficient.
Not the active physical model."""
import numpy as np,json
from scipy.special import roots_hermitenorm,logsumexp
from pathlib import Path
z,w=roots_hermitenorm(160);w=w/np.sqrt(2*np.pi)
def logmix(x,means,var,weights):
    return logsumexp(np.log(weights)[:,None]-(x[None,:]-means[:,None])**2/(2*var)-.5*np.log(2*np.pi*var),axis=0)
def kl(mp,mq,vp,vq,pp,pq):
    val=0.
    for p,m in zip(pp,mp):
        x=m+np.sqrt(vp)*z;val+=p*np.sum(w*(logmix(x,mp,vp,pp)-logmix(x,mq,vq,pq)))
    return float(val)
s2=3.;a=.4;b=-.2;dp=.7;dq=.45;V0=s2+1
co=((a-b)*s2+.5*(dp*dp-dq*dq))**2/V0**2
clean=.5*(a-b)**2*s2+.25*(dp*dp-dq*dq)**2
rows=[]
for g in [.3,.15,.075,.0375,.01875]:
    mp=np.array([-1,1])*g*dp;mq=np.array([-1,1])*g*dq;vp=1+s2*(1+a*g*g)**2;vq=1+s2*(1+b*g*g)**2
    I=kl(mp,mq,vp,vq,np.array([.5,.5]),np.array([.5,.5]))
    rows.append(dict(g=g,KL=I,KL_over_g4=I/g**4))
# same conditional second contrast moment but different fourth moment, coefficient cancels
canc=[]
for g in [.4,.2,.1,.05]:
    I=kl(np.array([-g,g]),np.array([-np.sqrt(2)*g,0,np.sqrt(2)*g]),1.,1.,np.array([.5,.5]),np.array([.25,.5,.25]))
    canc.append(dict(g=g,KL=I,KL_over_g4=I/g**4,KL_over_g8=I/g**8))
out=dict(scope='synthetic Gaussian response coefficient quadrature, no physical model',predicted_conditional_coefficient=co,clean_anchor_bound=clean,clean_over_observed=clean/co,weak=rows,cancellation=canc)
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
