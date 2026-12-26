"""Independent scalar sign-posterior entropy-gap check; not physical."""
import numpy as np,json
from pathlib import Path
from scipy.special import roots_hermitenorm,expit,logsumexp
z,w=roots_hermitenorm(160);w/=np.sqrt(2*np.pi)
def run(a,delta,rho=.05):
    b=a+delta
    rows=[]
    for sign in [-1,1]:
        x=z+sign*a
        lp=logsumexp(np.stack([-(x-a)**2/2,-(x+a)**2/2]),axis=0)-np.log(2)
        lq=logsumexp(np.stack([-(x-b)**2/2,-(x+b)**2/2]),axis=0)-np.log(2)
        ell=2*a*x;ellq=2*b*x;d=np.tanh(ell/2);de=ellq-ell
        post=np.logaddexp(0,ellq)-np.logaddexp(0,ell)-expit(ell)*de
        clip=np.clip(de,-rho,rho)
        lb=(1-d*d)*np.exp(-rho)*clip**2/8
        lb2=(1-d*d)*np.exp(-abs(de))*de**2/8
        rows.append([np.sum(w*(lp-lq)),np.sum(w*post),np.sum(w*lb),np.sum(w*lb2),np.sum(w*d*d)])
    mix,post,lb,lb2,d2=np.mean(rows,axis=0);joint=delta**2/2
    assert abs(joint-mix-post)<1e-13 and post>=max(lb,lb2)-1e-13
    return dict(a=a,delta=delta,joint=joint,mix=mix,post=post,posterior_d2=d2,clipped_discount=lb,point_discount=lb2,mix_upper_clipped=joint-lb,mix_upper_point=joint-lb2,gain=joint/mix)
rows=[run(a,d)for a,d in [(.05,.01),(.1,.01),(.2,.01),(.25,.005),(.5,.01),(1.,.02)]]
Path(__file__).with_suffix('.json').write_text(json.dumps(rows,indent=2)+'\n');print(json.dumps(rows,indent=2))
