"""Exact finite synthetic HMM check of posterior increment detection cost.
No physical-model simulations. Positive transitions/emissions; reverse chain.
"""
import numpy as np,json,itertools
from pathlib import Path
def run():
    # Cyclic three-state current; reversal is transpose at uniform stationary.
    P=np.array([[.37,.52,.11],[.11,.37,.52],[.52,.11,.37]])
    Q=P.T;E=np.array([[.7,.2,.1],[.15,.7,.15],[.15,.1,.75]])
    nodes=[(np.ones(3)/3,np.ones(3)/3,1.,1.,0.)]
    prev_m2=0.;prev_aff=1.;acc=0.;rows=[]
    for step in range(1,8):
        new=[];incr=0.;raw=0.;aff_loss=0.;maxr=0.;maxidentity=0.
        for a,b,p,q,s in nodes:
            p0=a@E;q0=b@E;assert np.all(p0>0)and np.all(q0>0)
            c=(p0-q0)/(p0+q0);m0=(p0+q0)/2;m=m0*(1+s*c)
            sp=(s+c)/(1+s*c);ds=sp-s;v0=np.dot(m,ds**2);v1=(1-s*s)**2*np.dot(m0,c*c/(1+s*c))
            maxidentity=max(maxidentity,abs(v0-v1),abs(np.dot(m,ds)))
            weight=(p+q)/2;incr+=weight*v0;raw+=weight*np.dot(m0,c*c);aff_loss+=np.sqrt(p*q)*(1-np.sqrt(p0*q0).sum())
            if np.dot(m0,c*c)>0:maxr=max(maxr,v0/np.dot(m0,c*c))
            for j in range(3):
                aa=(a*E[:,j]/p0[j])@P;bb=(b*E[:,j]/q0[j])@Q
                new.append((aa,bb,p*p0[j],q*q0[j],sp[j]))
        m2=sum((p+q)/2*s*s for a,b,p,q,s in new);aff=sum(np.sqrt(p*q)for a,b,p,q,s in new)
        tv=sum(abs(p-q)/2 for a,b,p,q,s in new);pe=(1-tv)/2
        acc+=incr;assert abs(m2-prev_m2-incr)<1e-12 and abs(m2-acc)<1e-12
        assert abs(prev_aff-aff-aff_loss)<1e-12 and incr<=32/27*raw+1e-13 and maxr<=32/27+1e-12
        assert pe+1e-13 >=(1-np.sqrt(m2))/2
        rows.append(dict(n=step,posterior_L2=m2,increment=incr,balanced_conditional_contrast_L2=raw,max_ratio=maxr,Hellinger=1-aff,affinity_loss=aff_loss,Bayes_error=pe,lower_bound=(1-np.sqrt(m2))/2,max_identity_error=maxidentity))
        nodes=new;prev_m2=m2;prev_aff=aff
    # sharp pointwise upper factor over |s|, not estimated from HMM.
    x=np.linspace(0,1,10001);v=(1-x)*(1+x)**2
    out=dict(scope='synthetic three-state nonreversible hidden Markov finite path enumeration, no TIRG data',max_posterior_increment_factor=32/27,dense_check_max=float(v.max()),rows=rows)
    Path('active_detection_posterior_martingale_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':run()
