"""Synthetic exact signed hidden-filter reservoir update and observation loss.
Finite-state hidden Markov example; no physical data.
"""
import numpy as np,json
from pathlib import Path
def norm2(b,a):
    return np.sum(np.divide(b*b,a,out=np.zeros_like(b),where=a>0))
def audit():
    P=np.array([[.37,.52,.11],[.11,.37,.52],[.52,.11,.37]])
    Q=P.T;E=np.array([[.7,.2,.1],[.15,.7,.15],[.15,.1,.75]])
    # Column density operators forward/reverse.
    F=P.T;R=Q.T;S=(F+R)/2;A=(F-R)/2
    # a is actual posterior hidden density and b=a(E[D|x,history]-s).
    nodes=[(np.ones(3)/3,np.zeros(3),0.,1.)];mx=np.zeros(3);rows=[]
    for k in range(7):
        new=[];before=after=pred=observed=source=propagation=cross=0.
        for a,b,s,prob in nodes:
            ap=(S+s*A)@a+A@b
            bp=(1-s*s)*A@a+(S-s*A)@b
            fplus=F@((1+s)*a+b)/2;fminus=R@((1-s)*a-b)/2
            mx[0]=max(mx[0],np.max(abs(ap-fplus-fminus)),np.max(abs(bp-fplus+fminus+s*ap)))
            assert np.min(ap)>0 and abs(bp.sum())<1e-12
            src=(1-s*s)*A@a;prop=(S-s*A)@b
            source+=prob*norm2(src,ap);propagation+=prob*norm2(prop,ap);cross+=2*prob*np.sum(src*prop/ap)
            before+=prob*norm2(b,a);pred+=prob*norm2(bp,ap)
            mm=ap@E;ds=(bp@E)/mm
            observed+=prob*np.dot(mm,ds*ds)
            residual=0.
            for j in range(3):
                ay=ap*E[:,j]/mm[j]
                by=(bp-ds[j]*ap)*E[:,j]/mm[j]
                residual+=mm[j]*norm2(by,ay);new.append((ay,by,s+ds[j],prob*mm[j]))
            mx[1]=max(mx[1],abs(norm2(bp,ap)-np.dot(mm,ds*ds)-residual));mx[2]=max(mx[2],abs(np.dot(mm,ds)))
            after+=prob*residual
        assert abs(pred-observed-after)<1e-12 and abs(pred-source-propagation-cross)<1e-12
        rows.append(dict(step=k+1,hidden_before=before,predicted_hidden=pred,observation_increment=observed,hidden_after=after,source_energy=source,propagated_energy=propagation,signed_cross=cross,net_feedback=propagation-before+cross));nodes=new
    assert np.max(mx)<1e-12
    out=dict(scope='synthetic HMM only; exact signed density recurrence and observation variance decomposition',max_errors=mx.tolist(),rows=rows)
    Path('active_filter_signed_reservoir_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':audit()
