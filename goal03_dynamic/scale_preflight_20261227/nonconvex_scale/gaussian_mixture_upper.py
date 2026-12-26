"""Exact conditional two-sign Gaussian-mixture upper identity and tail-safe fallback.
Independent quadrature examples, not physical KL endpoints."""
import numpy as np,json
from scipy.special import roots_hermitenorm
from pathlib import Path
z,w=roots_hermitenorm(160);w=w/np.sqrt(2*np.pi)
def calc(eP,dP,eQ,dQ):
    # scalar whitened test, anchor Q center
    e=eP-eQ;u=np.array([e+dP,e-dP]);v=np.array([dQ,-dQ]);p=np.mean(np.exp(z[:,None]*u-u*u/2),axis=1);q=np.mean(np.exp(z[:,None]*v-v*v/2),axis=1)
    I=np.sum(w*p*(np.log(p)-np.log(q)))
    M=np.exp(u[:,None]*u[None,:]).mean()+np.exp(v[:,None]*v[None,:]).mean()-2*np.exp(u[:,None]*v[None,:]).mean()
    chi=np.sum(w*(p-q)**2);assert abs(M-chi)<1e-11*max(1,abs(M))
    B=np.log1p(max(0,M)*np.exp(dQ*dQ/2));fallback=(e*e+(dP-dQ)**2)/2
    assert I<=min(B,fallback)+1e-10
    # explicitly rank 1,2 and sum tensor tail bound
    S=max(np.max(abs(u)),abs(dQ));B2=np.exp(dQ*dQ/2)*(e*e+.5*(e*e+dP*dP-dQ*dQ)**2+4*(np.exp(S*S)-1-S*S-S**4/2))
    return dict(eP=eP,dP=dP,eQ=eQ,dQ=dQ,KL=float(I),gaussian_mix_upper=float(B),same_sign_fallback=float(fallback),rank_tail_upper=float(B2))
rows=[calc(.4*g*g,.7*g,-.3*g*g,.45*g)for g in [.4,.2,.1,.05,.025,.0125]]+[calc(.9,2.,-.7,.6)]
Path(__file__).with_suffix('.json').write_text(json.dumps(rows,indent=2)+'\n');print(json.dumps(rows,indent=2))
