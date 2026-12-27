"""Frozen simple Hartree-residual selector, no R6 data and no arrow.
Run only after all three independent finite-step static equivalences qualify.
"""
from field_static_preflight import modes
import numpy as np
import json, argparse
from pathlib import Path
def baseline(R):
    _,K=modes(R);kap=R/3.;m=9/(2*np.pi*.280)**2;u=kap;g=.02*kap**-.5
    # return physical r,H, not effective.
    return np.array([(m-u*np.sum(1/(K+m))/2)/kap**2,
                     -g*np.sum(K/(K+m))/kap**2.5])
def fit(x,y,linear):
    A=np.c_[np.ones(len(x)),x] if linear else np.ones((len(x),1))
    return np.linalg.lstsq(A,y,rcond=None)[0]
def predict(a,x):return a[0]+(a[1]*x if len(a)==2 else 0.)
def select(R,Y):
    x=3/np.asarray(R,float);a=[]
    for j in range(2):
        y=Y[:,j];e=[]
        for linear in (False,True):
            err=[]
            for i in range(3):
                mask=np.arange(3)!=i;err.append(float(predict(fit(x[mask],y[mask],linear),x[i])-y[i]))
            e.append(err)
        c=np.max(np.abs(e[0]));l=np.max(np.abs(e[1]))
        # Predeclared parsimony: each residual component separately; require >=25%
        # reduction in worst absolute leave-one-scale-out error to add a coefficient.
        choice=bool(c>0 and l<=.75*c)
        beta=fit(x,y,choice)
        a.append(dict(component=['physical_r','physical_H'][j],loo_constant=e[0],loo_linear=e[1],worst_constant=float(c),worst_linear=float(l),choice='linear_1_over_kappa' if choice else 'constant',beta=beta.tolist(),prediction_R6_residual=float(predict(beta,.5))))
    return a
def run(path):
    p=Path(path);raw=json.loads(p.read_text());assert [z['R'] for z in raw]==[3,4,5]
    assert all(z['static_equivalence_pass'] is True and z['independent_receipt_sha256'] for z in raw)
    R=np.array([z['R'] for z in raw]);eff=np.array([[z['r_eff'],z['H_eff']] for z in raw]);kap=R/3.;phys=eff/np.c_[kap**2,kap**2.5];B=np.array([baseline(r) for r in R]);Y=phys-B;sel=select(R,Y)
    base6=baseline(6);res6=np.array([z['prediction_R6_residual'] for z in sel]);pred=base6+res6
    out=dict(scope='frozen R6 single candidate based only on qualified R3/R4/R5 static parameters; no R6 observations',
        inputs=raw,physical=phys.tolist(),hartree_baseline=B.tolist(),physical_residual=Y.tolist(),selection=sel,R6_baseline=base6.tolist(),R6_physical=pred.tolist(),R6_effective=(pred*np.array([4,2**2.5])).tolist())
    p.with_name('R6_static_candidate_frozen.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('qualified_json');a=p.parse_args();run(a.qualified_json)
