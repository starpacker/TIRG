"""Independent direct physical Fourier gradient check for shell Wick cross."""
import sys,json,numpy as np
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'weighted_prep'))
from prep_mass_transport import gradlogw
from prep_weights import gamma
from paired_movie import keys,q
rng=np.random.default_rng(202612270560);J=json.load(open(here/'active_shell_bound.json'));from fractions import Fraction as F
idx={tuple(k):i for i,k in enumerate(keys)}
vals=[]
for j in range(16):
    Y=gamma(rng,128);grad=gradlogw(Y)[:,0]
    # remove radial derivative (if s>3.5) for polynomial audit
    X=Y.copy();X[:,61]+=.824;ss=np.sqrt(X[:,61].real**2/40+np.sum(abs(X[:,np.arange(len(q))!=61])**2,axis=1))
    vv=X.copy();vv[:,61]/=40;grad+=10.25*np.maximum(ss-3.5,0)[:,None]*vv
    vals.append(np.column_stack([(Y[:,idx[tuple(x['k'])]].conj()*grad[:,idx[tuple(x['k'])]]).real for x in J['rows']]))
V=np.concatenate(vals);rows=[]
for k,x in enumerate(J['rows']):
    f=V[:,k];mean=float(F(x['gaussian_cross_mean']));var=float(F(x['cross_variance']))
    rows.append(dict(k=x['k'],analytic_mean=mean,analytic_var=var,MC_mean=float(f.mean()),MC_mean_SE=float(f.std(ddof=1)/np.sqrt(len(f))),MC_variance=float(f.var(ddof=1)),MC_variance_SE=float(np.std((f-mean)**2,ddof=1)/np.sqrt(len(f)))))
out=dict(seed=202612270560,n=len(V),scope='independent gradient sample audit, not proof of exact coefficients',rows=rows)
(here/'shell_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
