"""Short interval stationary passive path L2 ratios, rational certificates."""
import passive_path_density_bound as fl
import certify_passive_path_density as ex
from scipy.optimize import differential_evolution
from fractions import Fraction as F
import json
from pathlib import Path
rows=[]
for T in ['0.004','0.001','0.0005']:
    ex.T=F(T)
    for m in ['1.5','1.75','2.974']:
        z=differential_evolution(lambda s:fl.eval_bound(float(m),2,*s,T=float(T)),[(0,25),(0,60)],seed=13,popsize=7,maxiter=45,polish=True,tol=1e-6)
        sH,sW=[f'{a:.3f}'for a in z.x]
        r=ex.cert(m,sH,sW);r['T']=T;rows.append(r);print({k:v for k,v in r.items()if k!='rows'},flush=True)
out=dict(scope='rational short stationary physical passive path density ratio, not camera response/conditional law certificate',rows=rows)
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
