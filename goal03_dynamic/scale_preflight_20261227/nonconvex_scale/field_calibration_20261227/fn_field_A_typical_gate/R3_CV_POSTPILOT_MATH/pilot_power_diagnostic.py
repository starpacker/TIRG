"""Descriptive postpilot analysis, only frozen scores; no trajectories or scientific gate."""
import math,json,hashlib
from pathlib import Path
import numpy as np
src=Path('../R3_CV_PILOT_20261228_1128/SCORES.npz')
z=np.load(src)['scores'].reshape(2,4,8,2,2,2,7)
assert np.isfinite(z).all()
res=[]
for ri,root in enumerate((202612271131,202612271132)):
    fine=z[ri,:,:,:,:,1,:]
    coarse=z[ri,:,:,:,:,0,:]
    group=fine.mean(3).reshape(-1,7)
    variance=group.var(0,ddof=1)
    # Exploratory only; independent old groups within shared anchors not stationary.
    # Gaussian-planning n using empirical variance, not a CI or budget authorization.
    n={}
    for eps in (5e-5,2e-5,1e-5,5e-6):
        n[str(eps)]={name:math.ceil(1.96**2*variance[i]/eps**2) for i,name in enumerate(('direct','partial','full'))}
    rich=(4*fine-coarse)/3; v=rich[...,2]
    res.append(dict(root=root,group_variance=variance[:3].tolist(),nominal_independent_group_sample_size=n,
        fine_full_mean=float(fine[...,2].mean()),
        fine_full_chain_se=float(fine[...,2].mean((1,2,3)).std(ddof=1)/2),
        exploratory_richardson_full_mean=float(v.mean()),
        exploratory_richardson_full_chain_se=float(v.mean((1,2,3)).std(ddof=1)/2),
        exploratory_richardson_group_var=float(v.mean(3).reshape(-1).var(ddof=1))))
out=dict(scope="postpilot descriptive planning, not actual independent stationary draws or rigorous sample bound; no further runs",source_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),rows=res)
Path('POWER_DIAGNOSTIC.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
