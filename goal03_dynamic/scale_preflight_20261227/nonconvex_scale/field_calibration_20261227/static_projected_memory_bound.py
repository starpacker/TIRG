"""Recompute nominal signed Schur memory bound from existing static corrected
marginal receipts at immutable commit 4ff9b7f. No new data.
"""
import gzip,json,hashlib,numpy as np
from pathlib import Path
PINS={3:'63cc4ac10faa484318794a3925ec28ebc7b37184',4:'aa063c0fccad5305a14ab6b444d13547136371c2',5:'beeed15e23bdcd86bf4837d5ad05328da9ee455d'}
sig=np.array([.0007476619160650642,.00043839161449976796,.0002236587457687685,.0002236587457687685])
out=[]
for R,sha in PINS.items():
 p=Path(__file__).with_name(f'R{R}_static_corrected_camera_marginal.json.gz');b=p.read_bytes();assert hashlib.sha1(b'blob %d\0'%len(b)+b).hexdigest()==sha
 d=json.loads(gzip.decompress(b));q=np.array(d['root_mean'])[1];kap=R/3
 rows=[]
 for alpha in (1,1.5,2):
    # Complex unit physical camera observable f=Y_p/sqrt(noise); coefficient
    # energy ||∇Y_p||² <= (1+sqrt(E||∇eta||²))².
    lam=kap**(2-alpha);F=q[:,4]/sig
    E=(1+np.sqrt(q[:,7]))**2/sig
    # diagonal/product norm bound, antisymmetric diagonal exactly 0 for real
    # test; use for pair of different components via product of stds.
    a=np.sqrt(F)/lam;d0=np.sqrt(E/lam)
    # dimensionless memory matrix |Σ+−Σ-|/λ for normalized f_i.
    mat=2*(np.outer(a,a)+np.outer(d0,a)+np.outer(a,d0))
    fits=dict(alpha=alpha,eng_lambda=lam,centered_white_over_lambda_sq=(a*a).tolist(),energy_over_lambda=(d0*d0).tolist(),pairwise_bound=mat.tolist())
    rows.append(fits)
 print(R,'centered corrected physical white',q[:,4]/sig/kap**4,'alpha2 normalized centered',rows[-1]['centered_white_over_lambda_sq'],'pair12',rows[-1]['pairwise_bound'][0][1])
 out.append(dict(R=R,rows=rows))
print('Nominal only: true population centered moments and actual corrected cut conditions not certified.')
Path(__file__).with_name('STATIC_PROJECTED_MEMORY_BOUND.json').write_text(json.dumps(out,indent=2)+'\n')
