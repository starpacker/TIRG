"""Original R4,R5 static archived lowest-shell powers only, no physical evolution."""
import numpy as np,json,hashlib
from fractions import Fraction as F
from pathlib import Path
c={int(r['R']):r for r in json.load(open(Path(__file__).with_name('CERTIFICATE.json')))}
rows=[]
for R,path in [(4,'first_gate_R4_static_preflight_raw_20261230'),(5,'first_gate_R5_matched_raw_20261230')]:
 p=Path(path)/'STATIC_DEVELOPMENT.npz';d=np.load(p);keys=d['keys'];low=d['low_indices'];ix=(np.sum(keys[low]**2,axis=1)==1);assert ix.sum()==6;N=len(keys);V=R**3;kbar=np.sum(keys**2,axis=1).mean()/R**2;Fs=V*N*(9*kbar+13/6);w=float(F(c[R]['w']));NH=c[R]['NH']
 for j,tau in enumerate(d['taus']):
  for l,lev in enumerate(['coarse','fine']):
   ql=np.sum(abs(d['low_modes'][:,l,j,:,ix])**2,axis=0)/R # Boolean advanced index moved first; sum over lowest-shell six.
   assert ql.shape==(d['low_modes'].shape[0],4)
   vals=(ql/np.sqrt(1+ql)).mean(0);lower=lambda v:.0972*(NH*w*v)**2/(6*Fs)
   rows.append(dict(R=R,tau=float(tau),level=lev,mean_low_shell=float(ql.mean()),mean_weighted=float(vals.mean()),nominal_sigma_lower=lower(vals.mean()),leave_one=[lower(np.delete(vals,i).mean())for i in range(4)],sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
print(json.dumps(rows,indent=2))
