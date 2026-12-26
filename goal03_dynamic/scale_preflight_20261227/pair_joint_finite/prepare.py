"""Original exact low rank verifier for the grid-defined combined finite-lag common-time source."""
import os,sys,json
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
root=Path('/tmp/tirg-active/goal03_dynamic');here=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'density_power_current'))
import static
v={'ad':F(22893,400000),'ac':F(14053,400000),'dc':F(1,4)}
x=np.load(here/'low_trial.npy');assert x.shape==(177558,) and np.max(abs(x))<19000
np.savez(here/'solution.npz',c=x)
src=Counter()
for n,w in v.items():
 for h,z in static.source(n).items():src[h]+=10**6*w*z
def decode(key):
 n=key>>56
 return bytes((key>>(7*i))&127 for i in reversed(range(n)))
with np.load(here/'static_grid.npz')as p:
 cut=np.searchsorted(p['keys'],7<<56)
 for k,a,b in zip(p['keys'][:cut],p['low'][:cut],p['high'][:cut]):src[decode(int(k))]+=F((int(b)<<64)+int(a),1<<58)
import importlib.util
p=root/'density_phase_lowround/check.py'
spec=importlib.util.spec_from_file_location('pair_lowcheck',p);low=importlib.util.module_from_spec(spec);spec.loader.exec_module(low)
old=list(low.intrinsic())[1]
add={h:src.get(h,F())-old.get(h,F())for h in set(old)|set(src)}
ans=low.residual(x,add);ans['weights']={k:str(w)for k,w in v.items()}
print(json.dumps(ans,indent=2),flush=True);(here/'low.json').write_text(json.dumps(ans,indent=2))
