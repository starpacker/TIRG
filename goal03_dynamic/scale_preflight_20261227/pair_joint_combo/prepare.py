"""Freeze positive pair-only combination from archived projection; exact low degree proof."""
import os,sys,json
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import numpy as np
from fractions import Fraction as F
root=Path('/tmp/tirg-active/goal03_dynamic');here=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'density_power_current'))
import static
# Fixed weights from archived joint projection; scale 1/4 for established rounding conditions.
v={'ad':F(22893,400000),'ac':F(14053,400000),'dc':F(1,4)}
with np.load(root/'density_phase_current/trial.npz')as z:
 x=sum(float(w)*z[n]for n,w in v.items())
 assert x.shape==(177558,) and np.max(abs(x))<16000
np.savez(here/'solution.npz',c=x)
from collections import Counter
src=Counter()
for n,w in v.items():
 for h,z in static.source(n).items():src[h]+=10**6*w*z
# Reuse independent exact low-degree certificate but replace the entire source.
import importlib.util
p=root/'density_phase_lowround/check.py'
spec=importlib.util.spec_from_file_location('pair_lowcheck',p);low=importlib.util.module_from_spec(spec);spec.loader.exec_module(low)
old=list(low.intrinsic())[1]
add={h:src.get(h,F())-old.get(h,F())for h in set(old)|set(src)}
ans=low.residual(x,add)
ans['weights']={k:str(z)for k,z in v.items()};print(json.dumps(ans,indent=2),flush=True)
(here/'low.json').write_text(json.dumps(ans,indent=2))
