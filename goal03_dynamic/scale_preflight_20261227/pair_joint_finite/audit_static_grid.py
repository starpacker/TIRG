"""Rebuild common-time grid with explicit all-attempted term counter, including discarded zeroes.
Only deterministic arithmetic; audit of finite-lag static source, not real lag sign."""
import os,ctypes as ct,subprocess
from pathlib import Path
import numpy as np,json
from fractions import Fraction as F
from math import factorial,isqrt
import static_combo as sc
here=Path(__file__).resolve().parent
orig=sc.root/'density_phase_lag'/'shift.c'
src=orig.read_text().replace('static int used,capacity;','static int used,capacity;\nstatic unsigned long long attempted;\nAPI unsigned long long all_attempted(void){return attempted;}').replace('if(!x)return 0;','attempted++;if(!x)return 0;',1).replace('used=0;capacity=cap;','used=0;capacity=cap;attempted=0;')
# relative include originally resolved under density_phase_lag, preserve exact graph source via absolute path.
src=src.replace('#include "../density_phase_current/graph.c"',f'#include "{sc.root}/density_phase_current/graph.c"')
p=here/'shift_counted.c';p.write_text(src)
lib=here/'shift_counted.so';subprocess.run(['cc','-O3','-shared','-fPIC',str(p),'-o',str(lib)],check=True)
a=ct.CDLL(str(lib));ptr=ct.c_void_p;a.init.argtypes=[ptr]*3
ip=lambda v:np.array(v,'i4').tobytes()
assert a.init(ip(sc.c.w),ip(sc.c.q),b''.join(t[:123]for t in sc.c.trans))==0
a.all_attempted.restype=ct.c_uint64
vals=[];counts={}
for name,w in sc.weights.items():
 vals.append(sc.create(a,name,w));counts[name]=a.all_attempted()
key=np.unique(np.concatenate([x[0]for x in vals]));hi=np.zeros(len(key),'i8');lo=np.zeros(len(key),'u8')
for k,v in vals:
 idx=np.searchsorted(key,k);new=lo[idx]+v[:,0].view('u8')
 hi[idx]+=v[:,1]+(new<lo[idx]).astype('i8');lo[idx]=new
with np.load(here/'static_grid.npz')as p:
 assert np.array_equal(key,p['keys']) and np.array_equal(lo,p['low']) and np.array_equal(hi,p['high'])
# Each individual term gets a gross uniform absolute error 1e-10 micro units:
# input 2^-59, ratio 2^-52, |coeff|<5, both weighted ratios |k|<1100;
# fixed-point multiply/div errors <=(1101)*2^-58, endpoint multiplier <=700;
# ≤4 contraction multipliers <=500/1487 and truncations.
# Orbit-averaged Wick word L2 <= sqrt(8!/(2.974)^8)<3, including n=0..8.
assert all(F(factorial(n),1)/F('2.974')**n<9 for n in range(9))
error=F(sum(counts.values()),10**10)*F(33,10) # 3*1.1, true density radius .425 -> r L2<1.1
result=dict(all_attempted=counts,total=sum(counts.values()),grid_match=True,source_mean_error_upper_micro=str(error))
print(json.dumps(result,indent=2),flush=True);(here/'audit_static_grid.json').write_text(json.dumps(result,indent=2))
