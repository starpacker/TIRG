import sys,json
from pathlib import Path
from itertools import permutations,product
import numpy as np
P=Path(__file__).parent;sys.path.insert(0,str(P.parent))
from static_drift_moment_diagnostic import FieldStrang,PARAM,H,CAM,drift
from static_neutral_skew_passive_poisson import decompose,evaluate
M=FieldStrang(5,PARAM[5][0],0,H).model
X=(((M.K.astype(int)%17+1)/300)+1j*((M.keys[:,0]+2*M.keys[:,1]-3*M.keys[:,2])/400))[None,:]
B,A=decompose(M,X,drift(M,X));rs=[]
for perm in permutations(range(3)):
 for sig in product((-1,1),repeat=3):
  mat=np.eye(3,dtype=int)[list(perm)]*np.array(sig)[:,None];rid=np.array([M.idx[tuple(mat@p)]for p in M.keys])
  rs.append(evaluate(M,X[:,rid],B[:,rid],'B')[0,[2,4,5],1])
v=np.mean(rs,axis=0);expect=np.array([0.1449968445114789,0.1994069737870522,0.2130287209819468]);assert np.max(abs(v-expect))<1e-11
(P/'NATIVE_FIXTURE.json').write_text(json.dumps(dict(scope='deterministic nonphysical Fourier fixture; full native drift−active and evaluate residual versus C++ raw polynomial',orbit_maps=len(rs),native=v.tolist(),raw_polynomial=expect.tolist(),max_abs_error=float(np.max(abs(v-expect)))),indent=2)+'\n')
print(v,expect)
