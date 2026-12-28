"""Actual old approved unordered static full fields; no movies or new data.
Four exact camera-compatible Gaussian χ triad channel geometries.
"""
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H
from pathlib import Path
from itertools import permutations,product
import numpy as np,json,hashlib
import sympy as sy
P=Path(__file__).parent
m=6547816333015511/2251799813685248
T=json.load(open(P/'GAUSSIAN_A_CAMERA_CHANNEL_MATCHING.json'))['rows']
ms,gs=sy.symbols('m g',positive=True)
def setup(M):
 out=[]
 for row in T:
  t=np.array(row['triad']);kt=9*(t*t).sum(-1);aa=kt+m;S=kt.sum()
  c3=(S*S-2*(kt*kt).sum()+m*S)/(aa.prod()*aa.sum())
  pred=M.g*c3
  W=set()
  for perm in permutations(range(3)):
   for signs in product((-1,1),repeat=3):
    a=t[:,perm]*signs;v=tuple(sorted(tuple(z)for z in a));vv=tuple(sorted(tuple(-x for x in z)for z in a));W.add(min(v,vv))
  ids=np.array([[M.idx[p]for p in v]for v in sorted(W)])
  assert np.all(M.K[ids].sum(-1)==S)
  w=float(sy.sympify(row['symbolic'],locals={'m':ms,'g':gs}).subs({ms:m,gs:M.g}))
  out.append((ids,aa.sum(),pred,w))
 return out
def evaluate(M,X,A):
 b=M.drift_defect(X[None])[0]-M.q[0,0]*X
 d=b+(M.K+m)*X
 rows=[]
 for ids,rate,_,_ in A:
  z=X[:,ids];q=d[:,ids]
  raw=z.prod(axis=-1).real.mean(axis=-1)
  control=(q[:,:,0]*z[:,:,1]*z[:,:,2]+z[:,:,0]*q[:,:,1]*z[:,:,2]+z[:,:,0]*z[:,:,1]*q[:,:,2]).real.mean(axis=-1)/rate
  rows.append(np.stack([raw,control],axis=-1))
 return np.stack(rows,axis=-2)
def calc(A,pre):
 val=A.mean(0);p=np.array([x[2]for x in pre]);w=np.array([x[3]for x in pre])
 ratio=val/p[:,None];contrib=w[:,None]*ratio
 return np.concatenate([val,ratio,contrib],axis=-1),contrib.sum(0)
def main():
 rows=[]
 for R in (3,4,5):
  M=FieldStrang(R,*PARAM[R],H).model;pre=setup(M)
  for seed in SEEDS[R]:
   f=P/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.load(open(P/f'R{R}_static_drift_{seed}_receipt.json'));assert hashlib.sha256(f.read_bytes()).hexdigest()==rec['sha256'];data=np.load(f)['snapshots']
   for lev in (0,1):
    X=data[lev];flat=X.reshape(-1,M.N);part=[]
    for i in range(0,len(flat),24):part.append(evaluate(M,flat[i:i+24],pre))
    A=np.concatenate(part).reshape(X.shape[:2]+(4,2)).mean(0);v,total=calc(A,pre);jk=[calc(np.delete(A,j,axis=0),pre)for j in range(len(A))]
    J=np.array([x[0]for x in jk]);JT=np.array([x[1]for x in jk]);se=np.sqrt((len(A)-1)*((J-J.mean(0))**2).mean(0));st=np.sqrt((len(A)-1)*((JT-JT.mean(0))**2).mean(0))
    row=dict(R=R,seed=seed,level=['coarse','fine'][lev],raw_sha256=rec['sha256'],orbit_sizes=[len(x[0])for x in pre],Gaussian_triads=[x[2]for x in pre],Gaussian_K2_channels=[x[3]for x in pre],point=v.tolist(),chain_jackknife_SE=se.tolist(),total_Gaussian_kernel_diagnostic=total.tolist(),total_SE=st.tolist())
    rows.append(row);print(R,seed,lev,'control ratios',v[:,3].tolist(),'sum',total.tolist(),flush=True)
  (P/'STATIC_A_CHANNEL_PHYSICAL_DIAGNOSTIC.json').write_text(json.dumps(dict(scope='approved unordered actual finite-step full fields, four camera-compatible planar triad geometries; nominal stationary moment diagnostic; Gaussian kernel applied only as sensitivity check, NOT actual A current or full movie',columns=['raw triad','Poisson triad','raw ratio to Gaussian','Poisson ratio to Gaussian','raw Gaussian-kernel contribution','Poisson Gaussian-kernel contribution'],triads=[x['triad']for x in T],rows=rows),indent=2)+'\n')
if __name__=='__main__':main()
