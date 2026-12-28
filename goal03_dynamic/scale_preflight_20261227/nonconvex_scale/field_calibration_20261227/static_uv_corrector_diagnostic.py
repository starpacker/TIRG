"""Actual approved unordered static points only. No acquisition/time ordering."""
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H
from pathlib import Path
import numpy as np,json,hashlib
P=Path(__file__).parent;m=6547816333015511/2251799813685248
rows=[]
for R in (3,4,5):
 M=FieldStrang(R,*PARAM[R],H).model
 ks=[(0,0,0),(1,0,0),(1,1,0),(1,2,0)]
 pre=[]
 for k in ks:
  kk=np.array(k);Q=[M.idx.get(tuple(kk-p),-1)for p in M.keys];ps=np.flatnonzero(np.array(Q)>=0);qs=np.array(Q)[ps]
  c=-9*np.sum(M.keys[ps]*M.keys[qs],axis=1);w=M.g*c/(M.K[ps]+M.K[qs]+2*m)
  pre.append((ps,qs,c,w,4*np.sum(w**2/(M.K[qs]+m))*2))
 for seed in SEEDS[R]:
  f=P/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.load(open(P/f'R{R}_static_drift_{seed}_receipt.json'));assert hashlib.sha256(f.read_bytes()).hexdigest()==rec['sha256']
  X0=np.load(f)['snapshots']
  for lev in (0,1):
   arr=X0[lev];flat=arr.reshape(-1,M.N);res=[]
   for i in range(0,len(flat),24):
    X=flat[i:i+24];Y,KY=M.field(np.stack([X,X*M.K]));sq,ab=M.modes(np.stack([Y*Y,Y*KY]))
    beta=M.g*(ab-.5*M.K*sq)
    delt=M.drift_defect(X[None])[0]+(m-M.m[0])*X
    r=[]
    for k,(p,q,c,w,qref) in zip(ks,pre):
     D=2*w*X[:,q];h=np.sum(w*X[:,p]*X[:,q],axis=-1)
     if k==(0,0,0):h-=np.sum(w/(M.K[p]+m))
     b=np.sum(M.g*c*X[:,p]*X[:,q],axis=-1);assert np.max(abs(b-beta[:,M.idx[k]]))<1e-10
     dyn=np.sum(D*delt[:,p],axis=-1);act=np.sum(D*beta[:,p],axis=-1)
     br=2*np.sum(abs(D)**2,axis=-1)
     r.append(np.stack([br/qref,abs(h)**2,abs(act)**2,abs(dyn)**2,abs(dyn-act)**2],axis=-1))
    res.append(np.stack(r,axis=-2))
   stats=np.concatenate(res).reshape(arr.shape[:2]+(len(ks),5));means=stats.mean(0);point=means.mean(0);se=means.std(0,ddof=1)/np.sqrt(len(means))
   row=dict(R=R,seed=seed,level=['coarse','fine'][lev],k=[list(k) for k in ks],point=point.tolist(),chain_SE=se.tolist(),raw_sha256=rec['sha256'])
   rows.append(row);print(R,seed,lev,point[:,0].tolist(),flush=True)
 (P/'STATIC_UV_CORRECTOR_DIAGNOSTIC.json').write_text(json.dumps(dict(scope='prior approved unordered active finite-step full-state snapshots; static diagnostic only; no population, dynamics, or new samples',columns=['bracket/reference','corrector_L2','active_self_instant_L2','total_defect_instant_L2','passive_defect_instant_L2'],rows=rows),indent=2)+'\n')
