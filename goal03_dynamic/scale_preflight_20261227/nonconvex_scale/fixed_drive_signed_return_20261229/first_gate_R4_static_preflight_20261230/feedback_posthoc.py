"""Actual A/G/C signed return ledger from authorized static samples only.
Finite-burn development. No fitting, no new integrations, no gate threshold.
"""
import sys,json
from pathlib import Path
import numpy as np
d=Path(sys.argv[1]);r=json.loads((d/'RECEIPT.json').read_text());R=int(r.get('size_R',4));V=R**3
z=np.load(d/'STATIC_DEVELOPMENT.npz');x=z['physical_scalar'];lm=z['low_modes'];K=z['K'][z['low_indices']];a=.18*np.sqrt(3)
def full(arr,t):
 q,A,G,C,*_=np.moveaxis(arr,-1,0);S=q.var();W=q-q.mean();cv=lambda y:float(np.mean(W*(y-y.mean()))/S)
 ell=t+A.mean()/6+cv(q**3)/18
 BG=a*cv(G);BC=-cv(C)/18;BA=-cv(q*(A-A.mean()))/6;B=BA+BG+BC
 return dict(chi=float(V*S),m=float(q.mean()),ell=float(ell),B_G=BG,B_C=BC,B_A=BA,B0=B,loop_gain=float(B/ell),net_restoring=float(ell-B),stationarity_identity_residual=float((ell-B)-1/(V*S)),mean_b=float(arr[...,9].mean()))
rows=[]
for rate in range(2):
 for j,t in enumerate(z['taus']):
  arr=x[:,rate,j]; subs=arr[::4];low=lm[:,rate,j]
  assert len(subs)==len(low)
  q=subs[...,0];W=q-q.mean();S=q.var()
  ledger=full(subs,t);shell=[]
  for k in sorted(set(K.tolist())):
   if k==0: continue
   mask=K==k;A=np.sum(np.abs(low[...,mask])**2,axis=-1)/R
   cv=lambda y:float(np.mean(W*(y-y.mean()))/S)
   bg=a*k/(9*R*R)*cv(A);ba=-cv(q*(A-A.mean()))/6
   shell.append(dict(K_eng=int(k),kappa=float(np.sqrt(k)/(3*R)),count=int(mask.sum()),A=float(A.mean()),cov_q_A_over_S=cv(A),B_A=ba,B_G=bg,B_AG=ba+bg))
  sa=sum(p['B_A'] for p in shell);sg=sum(p['B_G'] for p in shell)
  rows.append(dict(R=R,rate=['coarse','fine'][rate],tau=float(t),all=full(arr,t),chains=[full(arr[:,c],t) for c in range(arr.shape[1])],first_half=full(arr[:len(arr)//2],t),second_half=full(arr[len(arr)//2:],t),same_stride_aggregate=ledger,shells=shell,low_B_A=sa,low_B_G=sg,low_B_AG=sa+sg,remaining_B_AG=ledger['B_A']+ledger['B_G']-sa-sg))
(d/'FEEDBACK_POSTHOC.json').write_text(json.dumps(dict(scope='same acquired static development only; no stationary or asymptotic certification',rows=rows),indent=2))
