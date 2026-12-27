"""Existing static unordered snapshots only: holdout conservative drift fits on
actual six real camera coordinates. No new trajectories or time direction.
"""
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,CAM,sha,drift
from pathlib import Path
from itertools import product
import numpy as np,json
HERE=Path(__file__).resolve().parent
def real(a):return np.stack([np.sqrt(2)*a.real,np.sqrt(2)*a.imag],axis=-1).reshape(len(a),-1)
def basegrad(x,scale,cam):
    y=(x[:,0::2]+1j*x[:,1::2])/scale
    r=abs(y)**2;n=len(x);D=np.zeros((n,3,6))
    for j in range(3):
       D[:,j,2*j]=2*x[:,2*j]/scale[j]**2
       D[:,j,2*j+1]=2*x[:,2*j+1]/scale[j]**2
    grads=[];names=[];degree=[]
    for p in product(range(4),repeat=3):
       if not 1<=sum(p)<=3:continue
       G=np.zeros((n,6))
       for j in range(3):
          if not p[j]:continue
          a=np.ones(n)*p[j]
          for k in range(3):a*=r[:,k]**(p[k]-(k==j))
          G+=a[:,None]*D[:,j]
       grads.append(G);names.append('rad'+str(p));degree.append('linear' if sum(p)==1 else 'radial')
    pw=(1,2,1)if cam=='A'else(1,1,1)
    signs=(1,1,1)if cam=='A'else(-1,1,1)
    z=np.stack([y[:,j]if signs[j]==1 else y[:,j].conj()for j in range(3)],axis=1)
    c=np.prod(z**np.array(pw),axis=1);Gc=np.zeros((n,6),complex)
    for j in range(3):
       a=np.ones(n,complex)*pw[j]/scale[j]
       for k in range(3):a*=z[:,k]**(pw[k]-(k==j))
       Gc[:,2*j]=a;Gc[:,2*j+1]=1j*signs[j]*a
    grads.append(Gc.real);names.append('Re closure');degree.append('closure')
    for j in range(3):
       grads.append(Gc.real*r[:,j,None]+c.real[:,None]*D[:,j]);names.append('Re closure r'+str(j));degree.append('closure')
    if cam=='B':
       grads.append((2*c[:,None]*Gc).real);names.append('Re closure²');degree.append('closure')
    return np.stack(grads,axis=2),names,degree
def load(R):
    r,H0=PARAM[R];M=FieldStrang(R,r,H0,H).model
    streams={}
    for cam,ps in CAM.items():
      ids=[M.idx[p]for p in ps];dat=[]
      for seed in SEEDS[R]:
       p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rc=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert sha(p)==rc['sha256']
       a=np.load(p)['snapshots'];levels=[]
       for lev in range(2):
        chains=[]
        for ci in range(N):
         X=a[lev,:,ci,:];B=np.concatenate([drift(M,X[j:j+12])for j in range(0,len(X),12)])
         chains.append((real(X[:,ids]),real(B[:,ids])))
        levels.append(chains)
       dat.append(levels)
      streams[cam]=dat
    return streams
def analyze(R):
    streams=load(R);kap=R/3;report={}
    for cam,dat in streams.items():
     result=[]
     for level in range(2):
      errors=[];coeffs=[];features=[]
      # fit one independent root; evaluate the other, then swap.
      for train in range(2):
       tx,tb=map(np.concatenate,zip(*dat[train][level]))
       scale=np.sqrt(np.mean(tx.reshape(len(tx),3,2)**2,axis=(0,2)))
       G,names,groups=basegrad(tx,scale,cam);cols=[]
       for kind in ('linear','radial','closure'):
        jj=[i for i,group in enumerate(groups)if group=='linear' or (kind in ('radial','closure') and group=='radial')or kind=='closure']
        A=G[:,:,jj].reshape(-1,len(jj));target=tb.ravel()
        w=np.sqrt(np.mean(A*A,axis=0));w=np.maximum(w,1e-12);M=A/w
        gram=M.T@M/len(M);rhs=M.T@target/len(M)
        c=np.linalg.solve(gram+1e-5*np.eye(len(jj)),rhs)/w
        cols.append((jj,c))
       # Also arbitrary low conditional drift regression with same invariant scalar basis
       # would not be guaranteed a reversible gradient; omitted from strict criterion.
       for x,b in dat[1-train][level]:
        A,_,_=basegrad(x,scale,cam);e=[np.mean(np.sum(b*b,axis=1))]
        for jj,c in cols:
         res=b-A[:,:,jj]@c;e.append(np.mean(np.sum(res*res,axis=1)))
        errors.append(e)
       coeffs.append([dict(names=[names[j]for j in jj],coef=c.tolist())for jj,c in cols])
      e=np.array(errors);mean=e.mean(0);se=e.std(0,ddof=1)/np.sqrt(len(e))
      result.append(dict(mean=mean.tolist(),nominal_held_chain_SE=se.tolist(),physical_rate_over_D=(mean/kap**2).tolist(),movie_KL_reference_upper_plugin=(.016*mean/4).tolist(),held_chain_errors=e.tolist(),fits=coeffs))
     report[cam]=result
    out=dict(scope='static diagnostic only; original existing calibrated conjugate-field R3–5 snapshots; causal path bound requires true stationary expectations, not finite sample plug-ins',R=R,columns=['raw','linear gradient','radial degree≤6 gradient','radial+closure gradient'],cameras=report)
    (HERE/f'R{R}_static_reversible_cut_drift.json').write_text(json.dumps(out,indent=2)+'\n')
    for cam in CAM:print(R,cam,'fine',report[cam][1]['mean'],'phys',report[cam][1]['physical_rate_over_D'],'movie ref plug-in',report[cam][1]['movie_KL_reference_upper_plugin'],flush=True)
if __name__=='__main__':
 for R in PARAM:analyze(R)
