"""Separate high-only directional Stein integrand by exact Gaussian degree.
Same fixed static subset as high-only comparison, no new acquisition.
"""
from wick_high_only_stein import setup_cube
from wick_directional_stein_bound import gaussian_square
from static_wick_high_corrector import sha,HERE
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,NOISE,drift
import numpy as np,json
def batch(M,X,p,low,cfg):
 b=drift(M,X);B0=-(M.K+M.m[0])*X;B=b-B0;zero=np.zeros(M.N);out=[]
 for A,V,w in cfg:
  f,df,gn,parts=gaussian_square(M,X*A,V,A*B*(~low),zero,p,True,True)
  out.append(np.column_stack([f,gn,parts]))
 return np.stack(out,1)/NOISE[9]
def run(R):
 r,h=PARAM[R];M=FieldStrang(R,r,h,H).model;p,low,cfg,ref=setup_cube(M);roots=[];shas=[]
 for seed in SEEDS[R]:
  src=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert sha(src)==rec['sha256'];shas.append(rec['sha256']);arr=np.load(src)['snapshots'];levels=[]
  for l in range(2):
   chains=[]
   for c in range(N):
    X=arr[l,::15,c,:];chains.append(np.concatenate([batch(M,X[j:j+3],p,low,cfg)for j in range(0,len(X),3)]).mean(0))
   levels.append(chains)
  roots.append(levels)
 x=np.array(roots).transpose(1,0,2,3,4).reshape(2,2*N,len(cfg),5);w=np.array([v[2]for v in cfg])
 def summ(a):return (np.sqrt(np.maximum(a[:,1:],0))*w[:,None]).sum(0)
 a=x.mean(1);v=np.array([summ(q)for q in a]);jk=np.array([[summ(np.delete(x[l],j,axis=0).mean(0))for l in range(2)]for j in range(2*N)])
 se=np.sqrt((len(jk)-1)/len(jk)*((jk-jk.mean(0))**2).sum(0))
 d=dict(scope='high-only reference Stein directional Gaussian-degree split, fixed same static subset, finite quadrature not certified',R=R,kappa=M.kap,raw_sha256=shas,snapshot_stride=15,columns=['J_H','J_H_mean','J_H_single_covariance','J_H_double_covariance'],point=v.tolist(),chain_jackknife_SE=se.tolist(),node_means=a.tolist(),weights=w.tolist())
 (HERE/f'R{R}_static_wick_high_only_directional_parts.json').write_text(json.dumps(d,indent=2)+'\n')
 print(R,'fine',v[1].tolist(),'SE',se[1].tolist(),flush=True)
if __name__=='__main__':
 for R in PARAM:run(R)
