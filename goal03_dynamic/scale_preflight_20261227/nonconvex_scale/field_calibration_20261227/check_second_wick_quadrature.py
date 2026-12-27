"""Compare reference OU inverse residual versus true commutator on fixed archived snapshots."""
from wick_commutator_ou import precompute,avg_comm,second_corrector
from static_wick_high_corrector import prep,evaluate,sha,HERE
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,drift,NOISE
import numpy as np,json
CONFIGS=((6,6.),(12,6.),(12,12.),(24,12.))
def run(R):
 r,h=PARAM[R];M=FieldStrang(R,r,h,H).model;pr=prep(M);xs=[];raw=[]
 for seed in SEEDS[R]:
  p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert sha(p)==rec['sha256'];raw.append(rec['sha256']);a=np.load(p)['snapshots'];xs.append(a[1,0,:,:])
 X=np.concatenate(xs);b=drift(M,X);b0=-(M.K+M.m[0])*X;eta2,eta3,Le2,Le3,F2,F3=evaluate(X,b,pr);lam=pr['cfg'][2,2];C=(Le2+Le3-lam*(eta2+eta3)+F2+F3)[:,2]
 den=NOISE[9];rows=[]
 for order,extent in CONFIGS:
  p=precompute(M,pr,order=order,extent=extent)
  low=M.K<p['cut'];cov=(1/(M.K+M.m[0]))*(~low);st=p['calc_sums'](cov,np.zeros(M.N))
  CL,_=avg_comm(M,X*low,np.zeros_like(X),p,st);CH=C-CL
  e,L=second_corrector(M,X,b,p);e0,L0=second_corrector(M,X,b0,p)
  assert np.max(abs(e-e0))<1e-10
  d0=CH-(lam*e-L0);c2=L-L0;res=d0+c2
  norms=[np.mean(abs(z)**2)/den for z in [CH,d0,c2,res,e]]
  rows.append(norms)
 out=dict(scope='fixed first retained fine snapshots in each independent chain; deterministic quadrature diagnostic not physics certificate',R=R,raw_sha256=raw,configs=CONFIGS,columns=['reference_high_source_norm2','reference_inverse_defect_norm2','true_second_commutator_norm2','actual_residual_norm2','eta2_norm2'],rows=rows)
 (HERE/f'R{R}_second_wick_quadrature.json').write_text(json.dumps(out,indent=2)+'\n')
 print(R,rows,flush=True)
if __name__=='__main__':
 for R in PARAM:run(R)
