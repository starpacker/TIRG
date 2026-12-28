"""Nominal pure mathematical Gaussian/Gibbs static Gram. No physical data."""
import sys,time,json,hashlib
from pathlib import Path
import numpy as np
from a_hodge_vector_evaluate import *
BASE=PTH.parent.parent;sys.path.insert(0,str(BASE/'fn_field_R5_primal'))
from hodge_vector_evaluate import evaluate_vector
from static_active_triad_hodge import setup,get
def dot(a,b):return np.einsum('ni,ni->n',a,b.conj()).real
def main():
 t0=time.process_time();out=[]
 # Deterministic real Fourier state; numerical check δν B=C_gauss solenoidal.
 j=np.arange(M.N)-zero;X=(.012*np.cos(j*.17)+.017j*np.sin(j*.13))[None,:];X[:,zero]=.2
 _,G=get(M,X,setup(M));C=decompose(M,X,drift(M,X))[1]
 # Active C_y gradient projection using weighted triad average:
 D=np.zeros_like(X);pcoef=(g/2*(K[q]+K[l]-K[p])*lam[p]+g/2*(K[p]+K[l]-K[q])*lam[q]+g/2*(K[p]+K[q]-K[l])*lam[l])/(lam[p]+lam[q]+lam[l])
 D[:,ids]=np.add.reduceat(X[:,q]*X[:,l]*pcoef[None,:],starts,axis=1)
 Cs=C-D;Cs[:,zero]=0.;e=float(np.max(abs(high_form(X,lam*X)-Cs)));assert e<1e-10,e
 print('Gaussian solenoidal B identity',e,flush=True)
 for held,seed in enumerate(ROOTS):
  X,lw,_=proposal(M,9,seed);W=np.exp(lw-logsumexp(lw));G=[];comp=[];hid=[]
  for j in range(0,len(X),16):
   Y=X[j:j+16];P,A=decompose(M,Y,drift(M,Y));F,Hh,Hm,rb=evaluate_a_flux(Y,P,held)
   B=np.stack([-evaluate_vector(Y,P,i)[...,::-1]for i in range(3)],1)
   Z=np.concatenate([F[:,None,:],B],axis=1);G.append(np.einsum('nki,nli->nkl',Z,Z.conj()).real)
   comp.append(np.stack([dot(Hh,Hh),dot(Hm,Hm),dot(Hh,Hm),rb*rb,dot(F,F)],1))
   # Verify old energy basis calculation direct.
   T,En,AA,bt,kk=calc(M,Y);cc=np.asarray(rows[held]['control_coeff']);ww=np.asarray(rows[held]['w_coeff']);t=T
   ref=bt-AA@cc[:len(ks)]-t*(AA@cc[len(ks):])-(ww[0]+ww[1]*t+ww[2]*t*t)
   hid.append(np.max(abs(ref-rb)))
  A=np.concatenate(G);C=np.concatenate(comp)
  E0=A.mean(0);Em=np.einsum('n,nij->ij',W,A);co0=C.mean(0);com=W@C
  # q=projection PSD: for exact Gram U, <a,Tb> bracket U0j/2 ± sqrt(U00*Ujj)/2.
  def bounds(E):return np.stack([E[0,1:]/2-.5*np.sqrt(E[0,0]*np.diag(E)[1:]),E[0,1:]/2+.5*np.sqrt(E[0,0]*np.diag(E)[1:])],1).tolist()
  o=dict(held=held,seed=seed,gaussian_full_polynomial_Gram=E0.tolist(),gibbs_nominal_full_polynomial_Gram=Em.tolist(),gaussian_components=co0.tolist(),gibbs_components=com.tolist(),gaussian_Hminus1_trial_norm=np.sqrt(np.diag(E0)).tolist(),gibbs_Hminus1_trial_norm=np.sqrt(np.diag(Em)).tolist(),gaussian_projection_cross_brackets=bounds(E0),gibbs_nominal_projection_cross_brackets=bounds(Em),energy_control_replay_error=float(max(hid)),weighted_ESS=float(1/(W@W)))
  print(o,flush=True);out.append(o)
 names=[PTH/'a_hodge_vector_evaluate.py',PTH/'A_HODGE_FLUX_COMPACT.json',BASE/'R5_PASSIVE_CONDITIONAL_BBAR_CONTROL.json',BASE/'fn_field_R5_primal/hodge_vector_evaluate.py']+[BASE/'fn_field_R5_primal'/f'HODGE_{k}{i}_RATIONAL.txt' for k in ('B','WDIFF')for i in range(3)]
 report=dict(scope='actual polynomial flux mathematical Gaussian/Gibbs static Gram; no physical data; all numbers nominal, no exact integration',convention='a,b use common δ=-div_mu; b Hodge covector negated and reversed; a low Q contraction upper surrogate with b conditional mean=0',B_solenoidal_exact_fixture_error=e,records=out,source_sha={str(p.relative_to(BASE)):hashlib.sha256(p.read_bytes()).hexdigest()for p in names},cpu_seconds=time.process_time()-t0)
 (PTH/'R5_A_HODGE_GRAM_NOMINAL.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':main()
