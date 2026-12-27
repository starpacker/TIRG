import numpy as np,json,math
from scipy.optimize import minimize_scalar
from fractions import Fraction
from pathlib import Path
here=Path(__file__).resolve().parent
def load(f):return json.loads((here/f).read_text())
def run():
 t=.013;r=load('canonical_backward_real_rank_013.json');R=np.sqrt(np.maximum(np.array(r['rank_real_squares']),0));b=load('canonical_active_score_reference_screen.json');d=load('canonical_score_drift_wick.json')
 J=np.zeros(6);J[1]=np.sqrt(t/2)*abs(float(Fraction(b['mean_uniform'])))+t/2*np.sqrt(d['rank1_square_hi'])
 J[3]=np.sqrt(t/2*b['b_variance'])+t/2*np.sqrt(d['rank3_square_hi']);J[5]=t/2*np.sqrt(d['rank5_square_hi'])
 z=np.zeros(14)
 for n,a in enumerate(R):
  for k,c in enumerate(J):
   if not a*c:continue
   for q in range(min(n,k)+1):
    l=n+k-2*q;z[l]+=a*c*math.factorial(q)*math.comb(n,q)*math.comb(k,q)*math.sqrt(math.factorial(l)/(math.factorial(n)*math.factorial(k)))
 def hyper(p):
  q=p/(p-1);return np.sqrt(np.dot((2*p-1)**np.arange(len(R)),R*R)*np.dot((2*q-1)**np.arange(len(J)),J*J))
 p=minimize_scalar(hyper,bounds=(1.01,3),method='bounded');res=dict(scope='diagnostic rank product norm upper based on numerical R0 rank norms, exact formula but not outward combined certificate',t=t,R0_RMS=float(np.linalg.norm(R)),R0_rank_rms=R.tolist(),score_rank_upper=J.tolist(),tensor_product_RMS_upper=float(np.linalg.norm(z)),hypercontract_RMS_upper=float(p.fun),hyper_p=float(p.x),empirical_signed_product_RMS=load('canonical_backward_mixed_score_013.json')['signed_sum_RMS'][1])
 (here/'canonical_backward_rank_product_screen.json').write_text(json.dumps(res,indent=2)+'\n');print(res)
if __name__=='__main__':run()
