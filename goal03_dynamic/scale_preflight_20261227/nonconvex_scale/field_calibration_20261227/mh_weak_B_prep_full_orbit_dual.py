"""Reprice preparation dual on exact full cubic-group test projection using frozen prior trial."""
from mh_weak_B_prep_full_orbit import *
import mh_weak_B_preparation_dual as prepmod
if __name__=='__main__':
 tr=np.load(HERE/'MH_WEAK_B_CHARGED_TRIAL_8351_11.npz');poly=polynomial_F(tr,True);pre=prepare_poly(poly)
 prepmod.test=lambda tr,x:eval_poly(x/np.sqrt(v)[None],pre)
 prep=prepmod.fit(tr,root=197501,lg=10)
 # fit writes the same default file; archive full orbit separately (original is regenerable).
 (HERE/'MH_WEAK_B_PREPARATION_DUAL_TRIAL.npz').replace(HERE/'MH_WEAK_B_PREP_FULL_ORBIT_DUAL_TRIAL.npz')
 out=[]
 for root in (8751,8752):
  r=prepmod.audit(tr,prep,root,lg=9);out.append(r)
  with open(HERE/'MH_WEAK_B_PREP_FULL_ORBIT_DUAL.json','w')as f:json.dump(dict(scope='full physical cubic group averaged preparation test; actual mathematical residual audit, not a population certificate',runs=out),f,default=lambda x:x.tolist(),indent=2)
  eh=np.sqrt(r['forward_error'][:,:,0]);eq=np.sqrt(r['dual_error'][:,0]);print(root,'signed',np.sum(r['signed'],axis=1),'dual product',eh@np.cumsum(eq[::-1])[::-1],'F projection L2',r['F_projection_error_L2'],flush=True)
